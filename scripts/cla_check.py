#!/usr/bin/env python3
"""Automated GitHub Contributor License Agreement (CLA) verifier and recorder.

Designed to run from `.github/workflows/cla.yml` using only the Python standard
library and `GITHUB_TOKEN` (zero third-party actions or pip dependencies).

Core responsibilities:
  1. On `pull_request_target` (opened / synchronize / reopened):
     Inspect the PR opener and all commit authors, compare against the signed
     record (`signatures/cla-v1.json` stored on the dedicated `cla-signatures`
     branch), post or update a single CLA status comment, and fail the check if
     any human contributor has not yet signed.
  2. On `issue_comment` (created on a PR):
     - If the commenter posts the exact CLA signature phrase, record their
       signature in `signatures/cla-v1.json` on the `cla-signatures` branch,
       confirm receipt, and re-evaluate the PR.
     - If the comment is `recheck`, re-evaluate the PR without modifying
       signatures.
     - Otherwise ignore cleanly.

All GitHub API I/O is abstracted behind `GitHubClient` so every branch can be
thoroughly unit-tested offline via dependency injection.
"""

from __future__ import annotations

import base64
import datetime
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from typing import Any, Protocol

SIGN_PHRASE = "I have read the quarticpp Contributor License Agreement (CLA.md) and I hereby sign the CLA."
RECHECK_PHRASE = "recheck"
COMMENT_MARKER = "<!-- quarticpp-cla-bot -->"
DEFAULT_SIGNATURES_BRANCH = "cla-signatures"
DEFAULT_SIGNATURES_PATH = "signatures/cla-v1.json"
DEFAULT_CLA_VERSION = "1.0"
DEFAULT_ALLOWLIST = frozenset(
    {
        "dependabot[bot]",
        "github-actions[bot]",
        "renovate[bot]",
        "pre-commit-ci[bot]",
    }
)


@dataclass(frozen=True)
class Contributor:
    login: str
    user_id: int | None = None
    is_bot: bool = False


@dataclass
class SignatureStore:
    cla_version: str = DEFAULT_CLA_VERSION
    signed_contributors: list[dict[str, Any]] = field(default_factory=list)

    def signed_logins(self) -> set[str]:
        return {
            str(entry.get("login", "")).lower()
            for entry in self.signed_contributors
            if entry.get("login")
        }

    def has_signed(self, login: str) -> bool:
        return login.lower() in self.signed_logins()

    def add_signature(
        self,
        login: str,
        user_id: int | None,
        pr_number: int,
        comment_id: int | None,
        signed_at: str,
    ) -> bool:
        if self.has_signed(login):
            return False
        self.signed_contributors.append(
            {
                "login": login,
                "user_id": user_id,
                "pull_request": pr_number,
                "comment_id": comment_id,
                "cla_version": self.cla_version,
                "signed_at": signed_at,
            }
        )
        self.signed_contributors.sort(key=lambda e: str(e.get("login", "")).lower())
        return True

    def to_json(self) -> str:
        payload = {
            "cla_version": self.cla_version,
            "signed_contributors": self.signed_contributors,
        }
        return json.dumps(payload, indent=2) + "\n"

    @classmethod
    def from_json(cls, raw: str) -> "SignatureStore":
        data = json.loads(raw)
        return cls(
            cla_version=str(data.get("cla_version", DEFAULT_CLA_VERSION)),
            signed_contributors=list(data.get("signed_contributors", [])),
        )


class GitHubAPI(Protocol):
    def get_pr(self, pr_number: int) -> dict[str, Any]: ...
    def list_pr_commits(self, pr_number: int) -> list[dict[str, Any]]: ...
    def list_issue_comments(self, pr_number: int) -> list[dict[str, Any]]: ...
    def create_issue_comment(self, pr_number: int, body: str) -> dict[str, Any]: ...
    def update_issue_comment(self, comment_id: int, body: str) -> dict[str, Any]: ...
    def set_commit_status(
        self, sha: str, state: str, description: str, target_url: str
    ) -> dict[str, Any]: ...
    def get_branch_sha(self, branch: str) -> str | None: ...
    def create_branch(self, branch: str, sha: str) -> None: ...
    def get_file(self, path: str, ref: str) -> tuple[str, str] | None: ...
    def put_file(
        self, path: str, content: str, message: str, branch: str, sha: str | None
    ) -> None: ...


class UrllibGitHubClient:
    """Minimal GitHub REST API client using only Python's standard library."""

    def __init__(self, repo: str, token: str, api_base: str = "https://api.github.com") -> None:
        self.repo = repo
        self.token = token
        self.api_base = api_base.rstrip("/")

    def _request(
        self, method: str, endpoint: str, payload: dict[str, Any] | None = None
    ) -> Any:
        url = f"{self.api_base}{endpoint}"
        data = json.dumps(payload).encode("utf-8") if payload is not None else None
        req = urllib.request.Request(
            url,
            data=data,
            method=method,
            headers={
                "Authorization": f"Bearer {self.token}",
                "Accept": "application/vnd.github+json",
                "X-GitHub-Api-Version": "2022-11-28",
                "User-Agent": "quarticpp-cla-bot",
                "Content-Type": "application/json",
            },
        )
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read().decode("utf-8")
            return json.loads(raw) if raw else {}

    def get_pr(self, pr_number: int) -> dict[str, Any]:
        return self._request("GET", f"/repos/{self.repo}/pulls/{pr_number}")

    def list_pr_commits(self, pr_number: int) -> list[dict[str, Any]]:
        commits: list[dict[str, Any]] = []
        page = 1
        while True:
            batch = self._request(
                "GET",
                f"/repos/{self.repo}/pulls/{pr_number}/commits?per_page=100&page={page}",
            )
            if not batch:
                break
            commits.extend(batch)
            if len(batch) < 100:
                break
            page += 1
        return commits

    def list_issue_comments(self, pr_number: int) -> list[dict[str, Any]]:
        comments: list[dict[str, Any]] = []
        page = 1
        while True:
            batch = self._request(
                "GET",
                f"/repos/{self.repo}/issues/{pr_number}/comments?per_page=100&page={page}",
            )
            if not batch:
                break
            comments.extend(batch)
            if len(batch) < 100:
                break
            page += 1
        return comments

    def create_issue_comment(self, pr_number: int, body: str) -> dict[str, Any]:
        return self._request(
            "POST", f"/repos/{self.repo}/issues/{pr_number}/comments", {"body": body}
        )

    def update_issue_comment(self, comment_id: int, body: str) -> dict[str, Any]:
        return self._request(
            "PATCH", f"/repos/{self.repo}/issues/comments/{comment_id}", {"body": body}
        )

    def set_commit_status(
        self, sha: str, state: str, description: str, target_url: str
    ) -> dict[str, Any]:
        return self._request(
            "POST",
            f"/repos/{self.repo}/statuses/{sha}",
            {
                "state": state,
                "context": "quarticpp / CLA",
                "description": description[:140],
                "target_url": target_url,
            },
        )

    def get_branch_sha(self, branch: str) -> str | None:
        encoded = urllib.parse.quote(branch, safe="")
        try:
            data = self._request("GET", f"/repos/{self.repo}/git/ref/heads/{encoded}")
            return str(data["object"]["sha"])
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return None
            raise

    def create_branch(self, branch: str, sha: str) -> None:
        self._request(
            "POST",
            f"/repos/{self.repo}/git/refs",
            {"ref": f"refs/heads/{branch}", "sha": sha},
        )

    def get_file(self, path: str, ref: str) -> tuple[str, str] | None:
        encoded_path = urllib.parse.quote(path, safe="/")
        encoded_ref = urllib.parse.quote(ref, safe="")
        try:
            data = self._request(
                "GET",
                f"/repos/{self.repo}/contents/{encoded_path}?ref={encoded_ref}",
            )
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return None
            raise
        content = base64.b64decode(data["content"]).decode("utf-8")
        return content, str(data["sha"])

    def put_file(
        self, path: str, content: str, message: str, branch: str, sha: str | None
    ) -> None:
        encoded_path = urllib.parse.quote(path, safe="/")
        payload: dict[str, Any] = {
            "message": message,
            "content": base64.b64encode(content.encode("utf-8")).decode("ascii"),
            "branch": branch,
        }
        if sha is not None:
            payload["sha"] = sha
        self._request("PUT", f"/repos/{self.repo}/contents/{encoded_path}", payload)


def normalize_comment_lines(body: str) -> list[str]:
    """Strip whitespace and optional blockquote '>' prefixes from comment lines."""
    lines: list[str] = []
    for raw in body.splitlines():
        cleaned = raw.strip()
        while cleaned.startswith(">"):
            cleaned = cleaned[1:].strip()
        cleaned = cleaned.strip("`").strip()
        if cleaned:
            lines.append(cleaned)
    return lines


def is_sign_comment(body: str) -> bool:
    return any(line == SIGN_PHRASE for line in normalize_comment_lines(body))


def is_recheck_comment(body: str) -> bool:
    return any(line.lower() == RECHECK_PHRASE for line in normalize_comment_lines(body))


def is_allowlisted(contributor: Contributor, allowlist: set[str]) -> bool:
    login_lower = contributor.login.lower()
    if contributor.is_bot or login_lower.endswith("[bot]"):
        return True
    return login_lower in allowlist


def collect_pr_contributors(
    pr: dict[str, Any], commits: list[dict[str, Any]]
) -> list[Contributor]:
    """Return deduplicated contributors from the PR opener and all PR commits."""
    seen: dict[str, Contributor] = {}

    def _add(user: dict[str, Any] | None) -> None:
        if not user or not user.get("login"):
            return
        login = str(user["login"])
        key = login.lower()
        if key not in seen:
            seen[key] = Contributor(
                login=login,
                user_id=user.get("id"),
                is_bot=(str(user.get("type", "")).lower() == "bot"),
            )

    _add(pr.get("user"))
    for commit in commits:
        _add(commit.get("author"))

    return list(seen.values())


def load_signature_store(
    api: GitHubAPI, signatures_branch: str, signatures_path: str
) -> tuple[SignatureStore, str | None]:
    existing = api.get_file(signatures_path, signatures_branch)
    if existing is None:
        return SignatureStore(), None
    raw, sha = existing
    return SignatureStore.from_json(raw), sha


def save_signature_store(
    api: GitHubAPI,
    store: SignatureStore,
    existing_sha: str | None,
    signatures_branch: str,
    signatures_path: str,
    base_branch: str,
    signer_login: str,
    pr_number: int,
) -> None:
    if api.get_branch_sha(signatures_branch) is None:
        base_sha = api.get_branch_sha(base_branch)
        if base_sha is None:
            raise RuntimeError(f"Base branch {base_branch!r} not found")
        api.create_branch(signatures_branch, base_sha)

    api.put_file(
        path=signatures_path,
        content=store.to_json(),
        message=f"CLA: record signature by @{signer_login} (PR #{pr_number})",
        branch=signatures_branch,
        sha=existing_sha,
    )


def format_status_comment(
    unsigned: list[Contributor],
    signed: list[Contributor],
    cla_doc_url: str,
) -> str:
    if not unsigned:
        names = ", ".join(f"@{c.login}" for c in signed) if signed else "all contributors"
        return (
            f"{COMMENT_MARKER}\n"
            f"### CLA Check Passed\n\n"
            f"Thank you! Every contributor on this pull request ({names}) has signed the "
            f"[quarticpp Contributor License Agreement]({cla_doc_url}) or is allowlisted.\n"
        )

    missing_list = "\n".join(f"- @{c.login}" for c in unsigned)
    return (
        f"{COMMENT_MARKER}\n"
        f"### Contributor License Agreement (CLA) Required\n\n"
        f"Thank you for your contribution to **quarticpp**! Because this repository is "
        f"dual-licensed under GNU GPL v3.0 and commercial licenses, all contributors must "
        f"sign the [Contributor License Agreement]({cla_doc_url}) before a pull request can be merged.\n\n"
        f"The following contributor(s) have not yet signed:\n"
        f"{missing_list}\n\n"
        f"**To sign**, please read [CLA.md]({cla_doc_url}) and post a comment on this pull request "
        f"containing the exact sentence below:\n\n"
        f"```text\n{SIGN_PHRASE}\n```\n\n"
        f"*(To re-run this check manually, comment `recheck`.)*\n"
    )


def upsert_cla_comment(api: GitHubAPI, pr_number: int, body: str) -> None:
    comments = api.list_issue_comments(pr_number)
    for comment in comments:
        if COMMENT_MARKER in str(comment.get("body", "")):
            api.update_issue_comment(int(comment["id"]), body)
            return
    api.create_issue_comment(pr_number, body)


def evaluate_pr(
    api: GitHubAPI,
    pr_number: int,
    repo: str,
    signatures_branch: str,
    signatures_path: str,
    allowlist: set[str],
    default_branch: str,
) -> int:
    pr = api.get_pr(pr_number)
    commits = api.list_pr_commits(pr_number)
    contributors = collect_pr_contributors(pr, commits)
    store, _ = load_signature_store(api, signatures_branch, signatures_path)

    signed: list[Contributor] = []
    unsigned: list[Contributor] = []
    for contributor in contributors:
        if is_allowlisted(contributor, allowlist) or store.has_signed(contributor.login):
            signed.append(contributor)
        else:
            unsigned.append(contributor)

    base_ref = str(pr.get("base", {}).get("ref") or default_branch)
    cla_doc_url = f"https://github.com/{repo}/blob/{base_ref}/CLA.md"
    head_sha = str(pr.get("head", {}).get("sha", ""))

    body = format_status_comment(unsigned, signed, cla_doc_url)
    upsert_cla_comment(api, pr_number, body)

    if unsigned:
        missing = ", ".join(f"@{c.login}" for c in unsigned)
        if head_sha:
            api.set_commit_status(
                head_sha,
                "failure",
                f"CLA signature required from: {missing}",
                cla_doc_url,
            )
        print(f"CLA check failed for PR #{pr_number}; missing signatures: {missing}")
        return 1

    if head_sha:
        api.set_commit_status(
            head_sha,
            "success",
            "All contributors have signed the quarticpp CLA.",
            cla_doc_url,
        )
    print(f"CLA check passed for PR #{pr_number}.")
    return 0


def handle_event(
    event_name: str,
    event: dict[str, Any],
    api: GitHubAPI,
    repo: str,
    signatures_branch: str = DEFAULT_SIGNATURES_BRANCH,
    signatures_path: str = DEFAULT_SIGNATURES_PATH,
    allowlist: set[str] | None = None,
    now_iso: str | None = None,
) -> int:
    eff_allowlist = {u.lower() for u in DEFAULT_ALLOWLIST}
    if allowlist:
        eff_allowlist |= {u.lower() for u in allowlist}

    default_branch = str(event.get("repository", {}).get("default_branch", "master"))

    if event_name in ("pull_request_target", "pull_request"):
        pr = event.get("pull_request")
        if not pr:
            print("No pull_request payload found; skipping.")
            return 0
        return evaluate_pr(
            api=api,
            pr_number=int(pr["number"]),
            repo=repo,
            signatures_branch=signatures_branch,
            signatures_path=signatures_path,
            allowlist=eff_allowlist,
            default_branch=default_branch,
        )

    if event_name == "issue_comment":
        issue = event.get("issue", {})
        if "pull_request" not in issue:
            print("Comment is on a regular issue (not a PR); ignoring.")
            return 0

        comment = event.get("comment", {})
        body = str(comment.get("body", ""))
        if COMMENT_MARKER in body:
            print("Ignoring CLA bot's own comment.")
            return 0

        pr_number = int(issue["number"])
        commenter = comment.get("user", {})
        login = str(commenter.get("login", ""))
        user_id = commenter.get("id")
        comment_id = comment.get("id")

        if is_sign_comment(body):
            if not login:
                print("Commenter login missing; cannot record signature.", file=sys.stderr)
                return 1
            store, sha = load_signature_store(api, signatures_branch, signatures_path)
            timestamp = now_iso or (
                datetime.datetime.now(datetime.timezone.utc)
                .replace(microsecond=0)
                .isoformat()
                .replace("+00:00", "Z")
            )
            added = store.add_signature(
                login=login,
                user_id=user_id,
                pr_number=pr_number,
                comment_id=comment_id,
                signed_at=timestamp,
            )
            if added:
                save_signature_store(
                    api=api,
                    store=store,
                    existing_sha=sha,
                    signatures_branch=signatures_branch,
                    signatures_path=signatures_path,
                    base_branch=default_branch,
                    signer_login=login,
                    pr_number=pr_number,
                )
                print(f"Recorded CLA signature for @{login} on PR #{pr_number}.")
            else:
                print(f"@{login} has already signed the CLA.")
            return evaluate_pr(
                api=api,
                pr_number=pr_number,
                repo=repo,
                signatures_branch=signatures_branch,
                signatures_path=signatures_path,
                allowlist=eff_allowlist,
                default_branch=default_branch,
            )

        if is_recheck_comment(body):
            return evaluate_pr(
                api=api,
                pr_number=pr_number,
                repo=repo,
                signatures_branch=signatures_branch,
                signatures_path=signatures_path,
                allowlist=eff_allowlist,
                default_branch=default_branch,
            )

        print("Comment does not contain CLA signature or recheck command; ignoring.")
        return 0

    print(f"Unhandled event {event_name!r}; ignoring.")
    return 0


def parse_allowlist(raw: str) -> set[str]:
    return {item.strip().lower() for item in raw.split(",") if item.strip()}


def main() -> int:
    event_name = os.environ.get("GITHUB_EVENT_NAME", "")
    event_path = os.environ.get("GITHUB_EVENT_PATH", "")
    repo = os.environ.get("GITHUB_REPOSITORY", "")
    token = os.environ.get("GITHUB_TOKEN", "")
    signatures_branch = os.environ.get("CLA_SIGNATURES_BRANCH", DEFAULT_SIGNATURES_BRANCH)
    signatures_path = os.environ.get("CLA_SIGNATURES_PATH", DEFAULT_SIGNATURES_PATH)
    allowlist = parse_allowlist(os.environ.get("CLA_ALLOWLIST", ""))

    if not event_name or not event_path or not repo or not token:
        print(
            "Missing required GitHub Actions environment variables "
            "(GITHUB_EVENT_NAME, GITHUB_EVENT_PATH, GITHUB_REPOSITORY, GITHUB_TOKEN).",
            file=sys.stderr,
        )
        return 2

    with open(event_path, encoding="utf-8") as fh:
        event = json.load(fh)

    api = UrllibGitHubClient(repo=repo, token=token)
    return handle_event(
        event_name=event_name,
        event=event,
        api=api,
        repo=repo,
        signatures_branch=signatures_branch,
        signatures_path=signatures_path,
        allowlist=allowlist,
    )


if __name__ == "__main__":
    raise SystemExit(main())
