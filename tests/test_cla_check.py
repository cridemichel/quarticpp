#!/usr/bin/env python3
"""Unit tests for scripts/cla_check.py using an in-memory fake GitHub API."""

from __future__ import annotations

import pathlib
import sys
import unittest
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import cla_check  # noqa: E402


class FakeGitHubAPI:
    def __init__(self, default_branch: str = "master") -> None:
        self.branches: dict[str, str] = {default_branch: "base-sha-000"}
        self.files: dict[tuple[str, str], tuple[str, str]] = {}
        self.prs: dict[int, dict[str, Any]] = {}
        self.commits: dict[int, list[dict[str, Any]]] = {}
        self.comments: dict[int, list[dict[str, Any]]] = {}
        self.statuses: list[dict[str, Any]] = []
        self._next_comment_id = 100
        self._next_file_rev = 1

    def add_pr(
        self,
        number: int,
        author_login: str,
        commit_logins: list[str],
        head_sha: str = "head-sha-123",
        base_ref: str = "master",
        author_type: str = "User",
    ) -> None:
        self.prs[number] = {
            "number": number,
            "user": {"login": author_login, "id": 1000, "type": author_type},
            "head": {"sha": head_sha},
            "base": {"ref": base_ref},
        }
        self.commits[number] = [
            {"author": {"login": login, "id": 2000 + i, "type": "User"}}
            for i, login in enumerate(commit_logins)
        ]
        self.comments.setdefault(number, [])

    def get_pr(self, pr_number: int) -> dict[str, Any]:
        return self.prs[pr_number]

    def list_pr_commits(self, pr_number: int) -> list[dict[str, Any]]:
        return list(self.commits.get(pr_number, []))

    def list_issue_comments(self, pr_number: int) -> list[dict[str, Any]]:
        return list(self.comments.get(pr_number, []))

    def create_issue_comment(self, pr_number: int, body: str) -> dict[str, Any]:
        cid = self._next_comment_id
        self._next_comment_id += 1
        entry = {"id": cid, "body": body}
        self.comments.setdefault(pr_number, []).append(entry)
        return entry

    def update_issue_comment(self, comment_id: int, body: str) -> dict[str, Any]:
        for clist in self.comments.values():
            for entry in clist:
                if entry["id"] == comment_id:
                    entry["body"] = body
                    return entry
        raise KeyError(comment_id)

    def set_commit_status(
        self, sha: str, state: str, description: str, target_url: str
    ) -> dict[str, Any]:
        record = {
            "sha": sha,
            "state": state,
            "description": description,
            "target_url": target_url,
        }
        self.statuses.append(record)
        return record

    def get_branch_sha(self, branch: str) -> str | None:
        return self.branches.get(branch)

    def create_branch(self, branch: str, sha: str) -> None:
        self.branches[branch] = sha

    def get_file(self, path: str, ref: str) -> tuple[str, str] | None:
        return self.files.get((ref, path))

    def put_file(
        self, path: str, content: str, message: str, branch: str, sha: str | None
    ) -> None:
        assert branch in self.branches, f"Branch {branch} must exist before writing"
        existing = self.files.get((branch, path))
        if existing is not None:
            assert existing[1] == sha, "Optimistic concurrency SHA mismatch"
        new_sha = f"blob-sha-{self._next_file_rev}"
        self._next_file_rev += 1
        self.files[(branch, path)] = (content, new_sha)


class TestCLACheck(unittest.TestCase):
    def test_unsigned_pr_fails_and_posts_instructions(self) -> None:
        api = FakeGitHubAPI()
        api.add_pr(42, "alice", ["alice"])
        rc = cla_check.handle_event(
            "pull_request_target",
            {"pull_request": {"number": 42}, "repository": {"default_branch": "master"}},
            api,
            repo="cridemichel/quarticpp",
            allowlist={"cridemichel"},
        )
        self.assertEqual(rc, 1)
        self.assertEqual(len(api.comments[42]), 1)
        self.assertIn("@alice", api.comments[42][0]["body"])
        self.assertIn(cla_check.SIGN_PHRASE, api.comments[42][0]["body"])
        self.assertEqual(api.statuses[-1]["state"], "failure")

    def test_signing_comment_records_signature_and_turns_green(self) -> None:
        api = FakeGitHubAPI()
        api.add_pr(42, "alice", ["alice"])

        # Step 1: PR opens unsigned
        rc1 = cla_check.handle_event(
            "pull_request_target",
            {"pull_request": {"number": 42}, "repository": {"default_branch": "master"}},
            api,
            repo="cridemichel/quarticpp",
            allowlist={"cridemichel"},
        )
        self.assertEqual(rc1, 1)

        # Step 2: Alice signs via PR comment (even wrapped in markdown quote/backticks)
        rc2 = cla_check.handle_event(
            "issue_comment",
            {
                "issue": {"number": 42, "pull_request": {"url": "https://api.github.com/..."}},
                "comment": {
                    "id": 999,
                    "body": f"> `{cla_check.SIGN_PHRASE}`\n",
                    "user": {"login": "alice", "id": 1000},
                },
                "repository": {"default_branch": "master"},
            },
            api,
            repo="cridemichel/quarticpp",
            allowlist={"cridemichel"},
            now_iso="2026-12-11T10:30:00Z",
        )
        self.assertEqual(rc2, 0)
        # Signature branch & JSON file created with audit entry
        self.assertIn("cla-signatures", api.branches)
        stored = api.get_file("signatures/cla-v1.json", "cla-signatures")
        self.assertIsNotNone(stored)
        assert stored is not None
        store = cla_check.SignatureStore.from_json(stored[0])
        self.assertTrue(store.has_signed("alice"))
        self.assertEqual(store.signed_contributors[0]["comment_id"], 999)
        self.assertEqual(store.signed_contributors[0]["signed_at"], "2026-12-11T10:30:00Z")

        # Existing bot comment was updated in-place (no duplicate spam)
        self.assertEqual(len(api.comments[42]), 1)
        self.assertIn("CLA Check Passed", api.comments[42][0]["body"])
        self.assertEqual(api.statuses[-1]["state"], "success")

    def test_multi_author_pr_requires_every_contributor(self) -> None:
        api = FakeGitHubAPI()
        api.add_pr(7, "alice", ["alice", "bob"])

        # Alice signs, Bob has not
        rc1 = cla_check.handle_event(
            "issue_comment",
            {
                "issue": {"number": 7, "pull_request": {}},
                "comment": {
                    "id": 10,
                    "body": cla_check.SIGN_PHRASE,
                    "user": {"login": "alice", "id": 1000},
                },
                "repository": {"default_branch": "master"},
            },
            api,
            repo="cridemichel/quarticpp",
            now_iso="2026-12-11T10:30:00Z",
        )
        self.assertEqual(rc1, 1)
        self.assertIn("@bob", api.comments[7][0]["body"])
        self.assertNotIn("- @alice", api.comments[7][0]["body"])

        # Bob signs -> now passes
        rc2 = cla_check.handle_event(
            "issue_comment",
            {
                "issue": {"number": 7, "pull_request": {}},
                "comment": {
                    "id": 11,
                    "body": cla_check.SIGN_PHRASE,
                    "user": {"login": "bob", "id": 2001},
                },
                "repository": {"default_branch": "master"},
            },
            api,
            repo="cridemichel/quarticpp",
            now_iso="2026-12-11T10:31:00Z",
        )
        self.assertEqual(rc2, 0)
        self.assertEqual(api.statuses[-1]["state"], "success")

    def test_allowlisted_maintainers_and_bots_pass_automatically(self) -> None:
        api = FakeGitHubAPI()
        api.add_pr(12, "dependabot[bot]", ["dependabot[bot]"], author_type="Bot")
        rc = cla_check.handle_event(
            "pull_request_target",
            {"pull_request": {"number": 12}, "repository": {"default_branch": "master"}},
            api,
            repo="cridemichel/quarticpp",
        )
        self.assertEqual(rc, 0)
        self.assertEqual(api.statuses[-1]["state"], "success")

        api.add_pr(13, "CristianBurrini", ["CristianBurrini"])
        rc2 = cla_check.handle_event(
            "pull_request_target",
            {"pull_request": {"number": 13}, "repository": {"default_branch": "master"}},
            api,
            repo="cridemichel/quarticpp",
            allowlist={"cristianburrini"},
        )
        self.assertEqual(rc2, 0)
        self.assertEqual(api.statuses[-1]["state"], "success")

    def test_regular_issue_and_unrelated_comments_are_ignored(self) -> None:
        api = FakeGitHubAPI()
        rc_issue = cla_check.handle_event(
            "issue_comment",
            {
                "issue": {"number": 5},  # no pull_request key
                "comment": {"id": 1, "body": cla_check.SIGN_PHRASE, "user": {"login": "alice"}},
                "repository": {"default_branch": "master"},
            },
            api,
            repo="cridemichel/quarticpp",
        )
        self.assertEqual(rc_issue, 0)
        self.assertEqual(api.statuses, [])

        api.add_pr(5, "alice", ["alice"])
        rc_other = cla_check.handle_event(
            "issue_comment",
            {
                "issue": {"number": 5, "pull_request": {}},
                "comment": {"id": 2, "body": "Looks good to me!", "user": {"login": "bob"}},
                "repository": {"default_branch": "master"},
            },
            api,
            repo="cridemichel/quarticpp",
        )
        self.assertEqual(rc_other, 0)
        self.assertEqual(api.statuses, [])

    def test_recheck_command_reevaluates_pr(self) -> None:
        api = FakeGitHubAPI()
        api.add_pr(8, "alice", ["alice"])
        rc = cla_check.handle_event(
            "issue_comment",
            {
                "issue": {"number": 8, "pull_request": {}},
                "comment": {"id": 3, "body": "recheck", "user": {"login": "cridemichel"}},
                "repository": {"default_branch": "master"},
            },
            api,
            repo="cridemichel/quarticpp",
        )
        self.assertEqual(rc, 1)
        self.assertEqual(api.statuses[-1]["state"], "failure")


if __name__ == "__main__":
    unittest.main()
