# Contributing to quarticpp

We welcome bug reports, numerical edge cases, performance improvements, documentation fixes, and platform-portability contributions!

## Contributor License Agreement (CLA)

Because `quarticpp` is dual-licensed under **GNU GPL v3.0** ([LICENSE](LICENSE)) and **Commercial Licenses** ([LICENSE-COMMERCIAL.md](LICENSE-COMMERCIAL.md)), **all contributors must agree to the [Contributor License Agreement (CLA.md)](CLA.md)** before a pull request can be merged.

- **Individual contributors:** Check the CLA box in the pull request template and include the confirmation line from [CLA.md](CLA.md#7-how-to-sign-this-cla).
- **Corporate / employer-backed contributors:** Ensure you have employer permission or submit a corporate confirmation as described in [CLA.md](CLA.md#7-how-to-sign-this-cla).

## Development & Verification Checklist

Before opening a pull request, please verify your changes locally:

```bash
# Strict warning-free build & full test suite (no Boost/GMP required)
make test_werror

# OpenMP parallel batch tests (if OpenMP is available)
make test_omp

# Optional CMake package & consumer verification
cmake -B build -DCMAKE_BUILD_TYPE=Release -DQUARTICPP_BUILD_TESTS=ON -DQUARTICPP_ENABLE_WERROR=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

### Guidelines

- **Zero external dependencies** for standard `float` / `double` / `long double` headers (`quartic.hpp`, `quartic_warm.hpp`, `quartic_batch.hpp`, `quartic_batch_cmplx.hpp`, `quartic_batch_warm.hpp`, `quartic_batch_omp.hpp`, `pvector.hpp`).
- **Preserve numerical accuracy contracts:** Any optimization or refactor must pass all shared ACM TOMS Table 1, edge-case, differential, and multi-million-root stability checks in `tests/`.
- **Zero compiler warnings** under `-Wall -Wextra -Werror` (GCC/Clang) and `/W4 /WX` (MSVC).
- **Include regression tests** for bug fixes (reproducing the bug first) and new public APIs.
- **License header:** New source or header files should carry the project's SPDX header:
  ```cpp
  // SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial
  // Copyright (c) 2026 Cristiano De Michele
  ```
