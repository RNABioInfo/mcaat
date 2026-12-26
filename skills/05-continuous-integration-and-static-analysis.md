---
name: continuous-integration-and-static-analysis
description: Use when changing CI, compiler warnings, sanitizers, formatting or linting.
---

# Continuous integration and static analysis

**Goal.** No defect that a machine can find reaches the main branch.

**Industry basis.** Continuous Delivery (Humble, Farley), DORA metrics, Google engineering practices, C++ Core Guidelines tooling, CWE Top 25.

## Standards

1. **The main branch is always releasable.** It is protected; changes arrive through reviewed pull requests with green checks.
2. **Pipeline stages,** fastest first: format → build → unit tests → sanitizers → end-to-end tests.
3. **Build matrix:** current and previous Debian or Ubuntu LTS, GCC and Clang, Release and Debug.
4. **Warnings are defects.** Own code builds clean with `-Wall -Wextra`. Turn on `-Werror` in CI once the count is zero. Third-party headers are included as system headers.
5. **Sanitizers:** address and undefined behaviour on every pull request. Thread sanitizer for changes in parallel code.
6. **Static analysis:** clang-tidy with the `bugprone`, `performance`, `concurrency` and `cppcoreguidelines` groups on changed files.
7. **Formatting is automatic.** clang-format settings are in the repository. Style is not discussed in review.
8. CI uses the same commands as a developer. No logic exists only in the workflow file.
9. Pin actions to a commit hash and give the workflow the least permissions it needs.

## Metrics and gates

| Metric | Gate |
|---|---|
| Pull-request pipeline time | < 15 min |
| New compiler warnings in own code | 0 |
| New clang-tidy findings | 0 |
| Main branch red | < 1 h |

## Current gap

`.github/workflows/msbuild.yml` builds a Windows solution file that does not exist. Replace it with a Linux CMake workflow that runs the commands in `04-testing.md`.

## Checklist

**Status 2026-12-26**, change: reorganization and fixes F1, F3, F4, F5, F6, F9, F12, `--thread`. Ticked = proven for this change. Reset the boxes for the next change.

- [ ] All checks pass locally before pushing. *Build and tests pass. Open: clang-tidy was not run and there is no Linux CI workflow.*
- [ ] A suppression has a comment with the reason. *Not applicable yet: no suppressions were added or reviewed.*
