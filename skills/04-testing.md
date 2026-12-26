---
name: testing
description: Use for every code change: how to write, name, place and run tests.
---

# Testing

**Goal.** Every behaviour we rely on has a fast automated test, and every fixed bug has a test that fails without the fix.

**Industry basis.** ISTQB test levels, the test pyramid (Cohn), FIRST principles (fast, independent, repeatable, self-validating, timely), GoogleTest documentation, "Software Engineering at Google" chapters 11–14.

## Structure

`unit_test/` mirrors `src/`. Each source file has one test file:

```
src/graph/sdbg_build.cpp   →   unit_test/graph/sdbg_build_test.cpp
```

- `unit_test/support/` holds shared helpers: temporary folders, random DNA, small graphs.
- A new source file without its test file is not complete.
- Header-only units have a test file with the same stem.

## Standards

1. **Arrange, act, assert**, one behaviour per test. The name states the expectation: `RejectsUnknownOption`.
2. **Regression tests first.** Write the failing test, then the fix. Put the finding ID in a comment, for example `// F5`.
3. **Test through public interfaces.** If a private function needs its own test, move it into a small module. Never use `#define private public`.
4. **Independent and repeatable.** Fixed random seeds, own temporary folder, no network, no order between tests.
5. **Test edges:** empty, one element, exact limit, limit ± 1, invalid.
6. **Test data is generated** in the test. Do not commit large files.
7. A flaky test is a defect. Fix it or remove it the same day; do not retry it.

## Levels

| Level | Scope | Time limit | When |
|---|---|---|---|
| Unit | One function or class | 1 s per test | Every build |
| Component | One stage on a small graph | 10 s per test | Every pull request |
| End to end | The binary on synthetic reads with known truth | 2 min in total | Every pull request |
| Validation | Real metagenomes and curated arrays | Hours | Every release |

## Metrics and gates

| Metric | Gate |
|---|---|
| Tests passing | 100% |
| Source files with a test file | 100% |
| Fixed defects with a regression test | 100% |
| Line coverage of changed code | ≥ 80% |
| Sanitizer findings while testing | 0 |

## Commands

```bash
cmake -S . -B build-test -DMCAAT_BUILD_TESTS=ON
cmake --build build-test -j
ctest --test-dir build-test --output-on-failure
```

## Checklist

**Status 2026-12-26**, change: reorganization and fixes F1, F3, F4, F5, F6, F9, F12, `--thread`. Ticked = proven for this change. Reset the boxes for the next change.

- [x] The new test fails when the fix is reverted. *Checked for every requested fix.*
- [x] No sleep, network access or fixed path. *Data is generated with fixed seeds in temporary folders.*
- [x] The full suite passes with `-DSANITIZER=ON`. *158 tests, no address or undefined-behaviour finding.*
