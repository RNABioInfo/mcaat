---
name: documentation
description: Use when behaviour, options, defaults, outputs or the build change.
---

# Documentation

**Goal.** A new user gets a correct first result, and a new developer a green test run, from the documentation alone.

**Industry basis.** Diátaxis (tutorial, how-to, reference, explanation), Google developer documentation style guide, ISO/IEC/IEEE 26514, Doxygen.

## Standards

1. Documentation changes in the same pull request as the code.
2. **One source per fact.** Defaults come from `Settings`. Other pages repeat a value only if a test or review step checks it.
3. Keep the four kinds apart: tutorial, task guide, reference, background.
4. Every command in the documentation is copied from a run that worked.
5. Plain language, short sentences, units with every number.
6. Say what a tool does **not** do, and mark experimental commands.
7. Every public item in a header has a Doxygen comment, as described in `07-cpp-coding-style.md`. It names limits, units and errors that the signature does not show.

## Where things are

| Document | Purpose |
|---|---|
| `readme.md` | Install, first run, option overview |
| `docs/index.html` | User guide |
| `docs/educational_guide.md` | Background |
| `docs/Doxyfile` | API reference; run `mkdir -p build-docs && doxygen docs/Doxyfile` in the root folder |
| `docs/api_overview.md` | Start page of the API reference |
| `CONTRIBUTING.md` | How to build, test and propose a change |
| `CHANGELOG.md` | What changed for users |
| `skills/` | Development standards |

## Metrics and gates

| Metric | Gate |
|---|---|
| Defaults that differ between code and docs | 0 |
| Broken links | 0 |
| Documented options that do not exist | 0 |
