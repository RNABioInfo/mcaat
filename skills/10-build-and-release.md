---
name: build-and-release
description: Use when changing CMake, dependencies, Docker, install scripts or preparing a release.
---

# Build and release

**Goal.** Anyone can build the same program from a clean checkout, and a version number always means one thing.

**Industry basis.** Modern CMake (target-based), Semantic Versioning 2.0.0, Keep a Changelog 1.1.0, reproducible-builds.org, OCI and CIS Docker guidance.

## Build

1. **Use targets instead of global settings.** `mcaat_core` (library), `megahit_core` (third party), `mcaat` (application), `mcaat_<module>_tests` (one test program per module).
2. The binary stays at `build/mcaat`. `install.sh`, Docker and the readme depend on this path.
3. Own sources are listed explicitly in `src/CMakeLists.txt`.
4. Released binaries are portable: build them with `-DMCAAT_NATIVE=OFF`. `-march=native` is for local builds only.
5. Downloads are pinned to a tag or commit. Tests are optional, so a normal build does not download GoogleTest.
6. Options are documented in the readme:

| Option | Default | Purpose |
|---|---|---|
| `MCAAT_NATIVE` | ON | Tune for the build machine |
| `MCAAT_BUILD_TESTS` | OFF | Build `unit_test/` |
| `SANITIZER` | OFF | Address and undefined-behaviour sanitizers. Turns `MCAAT_NATIVE` off |
| `STATIC_BUILD` | OFF | Static executable |

## Versions

- MAJOR: incompatible options or output format. MINOR: new function, or changed scientific output. PATCH: fixes without changed results on valid input.
- One source for the version: `project(mcaat VERSION …)`. The program, the citation file and the container read it from there. *Open: the project has no version yet, and the numbers are written by hand.*

## Release steps

1. All gates pass, including validation (`14-scientific-validation.md`).
2. Move "Unreleased" in `CHANGELOG.md` to the new version with the date.
3. Create a signed tag. CI builds the binaries, container and checksums from that tag.

## Container

Build from the checked-out source, pin the base image by digest, use several stages, run as a non-root user.

## Metrics and gates

| Metric | Gate |
|---|---|
| Clean clone to working binary | Documented commands only |
| Places where the version is written by hand | 1 |
| Release without changelog entry | 0 |
