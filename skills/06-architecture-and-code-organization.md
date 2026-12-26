---
name: architecture-and-code-organization
description: Use when adding a file, module or dependency between modules, or when a file grows too large.
---

# Architecture and code organization

**Goal.** A developer finds code by its concept, and can test and change one part without touching the others.

**Industry basis.** ISO/IEC 25010 (modularity, testability), SOLID, C++ Core Guidelines SF and I sections, the Pitchfork layout for C++ projects, "A Philosophy of Software Design" (deep modules).

## Layout

```
apps/mcaat/              main() only
include/mcaat/<module>/  public headers
src/<module>/            implementation
unit_test/<module>/      one test file per source file
cmake/                   build modules
libs/                    third-party submodules, never edited here
skills/                  these standards
docs/                    user and developer documentation
```

| Module | Concept | May depend on |
|---|---|---|
| `config` | Settings and system information | – |
| `io` | Reading sequence files | – |
| `graph` | Building and querying the de Bruijn graph | `config`, `cas/filtered_array.h` |
| `crispr_array` | Cycles, repeats, spacers | `config`, `graph`, `io` |
| `cas` | Cas gene detection | `graph` |
| `protospacer_detection` | Protospacers and phage excerpts | `graph` |
| `pipeline` | The order of stages and run artifacts | all of the above |
| `diagnostics` | Developer reports, not used by the commands | all of the above |
| `cli` | Option parsing, commands, exit codes | all of the above |

Dependencies point down this table. No module includes `cli`, and there are no cycles.

## Standards

1. **One concept per file.** Class `CycleFinder` lives in `cycle_finder.h` and `cycle_finder.cpp`.
2. **Includes start at the root:** `#include "mcaat/graph/sdbg_build.h"`. Order: own header, standard library, third party, MCAAT. Include what you use.
3. **Headers declare, sources define.** Only templates and very small functions stay in headers. Every header has a guard and compiles on its own.
4. **No `using namespace` in new headers.** Existing ones are removed when a file is reworked.
5. **`main()` stays trivial.** All logic is in `mcaat_core`, so tests link the same code.
6. **Configuration is input, results are output.** Do not add run state to `Settings`; return values instead.
7. **Stages exchange typed data.** Reports for people are not an interface between stages.
8. **No dead code.** Remove code that no build uses. Git keeps the history.
9. Source files are listed in CMake by name, not by glob.

## Metrics and gates

| Metric | Target | Action above it |
|---|---|---|
| File length | ≤ 500 lines | Plan a split |
| Function length | ≤ 60 lines | Split into named steps |
| Cyclomatic complexity | ≤ 15 per function | Split or simplify |
| Parameters | ≤ 5 | Introduce a struct |
| Include cycles | 0 | Block the merge |

Existing code above a target is not a blocker. Changed code must not make it worse.

## Known debt

`CasWorkflow::DetectCassette` has about 770 lines. Split it only once tests with real HMM profiles protect its behaviour.

## Checklist

**Status 2026-12-26**, change: reorganization and fixes F1, F3, F4, F5, F6, F9, F12, `--thread`. Ticked = proven for this change. Reset the boxes for the next change.

- [x] The file is in the module that matches its concept. *One folder per concept.*
- [x] It is listed in `src/CMakeLists.txt` and has a test file. *Every `.cpp` in `src/` has a test file.*
- [x] A move or rename updated includes, CMake, docs and scripts. *The build passes and links in the md files were checked.*
