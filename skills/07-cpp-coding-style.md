---
name: cpp-coding-style
description: Use when writing or reviewing C++ code.
---

# C++ coding style

**Goal.** Code reads the same everywhere and avoids known C++ traps.

**Industry basis.** C++ Core Guidelines, Google C++ Style Guide, SEI CERT C++, MISRA C++:2023 (selected rules).

## Naming

| Item | Style | Example |
|---|---|---|
| Files | `snake_case` | `run_artifacts.cpp` |
| Classes, structs | `PascalCase` | `RunArtifacts` |
| Functions | the style of the surrounding module | `step_cleanup`, `GetNodeSequence` |
| Variables | `snake_case` | `start_node` |
| Private members (new code) | trailing underscore | `created_paths_` |
| Constants | `UPPER_CASE` | `MAX_EDGE_COUNT` |

Do not rename existing public names only for style.

## Standards

1. C++17. Prefer the standard library to own implementations.
2. No raw `new` or `delete`. Use containers and smart pointers.
3. `const` by default. Pass large objects by `const&`.
4. No variable-length arrays. They are not standard C++ and can overflow the stack. Use `std::array` or `std::vector`.
5. Compare values of the same signedness. Use `size_t` for sizes and `uint64_t` for node ids.
6. Use `static_cast`, not C-style casts.
7. Initialise every variable at its declaration.
8. Identifiers must not start with an underscore followed by a capital letter; these are reserved.
9. Comments explain **why**. Document public functions in the header with Doxygen (`///`).
10. No commented-out code, and no `TODO` without an issue number.

## OpenMP

1. Give each thread its own data and merge in a fixed order.
2. No `critical` section inside a hot loop. Use an atomic operation or a reduction.
3. State which data is shared, and why it is safe, next to the pragma.
4. An exception must not leave a parallel region.

## Metrics and gates

| Metric | Gate |
|---|---|
| Warnings in changed files | 0 new |
| Raw `new`/`delete` in changed code | 0 |
| Public functions without a comment in changed headers | 0 |

## Checklist

**Status 2026-12-26**, change: reorganization and fixes F1, F3, F4, F5, F6, F9, F12, `--thread`. Ticked = proven for this change. Reset the boxes for the next change.

- [x] It compiles without new warnings. *34 warnings in a full build, all from older code; 34 before the change.*
- [ ] Names state meaning and unit. *Done in new code. Open: older code was moved, not renamed.*
- [ ] No duplicated helper that already exists. *Not checked across the whole code.*
