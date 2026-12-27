---
name: architecture-and-code-organization
description: Use when adding a file, module or dependency between modules, or when a file grows too large.
---

# Architecture and code organization

**Goal.** A developer finds code by its concept, and can test and change one part without touching the others.

**Industry basis.** ISO/IEC 25010 (modularity, testability), SOLID, C++ Core Guidelines SF and I sections, the Pitchfork layout for C++ projects, "A Philosophy of Software Design" (deep modules).

## Layout

```
src/main.cpp             main() only
src/<module>/            headers and sources, side by side, no subfolders
unit_test/<module>/      one test file per source file
data/                    rule tables the program reads
tools/                   developer reports and benchmarks, not part of the program
cmake/                   build modules
libs/                    third-party submodules, never edited here
skills/                  these standards
docs/                    user and developer documentation
```

| Module | Concept | May depend on |
|---|---|---|
| `config` | Settings, option parsing, text and system helpers | – |
| `graph` | Building and querying the de Bruijn graph | `config` |
| `io` | Reading sequence files and mapping reads to the graph | `graph` |
| `crispr_arrays` | Cycles, repeats, spacers, array files | `config`, `graph`, `io` |
| `cas` | Cas gene detection | `config`, `crispr_arrays`, `graph` |
| `protospacers` | Protospacers and phage excerpts | `graph` |
| `commands` | The commands, the order of stages, run artifacts | all of the above |

Dependencies point up this table. No module includes `commands`, and there are no cycles.
`src/` never includes `tools/`.

### Files in `crispr_arrays`

| File | Job |
|---|---|
| `cycle_finder` | Runs the cycle search: prune, find start nodes, search, write `cycles.txt` |
| `graph_pruning` | Removes nodes seen once and dead ends |
| `start_node_finder` | Finds the nodes where a cycle can start |
| `cycle_search` | Enumerates the cycles through one start node |
| `array_builder` | Turns cycles into arrays |
| `array_writer`, `array_file_reader` | Write and read `CRISPR_Arrays_<n>.txt` |
| `sequence_ops` | k-mers and consensus |
| `crispr_array`, `mapped_array` | An array as sequences, and an array with its paths in the graph |
| `coverage_filter` | Decides which neighbors are too rare to follow |
| `node_bitmap`, `disjoint_set` | Data structures of the steps above |
| `crispr_region`, `cycle_cover`, `spacer_ordering`, `spacer_similarity` | Order of the spacers; used by `tools/diagnostics` |
| `cycle_array_extractor` | Older way to get arrays from cycles; used by no command |

### Classes in `cas`

| Class | Job |
|---|---|
| `ProfileLibrary` | Loads the HMM profiles; score and length limits per profile |
| `TypeClassifier` | Loads the subtype rules; decides the subtype |
| `StartCodonFinder` | Finds start codons around a node |
| `HmmProfile` | One HMMER3 profile with its scores |
| `GeneDetector` | Follows the reading frames of one start codon and scores them against one profile |
| `GeneScorer` | Scores a start codon against profiles |
| `GeneFinder` | Finds the first gene of a cassette and the next gene behind another |
| `CassetteFinder` | Walks away from the array from gene to gene |
| `CasWorkflow` | Owns the parts above and runs them for each array |
| `CasWriter` | Writes `CAS_Systems_<n>.txt` |

## Standards

1. **One concept per file.** Class `CycleFinder` lives in `cycle_finder.h` and `cycle_finder.cpp`.
2. **Includes start at the root:** `#include "graph/graph_builder.h"`. Order: own header, standard library, third party, MCAAT. Include what you use.
3. **Names say what the file does.** No `utils`, `generic`, `helpers` or `misc`.
4. **Headers declare, sources define.** Only templates and very small functions stay in headers. Every header has a guard and compiles on its own.
5. **One namespace.** All code is in `mcaat`, without `using namespace` (see skill 07).
6. **`main()` stays trivial.** All logic is in `mcaat_core`, so tests link the same code.
7. **Configuration is input, results are output.** Do not add run state to `Settings`; return values instead.
8. **Stages exchange typed data.** Reports for people are not an interface between stages.
9. **No dead code.** Remove code that no build uses. Git keeps the history.
10. Source files are listed in CMake by name, not by glob.

## Metrics and gates

| Metric | Target | Action above it |
|---|---|---|
| File length | ≤ 500 lines | Plan a split |
| Function length | ≤ 60 lines | Split into named steps |
| Cyclomatic complexity | ≤ 15 per function | Split or simplify |
| Parameters | ≤ 5 | Introduce a struct |
| Include cycles | 0 | Block the merge |

Existing code above a target is not a blocker. Changed code must not make it worse.

## Kept without a command

These parts are complete and tested, but no command calls them yet. They are kept on purpose, as an exception to rule 9:

- `tools/diagnostics` with `crispr_region`, `cycle_cover`, `spacer_ordering`, `spacer_similarity` and `io`: order of the spacers in an array.
- `CycleArrayExtractor`: older way to get arrays from cycles.
- `PhageCurator::WriteQualityExcerpts`: phage excerpts by a quality beam search.

## Checklist

**Status 2026-12-27**, change: rewrite of all modules to the standard in skill 07. Ticked = proven for this change. Reset the boxes for the next change.

- [x] The file is in the module that matches its concept. *One folder per concept, no subfolders.*
- [x] It is listed in `src/CMakeLists.txt` and has a test file. *The lists were compared with the folders.*
- [x] A move or rename updated includes, CMake, docs and scripts. *The build passes and every header compiles alone.*
- [x] No file over 500 lines and no function over 60. *Longest: 344 and 38 lines.*
