---
name: cpp-coding-style
description: Use when writing or changing any C++ file. The one standard that every file in src/, tools/ and unit_test/ follows.
---

# C++ coding style

**Goal.** Every file looks as if one person wrote it. A reader who knows one file knows how to read all of them.

**Industry basis.** Google C++ Style Guide with 4-space indentation and 100 columns, C++ Core Guidelines (F, C, ES, R sections). `.clang-format` and `.clang-tidy` in the repository enforce the format and the names.

## Names

| Element | Style | Example |
|---|---|---|
| Files | `snake_case` | `run_artifacts.cpp` |
| Types | `PascalCase` | `RunArtifacts` |
| Functions that do or search something | `PascalCase`, starts with a verb | `FindStartNodes()` |
| Functions that only return a member or a derived value | `PascalCase`, noun, no `Get` | `Sizes()`, `PartialScoreThreshold()` |
| Variables, parameters, struct fields | `snake_case` | `start_node` |
| Private members | `snake_case_` | `blocked_nodes_` |
| Constants, enumerators | `kPascalCase` | `kMinFirstOrfBp` |
| Options structs | `...Options`, results `...Result` | `BeamSearchOptions` |

STL-like members (`begin`, `end`, `empty`, `insert`, `erase`) keep the STL name. Acronyms are written as words: `DnaSequence`, `LoadRulesFromCsv`. No leading underscore, no abbreviations that are not common in genomics.

## File layout

1. **Header:** guard `MCAAT_<MODULE>_<FILE>_H_`, own-minimum includes, `namespace mcaat {`, declarations. Types first, then free functions. Only what other files use.
2. **Source:** own header, standard library, third party, MCAAT (one blank line between groups). Then `namespace mcaat {`, then one anonymous `namespace {` with constants and helpers, then the public functions in the order of the header, then the private ones in the order of the header.
3. All code is in `namespace mcaat`. No `using namespace`, except `test_support` in tests.
4. A helper that only one source file uses is not in a header.

## Functions

1. One job, at most 60 lines, at most 3 levels of nesting. A long algorithm is a short function that calls named steps.
2. At most 5 parameters. Values that belong together are a struct.
3. Results are returned, not written to reference parameters. Return a struct for several results. A helper whose only job is to change one container in place may take it by reference: `SortByDistance(candidates)`.
4. Return early instead of nesting.
5. The same code never exists twice. The second use makes it a function.
6. A loop or condition with its body on the next line has braces. `if (done) return;` on one line has none.
7. No unused parameters, variables or functions, no commented-out code.

## Types and memory

1. `const` by default, also for loop variables: `for (const uint64_t node : path)`. Pass large inputs as `const&`, small ones by value.
2. Loops name the element type: `for (const NodePath& cycle : cycles)`. `auto` is for structured bindings, iterators, lambdas, `make_unique` and types of other libraries.
3. No `new` or `delete`, no C arrays of run-time size. Use `std::vector`, or `std::array` for the four edges of a node.
4. Repeated long types get a name: `using NodePath = std::vector<uint64_t>;`. See `graph/graph_types.h`.
5. A number with a meaning is a named constant with its unit or reason.
6. Same types on both sides of a comparison. Own code compiles without warnings.

## Comments

1. Every public type, function, field and enumerator has a Doxygen comment: `///` in front of it, or `///<` behind a field. One sentence on what it is or does, then limits or units when they are not obvious. No `@param` lists that repeat the names. Deleted functions need none.
2. `///` also directly in front of a private type, function or constant that needs an explanation. `//` is for a note on a group of constants and inside a function, and there only for *why*. Code that needs a *what* comment gets a better name.
3. No banners, no history, no authorship.

## Text, files and errors

1. Text helpers are in `config/text.h`: `StartsWith`, `Trim`, `ToLower`, `Split`, `SplitWords`, `EditDistance`, `FormatLocalTime`. No local copies. Text constants are `constexpr char kName[]`, or `constexpr std::string_view` when the code needs the size or searches in it.
2. File streams are named `in` and `out`. Check them with `if (!in)`. Read lines with `std::string line; while (std::getline(in, line))`.
3. An error that makes the result wrong throws `std::runtime_error` with the path. A problem that the run can continue with prints one line to `std::cerr`.
4. New output ends lines with `"\n"`. `std::endl` is only for progress lines on `std::cout` that must appear at once.
5. `<cctype>` functions get `static_cast<unsigned char>(c)`.

## OpenMP

1. Give each thread its own data and merge in a fixed order.
2. No `critical` section inside a hot loop. Use an atomic operation or a reduction.
3. State which data is shared, and why it is safe, next to the pragma.
4. An exception must not leave a parallel region.

Two places do not follow these rules yet, because the change would alter behaviour. They need a decision of their own:

- `BestGene` in `gene_finder.cpp` locks a mutex for each candidate. When two genes have exactly the same score, the thread that comes first decides.
- `ProfileLibrary::Preload` ends the program when a number in a profile file cannot be read, instead of reporting the file.

## Checks

```bash
clang-format --dry-run --Werror $(git ls-files 'src/*.cpp' 'src/*.h' 'tools/*.cpp' 'tools/*.h' 'unit_test/*.cpp' 'unit_test/*.h')
clang-tidy -p build-test $(git ls-files 'src/*.cpp')
mkdir -p build-docs && doxygen docs/Doxyfile
```

| Metric | Gate |
|---|---|
| `clang-format` differences | 0 |
| Naming findings of `clang-tidy` | 0 |
| Functions over 60 lines | 0 |
| Compiler warnings in own code | 0 |
| Public items without a description | 0 |
