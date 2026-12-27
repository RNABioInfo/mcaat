# Changelog

## [Unreleased]

### Fixed
- Results no longer depend on `--threads`. Every thread count gives the same arrays (F1).
- `--autoclean` removes only files that the run created. It used to delete a graph passed with `--graph` (F3).
- Invalid settings stop the program before it writes anything. The question that could delete the output folder is gone (F4).
- `phage-curate` finds protospacer paths again (F5) and writes the correct bases (F6).
- `--ram` is passed to the graph construction in bytes, not as a number of gigabytes (F9).
- `--low-abundance` has an effect (F12).
- `--thread` works like `--threads`. Unknown options, missing values and invalid numbers are errors.
- Several graphs can be built in one process.
- A run fails with an error if `cycles.txt` cannot be written.

### Recompute older results
- Results of runs with more than one thread can be incomplete or contain false spacers. Run them again.
- Sequences from `phage-curate` of older versions are wrong or missing. Run it again.

### Changed
- `--low-abundance` defaults to `false`, which is how the program behaved before the option worked.
- `cycles.txt` is sorted by start node.
- `--ram 1G` is allowed.
- Sources and headers are grouped by module in `src/<module>`. `include/`, `apps/` and `bench/` are gone; developer code is in `tools/`.
- The Cas subtype rules moved from `docs/_rules.csv` to `data/cas_rules.csv`. Update `--rules-csv` in your scripts.
- All modules are rewritten to one coding standard (`skills/07-cpp-coding-style.md`): short functions with one job, the same names, file layout and error handling everywhere. Commands, options and results are unchanged.
- C++ API: classes and functions have new names, and `CasWorkflow` is split into smaller classes. Code that links to MCAAT must be adapted.
- CMake is split into modules. New options: `MCAAT_NATIVE`, `MCAAT_BUILD_TESTS`.

### Added
- `skills/`: development standards for each quality category.
- `unit_test/`: unit tests for each source file.
- API reference: every public class, function and field is described. Build it with `doxygen docs/Doxyfile`.
- `CONTRIBUTING.md` and a GitHub workflow that builds and tests every change on Linux.

### Removed
- Unused files `io_ops`, `path_writer`, `node_counter` and `sequence_generic_func`, the debug main program, and the unused phmap download.
- Functions that no command used, such as the old Viterbi alignment and the reader and writer of path files.
- The GitHub workflow for a Visual Studio project that did not exist.

## 0.5.1
- Fixed crash in spacer ordering when no reads are found (guard added).
- Improved parallel scaling:
  - Replaced frequent `#pragma omp critical` usage with per-thread buffers and serial merges.
  - Introduced a lock-free visited bitmap (atomic 64-bit words) to remove synchronization hot-spots.
- Reduced allocator contention and reused per-thread containers to lower memory churn under heavy parallelism.
- Build fixes: added missing includes and small portability fixes so CMake build succeeds on target platforms.
- Build: CMake configure and full build completed successfully (targets `mcaat` and `runTests` built).


*Notes:* these changes focus on improving scalability and preventing serialization on large, memory-bound graphs.
