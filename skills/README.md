# MCAAT development standards

One file per quality category. Each file gives the goal, the industry standards it is based on, the rules and measurable gates. Most also have a checklist.

**How to use them.** Before a change, read the files that match it. Before a merge, go through their checklists. `04-testing.md` applies to every change.

| No. | Category | When it applies |
|---|---|---|
| [01](01-algorithmic-correctness.md) | Algorithmic correctness | Use when changing cycle finding, spacer extraction, Cas scoring or protospacer search, or any other code that decides scientific output. |
| [02](02-reliability-and-data-safety.md) | Reliability and data safety | Use when code creates, overwrites or deletes files, handles errors, or decides an exit code. |
| [03](03-command-line-interface.md) | Command-line interface | Use when adding or changing an option, a subcommand, help text, a settings-file key or an exit code. |
| [04](04-testing.md) | Testing | Use for every code change. Covers how to write, name, place and run tests. |
| [05](05-continuous-integration-and-static-analysis.md) | Continuous integration and static analysis | Use when changing CI, compiler warnings, sanitizers, formatting or linting. |
| [06](06-architecture-and-code-organization.md) | Architecture and code organization | Use when adding a file, module or dependency between modules, or when a file grows too large. |
| [07](07-cpp-coding-style.md) | C++ coding style | Use when writing or reviewing C++ code. |
| [08](08-performance-runtime.md) | Performance: run time | Use when changing hot code, parallel sections or anything justified by speed. |
| [09](09-performance-memory.md) | Performance: memory | Use when allocating per node, per thread or per read, or when changing the --ram budget. |
| [10](10-build-and-release.md) | Build and release | Use when changing CMake, dependencies, Docker, install scripts or preparing a release. |
| [11](11-output-formats-and-data.md) | Output formats and data | Use when changing any file MCAAT writes or reads back. |
| [12](12-supply-chain-and-security.md) | Supply chain and security | Use when adding or updating a dependency, handling untrusted input, or publishing an artifact. |
| [13](13-repository-and-review.md) | Repository, review and governance | Use when branching, committing, opening or reviewing a pull request. |
| [14](14-scientific-validation.md) | Scientific validation | Use before a release or when a change affects scientific results. |
| [15](15-documentation.md) | Documentation | Use when behaviour, options, defaults, outputs or the build change. |

**Words.** MUST and "never" are binding. "Prefer" and "aim for" allow an exception, which is explained in the pull request.

**Existing code.** The gates apply to new and changed code. Older code is improved when it is touched.

**Changing a standard.** Open a pull request with the reason. A standard that nobody can check is reworded or removed.
