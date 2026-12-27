---
name: command-line-interface
description: Use when adding or changing an option, a subcommand, help text, a settings-file key or an exit code.
---

# Command-line interface

**Goal.** A typing mistake is reported at once and never turns into a run with the wrong settings.

**Industry basis.** POSIX Utility Conventions (12.2), GNU Coding Standards for command-line interfaces, Command Line Interface Guidelines (clig.dev), Twelve-Factor App (config).

## Standards

1. **Reject what you do not know.** An unknown option or stray argument is an error and suggests the closest valid option.
2. **Parse strictly.** The whole value must be valid: `4x`, `-1` and an empty value are errors for a count. Never fall back to a default after a parse failure.
3. **One meaning per option.** Long options use `--kebab-case`. Aliases are allowed only for backward compatibility or a common slip (`--thread`), and are documented.
4. **Precedence:** command line, then settings file, then default. The three are never merged for one setting.
5. **Every accepted option does something.** Remove or implement options without effect.
6. **Name the unit** in the help and in the variable: `ram_gb`, `host_mem_bytes`. Convert in exactly one place.
7. **Help is generated from the real defaults**, so it cannot drift from the code.
8. `--help` prints to stdout and exits 0. `--version` does the same once it exists; it is not implemented yet.

### Exit codes

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | Error: bad usage, bad input or a failed stage |

### `--threads` contract

- Accepts a whole number from 1 to the number of hardware threads. `--thread` is an alias.
- Applies to **every** parallel section of the run, including graph building.
- Changes run time only. It never changes results (see `01-algorithmic-correctness.md`).
- Default: hardware threads − 2, at least 1.

## Metrics and gates

| Metric | Gate |
|---|---|
| Unknown options accepted | 0 |
| Options documented but ignored | 0 |
| Options in the code but missing from `--help` | 0 |
| Parser unit tests per option | At least one valid and one invalid value |

## Checklist

**Status 2026-12-26**, change: reorganization and fixes F1, F3, F4, F5, F6, F9, F12, `--thread`. Ticked = proven for this change. Reset the boxes for the next change.

- [x] The option is in `--help`, `readme.md` and `docs/index.html`. *Checked for every option except `--help` itself, which the website does not list.*
- [ ] Valid, invalid and missing values are tested. *Valid values for every option; invalid and missing values for `--threads`, `--ram` and unknown options. Open: invalid values for the other options.*
- [x] The value is recorded in `parameters.json`. *`FindArraysCommandTest.RecordsEverySetting`. Open point outside this item: `--benchmark` is recorded but not used.*
