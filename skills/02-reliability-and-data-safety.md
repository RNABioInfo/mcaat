---
name: reliability-and-data-safety
description: Use when code creates, overwrites or deletes files, handles errors, or decides an exit code.
---

# Reliability and data safety

**Goal.** MCAAT never destroys data it did not create, and a caller can always tell success from failure.

**Industry basis.** ISO/IEC 25010 (reliability, fault tolerance), SEI CERT C++ (ERR, FIO), C++ Core Guidelines E and R sections, principle of least surprise.

## Standards

### Deleting files

1. Delete only what this run created. Record each path **before** creating it, together with whether it already existed.
2. Never call `remove_all` on a path that came from the user, including `--output-folder` and `--graph`.
3. No deletion on an error path. Leave the evidence and print where it is.
4. Never delete inside a folder that existed before the run, except files the run itself added.

### Validation and errors

1. **Validate first, touch the disk second.** All settings are checked before any folder is created.
2. Report errors with exceptions derived from `std::exception`. Catch them once, at the application boundary, and convert them to an exit code.
3. Messages go to `stderr` and say what is wrong, the value received and what is accepted.
4. Do not swallow errors. An empty `catch (...) {}` needs a comment that explains why ignoring is safe.
5. Check every stream after opening and after the last write.
6. No interactive prompts. MCAAT runs in batch jobs, where a prompt hangs forever.

### Resources

1. Use RAII for memory, files and descriptors. Restore redirected streams even when an exception is thrown.
2. Large outputs are written to a temporary name and renamed when complete.

## Metrics and gates

| Metric | Gate |
|---|---|
| User files removed or changed by any command | 0 |
| Failure cases that exit with 0 | 0 |
| Uncaught exceptions (exit 134) | 0 |
| Prompts in non-interactive use | 0 |
| Sanitizer findings in the unit tests | 0 |

## Checklist

**Status 2026-12-26**, change: reorganization and fixes F1, F3, F4, F5, F6, F9, F12, `--thread`. Ticked = proven for this change. Reset the boxes for the next change.

- [x] A test puts an unrelated file next to the output and checks that it survives. *`FindArraysCommandTest.CleanupKeepsUnrelatedFiles`.*
- [ ] Failure returns a non-zero code and names the cause. *Done for settings, options, missing files and an unwritable `cycles.txt`. Open: a corrupt `.gz` input still exits with 0.*
- [x] Nothing is created before validation has passed. *`FindArraysCommandTest.InvalidSettingsChangeNothing`.*
