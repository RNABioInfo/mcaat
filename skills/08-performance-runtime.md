---
name: performance-runtime
description: Use when changing hot code, parallel sections or anything justified by speed.
---

# Performance: run time

**Goal.** Speed-ups are based on measurements and leave the results unchanged.

**Industry basis.** ISO/IEC 25010 (time behaviour), Amdahl's law, Brendan Gregg's USE method, Google Benchmark practice, C++ Core Guidelines Per section.

## Standards

1. **Measure first.** Profile, name the bottleneck, then change it. State the before and after numbers.
2. **Correct first.** An optimization that changes output is a behaviour change and needs its own review.
3. **Improve the algorithm before tuning instructions.**
4. **Fair measurements:** Release build, same machine, nothing else running, at least 3 runs, report median and spread. Record CPU, thread count, commit and dataset.
5. **Compare equal work.** Do not report a speed-up for a parallel run that finds different cycles.
6. **Pass the correct unit to libraries.** MEGAHIT's `host_mem` is in bytes. Giving it gigabytes forced hundreds of small passes.
7. No lock per element. Use thread-local results and one merge.
8. Do not copy containers in inner loops. Reserve when the size is known.

## Metrics and gates

| Metric | Gate |
|---|---|
| Wall time per stage on the reference dataset | ≤ 10% slower than the last release |
| Parallel efficiency at 8 threads, graph building | Tracked |
| Results compared with the unoptimized version | Identical |

## Checklist

**Status 2026-12-26**, change: reorganization and fixes F1, F3, F4, F5, F6, F9, F12, `--thread`. Ticked = proven for this change. Reset the boxes for the next change.

- [ ] The profile that motivated the change is in the pull request. *Not applicable: this change fixes results, not speed.*
- [x] Before and after numbers use the same setup. *Same graphs and machine. 8 threads: `many` 1109 to 641 ms, `n600` 895 to 1152 ms (29% slower, above the 10% gate).*
- [x] The determinism test passes. *`CycleFinder.ResultIsIdenticalForEveryThreadCount`.*
