---
name: performance-runtime
description: Use when changing hot code, parallel sections or anything justified by speed.
---

# Performance: run time

**Goal.** Faster because of measurements, with unchanged results.

**Industry basis.** ISO/IEC 25010 (time behaviour), Amdahl's law, Brendan Gregg's USE method, Google Benchmark practice, C++ Core Guidelines Per section.

## Standards

1. **Measure first.** Profile, name the bottleneck, then change it. State the before and after numbers.
2. **Correct first.** An optimization that changes output is a behaviour change and needs its own review.
3. **Improve the algorithm before the instructions.**
4. **Fair measurements:** Release build, same machine, nothing else running, at least 3 runs, report median and spread. Record CPU, thread count, commit and dataset.
5. **Compare equal work.** A parallel run that finds different cycles is not a speed-up figure.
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

- [ ] The profile that motivated the change is in the pull request.
- [ ] Before and after numbers use the same setup.
- [ ] The determinism test passes.
