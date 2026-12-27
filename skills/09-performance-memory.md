---
name: performance-memory
description: Use when allocating per node, per thread or per read, or when changing the --ram budget.
---

# Performance: memory

**Goal.** Memory use is predictable, stays within `--ram`, and does not grow with thread count more than necessary.

**Industry basis.** ISO/IEC 25010 (resource utilization, capacity), C++ Core Guidelines R and Per sections, slurm and cgroup practice on shared clusters.

## Standards

1. **State the cost.** Any structure sized by nodes, reads or threads has its formula in a comment, for example `nodes / 8 bytes, once`.
2. **Avoid per-thread copies of node-sized data.** Share read-only data. Keep per-thread data proportional to the local search.
3. **`--ram` is a budget for the whole run.** It is stored in GB, converted to bytes in one function, and passed on in the unit each library expects.
4. **Fail early.** If an estimate exceeds the budget, say so before the long computation starts.
5. Caches have an upper size.
6. Free node-sized data when its stage ends.
7. Move large results; do not copy them.

## Metrics and gates

| Metric | How to measure | Gate |
|---|---|---|
| Peak resident memory | `/usr/bin/time -v` | ≤ 10% above the last release |
| Peak memory compared with `--ram` | Reference dataset | Never above the budget |
| Growth from 1 to 16 threads | Same graph | Tracked |

## Checklist

**Status 2026-12-26**, change: reorganization and fixes F1, F3, F4, F5, F6, F9, F12, `--thread`. Ticked = proven for this change. Reset the boxes for the next change.

- [ ] The memory for the largest expected graph was calculated. *Open: no run on a real metagenome.*
- [ ] No unbounded container lives for the whole run. *Open: all found cycles stay in memory until the end.*
