# MCAAT cycle finder: changes to the algorithm and its speed

> Describes the code of version 0.5.1. Functions named here, such as `DepthLevelSearch`, have since been replaced. See `skills/06-architecture-and-code-organization.md` for the current files.

This report covers the changes to the cycle finder in the `optimizations` branch: what changed, why, and what to expect from it.

## Summary

1. Threads collect results in their own buffers. One thread merges them at the end.
2. Visited nodes are marked in an atomic bitset with 1 bit per node, without locks.
3. Each thread reuses its containers, as in MEGAHIT, so the program allocates less memory.
4. The graph traversal uses fixed-size arrays, prefetching and branch hints.

## Changes

### 1. Buffers per thread

- **Change:** Threads used to write to shared containers inside `#pragma omp critical`. Now each thread writes to its own buffer (`local_chunks`, `local_results`). A single thread merges the buffers after the parallel loop.
- **Where:**
  - `CycleFinder::ChunkStartNodes` collects start nodes in `local_chunks[tid]`.
  - `CycleFinder::FindApproximateCRISPRArrays` collects cycles in `local_results` and merges them into `this->results`.
- **Why:** Threads no longer wait for each other in the hot loops, so the program can use more cores. The merge takes little time in comparison.

### 2. Bitset for visited nodes

- **Change:** The global `std::vector<uint64_t> s_visited_words` stores one bit per node. `InitializeVisitedGlobal(n)`, `IsVisitedGlobal(node)` and `MarkVisitedGlobal(node)` access it. They use the GCC/Clang builtins `__atomic_load_n` and `__atomic_fetch_or` with `__ATOMIC_RELAXED`.
- **Where:** `src/cycle_finder.cpp`, used in `FindCycle`, `FindCycleUtil` and the background checks.
- **Why:** Marking a node takes one atomic operation and no lock. The bitset is small, and its size is known in advance. A `vector<std::atomic>` would be harder to handle because atomics cannot be copied, which also makes resizing difficult.
- **Limits:** Bits only change from 0 to 1, so no mark is lost when several threads write at once. The marks decide which nodes later searches skip, however, so the cycles found depended on the timing of the threads. This was fixed after 0.5.1 (see `CHANGELOG.md`).

### 3. Memory reuse per thread

- **Change:** `DepthLevelSearch` keeps its stack and its visited set in `static thread_local` containers (`dls_stack_pool`, `dls_visited_pool`). Each call clears them but keeps their memory. The stack starts with a small reserve.
- **Where:** `CycleFinder::DepthLevelSearch`.
- **Why:** Many threads that allocate and free memory all the time slow each other down.

### 4. Faster traversal

- **Change:**
  - Neighbors are stored in a fixed-size array (`uint64_t neighbors[MAX_EDGE_COUNT]`), so no node needs a heap allocation for them.
  - The neighbor array is prefetched, and `__builtin_expect` marks the rare branches.
  - The neighbor loop is short, because a node has at most 4 outgoing edges.
- **Where:** `DepthLevelSearch`.
- **Why:** Fewer cache misses and fewer mispredicted branches, with little extra code.

### 5. Merging results and returning memory

- **Change:** After each bucket of start nodes, `local_results` is merged into `this->results`, and `malloc_trim(0)` returns free heap memory to the operating system.
- **Where:** `FindApproximateCRISPRArrays`.
- **Why:** An `unordered_map` must not be changed by several threads at once. `malloc_trim` keeps the memory use of long runs from growing more than needed.

## Expected effect

- The program should scale beyond about 24 cores, where the earlier version stopped getting faster. Threads wait less for locks and for the allocator.
- The visited bitset needs 1 bit per node. The buffers need extra memory for each thread, but only for the selected nodes.

## Open points

- Memory is not yet allocated per NUMA node. This is the next step for machines with several sockets, where memory bandwidth is the limit.
- Profiling with perf or VTune should show what still limits scaling, for example cache lines shared between threads, the allocator or the serial parts.

## How to check the changes

1. Check out commit `09df178` of the `optimizations` branch. The latest version of the branch no longer contains the visited bitset.
2. Build it (`cmake .. && make -j`) and run the same workload as before.
3. Compare the run time for 1, 8, 24, 48 and 128 threads, the nodes per second and the cycles found.
4. Use `perf top`, `perf record` or `numastat` to see how much time goes into locks and atomics and what else is slow.

## Changed files

- `src/cycle_finder.cpp`: visited bitset, buffers per thread, reused containers, faster traversal and merging.
- `include/cycle_finder.h`: declarations for the visited nodes, where needed.
