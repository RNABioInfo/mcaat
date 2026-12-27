# Optimization of the depth-level search (DLS)

> Describes `CycleFinder::DepthLevelSearch` as it was in September 2025. The function has since been replaced. See `skills/06-architecture-and-code-organization.md` for the current files.

`DepthLevelSearch` checks whether a path leads from a node back to itself within a given number of steps. These notes describe how it was made faster:

1. Each thread reuses its stack and its visited set.
2. Branch hints tell the compiler which conditions are rare.
3. The neighbor array is prefetched.
4. The neighbor loop is kept short and simple.
5. Dead ends and nodes at the depth limit are skipped early.
6. Neighbors are read in memory order.

The new version processed 30–40M nodes in 5 minutes. The old one needed 17.5 minutes for 10M. The notes from that time give a speedup of 7–8x.

[`educational_guide.md`](educational_guide.md) explains the C++ features in more detail.

## 1. Memory reuse per thread

The search runs for millions of nodes. If every call created a new stack and a new visited set, the program would spend much of its time in `malloc`, and threads could block each other there.

The containers are therefore `static thread_local`:

- `static thread_local std::vector<StackEntry> dls_stack_pool;`
- `static thread_local phmap::flat_hash_set<uint64_t> dls_visited_pool;`

Each call empties them with `dls_stack_pool.clear(); dls_visited_pool.clear();` and keeps their memory. The first call reserves space for the stack: `if (dls_stack_pool.capacity() == 0) dls_stack_pool.reserve(64);`. The code then works on references such as `auto& dls_stack = dls_stack_pool;`.

The containers grow to the size they need and stay there. This costs a little memory per thread. It also fragments the heap less, and threads need no locks because they share nothing.

**Effect:** 50–70% less time for allocation (measured with tools such as `perf`), the largest gain of the six. This technique is called object pooling. `valgrind --tool=massif` shows how much heap a program uses.

## 2. Branch hints (`__builtin_expect`)

The CPU guesses the outcome of a branch and loses 10–20 cycles if it is wrong. `__builtin_expect(expression, expected_value)` tells the compiler which outcome is likely, and the compiler arranges the code for it.

- `if (__builtin_expect(sdbg.EdgeOutdegreeZero(v), 0))`: few nodes have no outgoing edges.
- `if (__builtin_expect(depth >= limit, 0))`: the search seldom reaches the depth limit.
- `if (__builtin_expect(not_visited || is_start_revisit, 1))`: most neighbors are new.

**Effect:** 5–15% faster. The gain is larger on CPUs with weak branch predictors, such as older ARM cores, than on modern x86. Use hints only where you know the likely outcome, and measure mispredictions with `perf stat`.

## 3. Prefetching (`__builtin_prefetch`)

Reading from RAM takes more than 100 cycles. `__builtin_prefetch(address, read_write, locality)` loads data into the cache in advance.

The search calls `__builtin_prefetch(&neighbors[0], 0, 1);` after it has filled the neighbor array and before the loop reads it. `0` means reading and `1` means that the data is needed only briefly. The array has at most 4 entries, so one cache line often holds all of them.

**Effect:** 10–40% less waiting for memory. This matters most for large graphs (18B nodes). The CPU also prefetches on its own when it sees a regular pattern. The hint is meant for access patterns it cannot predict. `locality` ranges from 0 to 3 and is worth testing.

## 4. Neighbor loop

The loop over the neighbors runs millions of times. A node of a de Bruijn graph has at most 4 outgoing edges, one each for A, C, G and T.

With so few iterations, unrolling can save the counter, the comparison and the jump. The code comments call the loop unrolled, but it is a normal `for (int i = 0; i < outdegree; ++i)`, so the compiler decides whether to unroll it. GCC does this with `-funroll-loops`, and `-S` shows the generated assembly.

**Effect:** unrolling is expected to make small loops 10–20% faster. It makes the code larger, and too much of it causes instruction cache misses.

## 5. Early exits

The search leaves an iteration with `continue` as soon as it knows that the node leads nowhere. The order is:

1. Skip the node if it has no outgoing edges.
2. Fetch the neighbors.
3. Skip the node if it is at the depth limit.
4. Process the neighbors.

The depth check is cheaper than fetching the neighbors, so it could also come before step 2.

**Effect:** 5–10% faster. In general, put cheap checks and checks that often apply first. `gprof` shows where the time goes.

## 6. Neighbors in memory order

The neighbors are stored next to each other and read from 0 to n-1. This suits the cache and the hardware prefetcher, and a compiler can turn simple loops of this kind into SIMD instructions (SSE, AVX).

**Effect:** 5–10% if the loop is vectorized. godbolt.org shows whether a compiler does that.

## General advice

- Profile with `perf`, `gprof`, `valgrind` or VTune before you change anything.
- Improve the algorithm and the data structures first, then add low-level hints.
- Make one change at a time and measure it. The gain depends on the data and the CPU.
- Check that the results stay the same. None of these changes uses an approximation.
- Faster code often needs more memory or a larger binary. Measure that too.
