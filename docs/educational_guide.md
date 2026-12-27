# C++ features for faster graph traversal

> Describes the code of version 0.5.1. Functions named here, such as `DepthLevelSearch`, have since been replaced. See `skills/06-architecture-and-code-organization.md` for the current files.

`CycleFinder::DepthLevelSearch` searches for cycles in a de Bruijn graph. It uses four features to run faster: `__builtin_expect`, `__builtin_prefetch`, `thread_local` and `phmap::flat_hash_set`. This guide explains what each one does, how the search uses it and when to use it elsewhere.

## 1. `__builtin_expect`: branch prediction hints

### What it is
`__builtin_expect` is a GCC and Clang intrinsic. It tells the compiler which value of a condition is more likely.

- **Syntax**: `__builtin_expect(expression, expected_value)`
  - `expression`: the condition, e.g. `x == y`.
  - `expected_value`: the likely value, `0` for false and `1` for true.
  - **Returns**: the value of `expression`, unchanged.

### Why it helps
A CPU guesses which way a branch will go and starts executing that path early. A wrong guess (misprediction) costs 10–20 cycles, because the CPU has to discard the work. With the hint, the compiler lays out the code so that the likely path runs straight through. In code with many branches this can save 5–15% of the run time.

### Example in `CycleFinder::DepthLevelSearch`

```cpp
if (__builtin_expect(sdbg.EdgeOutdegreeZero(v), 0)) {
    continue;
}
```

`sdbg.EdgeOutdegreeZero(v)` is true if the node has no outgoing edges. Most nodes in the graph have between one and four, so the expected value is `0`.

```cpp
if (__builtin_expect(depth >= limit, 0)) {
    continue;
}
```

Most nodes are visited before the search reaches its depth limit, so this condition is also expected to be false.

### When to use it
- Use it only if you know which outcome is likely. A wrong hint makes the code slower.
- Other compilers do not have `__builtin_expect`. Wrap it in a macro for portable code:

```cpp
#ifdef __GNUC__
#define LIKELY(x) __builtin_expect((x), 1)
#define UNLIKELY(x) __builtin_expect((x), 0)
#else
#define LIKELY(x) (x)
#define UNLIKELY(x) (x)
#endif

if (UNLIKELY(sdbg.EdgeOutdegreeZero(v))) { ... }
```

## 2. `__builtin_prefetch`: loading data early

### What it is
`__builtin_prefetch` asks the CPU to load data from RAM into the cache before the program needs it. A cache access takes 1–4 cycles, a RAM access more than 100.

- **Syntax**: `__builtin_prefetch(address, rw, locality)`
  - `address`: pointer to the data.
  - `rw`: `0` for reading, `1` for writing. Usually `0`.
  - `locality`: how long the data should stay in the cache:
    - `0`: used once.
    - `1`: used briefly.
    - `2`: used several times.
    - `3`: used often, keep it.
  - **Returns**: nothing. The CPU may ignore the request.

### Why it helps
Graph traversal jumps around in memory, so the CPU often waits for data. Prefetching can save 10–20% of the run time in code that is limited by memory access.

### Example in `CycleFinder::DepthLevelSearch`

```cpp
__builtin_prefetch(&neighbors[0], 0, 1);
```

This loads the start of the `neighbors` array for reading (`0`) and brief use (`1`). The array holds at most 4 node IDs. A cache line has 64 bytes and fits 8 `uint64_t` values, so one prefetch often loads the whole array before the loop reads `neighbors[i]`.

### When to use it
- Prefetch a few instructions before you need the data, so that the CPU has time to load it.
- Do not prefetch too much. It pushes other useful data out of the cache.
- Use `locality = 1` for data you need briefly, like `neighbors`, and `3` for data you read again and again.
- `__builtin_prefetch` exists only in GCC and Clang. MSVC has `_mm_prefetch`. A macro hides the difference:

```cpp
#ifdef __GNUC__
#define PREFETCH(addr, rw, loc) __builtin_prefetch(addr, rw, loc)
#else
#define PREFETCH(addr, rw, loc) /* MSVC intrinsic or no-op */
#endif
```

## 3. `thread_local`: one copy per thread

### What it is
`thread_local` is a C++11 keyword. Each thread gets its own copy of the variable, and changes in one thread do not affect the others. A `thread_local` variable inside a function is created when the thread first reaches it and destroyed when the thread ends.

- **Syntax**: `thread_local Type variable_name;`

### Why it helps
Threads that share data need locks, and waiting for locks is slow. Threads with their own copies need none.

### Example in `CycleFinder::DepthLevelSearch`

```cpp
static thread_local std::vector<StackEntry> dls_stack_pool;
static thread_local phmap::flat_hash_set<uint64_t> dls_visited_pool;
```

`dls_stack_pool` is the stack of the depth-first search and `dls_visited_pool` is the set of visited nodes. Each call clears both containers and keeps their memory for the next call in the same thread. The search runs very often, so this avoids many allocations.

### Alternatives
- **`static` without `thread_local`**: all threads share the variable, so every access needs a lock. Without one, several threads could change `dls_visited_pool` at the same time.
- **Local variables**: they are safe, but each call allocates and frees their memory again.

### When to use it
- Use it for temporary buffers and other state that belongs to one thread.
- The constructor runs once per thread, so it should be cheap. The default constructors of `std::vector` and `phmap::flat_hash_set` are.
- Empty the containers with `clear()` so that they keep their memory.
- GCC, Clang and MSVC all support `thread_local`.

## 4. `phmap::flat_hash_set`: a fast hash set

### What it is
`phmap::flat_hash_set` comes from the Parallel Hashmap library. It stores its elements in one contiguous array. If two elements collide, it looks for another place in the same array (open addressing). `std::unordered_set` typically keeps its elements in linked lists. The flat layout causes fewer cache misses, and lookups can check several slots at once with SIMD instructions.

### Why it helps
The search checks for every neighbor whether it was visited before. `phmap::flat_hash_set` is often 2–3x faster at this than `std::unordered_set`.

### Example in `CycleFinder::DepthLevelSearch`

```cpp
static thread_local phmap::flat_hash_set<uint64_t> dls_visited_pool;
// ...
auto visited_it = dls_visited.find(neighbor);
bool not_visited = (visited_it == dls_visited.end());
if (not_visited || is_start_revisit) {
    dls_visited.insert(neighbor);
}
```

`find` checks whether the neighbor was visited and `insert` adds it. The search does not explore a visited node twice, except for the start node, which closes a cycle.

### Comparison with other containers

| Container | Structure | Lookup | Memory |
|---|---|---|---|
| `phmap::flat_hash_set` | Flat array, open addressing | O(1) on average | No pointers, but some slots stay empty |
| `std::unordered_set` | Buckets, typically with linked lists | O(1) on average, with more cache misses | Pointers for buckets and elements |
| `std::set` | Balanced tree, e.g. a red-black tree | O(log n) | Several pointers per element |
| `std::vector` | Dynamic array | O(n) | Only the elements and spare capacity |

`std::set` keeps its elements sorted, which the search does not need. The stack `dls_stack_pool` is a `std::vector`, because a depth-first search only adds and removes elements at the end. `push_back` and `pop_back` do this in O(1) (amortized) without hashing.

### When to use it
- Use it for sets of keys, such as node IDs, that you look up often.
- Call `reserve(n)` if you know the size, so that the set does not have to rehash while it grows. `DepthLevelSearch` reuses the memory of earlier calls instead.
- For very small sets, a linear search in a `std::vector` can be faster.
- The library is not part of the C++ standard. `std::unordered_set` works as a slower replacement.

## All four together

This version of the neighbor loop also prefetches the next neighbor:

```cpp
thread_local std::vector<StackEntry> dls_stack_pool;
thread_local phmap::flat_hash_set<uint64_t> dls_visited_pool;
// ...
for (int i = 0; i < outdegree; ++i) {
    if (i + 1 < outdegree) {
        PREFETCH(&neighbors[i + 1], 0, 1); // Prefetch next neighbor
    }
    uint64_t neighbor = neighbors[i];
    auto visited_it = dls_visited.find(neighbor);
    bool not_visited = (visited_it == dls_visited.end());
    bool is_start_revisit = (neighbor == start_node && depth > 0);
    if (LIKELY(not_visited || is_start_revisit)) {
        dls_visited.insert(neighbor);
        dls_stack.push_back({neighbor, depth + 1});
    }
}
```

## Summary

| Feature | Effect |
|---|---|
| `__builtin_expect` | Fewer mispredicted branches |
| `__builtin_prefetch` | Less waiting for memory |
| `thread_local` | No locks, and memory is reused between calls |
| `phmap::flat_hash_set` | Faster lookups than `std::unordered_set` and `std::set` |
