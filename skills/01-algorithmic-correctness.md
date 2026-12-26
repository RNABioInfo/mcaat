---
name: algorithmic-correctness
description: Use when changing cycle finding, spacer extraction, Cas scoring or protospacer search, or any other code that decides scientific output.
---

# Algorithmic correctness

**Goal.** The same input and parameters give the same, correct result on every run, thread count and supported platform.

**Industry basis.** ISO/IEC 25010 (functional correctness), metamorphic testing (Chen et al.), FAIR4RS principles for research software, C++ Core Guidelines CP and ES sections.

## Standards

1. **State the contract.** Every algorithm documents its input, output, complexity, limits and what happens at each limit. A limit that drops results must be reported to the user, never applied silently.
2. **Deterministic by construction.** Output MUST NOT depend on thread count, scheduling, hash order or pointer values.
   - Process work items in a defined order, normally ascending node id.
   - Threads may compute speculatively, but results are committed in that order.
   - Break ties explicitly. Do not rely on `unordered_map` iteration for anything written to disk.
3. **No unexplained constants.** A threshold is a named constant or a setting, with its unit and the reason for its value. Take `k` from the graph instead of repeating 23.
4. **Integer safety.** Node ids are `uint64_t` everywhere. Check a divisor for zero. Do not narrow an id to `int`.
5. **Check against an independent truth.** Use synthetic data with planted answers, a slow reference implementation, or a mathematical property. "It looks right" is not evidence.
6. **Separate a refactor from a behaviour change.** A refactor gives byte-identical output. A behaviour change states what changed and why in the changelog.

## Metrics and gates

| Metric | How to measure | Gate |
|---|---|---|
| Determinism | Compare `cycles.txt` and `CRISPR_Arrays_*.txt` (without the timestamp) at 1, 2, 8 and 16 threads | 100% identical |
| Recall on synthetic truth | Planted spacers found / planted spacers | No drop from the last release |
| Precision | True spacers reported / all spacers reported | No drop from the last release |
| Exact boundaries | Spacers with the exact planted sequence | Tracked; the domain owner sets the target |
| Sequence reconstruction | Known path → sequence | 100% |

## Properties worth testing

- Reverse-complementing every read finds the same arrays.
- Shuffling the reads does not change the result.
- Adding unrelated sequence does not remove an array.
- `revcomp(revcomp(s)) == s`; `glue(kmers(s)) == s` when no k-mer repeats.

## Checklist

- [ ] The contract and limits are documented in the header.
- [ ] A test with a known answer fails without the change and passes with it.
- [ ] Output is identical at 1, 2 and 8 threads.
- [ ] Divisors, empty inputs and the largest ids are handled.
- [ ] Any change to scientific output is in `CHANGELOG.md`.
