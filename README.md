# Set Cover Blitz — Exact Minimum Subsets

[![make.fun](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/naiputrisan/setcover-1225/rank.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/naiputrisan/setcover-1225/reward.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact solver for the minimum set cover problem: given a universe of
`U <= 40` elements and `M <= 64` subsets, find the smallest number of
subsets whose union is the whole universe, or report `-1` when no cover
exists. Only provably optimal answers are produced; the score is the CPU
time of one execution over all cases.

## Approach

- Bitmask representation (Python ints) for the universe and every subset.
- Preprocessing reductions: duplicate and dominated subsets are dropped,
  essential elements force their unique covering subset, and elements that
  are covered by every subset covering some other element are removed as
  redundant. Reductions repeat until a fixed point.
- Upper bound from greedy set cover plus a small number of randomized
  greedy restarts with fixed seed.
- Branch and bound branching on the uncovered element contained in the
  fewest subsets; branch candidates are deduplicated, dominated candidates
  are pruned, and elements common to every candidate are removed for free.
- Lower bounds: a top-sizes coverage bound (precomputed per population
  count) and a packing bound (a maximal set of elements no two of which
  share a subset).
- Memoization on the uncovered mask with the best depth seen.

## Run

Input on stdin: first line `T`, then per case a line `U M` followed by `M`
lines `k idx...` listing the elements of each subset (indices in
`[0, U-1]`). Output: one line per case, the minimum number of subsets
needed to cover `{0..U-1}`, or `-1` if impossible.

```sh
python3 main.py < input.txt
```

Example:

```text
1
5 3
3 0 1 2
2 2 3
2 3 4
```

prints `2`.

Pure Python 3 standard library, no dependencies.
