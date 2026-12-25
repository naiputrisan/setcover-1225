# Set Cover Blitz solver

![make.fun bounty](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)
![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/naiputrisan/setcover-1225/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/naiputrisan/setcover-1225/reward.svg)

Exact minimum set cover for batches of instances (U up to 40, M up to 64),
entered in the [make.fun](https://make.fun) bounty
`u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499`.

`main.py` (Python standard library only) reads the batch file from
`$MAKEFUN_INPUT_DIR` (fallback `/input`) and writes one answer per instance
to `$MAKEFUN_OUTPUT_DIR` (fallback `/output`): the minimum number of subsets
covering the universe, or -1 when impossible.

Method: bitmask subsets, dominated-subset removal, greedy upper bound, then
iterative-deepening depth-first search from a size lower bound, pruned by a
greedy element-packing bound, a top-r coverage bound, dominated-branch
removal, and memoised failed states. Branching picks the uncovered element
covered by the fewest subsets.
