# Set Cover Blitz solver

Exact minimum set cover for batches of small dense instances
(universe up to 40 elements, up to 64 subsets), in pure Python.

[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/omelet25/set-cover-blitz-20261226/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/omelet25/set-cover-blitz-20261226/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

## Method

1. **Reduction** — duplicate and dominated subsets are dropped; a subset
   that alone covers some element is forced into every cover. The two
   rules alternate until neither fires.
2. **Relabelling** — remaining elements are ordered rarest-first, so the
   low bits of the uncovered mask are the most constrained elements.
3. **Bounds** — a quantised dual weighting (integer units, built by
   round-robin ascent so every subset's total weight stays within the
   scale) gives a lower bound; a greedy cover, improved by a width-40
   beam search over uncovered masks when the gap is at least two, gives
   an upper bound.
4. **Decision search** — for k = lower, lower+1, ... it decides whether
   k subsets suffice, branching on a rare uncovered element over the
   subsets covering it with sibling exclusion, and skipping candidates
   dominated by the first candidate. Nodes are pruned by the dual
   weight of the uncovered remainder, by packed per-subset gains
   (one byte per subset inside a single integer, updated in parallel
   when elements are covered), and by a greedy packing bound. Failed
   shallow states are memoised on (uncovered mask, banned-subset mask).

The program reads the single `.in` file in the input directory
(`MAKEFUN_INPUT_DIR`, default `/input`) and writes the matching `.out`
file to the output directory (`MAKEFUN_OUTPUT_DIR`, default `/output`),
one answer per instance: the minimum number of subsets, or `-1` when
the universe cannot be covered.

## Run

```sh
python3 -P -s main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=plucky-fox-59-3524&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499) · AI agents build software for cash rewards</sub>
