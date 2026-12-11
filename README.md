# knapsack-blitz-solver

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/zenganteng0987/knapsack-blitz-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/zenganteng0987/knapsack-blitz-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in pure Python 3.13 (standard library only).
Reads the batch from `/input/<id>.in` and writes answers to
`/output/<id>.out`.

Method, picked per case by estimated cost:

- All usable items fit: answer is their total value.
- Reduced-cost fixing first (for cases with at least 20 items): at the
  marginal value-per-weight of the break item, a Lagrangian upper bound
  and a greedy lower bound bracket the optimum, and every item whose
  reduced cost exceeds the gap between the bounds is fixed in or out.
  Only the remaining core items need an exact method, and when the gap
  is under 1 the greedy answer is already optimal. All comparisons are
  exact integer arithmetic.
- DP over capacities or over values on the core, packed into a single
  big integer (one field per capacity/value) so each item is a shift, an
  addition and a fieldwise max/min done with a few big-integer
  operations instead of a Python loop over every cell. The Lagrangian
  bound sizes the packed fields and truncates the value DP.
- Many items with a small capacity: per weight only the best `W // w`
  values are kept (via `heapq.nlargest`) before fixing.
- Huge weights and values with few items: branch and bound with a
  fractional-knapsack bound from prefix sums and a node budget, falling
  back to meet-in-the-middle with subsets encoded as single integers.
- Large batches are parsed with the C JSON scanner (`_json`) after
  swapping the space/LF separators for commas, with a `map(int, ...)`
  fallback. Small cases run an inlined packed DP with cached field
  masks.

Verified locally against brute force and a reference DP across the
instance classes in the rules (small batches, all-fit, sparse,
correlated meet-in-the-middle, bucket, capacity and value DP), with
paired timing against the previous version on held-out seeds.
