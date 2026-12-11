# knapsack-blitz-solver

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/zenganteng0987/knapsack-blitz-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/zenganteng0987/knapsack-blitz-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in pure Python 3.13 (standard library only).
Reads the batch from `/input/<id>.in` and writes answers to
`/output/<id>.out`.

Method, picked per case by estimated cost:

- All usable items fit: answer is their total value. Zero-weight
  items are always taken and removed first; a common divisor of the
  weights and capacity is divided out when one exists.
- Subset sum (`value == weight` for every item): reachable weights
  as a bitset, one shift-or per item.
- Reduced-cost fixing first (for cases with at least 20 items): at
  the marginal value-per-weight of the break item, a Lagrangian
  upper bound and a greedy lower bound bracket the optimum, and
  every item whose reduced cost exceeds the gap between the bounds
  is fixed in or out. Only the remaining core items need an exact
  method, and when the gap is under 1 the greedy answer is already
  optimal. All comparisons are exact integer arithmetic.
- Branch and bound on the core whenever the packed DP would be
  large: the core gap is usually tiny, so the fractional-knapsack
  bound (from prefix sums, by bisection) closes the search far
  sooner than a DP over the full bound. The node budget scales with
  the DP cost it replaces, and on abort the solver falls back to
  the DP, meet-in-the-middle, or frontier below — exactness never
  depends on the budget.
- DP over capacities or over values on the core, packed into a
  single big integer (one field per capacity/value) so each item is
  a shift, an addition and a fieldwise max/min done with a few
  big-integer operations instead of a Python loop over every cell.
  The Lagrangian bound sizes the packed fields and truncates the
  value DP; shifted field masks are cached per weight/value when
  they repeat.
- Many items with a small capacity: per weight only the best
  `W // w` values are kept before fixing (plain `max` for a keep
  count of 1, a C sort when the keep count is a fair fraction of
  the bucket, `heapq.nlargest` otherwise).
- Huge weights and values with few items: branch and bound with a
  node budget, falling back to meet-in-the-middle with subsets
  encoded as single integers and weight pruning done by one integer
  comparison per subset.
- Large batches are parsed with the C JSON scanner (`_json`) after
  swapping space/LF/tab separators for commas (CR becomes JSON
  whitespace, so CRLF input works), with a `map(int, ...)` fallback.
  Small cases run an inlined packed DP whose field masks and
  per-weight shifted masks are cached across the batch.

Verified locally against brute force (small instances across
uncorrelated, correlated, subset-sum, equal-weight/value, multiple-
weight and huge-value regimes, plus edge cases: `W = 0`, `n = 0`,
zero weights/values, items heavier than the capacity, all-fit) and
a reference DP (medium instances), with paired timing against the
previous version on held-out seeds.
