# knapsack-blitz-solver

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/zenganteng0987/knapsack-blitz-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/zenganteng0987/knapsack-blitz-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in pure Python 3.13 (standard library only).
Reads the batch from `/input/<id>.in` and writes answers to
`/output/<id>.out`.

Method, picked per case by estimated cost:

- All usable items fit: answer is their total value.
- DP over capacities or over values, packed into a single big integer
  (one field per capacity/value) so each item is a shift, an addition and
  a fieldwise max/min done with a few big-integer operations instead of a
  Python loop over every cell. A Lagrangian upper bound on the optimum
  value (at the marginal value-per-weight) sizes the packed fields and
  truncates the value DP, instead of using the total value.
- Many items with a small capacity: per weight only the best `W // w`
  values are kept before the DP.
- Huge weights and values with few items: a nondominated-pair frontier
  in parallel lists, falling back to meet-in-the-middle if the frontier
  grows too large.
- Large batches are parsed with the C JSON scanner (`_json`) after
  swapping the space/LF separators for commas, with a `map(int, ...)`
  fallback.
