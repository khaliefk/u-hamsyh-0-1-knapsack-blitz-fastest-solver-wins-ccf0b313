<div align="center">

# 0/1 Knapsack Blitz: Fastest Solver Wins

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/khaliefk/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/khaliefk/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for the make.fun bounty [0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313), by khaliefk.

</div>

## What it does

`main.py` solves a batch of exact 0/1 knapsack cases. It reads the batch from the input directory named by `MAKEFUN_INPUT_DIR`, falling back to `/input` when the variable is unset, and writes one answer per case to the matching file in `MAKEFUN_OUTPUT_DIR` or `/output`. Each answer is the maximum total value whose total weight fits the capacity. Input format: a first line `T`, then per case a line `N W` followed by `N` lines of `weight value`. Python 3.13, standard library only.

## How it stays fast

Parsing is a single `map(int, data.split())` over the whole file. Items heavier than the capacity or worth zero are dropped up front. Every case meets at least one of four bounds, and the solver picks the cheapest exact method per case:

- All-fit: when the usable items' total weight is at most `W`, the answer is their total value. One pass, no DP.
- Meet in the middle for `n <= 30`, taken when enumeration beats both DP cost estimates. Each half's subsets are enumerated with overweight ones discarded, the right half is pruned to its Pareto frontier (weight ascending, value strictly ascending), and every left subset finishes with a binary search.
- DP over values when `n * total_value` is the smaller estimate. Items are grouped by value and only the lightest items per value survive, since heavier ones past the point where the group's combined weight exceeds `W` can never be taken. With few distinct values (at most 64 groups, and at most one group per six surviving items) each group's transition is a min-plus convolution against its prefix weights. Those prefix weights are convex because the group's items are sorted lightest first, so the argmin is monotone and divide-and-conquer optimization applies per residue class. With many distinct values the solver switches to a plain DP over values, one zip comprehension per item.
- Capacity path otherwise. Items are grouped by weight, keeping at most `W // w` best values per weight, then sorted heaviest first and merged into a nondominated (weight, value) Pareto frontier one item at a time. Heavy items first keeps the frontier small. If the projected merge work stops beating the capacity DP, the merge aborts and a zip-comprehension DP over capacities finishes the case instead.

## Run it

Place a batch at `/input/<id>.in`, then:

```sh
python3.13 main.py
```

Answers land in `/output/<id>.out`, one per line in input order. Outside the grader's container, `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` stand in for `/input` and `/output`:

```sh
mkdir -p out && MAKEFUN_INPUT_DIR=input MAKEFUN_OUTPUT_DIR=out python3.13 main.py
```

## License

MIT. See [LICENSE](LICENSE).
