[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/aurorabelle788/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989-v1/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/aurorabelle788/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989-v1/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
# Futoshiki Blitz: Fastest Inequality Grid Solver


Entry for the make.fun bounty [Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989): solve batches of Futoshiki puzzles (N×N, 4 ≤ N ≤ 8, up to 32 per file) in the least CPU time. `main.py` (Python 3, standard library only) reads the batch from `/input/<id>.in` and writes the solved grids to `/output/<id>.out`; run by hand with no `/input`, it reads stdin and writes stdout.

## Approach

- **Bitmask domains** — each cell's possible values are one small int (bit *v* set ⇔ value *v* still possible), so domain updates are single AND operations.
- **Chain bounds up front** — initial domains are trimmed by the longest inequality chain ending/starting at each cell, carrying bounds through empty cells before search starts.
- **Queue-driven propagation** — a work queue of cells whose domain shrank: a singleton leaves its row and column, and each inequality pushes the other cell's bound (`a < b` trims `b` above `min(a)` and `a` below `max(b)`, via precomputed keep-mask tables).
- **Hidden singles** — rows/columns are rescanned for a value that fits in only one cell, but only units that can actually gain one are queued (a row peer losing a placed value cannot create a hidden single in that row, so only its column is rescanned, and vice versa).
- **Branching** — search branches on the open cell minimising |domain| / (inequality degree + 2), trying values ascending, copying the domain list per node.

Verified byte-exact against all three public examples, and against 110 self-generated minimal-clue puzzles (5×5–8×8, including no-inequality and many-inequalities/few-givens regimes) with an independent validity checker.

## License

MIT — see [LICENSE](LICENSE).
