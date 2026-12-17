# Futoshiki Blitz — bitmask bounds, hidden singles, dynamic-degree MRV

[![make.fun bounty](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/yylunpdo/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/yylunpdo/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A make.fun program/v1 entry for the 2.00 USDC bounty
[Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
(referral code `8ynwkz68` if you join through this entry).

## How it solves

`main.py` is pure standard-library Python. It reads the one batch
file in `/input` and writes the solved grids to `/output/<id>.out`
(with no `/input`, it reads stdin and writes stdout, so the brief's
sample command works by hand).

Each cell's possible values are an 8-bit mask. Propagation is a work
queue: a singleton's value leaves its row and column, and each
inequality trims the smaller cell below the larger cell's largest
possible value and the larger cell above the smaller cell's smallest
possible value — bounds travel through empty cells, not only filled
ones. A cell is re-queued only when a change can matter (it became a
singleton, or its min/max moved). When the queue drains, every row
and column gets a hidden-single scan (a value that fits in exactly
one cell of a unit is placed there), then propagation resumes.

Search branches on the smallest domain (MRV), ties broken by dynamic
degree (most still-open peers), values tried least-constraining
first (fewest peers can still take the value).

## Honest test results

Local machine, best of 3 batches, in-process `run()` per file
(Python startup excluded; a full cold process on the practice file
took about 61 ms wall):

- Kit examples, byte-identical to the kit references:
  `ex1-brief` (1 puzzle) 0.06 ms, `ex2-edges` (9 puzzles) 2.8 ms,
  `p1-practice` (31 puzzles) 12.4 ms per run.
- Grader layout (`/input` → `/output`, stdin closed, cwd `/`,
  `python3 -P -s main.py`): practice output byte-identical to the
  reference, sha256
  `5945481a8c6bd591ea12bf63720ad7d62f5b9d44858ea73558e1c08cf8793f7c`.
- Self-generated minimal-clue sets (random Latin squares, clues
  removed while the solution stayed unique, uniqueness counted by a
  separate counter): 16 mixed puzzles 17.8 ms, 12 high-inequality
  8x8-heavy puzzles 41.5 ms, 12 low-inequality 4.7 ms,
  16 no-inequality 2.5 ms per run — all matching the generating
  squares.
- Fuzz vs brute force: 400 random 4x4/5x5 puzzles (283 with a unique
  solution, 65 inconsistent) — every unique solution matched brute
  force exactly, every inconsistent puzzle returned no solution,
  every returned grid satisfied givens, inequalities, and the Latin
  rule.

Variants measured and rejected on those sets: lookahead value
ordering (won on practice, lost on the generated sets), root probing
of binary cells, and naked pairs (fewer search nodes, more time).
Hidden singles were the single biggest win: on the practice file
they cut search nodes from 887 to about 105 per run.
