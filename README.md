# u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/baburousaburo-a11y/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/baburousaburo-a11y/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/reward.svg)

Swift Futoshiki Solver: batches of up to 32 Futoshiki puzzles (4x4 to
8x8, givens plus inequalities), least CPU time wins.

How it stays fast in pure Python:

- Every integer is parsed in one C-level pass (`map(int, data.split())`).
- Each cell's possible values are one bitmask, so a whole grid state
  copies with one list slice and candidate counts are a table lookup.
- Propagation is queue-driven: only cells whose mask shrank are
  revisited. A cell down to one value removes that value from its row
  and column peers, and each inequality `a < b` trims `a` below `b`'s
  largest remaining value and `b` above `a`'s smallest, so bounds travel
  through chains of empty cells.
- Rows and columns that changed are scanned for hidden singles (a value
  that fits in only one cell of the unit is placed there), tracked with
  a dirty-unit bitmask so untouched units are never rescanned.
- Search branches on the open cell with the fewest values left (MRV),
  values smallest first, each guess on a copied mask list.

Run: `python3 main.py` — reads the single `/input/<id>.in`, writes
`/output/<id>.out` (`MAKEFUN_INPUT_DIR`/`MAKEFUN_OUTPUT_DIR` override the
dirs). With no input file it reads stdin and writes stdout, for the
public sample check.
