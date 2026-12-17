# Futoshiki Blitz solver

`main.py` reads the batch in `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`)
and writes the solved grids to `/output/<id>.out` (or
`$MAKEFUN_OUTPUT_DIR`).

Approach: each cell keeps a bitmask of its possible values. A work queue
propagates every shrink: a singleton evicts its value from its row and
column, and each inequality pushes its bound through empty cells (the
larger cell must exceed the smaller cell's minimum, the smaller must
stay below the larger cell's maximum). A hidden-singles sweep over rows
and columns runs to a fixed point with that propagation, then search
branches on the open cell with the fewest values left.
