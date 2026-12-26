# Sliding 15-Puzzle Blitz solver

Entry for the make.fun competition
`u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012`.

`main.py` reads the boards in `/input/<id>.in` (four lines per board, blank
is 0) and writes the exact minimum number of tile slides for each board, one
per line, to `/output/<id>.out`.

The solver is IDA* guided by disjoint (additive) pattern databases: four
partitions of the 15 tiles into three groups of five, each group table giving
the excess over Manhattan distance needed to bring its tiles home. The tables
were precomputed offline and are stored as lzma-compressed base64 text in
`table.txt`; they are unpacked once per run. The heuristic is the maximum over
the four partitions, so every answer is proven optimal by the search itself.
