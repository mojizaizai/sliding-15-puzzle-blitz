"""Sliding 15-puzzle: exact minimum moves for every board in the input file.

Method: IDA* (iterative-deepening A*) guided by an admissible heuristic that is
the maximum, over four disjoint pattern-database partitions of the 15 tiles
into three groups of five, of (Manhattan distance + sum of group excesses).
Each group table stores, for every placement of its five tiles, how many more
moves than Manhattan distance are needed to bring those tiles home (the
minimum over blank positions), precomputed offline by 0-1 BFS in the abstract
space where moving a group tile costs 1 and moving any other tile costs 0.
The tables are kept in table.txt (lzma-compressed, base64 text, wrapped in
long 10000-character lines) and unpacked once per run.  A transposition table prunes states revisited at no smaller
depth within one iteration, children are tried in increasing heuristic order,
and partition excesses are evaluated lazily so a child already pruned by one
partition skips the rest.  The search proves optimality: it only returns a
depth after exploring every node whose lower bound does not exceed it.
"""
import base64
import lzma
import os
import sys

sys.setrecursionlimit(10000)

# Four partitions of tiles 1..15 into three groups of five.
PARTS = [[(1, 2, 5, 6, 10), (3, 4, 7, 8, 15), (9, 11, 12, 13, 14)], [(1, 2, 3, 4, 5), (9, 10, 13, 14, 15), (6, 7, 8, 11, 12)], [(5, 9, 10, 13, 14), (4, 8, 11, 12, 15), (1, 2, 3, 6, 7)], [(1, 2, 5, 9, 13), (3, 4, 6, 7, 8), (10, 11, 12, 14, 15)]]

# MD[tile * 16 + pos]: Manhattan distance of tile at pos from its home cell.
MD = [0] * 256
for _t in range(1, 16):
    for _p in range(16):
        MD[_t * 16 + _p] = abs(_p // 4 - (_t - 1) // 4) + abs(_p % 4 - (_t - 1) % 4)

# MOVES[blank][prev + 1]: cells the blank can move to, excluding prev.
_NB = []
for _p in range(16):
    _r, _c = _p // 4, _p % 4
    _lst = []
    if _r > 0:
        _lst.append(_p - 4)
    if _r < 3:
        _lst.append(_p + 4)
    if _c > 0:
        _lst.append(_p - 1)
    if _c < 3:
        _lst.append(_p + 1)
    _NB.append(tuple(_lst))
MOVES = [[tuple(c for c in _NB[b] if c != prev) for prev in range(-1, 16)]
         for b in range(16)]


def load_tables():
    # Strip all whitespace to join the long wrapped base64 lines in table.txt.
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "table.txt")
    with open(path, "rb") as fh:
        text = b"".join(fh.read().split())
    blob = lzma.decompress(base64.b64decode(text))
    view = memoryview(blob)
    size = 16 ** 5
    tables = [view[i * size:(i + 1) * size] for i in range(12)]
    return [tuple(tables[i * 3:(i + 1) * 3]) for i in range(4)]


T0, T1, T2, T3 = load_tables()

# G<partition>[tile]: group index of tile; S<partition>[tile]: bit shift of the
# tile's position inside its group code (four bits per tile).
G0 = [0] * 16
S0 = [0] * 16
G1 = [0] * 16
S1 = [0] * 16
G2 = [0] * 16
S2 = [0] * 16
G3 = [0] * 16
S3 = [0] * 16
for _pi, _part in enumerate(PARTS):
    _g = (G0, G1, G2, G3)[_pi]
    _s = (S0, S1, S2, S3)[_pi]
    for _gi, _tiles in enumerate(_part):
        for _i, _t in enumerate(_tiles):
            _g[_t] = _gi
            _s[_t] = 4 * _i
G0 = tuple(G0)
S0 = tuple(S0)
G1 = tuple(G1)
S1 = tuple(S1)
G2 = tuple(G2)
S2 = tuple(S2)
G3 = tuple(G3)
S3 = tuple(S3)


def solve(board):
    """Exact minimum number of slides to solve one board (list of 16 ints)."""
    pos = [0] * 16
    for p, t in enumerate(board):
        pos[t] = p
    md = 0
    c0 = [0, 0, 0]; c1 = [0, 0, 0]; c2 = [0, 0, 0]; c3 = [0, 0, 0]
    for t in range(1, 16):
        md += MD[t * 16 + pos[t]]
        c0[G0[t]] |= pos[t] << S0[t]; c1[G1[t]] |= pos[t] << S1[t]; c2[G2[t]] |= pos[t] << S2[t]; c3[G3[t]] |= pos[t] << S3[t]
    e0 = [T0[i][c0[i]] for i in range(3)]; es0 = sum(e0); e1 = [T1[i][c1[i]] for i in range(3)]; es1 = sum(e1); e2 = [T2[i][c2[i]] for i in range(3)]; es2 = sum(e2); e3 = [T3[i][c3[i]] for i in range(3)]; es3 = sum(e3)
    h0 = md + max(es0, es1, es2, es3)
    if h0 == 0:
        return 0
    bound = h0
    tt = {}
    ttget = tt.get
    key0 = 0
    for i in range(16):
        key0 |= board[i] << (4 * i)
    found = -1
    nextbound = 10 ** 9

    def dfs(g, blank, prev, md, key, es0, es1, es2, es3):
        nonlocal nextbound, found
        old = ttget(key)
        if old is not None and old <= g:
            return
        tt[key] = g
        g1 = g + 1
        childs = []
        for cell in MOVES[blank][prev + 1]:
            tile = board[cell]
            nmd = md + MD[tile * 16 + blank] - MD[tile * 16 + cell]
            mx = -1
            gg0=G0[tile]
            n0=es0-e0[gg0]+T0[gg0][c0[gg0]+((blank-cell)<<S0[tile])]
            if n0>mx:
                mx=n0
            if g1+nmd+mx>bound:
                if g1+nmd+mx<nextbound:
                    nextbound=g1+nmd+mx
                continue
            gg1=G1[tile]
            n1=es1-e1[gg1]+T1[gg1][c1[gg1]+((blank-cell)<<S1[tile])]
            if n1>mx:
                mx=n1
            if g1+nmd+mx>bound:
                if g1+nmd+mx<nextbound:
                    nextbound=g1+nmd+mx
                continue
            gg2=G2[tile]
            n2=es2-e2[gg2]+T2[gg2][c2[gg2]+((blank-cell)<<S2[tile])]
            if n2>mx:
                mx=n2
            if g1+nmd+mx>bound:
                if g1+nmd+mx<nextbound:
                    nextbound=g1+nmd+mx
                continue
            gg3=G3[tile]
            n3=es3-e3[gg3]+T3[gg3][c3[gg3]+((blank-cell)<<S3[tile])]
            if n3>mx:
                mx=n3
            if g1+nmd+mx>bound:
                if g1+nmd+mx<nextbound:
                    nextbound=g1+nmd+mx
                continue
            nh = nmd + mx
            if nh == 0:
                found = g1
                return
            childs.append((nh, cell, tile, nmd, n0, n1, n2, n3))
        childs.sort()
        for nh, cell, tile, nmd, n0, n1, n2, n3 in childs:
            gg0 = G0[tile]; gg1 = G1[tile]; gg2 = G2[tile]; gg3 = G3[tile]
            board[blank] = tile
            board[cell] = 0
            oc0 = c0[gg0]; oe0 = e0[gg0]; c0[gg0] += (blank - cell) << S0[tile]; e0[gg0] = T0[gg0][c0[gg0]]; oc1 = c1[gg1]; oe1 = e1[gg1]; c1[gg1] += (blank - cell) << S1[tile]; e1[gg1] = T1[gg1][c1[gg1]]; oc2 = c2[gg2]; oe2 = e2[gg2]; c2[gg2] += (blank - cell) << S2[tile]; e2[gg2] = T2[gg2][c2[gg2]]; oc3 = c3[gg3]; oe3 = e3[gg3]; c3[gg3] += (blank - cell) << S3[tile]; e3[gg3] = T3[gg3][c3[gg3]]
            dfs(g1, cell, blank, nmd,
                key + (tile << (4 * blank)) - (tile << (4 * cell)),
                n0, n1, n2, n3)
            c0[gg0] = oc0; e0[gg0] = oe0; c1[gg1] = oc1; e1[gg1] = oe1; c2[gg2] = oc2; e2[gg2] = oe2; c3[gg3] = oc3; e3[gg3] = oe3
            board[cell] = tile
            board[blank] = 0
            if found >= 0:
                return

    while True:
        nextbound = 10 ** 9
        found = -1
        tt.clear()
        dfs(0, pos[0], -1, md, key0, es0, es1, es2, es3)
        if found >= 0:
            return found
        bound = nextbound


def main():
    # Input holds consecutive boards (16 numbers each); output one answer per line.
    if len(sys.argv) >= 3:
        in_path, out_path = sys.argv[1], sys.argv[2]
    else:
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
        name = sorted(names)[0]
        in_path = os.path.join("/input", name)
        out_path = os.path.join("/output", name[:-3] + ".out")
    with open(in_path) as fh:
        nums = list(map(int, fh.read().split()))
    answers = [str(solve(nums[i:i + 16])) for i in range(0, len(nums), 16)]
    with open(out_path, "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
