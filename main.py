# SPDX-License-Identifier: MIT
"""Fastest Python Futoshiki solver for batches of up to 32 puzzles.

Strategy, tuned for least CPU time in pure Python:
  * every integer is parsed in one C-level pass (map(int, data.split()));
  * each cell's possible values are one bitmask (bit v set = value v is
    still possible), so a whole grid state copies with one list slice and
    candidate counts are a table lookup;
  * propagation is queue-driven: only cells whose mask shrank are
    revisited. A cell down to one value removes that value from every
    row/column peer, and each inequality a < b trims a below b's largest
    remaining value and b above a's smallest, so bounds travel through
    chains of empty cells instead of waiting for a cell to fill;
  * when the queue drains, the rows and columns that changed since the
    last scan are checked for hidden singles (a value that fits in only
    one cell of the row/column is placed there), which prunes far more
    search than it costs;
  * search branches on the open cell with the fewest values left (MRV),
    trying its values smallest first, each guess on a copied mask list.
"""
import os
import sys

# Per grid size: row/column peers, the 2n units (rows then columns), and
# each cell's two unit indices as bits of a dirty-unit mask.
PEERS = {}
UNITS = {}
CELL_UNITS = {}
for _n in range(4, 9):
    _peers = []
    for _r in range(_n):
        for _c in range(_n):
            _p = [_r * _n + _k for _k in range(_n) if _k != _c]
            _p += [_k * _n + _c for _k in range(_n) if _k != _r]
            _peers.append(tuple(_p))
    PEERS[_n] = _peers
    UNITS[_n] = ([tuple(_r * _n + _c for _c in range(_n))
                  for _r in range(_n)] +
                 [tuple(_r * _n + _c for _r in range(_n))
                  for _c in range(_n)])
    CELL_UNITS[_n] = [(1 << (i // _n)) | (1 << (_n + i % _n))
                      for i in range(_n * _n)]

POPCOUNT = [bin(i).count("1") for i in range(512)]


def solve_puzzle(n, grid, ineqs):
    """grid: list of n*n ints (0 = empty). ineqs: list of (smaller, bigger)
    cell indices. Returns the solved list of n*n ints."""
    m = n * n
    full = (1 << (n + 1)) - 2  # bits 1..n
    dom = [full] * m
    givens = []
    for i, v in enumerate(grid):
        if v:
            dom[i] = 1 << v
            givens.append(i)
    peers = PEERS[n]
    units = UNITS[n]
    cell_units = CELL_UNITS[n]
    greater = [[] for _ in range(m)]  # greater[a]: cells b with a < b
    smaller = [[] for _ in range(m)]  # smaller[b]: cells a with a < b
    for a, b in ineqs:
        greater[a].append(b)
        smaller[b].append(a)
    inq = bytearray(m)

    def propagate(dom, queue, dirty):
        """Shrink masks to a fixed point. queue holds cells whose mask
        just shrank; dirty is a bitmask of units to scan for hidden
        singles. False on contradiction (inq is left clean either way)."""
        for cell in queue:
            inq[cell] = 1
        while True:
            while queue:
                cell = queue.pop()
                inq[cell] = 0
                mask = dom[cell]
                if not mask:
                    for c in queue:
                        inq[c] = 0
                    return False
                if mask & (mask - 1) == 0:
                    # One value left: it leaves the whole row and column.
                    for p in peers[cell]:
                        pm = dom[p]
                        if pm & mask:
                            pm &= ~mask
                            if not pm:
                                for c in queue:
                                    inq[c] = 0
                                return False
                            dom[p] = pm
                            dirty |= cell_units[p]
                            if not inq[p]:
                                inq[p] = 1
                                queue.append(p)
                if greater[cell]:
                    # cell < b  =>  b stays above cell's smallest value.
                    keep = ~(((mask & -mask) << 1) - 1)
                    for b in greater[cell]:
                        bm = dom[b]
                        nb = bm & keep
                        if nb != bm:
                            if not nb:
                                for c in queue:
                                    inq[c] = 0
                                return False
                            dom[b] = nb
                            dirty |= cell_units[b]
                            if not inq[b]:
                                inq[b] = 1
                                queue.append(b)
                if smaller[cell]:
                    # a < cell  =>  a stays below cell's largest value.
                    keep = (1 << (mask.bit_length() - 1)) - 1
                    for a in smaller[cell]:
                        am = dom[a]
                        na = am & keep
                        if na != am:
                            if not na:
                                for c in queue:
                                    inq[c] = 0
                                return False
                            dom[a] = na
                            dirty |= cell_units[a]
                            if not inq[a]:
                                inq[a] = 1
                                queue.append(a)
            if not dirty:
                return True
            scan = dirty
            dirty = 0
            while scan:
                bit = scan & -scan
                scan ^= bit
                unit = units[bit.bit_length() - 1]
                once = 0
                twice = 0
                singles = 0
                for cell in unit:
                    mask = dom[cell]
                    twice |= once & mask
                    once |= mask
                    if mask & (mask - 1) == 0:
                        singles |= mask
                if once != full:
                    for c in queue:
                        inq[c] = 0
                    return False
                # Values fitting in exactly one cell, not already placed.
                hidden = once & ~twice & ~singles
                while hidden:
                    value = hidden & -hidden
                    hidden ^= value
                    for cell in unit:
                        if dom[cell] & value:
                            dom[cell] = value
                            dirty |= cell_units[cell]
                            if not inq[cell]:
                                inq[cell] = 1
                                queue.append(cell)
                            break

    def search(dom):
        # Branch on the open cell with the fewest values left.
        best = -1
        best_mask = 0
        best_count = 99
        for i, mask in enumerate(dom):
            if mask & (mask - 1):
                count = POPCOUNT[mask]
                if count < best_count:
                    best_count = count
                    best = i
                    best_mask = mask
                    if count == 2:
                        break
        if best < 0:
            return dom
        mask = best_mask
        while mask:
            bit = mask & -mask
            mask ^= bit
            child = dom[:]
            child[best] = bit
            if propagate(child, [best], cell_units[best]):
                solved = search(child)
                if solved is not None:
                    return solved
        return None

    init = list(dict.fromkeys(givens + [x for e in ineqs for x in e]))
    if not propagate(dom, init, (1 << (2 * n)) - 1):
        return grid  # unreachable: every puzzle has exactly one solution
    solved = search(dom)
    return [mask.bit_length() - 1 for mask in solved]


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 1
    lines = []
    append = lines.append
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        grid = nums[pos:pos + m]
        pos += m
        ineqs = []
        for _ in range(k):
            ineqs.append((nums[pos] * n + nums[pos + 1],
                          nums[pos + 2] * n + nums[pos + 3]))
            pos += 4
        solved = solve_puzzle(n, grid, ineqs)
        for r in range(n):
            append(" ".join(map(str, solved[r * n:(r + 1) * n])))
    return ("\n".join(lines) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            answer = solve(fh.read())
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
            fh.write(answer)
    else:
        # Local sample check: piped stdin in, stdout out.
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
