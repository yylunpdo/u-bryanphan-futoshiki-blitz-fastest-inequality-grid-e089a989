"""Futoshiki Blitz solver: bitmask domains, queue propagation, hidden
singles, and MRV search with dynamic-degree tie-breaking.

Reads the single batch file in /input and writes the solved grids to
/output/<id>.out.  With no /input directory (a hand-run sample) it
reads standard input and writes standard output instead.
"""

import os
import sys

# Tables over 8-bit domain masks (bit v-1 set means value v is possible).
# GT[d] keeps only values greater than d's smallest value; LT[d] keeps
# only values smaller than d's largest value.  Both are what an
# inequality neighbour may still take.
GT = [0] * 256
LT = [0] * 256
POP = [0] * 256
VAL = [0] * 256
for _d in range(256):
    POP[_d] = _d.bit_count()
    if _d:
        GT[_d] = 255 ^ (((_d & -_d) << 1) - 1)
        LT[_d] = (1 << (_d.bit_length() - 1)) - 1
for _v in range(1, 9):
    VAL[1 << (_v - 1)] = _v

_LAYOUT = {}


def layout(n):
    """Peers (row+column mates) and units (rows, then columns) for n."""
    hit = _LAYOUT.get(n)
    if hit is not None:
        return hit
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    peers = []
    for r in range(n):
        for c in range(n):
            peers.append(tuple(
                [r * n + cc for cc in range(n) if cc != c]
                + [rr * n + c for rr in range(n) if rr != r]))
    hit = (tuple(peers), tuple(units))
    _LAYOUT[n] = hit
    return hit


def solve(n, givens, ineqs):
    """Return the solved grid as a flat list of values 1..n."""
    peers, units = layout(n)
    full = (1 << n) - 1
    less = [() for _ in range(n * n)]     # less[i]: cells greater than i
    greater = [() for _ in range(n * n)]  # greater[i]: cells smaller than i
    for a, b in ineqs:
        less[a] += (b,)
        greater[b] += (a,)
    dom = [full] * (n * n)
    stack = []
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << (v - 1)
            stack.append(i)
    for a, b in ineqs:
        stack.append(a)
        stack.append(b)

    def propagate(dom, stack):
        """Shrink domains to a fixed point; False on contradiction.

        A cell is queued only when a change can matter to others: it
        became a singleton (its value leaves its row and column), or
        its smallest/largest possible value moved (an inequality
        neighbour's bound moves with it).  When the queue drains, a
        hidden-single scan of every row and column runs: a value that
        fits in exactly one cell of a unit is placed there.
        """
        inq = bytearray(n * n)
        st = []
        append = st.append
        pop = st.pop
        for i in stack:
            if not inq[i]:
                inq[i] = 1
                append(i)
        while True:
            while st:
                i = pop()
                inq[i] = 0
                d = dom[i]
                if not d:
                    return False
                if d & (d - 1) == 0:
                    for p in peers[i]:
                        pd = dom[p]
                        if pd & d:
                            pd &= ~d
                            if not pd:
                                return False
                            dom[p] = pd
                            if (pd & (pd - 1) == 0
                                    or ((less[p] or greater[p])
                                        and (pd & (d - 1) == 0
                                             or pd < (d << 1)))):
                                if not inq[p]:
                                    inq[p] = 1
                                    append(p)
                if less[i]:
                    gt = GT[d]
                    for j in less[i]:
                        jd = dom[j]
                        nj = jd & gt
                        if nj != jd:
                            if not nj:
                                return False
                            dom[j] = nj
                            if (nj & (nj - 1) == 0
                                    or (nj & -nj) != (jd & -jd)
                                    or nj.bit_length() != jd.bit_length()):
                                if not inq[j]:
                                    inq[j] = 1
                                    append(j)
                if greater[i]:
                    lt = LT[d]
                    for j in greater[i]:
                        jd = dom[j]
                        nj = jd & lt
                        if nj != jd:
                            if not nj:
                                return False
                            dom[j] = nj
                            if (nj & (nj - 1) == 0
                                    or (nj & -nj) != (jd & -jd)
                                    or nj.bit_length() != jd.bit_length()):
                                if not inq[j]:
                                    inq[j] = 1
                                    append(j)
            found = False
            for unit in units:
                once = 0
                twice = 0
                singles = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                    if d & (d - 1) == 0:
                        singles |= d
                if once != full:
                    return False
                hidden = once & ~twice & ~singles
                while hidden:
                    bit = hidden & -hidden
                    hidden ^= bit
                    for i in unit:
                        if dom[i] & bit:
                            if dom[i] != bit:
                                if dom[i] & (dom[i] - 1) == 0:
                                    return False
                                dom[i] = bit
                                found = True
                                if not inq[i]:
                                    inq[i] = 1
                                    append(i)
                            break
            if not found:
                return True

    def search(dom):
        # Branch on the smallest domain; ties go to the cell with the
        # most still-open peers (dynamic degree).
        best = -1
        bestc = 99
        bestd = 0
        bestdeg = -1
        pop = POP
        for i, d in enumerate(dom):
            c = pop[d]
            if c <= 1:
                continue
            if c < bestc:
                best = i
                bestc = c
                bestd = d
                bestdeg = -1
            if c == bestc:
                deg = 0
                for p in peers[i]:
                    if pop[dom[p]] > 1:
                        deg += 1
                if deg > bestdeg:
                    best = i
                    bestd = d
                    bestdeg = deg
        if best < 0:
            return dom
        vals = []
        d = bestd
        while d:
            bit = d & -d
            d ^= bit
            vals.append(bit)
        if len(vals) > 1:
            # Least-constraining value first: the value fewest peers
            # can still take is tried before the others.
            scored = []
            for bit in vals:
                s = 0
                for p in peers[best]:
                    if dom[p] & bit:
                        s += 1
                scored.append((s, bit))
            scored.sort()
            vals = [bit for _, bit in scored]
        for bit in vals:
            nd = dom[:]
            nd[best] = bit
            if propagate(nd, [best]):
                r = search(nd)
                if r is not None:
                    return r
        return None

    if not propagate(dom, stack):
        return None
    solved = search(dom)
    if solved is None:
        return None
    return [VAL[d] for d in solved]


def run(data):
    nums = list(map(int, data.split()))
    pos = 1
    lines = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        grid = solve(n, givens, ineqs)
        for r in range(n):
            lines.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return "\n".join(lines) + "\n"


def main():
    names = []
    if os.path.isdir("/input"):
        names = [name for name in os.listdir("/input")
                 if name.endswith(".in")]
    if names:
        name = sorted(names)[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        out = run(data)
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(out)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
