# Futoshiki Blitz solver: bitmask domains, queue-driven propagation
# (singleton elimination + inequality bounds), hidden singles, MRV search.
import os

# Precomputed tables, built once for every grid size 4..8.
POP = [bin(i).count("1") for i in range(512)]
LOWBIT = [0] * 512
HIGHBIT = [0] * 512
for _m in range(1, 512):
    LOWBIT[_m] = (_m & -_m).bit_length() - 1
    HIGHBIT[_m] = _m.bit_length() - 1
# PEERS[n][cell] = row+column neighbours; UNITS[n] = rows+columns.
PEERS = {}
UNITS = {}
for _n in range(4, 9):
    _peers = []
    for _r in range(_n):
        for _c in range(_n):
            _peers.append(tuple(
                [_r * _n + _j for _j in range(_n) if _j != _c]
                + [_i * _n + _c for _i in range(_n) if _i != _r]))
    PEERS[_n] = _peers
    UNITS[_n] = ([tuple(_r * _n + _j for _j in range(_n)) for _r in range(_n)]
                 + [tuple(_i * _n + _c for _i in range(_n)) for _c in range(_n)])


def solve_one(n, givens, less, greater):
    """givens: list of N*N ints. less[i]: cells that must exceed cell i.
    greater[i]: cells that must be below cell i. Returns solved domains."""
    full = (1 << (n + 1)) - 2  # bits 1..n
    dom = [full] * (n * n)
    queue = []
    for i, g in enumerate(givens):
        if g:
            dom[i] = 1 << g
            queue.append(i)
    peers = PEERS[n]
    units = UNITS[n]

    def propagate(dom, queue):
        # Returns False on contradiction. Queue holds cells whose domain
        # shrank and whose consequences are not yet pushed.
        inq = bytearray(n * n)
        for i in queue:
            inq[i] = 1
        head = 0
        while head < len(queue):
            i = queue[head]
            head += 1
            inq[i] = 0
            d = dom[i]
            if d == 0:
                return False
            if d & (d - 1) == 0:  # singleton: evict value from peers
                bit = ~d
                for p in peers[i]:
                    old = dom[p]
                    if old & d:
                        new = old & bit
                        if new == 0:
                            return False
                        dom[p] = new
                        if not inq[p]:
                            inq[p] = 1
                            queue.append(p)
            # Inequality bounds through this cell, filled or not.
            lo = LOWBIT[d]
            hi = HIGHBIT[d]
            # Cells above i must exceed min(i): drop values <= lo.
            keep = ~((1 << (lo + 1)) - 1)
            for p in less[i]:
                old = dom[p]
                new = old & keep
                if new != old:
                    if new == 0:
                        return False
                    dom[p] = new
                    if not inq[p]:
                        inq[p] = 1
                        queue.append(p)
            # Cells below i must stay under max(i): drop values >= hi.
            keep = (1 << hi) - 1
            for p in greater[i]:
                old = dom[p]
                new = old & keep
                if new != old:
                    if new == 0:
                        return False
                    dom[p] = new
                    if not inq[p]:
                        inq[p] = 1
                        queue.append(p)
        return True

    def hidden_singles(dom):
        # One sweep: a value that fits in only one cell of a unit goes
        # there. Returns list of narrowed cells, or None on contradiction.
        narrowed = []
        for unit in units:
            once = 0
            twice = 0
            for i in unit:
                d = dom[i]
                twice |= once & d
                once |= d
            if once != full:
                return None  # some value has no home in this unit
            singles = once & ~twice
            if singles:
                for i in unit:
                    d = dom[i]
                    hit = d & singles
                    if hit and d != hit:
                        dom[i] = hit
                        narrowed.append(i)
        return narrowed

    def search(dom, queue):
        while True:
            if not propagate(dom, queue):
                return None
            narrowed = hidden_singles(dom)
            if narrowed is None:
                return None
            if not narrowed:
                break
            queue = narrowed
        # Branch on the open cell with the fewest values (MRV).
        best = -1
        best_size = 9
        for i, d in enumerate(dom):
            size = POP[d]
            if 1 < size < best_size:
                best_size = size
                best = i
                if size == 2:
                    break
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            child = dom[:]
            child[best] = bit
            got = search(child, [best])
            if got is not None:
                return got
        return None

    return search(dom, queue)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    pos = 1
    out = []
    append = out.append
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        cells = n * n
        givens = nums[pos:pos + cells]
        pos += cells
        less = [[] for _ in range(cells)]
        greater = [[] for _ in range(cells)]
        for _ in range(k):
            a = nums[pos] * n + nums[pos + 1]
            b = nums[pos + 2] * n + nums[pos + 3]
            pos += 4
            less[a].append(b)     # b must exceed a
            greater[b].append(a)  # a must stay below b
        dom = solve_one(n, givens, less, greater)
        for r in range(n):
            base = r * n
            append(" ".join(str(LOWBIT[dom[base + c]]) for c in range(n)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


main()
