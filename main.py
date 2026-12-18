import os
import sys

# Futoshiki solver, built for speed:
# - domains as bitmasks (bit v set <=> value v still possible)
# - initial domains trimmed by longest inequality-chain bounds
# - queue-driven propagation: singleton elimination from row/column,
#   inequality bounds carried through empty cells, hidden singles
#   in rows/columns (only units that can gain one are rescanned)
# - branching on the open cell minimising |domain| / (inequality
#   degree + 2), values ascending
# Stdlib only; reads /input/<id>.in, writes /output/<id>.out
# (falls back to stdin/stdout when /input is absent, for local checks).

# KEEP_ABOVE[m]: bits strictly above m's lowest set bit (values > min).
# KEEP_BELOW[m]: bits strictly below m's highest set bit (values < max).
KEEP_ABOVE = [~(((m & -m) << 1) - 1) if m else 0 for m in range(512)]
KEEP_BELOW = [(1 << (m.bit_length() - 1)) - 1 if m else 0 for m in range(512)]

_cache = {}


def _tables(n):
    t = _cache.get(n)
    if t is None:
        nn = n * n
        rpeers = []
        cpeers = []
        for i in range(nn):
            r, c = divmod(i, n)
            rpeers.append(tuple(r * n + j for j in range(n) if j != c))
            cpeers.append(tuple(j * n + c for j in range(n) if j != r))
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        cell_units = [(i // n, n + i % n) for i in range(nn)]
        full = (1 << (n + 1)) - 2  # bits 1..n
        t = (rpeers, cpeers, units, cell_units, full)
        _cache[n] = t
    return t


def solve_one(n, givens, less, greater, degree):
    rpeers, cpeers, units, cell_units, full = _tables(n)
    nn = n * n
    inv_deg = [1.0 / (d + 2) for d in degree]

    def propagate(dom, stack, dirty):
        inq = bytearray(nn)
        for i in stack:
            inq[i] = 1
        df = bytearray(2 * n)
        for u in dirty:
            df[u] = 1
        push = stack.append
        dpush = dirty.append
        while True:
            while stack:
                i = stack.pop()
                inq[i] = 0
                m = dom[i]
                if m == 0:
                    return False
                if m & (m - 1) == 0:  # singleton: leave row and column
                    nm = ~m
                    # A row peer losing m cannot create a hidden single
                    # in that row (m is placed there); only its column
                    # unit needs rescanning. Symmetrically for columns.
                    for p in rpeers[i]:
                        if dom[p] & m:
                            d = dom[p] & nm
                            if d == 0:
                                return False
                            dom[p] = d
                            if not inq[p]:
                                inq[p] = 1
                                push(p)
                            u = cell_units[p][1]
                            if not df[u]:
                                df[u] = 1
                                dpush(u)
                    for p in cpeers[i]:
                        if dom[p] & m:
                            d = dom[p] & nm
                            if d == 0:
                                return False
                            dom[p] = d
                            if not inq[p]:
                                inq[p] = 1
                                push(p)
                            u = cell_units[p][0]
                            if not df[u]:
                                df[u] = 1
                                dpush(u)
                keep = KEEP_ABOVE[m]  # i < j: j must exceed min(i)
                for j in less[i]:
                    d = dom[j] & keep
                    if d != dom[j]:
                        if d == 0:
                            return False
                        dom[j] = d
                        if not inq[j]:
                            inq[j] = 1
                            push(j)
                        u0, u1 = cell_units[j]
                        if not df[u0]:
                            df[u0] = 1
                            dpush(u0)
                        if not df[u1]:
                            df[u1] = 1
                            dpush(u1)
                keep = KEEP_BELOW[m]  # j < i: j must stay below max(i)
                for j in greater[i]:
                    d = dom[j] & keep
                    if d != dom[j]:
                        if d == 0:
                            return False
                        dom[j] = d
                        if not inq[j]:
                            inq[j] = 1
                            push(j)
                        u0, u1 = cell_units[j]
                        if not df[u0]:
                            df[u0] = 1
                            dpush(u0)
                        if not df[u1]:
                            df[u1] = 1
                            dpush(u1)
            if not dirty:
                return True
            while dirty:  # hidden singles in dirty rows/columns
                u = dirty.pop()
                df[u] = 0
                once = 0
                twice = 0
                placed = 0
                for c in units[u]:
                    m = dom[c]
                    twice |= once & m
                    once |= m
                    if m & (m - 1) == 0:
                        placed |= m
                if once != full:
                    return False
                hs = once & ~twice & ~placed
                while hs:
                    b = hs & -hs
                    hs ^= b
                    for c in units[u]:
                        if dom[c] & b:
                            dom[c] = b
                            if not inq[c]:
                                inq[c] = 1
                                push(c)
                            u0, u1 = cell_units[c]
                            if not df[u0]:
                                df[u0] = 1
                                dpush(u0)
                            if not df[u1]:
                                df[u1] = 1
                                dpush(u1)
                            break
            if not stack:
                return True

    def search(dom, open_cells):
        best = -1
        best_score = 1e9
        for i in open_cells:
            score = dom[i].bit_count() * inv_deg[i]
            if score < best_score:
                best_score = score
                best = i
        if best < 0:
            return dom
        m = dom[best]
        while m:
            b = m & -m
            m ^= b
            child = dom[:]
            child[best] = b
            if propagate(child, [best], []):
                r = search(child,
                           [i for i in open_cells if child[i] & (child[i] - 1)])
                if r is not None:
                    return r
        return None

    # Longest inequality-chain bounds: lo[i] = 1 + longest chain of
    # "<" ending at i, hi[i] = n - longest chain starting at i.
    lo = [1] * nn
    hi = [n] * nn
    edges = [(a, b) for a in range(nn) for b in less[a]]
    changed = True
    while changed:
        changed = False
        for a, b in edges:
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] > hi[b] - 1:
                hi[a] = hi[b] - 1
                changed = True
    dom = [0] * nn
    stack = []
    for i in range(nn):
        v = givens[i]
        if v:
            dom[i] = 1 << v
            stack.append(i)
        else:
            dom[i] = ((1 << (hi[i] + 1)) - 1) & ~((1 << lo[i]) - 1)
            if dom[i] & (dom[i] - 1) == 0:
                stack.append(i)
    propagate(dom, stack, list(range(2 * n)))
    return search(dom, [i for i in range(nn) if dom[i] & (dom[i] - 1)])


def run(data):
    nums = list(map(int, data.split()))
    pos = 1
    out = []
    digits = "012345678"
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        givens = nums[pos:pos + nn]
        pos += nn
        less = [[] for _ in range(nn)]
        greater = [[] for _ in range(nn)]
        degree = [0] * nn
        for _ in range(k):
            a = nums[pos] * n + nums[pos + 1]
            b = nums[pos + 2] * n + nums[pos + 3]
            pos += 4
            less[a].append(b)
            greater[b].append(a)
            degree[a] += 1
            degree[b] += 1
        dom = solve_one(n, givens, less, greater, degree)
        for r in range(n):
            base = r * n
            out.append(" ".join(digits[dom[base + c].bit_length() - 1]
                                 for c in range(n)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        result = run(data)
        stem = name[:-3] if name.endswith(".in") else name
        try:
            os.makedirs("/output", exist_ok=True)
        except OSError:
            pass
        with open("/output/" + stem + ".out", "wb") as f:
            f.write(result)
    else:
        sys.stdout.buffer.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
