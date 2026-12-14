import os
import sys


def bipartite_cover(adj, verts):
    # If the component is bipartite, return its minimum vertex cover size
    # (Koenig: maximum matching size); otherwise return None.
    color = {}
    order = []
    m = verts
    while m:
        b = m & -m
        m ^= b
        s = b.bit_length() - 1
        if s in color:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            order.append(v)
            nb = adj[v] & verts
            while nb:
                ub = nb & -nb
                u = ub.bit_length() - 1
                nb ^= ub
                if u in color:
                    if color[u] == color[v]:
                        return None
                else:
                    color[u] = color[v] ^ 1
                    stack.append(u)
    match_r = {}

    def try_khun(v, seen):
        nb = adj[v] & verts
        while nb:
            ub = nb & -nb
            u = ub.bit_length() - 1
            nb ^= ub
            if u in seen:
                continue
            seen.add(u)
            if u not in match_r or try_khun(match_r[u], seen):
                match_r[u] = v
                return True
        return False

    size = 0
    for v in order:
        if color[v] == 0 and try_khun(v, set()):
            size += 1
    return size


def max_clique(adj, verts):
    # BBMC maximum clique (bitset MCS) on `adj` restricted to `verts`.
    idx = []
    m = verts
    while m:
        b = m & -m
        idx.append(b.bit_length() - 1)
        m ^= b
    n = len(idx)
    if n == 0:
        return 0
    pos = [0] * (max(idx) + 1)
    for i, v in enumerate(idx):
        pos[v] = i
    g = [0] * n
    for i, v in enumerate(idx):
        nb = adj[v] & verts
        mask = 0
        while nb:
            b = nb & -nb
            mask |= 1 << pos[b.bit_length() - 1]
            nb ^= b
        g[i] = mask
    # Degeneracy ordering, then relabel.
    deg = [g[i].bit_count() for i in range(n)]
    alive = (1 << n) - 1
    order = []
    for _ in range(n):
        bv = -1
        bd = 99
        m = alive
        while m:
            b = m & -m
            v = b.bit_length() - 1
            if deg[v] < bd:
                bd = deg[v]
                bv = v
            m ^= b
        order.append(bv)
        alive &= ~(1 << bv)
        nb = g[bv] & alive
        while nb:
            b = nb & -nb
            deg[b.bit_length() - 1] -= 1
            nb ^= b
    remap = [0] * n
    for new, old in enumerate(order):
        remap[old] = new
    g2 = [0] * n
    for i in range(n):
        nb = g[order[i]]
        mask = 0
        while nb:
            b = nb & -nb
            mask |= 1 << remap[b.bit_length() - 1]
            nb ^= b
        g2[i] = mask
    g = g2

    # Lower bound: greedy cliques from several starts.
    best = 0
    full = (1 << n) - 1
    for start in range(n):
        cand = full & g[start]
        c = 1
        while cand:
            b = cand & -cand
            c += 1
            cand &= g[b.bit_length() - 1]
        if c > best:
            best = c

    def color_classes(P):
        classes = []
        p = P
        while p:
            cls = 0
            avail = p
            while avail:
                b = avail & -avail
                cls |= b
                p &= ~b
                avail &= ~g[b.bit_length() - 1]
                avail &= ~b
            classes.append(cls)
        return classes

    def expand(P, depth):
        nonlocal best
        classes = color_classes(P)
        for ci in range(len(classes) - 1, -1, -1):
            if depth + ci + 1 <= best:
                return
            cls = classes[ci]
            while cls:
                b = cls & -cls
                cls ^= b
                v = b.bit_length() - 1
                newP = P & g[v]
                if newP:
                    expand(newP, depth + 1)
                elif depth + 1 > best:
                    best = depth + 1
                P &= ~b
                if depth + ci + 1 <= best:
                    return

    expand(full, 0)
    return best


def solve_graph(n, adj):
    if n == 0:
        return 0
    # Solve each connected component apart: bipartite components by
    # Koenig's theorem, the rest as n - (maximum clique of the complement).
    full = (1 << n) - 1
    comp_adj = [full & ~adj[v] & ~(1 << v) for v in range(n)]
    seen = 0
    total = 0
    for s in range(n):
        if (seen >> s) & 1 or adj[s] == 0:
            seen |= 1 << s
            continue
        comp = 0
        frontier = 1 << s
        while frontier:
            b = frontier & -frontier
            frontier ^= b
            if comp & b:
                continue
            comp |= b
            frontier |= adj[b.bit_length() - 1] & ~comp
        seen |= comp
        bc = bipartite_cover(adj, comp)
        if bc is not None:
            total += bc
        else:
            total += comp.bit_count() - max_clique(comp_adj, comp)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    it = iter(map(int, data.split()))
    t = next(it, 0)
    out = []
    for _ in range(t):
        n = next(it)
        m = next(it)
        adj = [0] * n
        for _ in range(m):
            u = next(it)
            v = next(it)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    out_name = name[:-2] + "out" if name.endswith("in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
