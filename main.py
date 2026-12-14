import os
import sys

BITS = [(1 << i, i) for i in range(40)]


def bipartite_cover(adj, verts, n):
    # If the component is bipartite, return its minimum vertex cover size
    # (Koenig: maximum matching size); otherwise return None.
    color = [-1] * n
    left = []
    m = verts
    while m:
        b = m & -m
        m ^= b
        s = b.bit_length() - 1
        if color[s] >= 0:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            if color[v] == 0:
                left.append(v)
            nb = adj[v] & verts
            cv = color[v] ^ 1
            while nb:
                ub = nb & -nb
                u = ub.bit_length() - 1
                nb ^= ub
                cu = color[u]
                if cu >= 0:
                    if cu == color[v]:
                        return None
                else:
                    color[u] = cv
                    stack.append(u)
    match_r = [-1] * n
    seen = [0] * n
    stamp = 0

    def try_khun(v):
        nb = adj[v] & verts
        while nb:
            ub = nb & -nb
            u = ub.bit_length() - 1
            nb ^= ub
            if seen[u] == stamp:
                continue
            seen[u] = stamp
            w = match_r[u]
            if w < 0 or try_khun(w):
                match_r[u] = v
                return True
        return False

    size = 0
    cap = min(len(left), verts.bit_count() - len(left))
    for v in left:
        stamp += 1
        if try_khun(v):
            size += 1
            if size == cap:
                break
    return size


def max_clique(adj, verts):
    # Maximum clique of `adj` restricted to `verts`: degeneracy-ordered
    # initial expansion over a bitset MCS search, no relabelling.
    BL = int.bit_length
    vs = [v for b, v in BITS if verts & b]
    k = len(vs)
    if k == 0:
        return 0
    # Degeneracy ordering with degree buckets.
    deg = [0] * 40
    buckets = [0] * 40
    for v in vs:
        d = (adj[v] & verts).bit_count()
        deg[v] = d
        buckets[d] |= 1 << v
    alive = verts
    order = []
    cur = 0
    for _ in range(k):
        while not buckets[cur]:
            cur += 1
        b = buckets[cur] & -buckets[cur]
        bv = BL(b) - 1
        buckets[cur] &= ~b
        order.append(bv)
        alive &= ~b
        nb = adj[bv] & alive
        while nb:
            ub = nb & -nb
            u = BL(ub) - 1
            nb ^= ub
            d = deg[u]
            buckets[d] &= ~ub
            deg[u] = d - 1
            buckets[d - 1] |= ub
            if d - 1 < cur:
                cur = d - 1
    # Lower bound: greedy cliques from the core vertices backwards.
    best = 0
    for v in reversed(order):
        if (adj[v] & verts).bit_count() + 1 <= best:
            continue
        cand = adj[v] & verts
        c = 1
        while cand:
            b = cand & -cand
            c += 1
            cand &= adj[BL(b) - 1]
        if c > best:
            best = c
            if best == k:
                return best

    def expand(P, depth, adj=adj, BL=BL):
        nonlocal best
        if depth + P.bit_count() <= best:
            return
        # Greedy colouring of P into bitset classes.
        classes = []
        p = P
        while p:
            cls = 0
            avail = p
            while avail:
                b = avail & -avail
                cls |= b
                p &= ~b
                avail &= ~adj[BL(b) - 1]
                avail &= ~b
            classes.append(cls)
        for ci in range(len(classes) - 1, -1, -1):
            if depth + ci + 1 <= best:
                return
            cls = classes[ci]
            while cls:
                b = cls & -cls
                cls ^= b
                newP = P & adj[BL(b) - 1]
                if newP:
                    expand(newP, depth + 1)
                elif depth + 1 > best:
                    best = depth + 1
                P &= ~b
                if depth + ci + 1 <= best:
                    return

    # Root colouring bound: if it meets the lower bound, done.
    classes = 0
    p = verts
    while p:
        classes += 1
        avail = p
        while avail:
            b = avail & -avail
            p &= ~b
            avail &= ~adj[BL(b) - 1]
            avail &= ~b
    if classes <= best:
        return best
    # Initial expansion from the core backwards: cliques through
    # order[i] use vertices removed after it.
    later = 0
    for i in range(k - 1, -1, -1):
        if k - i <= best:
            later |= 1 << order[i]
            continue
        v = order[i]
        P = adj[v] & later
        if P and P.bit_count() + 1 > best:
            expand(P, 1)
        elif best < 1:
            best = 1
        later |= 1 << v
    return best


def solve_graph(n, adj):
    if n == 0:
        return 0
    # Solve each connected component apart: bipartite components by
    # Koenig's theorem, the rest as k - (maximum clique of the complement).
    full = (1 << n) - 1
    comp_adj = None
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
        bc = bipartite_cover(adj, comp, n)
        if bc is not None:
            total += bc
        else:
            if comp_adj is None:
                comp_adj = [full & ~adj[v] & ~(1 << v) for v in range(n)]
            total += comp.bit_count() - max_clique(comp_adj, comp)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    t = nums[0]
    p = 1
    out = []
    for _ in range(t):
        n = nums[p]
        m = nums[p + 1]
        p += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[p]
            v = nums[p + 1]
            p += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    out_name = name[:-2] + "out" if name.endswith("in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
