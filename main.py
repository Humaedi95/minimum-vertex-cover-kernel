"""Minimum vertex cover, exact, for batches of graphs with up to 40 vertices.

Answer for a graph = N - (size of a maximum independent set).
Per connected component:
  * bipartite component -> Koenig: cover = maximum matching (Kuhn).
  * otherwise reduce vertices of degree <= 1 (some maximum independent
    set contains each such vertex), re-check bipartiteness, then find a
    maximum independent set as a maximum clique of the complement graph
    with a Tomita-style branch and bound (greedy colouring bound over
    Python-int bitmasks).
"""
import os
import sys


def max_matching(adj, left, allowed):
    """Kuhn's algorithm; adj[v] is a bitmask, left = iterable of left side,
    allowed = bitmask of vertices that may be matched to."""
    match_r = {}

    def try_k(u, seen):
        m = adj[u] & allowed
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if v in seen:
                continue
            seen.add(v)
            if v not in match_r or try_k(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    size = 0
    for u in left:
        if try_k(u, set()):
            size += 1
    return size


def greedy_independent(adj, verts):
    """Iteratively take a minimum-degree vertex of the remaining graph."""
    remaining = 0
    for v in verts:
        remaining |= 1 << v
    taken = 0
    while remaining:
        # pick vertex of minimum degree inside `remaining`
        best_v = -1
        best_d = 100
        m = remaining
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & remaining).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d == 0:
                    break
        taken += 1
        remaining &= ~((1 << best_v) | adj[best_v])
    return taken


def alpha_branch(adj, verts):
    """Maximum independent set by branch and bound directly on G.

    Vertices of degree <= 1 are taken outright (some maximum independent
    set contains each).  A degree-2 vertex whose neighbours are adjacent
    can likewise be taken; if its neighbours are not adjacent it is
    folded: the three vertices are replaced by one vertex joined to the
    neighbours of both, and the answer grows by one.  A greedy clique
    cover of what remains bounds the independent set still available,
    disconnected remainders are solved piece by piece, and branching
    picks a vertex of maximum degree: take it (deleting its closed
    neighbourhood) or drop it.  This is the fast path for sparse and
    medium graphs, where the complement is dense and clique colouring
    bounds are weak.
    """
    adj = adj[:]  # folding appends vertices; keep the caller's list clean
    rem0 = 0
    for v in verts:
        rem0 |= 1 << v
    best = greedy_independent(adj, verts)

    def clique_cover(rem, limit):
        cnt = 0
        r = rem
        while r:
            cnt += 1
            if cnt > limit:
                return cnt
            lsb = r & -r
            v = lsb.bit_length() - 1
            r ^= lsb
            cand = r & adj[v]
            while cand:
                lsb = cand & -cand
                u = lsb.bit_length() - 1
                r ^= lsb
                cand &= adj[u]
        return cnt

    def expand(rem, cur):
        nonlocal best
        # Reductions, tracking a maximum-degree vertex for branching.
        while True:
            pick = -1
            pick_deg = 1
            deg2 = -1
            deg2_nbrs = 0
            m = rem
            reduced = False
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                if not (rem >> v) & 1:
                    continue
                nbrs = adj[v] & rem
                d = nbrs.bit_count()
                if d <= 1:
                    cur += 1
                    rem &= ~((1 << v) | nbrs)
                    reduced = True
                else:
                    if d == 2 and deg2 < 0:
                        deg2 = v
                        deg2_nbrs = nbrs
                    if d > pick_deg:
                        pick_deg = d
                        pick = v
            if not rem:
                if cur > best:
                    best = cur
                return
            if reduced:
                continue
            if deg2 >= 0:
                a = (deg2_nbrs & -deg2_nbrs).bit_length() - 1
                b = (deg2_nbrs ^ (1 << a)).bit_length() - 1
                gone = (1 << deg2) | (1 << a) | (1 << b)
                if (adj[a] >> b) & 1:
                    # Triangle: some maximum independent set contains deg2.
                    cur += 1
                    rem &= ~gone
                    continue
                # Fold deg2, a, b into one new vertex.
                w = len(adj)
                nmask = (adj[a] | adj[b]) & rem & ~gone
                adj.append(nmask)
                mm = nmask
                while mm:
                    bit = mm & -mm
                    adj[bit.bit_length() - 1] |= 1 << w
                    mm ^= bit
                cur += 1
                rem = (rem & ~gone) | (1 << w)
                continue
            break
        if cur + rem.bit_count() <= best:
            return
        if cur + clique_cover(rem, best - cur) <= best:
            return
        # Solve disconnected remainders piece by piece.
        lsb = rem & -rem
        seen = lsb
        stack = [lsb.bit_length() - 1]
        while stack:
            v = stack.pop()
            mm = adj[v] & rem & ~seen
            while mm:
                bit = mm & -mm
                seen |= bit
                stack.append(bit.bit_length() - 1)
                mm ^= bit
        if seen != rem:
            total = cur
            rest = rem
            while rest:
                lsb = rest & -rest
                seen = lsb
                stack = [lsb.bit_length() - 1]
                while stack:
                    v = stack.pop()
                    mm = adj[v] & rest & ~seen
                    while mm:
                        bit = mm & -mm
                        seen |= bit
                        stack.append(bit.bit_length() - 1)
                        mm ^= bit
                piece = []
                mm = seen
                while mm:
                    bit = mm & -mm
                    piece.append(bit.bit_length() - 1)
                    mm ^= bit
                total += alpha_branch(adj, piece)
                rest &= ~seen
            if total > best:
                best = total
            return
        # Branch: take the maximum-degree vertex, or drop it.
        expand(rem & ~((1 << pick) | adj[pick]), cur + 1)
        expand(rem & ~(1 << pick), cur)

    expand(rem0, 0)
    return best


def alpha_max_clique(adj, verts):
    """Maximum independent set size of G[verts] = max clique of complement."""
    # Remap to 0..k-1 and build complement adjacency bitmasks.
    k = len(verts)
    pos = {v: i for i, v in enumerate(verts)}
    full = (1 << k) - 1
    hadj = [0] * k
    for i, v in enumerate(verts):
        mask = 0
        m = adj[v]
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            m ^= lsb
            j = pos.get(u)
            if j is not None:
                mask |= 1 << j
        hadj[i] = full & ~mask & ~(1 << i)

    best = greedy_independent(adj, verts)

    # Initial candidate order: descending degree in the complement.
    order = sorted(range(k), key=lambda i: -hadj[i].bit_count())

    def colour_sort(p):
        """Greedy colouring of complement graph; return (verts, colours)
        sorted by colour ascending. Colour classes are independent sets
        in the complement, i.e. cliques of G, so the colour number of a
        vertex bounds any clique inside the prefix ending at it."""
        classes = []  # bitmask per colour class
        coloured = []
        for v in p:
            av = hadj[v]
            for ci, cmask in enumerate(classes):
                if not av & cmask:
                    classes[ci] = cmask | (1 << v)
                    coloured.append((ci + 1, v))
                    break
            else:
                classes.append(1 << v)
                coloured.append((len(classes), v))
        coloured.sort()
        return [v for _, v in coloured], [c for c, _ in coloured]

    sys.setrecursionlimit(10000)

    def expand(p, colours, depth):
        nonlocal best
        for i in range(len(p) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = p[i]
            av = hadj[v]
            new_p = [u for u in p[:i] if (av >> u) & 1]
            if new_p:
                np_, nc = colour_sort(new_p)
                expand(np_, nc, depth + 1)
            elif depth + 1 > best:
                best = depth + 1

    p, colours = colour_sort(order)
    expand(p, colours, 0)
    return best


def component_cover(adj, verts):
    """Minimum vertex cover size of one connected component (verts list)."""
    # Bipartite check + bipartition.
    colour = {verts[0]: 0}
    stack = [verts[0]]
    bipartite = True
    while stack:
        v = stack.pop()
        m = adj[v]
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            m ^= lsb
            cu = colour.get(u)
            if cu is None:
                colour[u] = colour[v] ^ 1
                stack.append(u)
            elif cu == colour[v]:
                bipartite = False
    if bipartite:
        left = [v for v in verts if colour[v] == 0]
        allowed = 0
        for v in verts:
            allowed |= 1 << v
        return max_matching(adj, left, allowed)

    # Reduce degree <= 1 vertices: some maximum independent set contains
    # each of them; taking one removes it and its (at most one) neighbour.
    remaining = 0
    for v in verts:
        remaining |= 1 << v
    taken = 0
    changed = True
    while changed:
        changed = False
        m = remaining
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if not (remaining >> v) & 1:
                continue
            nbrs = adj[v] & remaining
            if nbrs.bit_count() <= 1:
                taken += 1
                remaining &= ~((1 << v) | nbrs)
                changed = True
    if not remaining:
        return len(verts) - taken
    rest = []
    m = remaining
    while m:
        lsb = m & -m
        rest.append(lsb.bit_length() - 1)
        m ^= lsb
    # The remainder may have split / become bipartite; solve per piece.
    alpha = taken
    unseen = remaining
    while unseen:
        lsb = unseen & -unseen
        seed = lsb.bit_length() - 1
        # BFS one piece
        piece = 0
        stack = [seed]
        unseen &= ~lsb
        piece |= lsb
        col = {seed: 0}
        bip = True
        while stack:
            v = stack.pop()
            mm = adj[v] & remaining
            while mm:
                b = mm & -mm
                u = b.bit_length() - 1
                mm ^= b
                cu = col.get(u)
                if cu is None:
                    col[u] = col[v] ^ 1
                    stack.append(u)
                    piece |= b
                    unseen &= ~b
                elif cu == col[v]:
                    bip = False
        pverts = []
        mm = piece
        while mm:
            b = mm & -mm
            pverts.append(b.bit_length() - 1)
            mm ^= b
        if bip:
            left = [v for v in pverts if col[v] == 0]
            alpha += len(pverts) - max_matching(adj, left, piece)
        else:
            # Dense piece: maximum clique of the (sparse) complement.
            # Sparse/medium piece: branch directly on G.
            degsum = 0
            for v in pverts:
                degsum += (adj[v] & piece).bit_count()
            if degsum >= 8 * len(pverts):
                alpha += alpha_max_clique(adj, pverts)
            else:
                alpha += alpha_branch(adj, pverts)
    return len(verts) - alpha


def solve_graph(n, adj):
    seen = 0
    total = 0
    for s in range(n):
        if (seen >> s) & 1 or adj[s] == 0:
            seen |= 1 << s
            continue
        # BFS the component of s
        comp = 0
        stack = [s]
        seen |= 1 << s
        comp |= 1 << s
        while stack:
            v = stack.pop()
            m = adj[v] & ~seen
            while m:
                lsb = m & -m
                u = lsb.bit_length() - 1
                m ^= lsb
                seen |= lsb
                comp |= lsb
                stack.append(u)
        verts = []
        m = comp
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        total += component_cover(adj, verts)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR")
    name = None
    if in_dir is None and not os.path.isdir("/input"):
        # Local convenience only: no input directory anywhere.
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))
        return
    if in_dir is None:
        in_dir = "/input"
    entries = sorted(os.listdir(in_dir)) if os.path.isdir(in_dir) else []
    files = [e for e in entries if os.path.isfile(os.path.join(in_dir, e))]
    if not files:
        if "MAKEFUN_INPUT_DIR" not in os.environ:
            sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))
        return
    name = files[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    result = solve(data)
    if out_dir is None:
        out_dir = "/output"
    os.makedirs(out_dir, exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else os.path.splitext(name)[0]
    with open(os.path.join(out_dir, stem + ".out"), "wb") as f:
        f.write(result)


if __name__ == "__main__":
    main()
