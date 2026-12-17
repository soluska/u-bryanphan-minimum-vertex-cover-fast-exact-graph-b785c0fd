import os
import sys

sys.setrecursionlimit(10000)

_cache = {}
_graph_cache = {}
_BIT = [1 << i for i in range(64)]


def _bipartite_cover(adj, m):
    """Return exact cover size via Koenig if bipartite, else -1."""
    color = [-1] * m
    for s in range(m):
        if color[s] != -1:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            cv = color[v] ^ 1
            nb = adj[v]
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                nb ^= b
                if color[u] == -1:
                    color[u] = cv
                    stack.append(u)
                elif color[u] != cv:
                    return -1
    # Maximum matching (Kuhn) from color-0 side.
    match_r = [-1] * m

    def augment(v, seen):
        nb = adj[v]
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            if seen[u]:
                continue
            seen[u] = True
            if match_r[u] == -1 or augment(match_r[u], seen):
                match_r[u] = v
                return True
        return False

    matching = 0
    for v in range(m):
        if color[v] == 0:
            if augment(v, [False] * m):
                matching += 1
    return matching


def _matching_lb(adj, mask):
    """Size of a greedy maximal matching inside mask (lower bound)."""
    used = 0
    cnt = 0
    mm = mask
    while mm:
        b = mm & -mm
        v = b.bit_length() - 1
        mm ^= b
        if used & b:
            continue
        nb = adj[v] & mask & ~used & ~b
        if nb:
            u_b = nb & -nb
            used |= b | u_b
            cnt += 1
    return cnt


def _greedy_cover_ub(adj, mask):
    """Upper bound: max-degree greedy cover, and complement of greedy MIS."""
    # Max-degree greedy.
    mm = mask
    cnt = 0
    while mm:
        best_v = -1
        best_d = 0
        t = mm
        while t:
            b = t & -t
            v = b.bit_length() - 1
            t ^= b
            d = (adj[v] & mm).bit_count()
            if d > best_d:
                best_d = d
                best_v = v
        if best_d == 0:
            break
        cnt += 1
        mm &= ~(1 << best_v)
    ub = cnt
    # Greedy maximal independent set (min degree first) -> complement cover.
    mm = mask
    mis = 0
    while mm:
        best_v = -1
        best_d = 100
        t = mm
        while t:
            b = t & -t
            v = b.bit_length() - 1
            t ^= b
            d = (adj[v] & mm).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
        mis += 1
        mm &= ~((1 << best_v) | adj[best_v])
    alt = mask.bit_count() - mis
    if alt < ub:
        ub = alt
    return ub


def _mvc_branch(adj, m):
    """Exact minimum vertex cover by branch-and-bound on bitmasks."""
    memo = {}

    def solve(mask):
        forced = 0
        # Reductions: isolated vertices drop out; a leaf forces its
        # neighbour into the cover; a degree-2 vertex in a triangle
        # forces both of its neighbours.
        while True:
            if not mask:
                return forced
            hit = memo.get(mask)
            if hit is not None:
                return forced + hit
            # Scan degrees once.
            leaf_nb = -1
            tri_pair = -1
            isolated = 0
            max_v = -1
            max_d = 0
            t = mask
            while t:
                b = t & -t
                v = b.bit_length() - 1
                t ^= b
                nb = adj[v] & mask
                d = nb.bit_count()
                if d == 0:
                    isolated |= b
                elif d == 1:
                    if leaf_nb < 0:
                        leaf_nb = nb.bit_length() - 1
                elif d == 2 and tri_pair < 0:
                    b1 = nb & -nb
                    rest = nb ^ b1
                    if adj[b1.bit_length() - 1] & rest:
                        tri_pair = nb
                if d > max_d:
                    max_d = d
                    max_v = v
            if isolated:
                mask &= ~isolated
                continue
            if leaf_nb >= 0:
                forced += 1
                mask &= ~(1 << leaf_nb)
                continue
            if tri_pair >= 0:
                forced += 2
                mask &= ~tri_pair
                continue
            break
        if max_d <= 2:
            # Disjoint paths/cycles (non-bipartite case reaches here only
            # for odd cycles, but handle all): each component with c
            # vertices and e edges needs c//2 if cycle, else c//2 too
            # for a path.  Isolated vertices were removed above, so
            # every component has >= 2 vertices; path P_c needs c//2,
            # cycle C_c needs (c+1)//2.
            total = forced
            rest = mask
            while rest:
                # Extract one component.
                seed = rest & -rest
                comp = seed
                frontier = seed
                while frontier:
                    expand = 0
                    f = frontier
                    while f:
                        b = f & -f
                        f ^= b
                        expand |= adj[b.bit_length() - 1]
                    frontier = expand & rest & ~comp
                    comp |= frontier
                rest &= ~comp
                c = comp.bit_count()
                # Cycle iff every vertex has degree 2 within comp.
                is_cycle = True
                t = comp
                while t:
                    b = t & -t
                    v = b.bit_length() - 1
                    t ^= b
                    if (adj[v] & comp).bit_count() != 2:
                        is_cycle = False
                        break
                total += (c + 1) // 2 if is_cycle else c // 2
            return total
        lb = _matching_lb(adj, mask)
        # Branch on a maximum-degree vertex v:
        #   take v            -> 1 + solve(mask - v)
        #   leave v           -> deg(v) + solve(mask - v - N(v))
        v = max_v
        v_bit = 1 << v
        nb = adj[v] & mask
        mask1 = mask & ~v_bit
        mask2 = mask & ~v_bit & ~nb
        # Lower bounds for both branches; explore the promising one first
        # and skip the other if its bound cannot beat the incumbent.
        lb1 = 1 + _matching_lb(adj, mask1)
        lb2 = max_d + _matching_lb(adj, mask2)
        if lb1 <= lb2:
            best = 1 + solve(mask1)
            if lb2 < best:
                alt = max_d + solve(mask2)
                if alt < best:
                    best = alt
        else:
            best = max_d + solve(mask2)
            if lb1 < best:
                alt = 1 + solve(mask1)
                if alt < best:
                    best = alt
        if best < lb:
            best = lb
        memo[mask] = best
        return forced + best

    return solve((1 << m) - 1)


def _mis_tomita(adj, m):
    """Maximum independent set = maximum clique of the complement.

    Tomita-style branch and bound with greedy colouring bounds on
    bitmasks.  Vertices are relabelled by ascending original degree so
    that low indices are high-degree in the complement.
    """
    order = sorted(range(m), key=lambda v: adj[v].bit_count())
    pos = [0] * m
    for i, v in enumerate(order):
        pos[v] = i
    full = (1 << m) - 1
    comp = [0] * m
    for i, v in enumerate(order):
        nb = adj[v]
        if nb.bit_count() * 2 <= m:
            # Sparse: map the neighbour set, then complement it.
            mapped = 0
            t = nb
            while t:
                b = t & -t
                u = b.bit_length() - 1
                t ^= b
                mapped |= _BIT[pos[u]]
            comp[i] = full & ~mapped & ~_BIT[i]
        else:
            # Dense: map the (few) non-neighbours directly.
            mapped = 0
            t = full & ~nb & ~_BIT[v]
            while t:
                b = t & -t
                u = b.bit_length() - 1
                t ^= b
                mapped |= _BIT[pos[u]]
            comp[i] = mapped

    # Greedy independent sets (degree order both ways) for an
    # initial incumbent.
    best = 0
    for cand in (order, order[::-1]):
        cnt = 0
        taken = 0
        for v in cand:
            if not (adj[v] & taken):
                taken |= _BIT[v]
                cnt += 1
        if cnt > best:
            best = cnt

    # Colour-sort: returns (vertices, colours) with colours
    # non-decreasing; colour of a vertex bounds any clique using it
    # together with earlier vertices.
    def expand(cand, depth):
        nonlocal best
        verts = []
        colors = []
        uncolored = cand
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                verts.append(v)
                colors.append(color)
                uncolored &= ~b
                avail &= ~b & ~comp[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts[i]
            new_cand = cand & comp[v]
            if new_cand:
                expand(new_cand, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~(1 << v)

    expand(full, 0)
    return best


def _reduce(adj, m):
    """Kernelise: drop isolated vertices, take neighbours of leaves,
    and take both neighbours of a degree-2 vertex in a triangle.
    Returns (forced_count, core_adj, core_m) with
    optimum = forced_count + optimum(core)."""
    mask = (1 << m) - 1
    forced = 0
    while mask:
        isolated = 0
        leaf_neighbours = 0
        tri_pair = 0
        degrees = [0] * m
        t = mask
        while t:
            b = t & -t
            v = b.bit_length() - 1
            t ^= b
            nb = adj[v] & mask
            d = nb.bit_count()
            degrees[v] = d
            if d == 0:
                isolated |= b
            elif d == 1:
                leaf_neighbours |= nb
            elif d == 2 and not tri_pair:
                b1 = nb & -nb
                if adj[b1.bit_length() - 1] & (nb ^ b1):
                    tri_pair = nb
        if isolated:
            mask &= ~isolated
            continue
        if leaf_neighbours:
            # Neighbours of leaves can all be taken at once, except
            # that a K2 component (both endpoints leaves) needs only
            # one of them; such endpoints appear in leaf_neighbours
            # with degree 1, so drop the higher endpoint of each K2.
            take = leaf_neighbours
            t = leaf_neighbours
            while t:
                b = t & -t
                v = b.bit_length() - 1
                t ^= b
                if degrees[v] == 1:
                    u = (adj[v] & mask).bit_length() - 1
                    if u < v:
                        take &= ~b
            forced += take.bit_count()
            mask &= ~take
            continue
        if tri_pair:
            forced += 2
            mask &= ~tri_pair
            continue
        break
    if mask == (1 << m) - 1:
        return 0, adj, m
    verts = []
    t = mask
    while t:
        b = t & -t
        verts.append(b.bit_length() - 1)
        t ^= b
    pos = {v: i for i, v in enumerate(verts)}
    core = [0] * len(verts)
    for i, v in enumerate(verts):
        nb = adj[v] & mask
        mapped = 0
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            mapped |= 1 << pos[u]
        core[i] = mapped
    return forced, core, len(verts)


def _solve_core(adj, m):
    """Exact cover of a connected, kernelised component (min degree >= 2)."""
    edges2 = 0
    max_d = 0
    for v in range(m):
        d = adj[v].bit_count()
        edges2 += d
        if d > max_d:
            max_d = d
    if edges2 == 0:
        return 0
    if edges2 == m * (m - 1):
        return m - 1
    bip = _bipartite_cover(adj, m)
    if bip >= 0:
        return bip
    if max_d <= 2:
        return _mvc_branch(adj, m)
    # Tomita maximum-clique search on the complement (i.e. maximum
    # independent set) beats cover branching once the average degree
    # reaches about 3; below that the kernelised core is tiny or the
    # cover branch with its reductions finishes first.
    if edges2 >= 2.8 * m:
        return m - _mis_tomita(adj, m)
    lb = _matching_lb(adj, (1 << m) - 1)
    ub = _greedy_cover_ub(adj, (1 << m) - 1)
    if lb == ub:
        return lb
    return _mvc_branch(adj, m)


def _solve_component(adj, m):
    if m <= 1:
        return 0
    key = tuple(adj)
    hit = _cache.get(key)
    if hit is not None:
        return hit
    forced, core, core_m = _reduce(adj, m)
    ans = forced
    if core_m:
        # The core may have disconnected during reduction.
        remaining = (1 << core_m) - 1
        while remaining:
            seed = remaining & -remaining
            comp = seed
            frontier = seed
            while frontier:
                expand = 0
                f = frontier
                while f:
                    b = f & -f
                    f ^= b
                    expand |= core[b.bit_length() - 1]
                frontier = expand & remaining & ~comp
                comp |= frontier
            remaining &= ~comp
            verts = []
            t = comp
            while t:
                b = t & -t
                verts.append(b.bit_length() - 1)
                t ^= b
            if len(verts) == core_m:
                ans += _solve_core(core, core_m)
            elif len(verts) > 1:
                pos = {v: i for i, v in enumerate(verts)}
                local = [0] * len(verts)
                for i, v in enumerate(verts):
                    nb = core[v] & comp
                    mapped = 0
                    while nb:
                        b = nb & -nb
                        u = b.bit_length() - 1
                        nb ^= b
                        mapped |= 1 << pos[u]
                    local[i] = mapped
                ans += _solve_core(local, len(verts))
    _cache[key] = ans
    return ans


def solve_graph(n, adj):
    if n <= 1:
        return 0
    key = tuple(adj)
    hit = _graph_cache.get(key)
    if hit is not None:
        return hit
    total = 0
    remaining = (1 << n) - 1
    while remaining:
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        while frontier:
            expand = 0
            f = frontier
            while f:
                b = f & -f
                f ^= b
                expand |= adj[b.bit_length() - 1]
            frontier = expand & remaining & ~comp
            comp |= frontier
        remaining &= ~comp
        if comp == (1 << n) - 1:
            # Connected: no relabelling needed.
            total += _solve_component(adj, n)
            break
        verts = []
        t = comp
        while t:
            b = t & -t
            verts.append(b.bit_length() - 1)
            t ^= b
        m = len(verts)
        if m == 1:
            continue
        pos = {v: i for i, v in enumerate(verts)}
        local = [0] * m
        for i, v in enumerate(verts):
            nb = adj[v] & comp
            mapped = 0
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                nb ^= b
                mapped |= 1 << pos[u]
            local[i] = mapped
        total += _solve_component(local, m)
    _graph_cache[key] = total
    return total


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    idx = 0
    t = nums[idx]
    idx += 1
    out = []
    for _ in range(t):
        if idx >= len(nums):
            break
        n = nums[idx]
        e = nums[idx + 1]
        idx += 2
        adj = [0] * n
        bit = _BIT
        end = idx + 2 * e
        for i in range(idx, end, 2):
            u = nums[i]
            v = nums[i + 1]
            if u != v:
                adj[u] |= bit[v]
                adj[v] |= bit[u]
        idx = end
        out.append(str(solve_graph(n, adj)))
    return ("\n".join(out) + "\n").encode() if out else b""


def main():
    in_dir = os.environ.get("INPUT_DIR", "/input")
    out_dir = os.environ.get("OUTPUT_DIR", "/output")
    try:
        names = os.listdir(in_dir)
    except OSError:
        return
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(names):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = run(data)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "wb") as fh:
            fh.write(result)


if __name__ == "__main__":
    main()
