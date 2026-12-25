"""Exact laboratory: subcubic spanning trees with prescribed odd-degree set.

Model (from the abstract of Wang--Wu, arXiv:2612.41223, abstract only):
G has n vertices and minimum degree at least (n+1)/2; for every nonempty
even-cardinality S, G has a spanning tree T where vertices of S have
degree 1 or 3 and every other vertex has degree exactly 2.

Everything here is exact integer arithmetic (stdlib only).  Valid trees
are enumerated through Pruefer sequences; censuses over dense graphs go
through the sparse complement; counts for larger structured families use
inclusion-exclusion over complement edges with a Moon/Cayley-type formula
for trees containing a given forest with prescribed degree sets.
"""
import heapq
import itertools
import math
import random
from collections import Counter, defaultdict
from fractions import Fraction


# ---------------------------------------------------------------- basics
def pairs(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def threshold(n):
    """ceil((n+1)/2): smallest integer delta with delta >= (n+1)/2."""
    return (n + 2) // 2


def branch_leaf_counts(s):
    """(number of degree-3 vertices, number of leaves) forced by |S|=s.

    Sum of degrees: 3t + (s-t) + 2(n-s) = 2n-2  =>  t = (s-2)/2.
    """
    if s % 2 or s < 2:
        raise ValueError("s must be even and >= 2")
    return (s - 2) // 2, (s + 2) // 2


def prufer_edges(n, seq):
    deg = [1] * n
    for x in seq:
        deg[x] += 1
    d = deg[:]
    leaves = [i for i in range(n) if d[i] == 1]
    heapq.heapify(leaves)
    out = []
    for x in seq:
        leaf = heapq.heappop(leaves)
        out.append((min(leaf, x), max(leaf, x)))
        d[leaf] -= 1
        d[x] -= 1
        if d[x] == 1:
            heapq.heappush(leaves, x)
    a, b = heapq.heappop(leaves), heapq.heappop(leaves)
    out.append((min(a, b), max(a, b)))
    return out, deg


def valid_trees_by_S(n):
    """dict: frozenset S -> list of edge-bitmasks (over pairs(n)).

    A tree is valid iff every degree is 1, 2 or 3; then S is exactly its
    odd-degree set (degrees 1 and 3), automatically even and nonempty.
    Pruefer counts are degree-1, so counts must lie in {0,1,2}.
    """
    ps = pairs(n)
    pidx = {p: k for k, p in enumerate(ps)}
    by_s = defaultdict(list)
    if n == 2:
        by_s[frozenset({0, 1})].append(1)
        return by_s
    for seq in itertools.product(range(n), repeat=n - 2):
        cnt = [0] * n
        for x in seq:
            cnt[x] += 1
            if cnt[x] > 2:
                break
        else:
            deg = [c + 1 for c in cnt]
            s_set = frozenset(v for v in range(n) if deg[v] % 2 == 1)
            edges, _ = prufer_edges(n, seq)
            mask = 0
            for e in edges:
                mask |= 1 << pidx[e]
            by_s[s_set].append(mask)
    return by_s


def count_complete_per_S(n, s):
    """Valid trees in K_n for one fixed S, |S|=s.

    Choose the t=(s-2)/2 branch vertices inside S; Pruefer multiset has
    branch vertices twice, non-S vertices once, leaves zero times.
    """
    t, _ = branch_leaf_counts(s)
    return math.comb(s, t) * math.factorial(n - 2) // (2 ** t)


def edge_mask(n, edges):
    pidx = {p: k for k, p in enumerate(pairs(n))}
    mask = 0
    for i, j in edges:
        mask |= 1 << pidx[(min(i, j), max(i, j))]
    return mask


def degrees_of(n, edges):
    deg = [0] * n
    for i, j in {(min(i, j), max(i, j)) for i, j in edges}:
        deg[i] += 1
        deg[j] += 1
    return deg


def counts_in_graph(n, edges, by_s=None):
    """dict S -> number of valid trees contained in G (n <= 8 by enum)."""
    if by_s is None:
        by_s = valid_trees_by_S(n)
    gm = edge_mask(n, edges)
    return {s: sum(1 for t in trees if t & ~gm == 0)
            for s, trees in by_s.items()}


# ------------------------------------------------- complement bitset census
def tree_bitsets(n, by_s):
    """Per S: (ALL, [bitmask of trees using pair k]) for complement counts.

    A valid tree lies in G iff it uses no edge of the complement H, so
    count = popcount(ALL & ~union of per-edge bitmasks over H).
    """
    out = {}
    for s_set, trees in by_s.items():
        per = [0] * len(pairs(n))
        for ti, t in enumerate(trees):
            m = t
            while m:
                lsb = m & -m
                per[lsb.bit_length() - 1] |= 1 << ti
                m ^= lsb
        out[s_set] = ((1 << len(trees)) - 1, per)
    return out


def counts_for_complement(n, bitsets, comp_edges):
    pidx = {p: k for k, p in enumerate(pairs(n))}
    hidx = [pidx[(min(i, j), max(i, j))] for i, j in comp_edges]
    res = {}
    for s_set, (all_mask, per) in bitsets.items():
        union = 0
        for k in hidx:
            union |= per[k]
        res[s_set] = (all_mask & ~union).bit_count()
    return res


def census_small(n):
    """Full labelled census for n <= 6, grouped by delta = min degree.

    Returns dict delta -> Counter with graph counts, graphs having a bad
    S (zero valid trees), bad (G,S) pairs, and min count over S.
    """
    ps = pairs(n)
    by_s = valid_trees_by_S(n)
    stats = {}
    for mask in range(1 << len(ps)):
        deg = [0] * n
        for k, (i, j) in enumerate(ps):
            if mask >> k & 1:
                deg[i] += 1
                deg[j] += 1
        delta = min(deg)
        if delta < threshold(n) - 1:
            continue
        counts = {s: sum(1 for t in trees if t & ~mask == 0)
                  for s, trees in by_s.items()}
        st = stats.setdefault(delta, Counter())
        st["graphs"] += 1
        bad = sum(1 for c in counts.values() if c == 0)
        if bad:
            st["graphs_with_bad"] += 1
            st["bad_pairs"] += bad
        cur = st.get("min_count", None)
        st["min_count"] = min(counts.values()) if cur is None else min(cur, min(counts.values()))
    return stats


# ------------------------------------------- complement component-type census
def component_types(n, extra_star=False):
    """Multisets of complement components: paths P_k, cycles C_k, and
    optionally K_{1,3} stars ('S',4).

    delta(G) >= threshold(n) for n=7,8 iff complement max degree <= 2,
    i.e. components are paths/cycles.  For n=7 the Ore condition
    deg(u)+deg(v) >= 8 for nonadjacent u,v is complement-adjacent degree
    sum <= 4, whose components are paths/cycles or K_{1,3} (a degree-3
    vertex forces leaf neighbours; degree >= 4 is impossible).
    """
    types = []

    def rec(remaining, comps, start):
        if remaining == 0:
            types.append(tuple(comps))
            return
        opts = [('P', k) for k in range(1, remaining + 1)]
        opts += [('C', k) for k in range(3, remaining + 1)]
        if extra_star and remaining >= 4:
            opts.append(('S', 4))
        for opt in sorted(set(opts)):
            if opt < start or opt[1] > remaining:
                continue
            rec(remaining - opt[1], comps + [opt], opt)

    rec(n, [], ('C', 0))
    return types


def representative(comps):
    """Complement edge list realising a component type on consecutive blocks."""
    edges = []
    v = 0
    for kind, k in comps:
        vs = list(range(v, v + k))
        if kind == 'P':
            edges += [(vs[i], vs[i + 1]) for i in range(k - 1)]
        elif kind == 'C':
            edges += [(min(vs[i], vs[(i + 1) % k]), max(vs[i], vs[(i + 1) % k]))
                      for i in range(k)]
        elif kind == 'S':
            edges += [(vs[0], x) for x in vs[1:]]
        v += k
    return edges


def labelled_count(n, comps):
    total = Fraction(math.factorial(n))
    for kind, k in comps:
        if kind == 'P':
            struct = 1 if k == 1 else math.factorial(k) // 2
        elif kind == 'C':
            struct = math.factorial(k - 1) // 2
        else:  # K_{1,3}: choose centre
            struct = 4
        total *= Fraction(struct, math.factorial(k))
    for c in Counter(comps).values():
        total /= math.factorial(c)
    assert total.denominator == 1
    return int(total)


def type_census(n, extra_star=False):
    """Exact census compressed by complement isomorphism type.

    Counts for a labelled graph depend only on the complement type and
    the position of S, and min/bad counts over S are the same for every
    labelled copy, so checking one representative per type and weighting
    by labelled_count is a full census.
    """
    by_s = valid_trees_by_S(n)
    bitsets = tree_bitsets(n, by_s)
    total = bad_labelled = 0
    overall_min = None
    argmin_types = []
    min_by_s = {}
    for comps in component_types(n, extra_star):
        lc = labelled_count(n, comps)
        total += lc
        counts = counts_for_complement(n, bitsets, representative(comps))
        if any(c == 0 for c in counts.values()):
            bad_labelled += lc
        m = min(counts.values())
        if overall_min is None or m < overall_min:
            overall_min, argmin_types = m, [comps]
        elif m == overall_min:
            argmin_types.append(comps)
        for s in range(2, n + 1, 2):
            ms = min(c for s_set, c in counts.items() if len(s_set) == s)
            if s not in min_by_s or ms < min_by_s[s][0]:
                min_by_s[s] = (ms, [comps])
            elif ms == min_by_s[s][0]:
                min_by_s[s][1].append(comps)
    return {
        "labelled": total,
        "bad_labelled": bad_labelled,
        "min_count": overall_min,
        "argmin_types": argmin_types,
        "min_by_s": min_by_s,
    }


# ------------------------------------------------------- sharpness: K_{a,b}
def complete_bipartite(n, a):
    return [(i, j) for i in range(a) for j in range(a, n)]


def kab_count(n, a, s_set):
    """Exact valid-tree count in K_{a,n-a} for a given S.

    Bipartite degree-sequence enumeration (Pitman): trees on bipartition
    (A,B) with degree sequences d,e number
    (a-1)!/prod(d_i-1)! * (b-1)!/prod(e_j-1)!.
    Here d_i-1 is 0 or 2 on S cap A and 1 off S, so the count collapses
    to C(s_A,t_A) C(s_B,t_B) (a-1)! (b-1)! / 2^t, where t_A is forced by
    sum_A d = n-1:  2 t_A = n-1-2a+s_A.  Non-integer/out-of-range t_A
    (the parity obstruction) gives 0.
    """
    s_a = sum(1 for v in s_set if v < a)
    s_b = len(s_set) - s_a
    b = n - a
    t, _ = branch_leaf_counts(len(s_set))
    num = n - 1 - 2 * a + s_a
    if num % 2 or num < 0:
        return 0
    t_a = num // 2
    t_b = t - t_a
    if t_a > s_a or t_b < 0 or t_b > s_b:
        return 0
    return (math.comb(s_a, t_a) * math.comb(s_b, t_b)
            * math.factorial(a - 1) * math.factorial(b - 1) // (2 ** t))


def kab_bad_by_s(n, a):
    """For each even s: (bad S count, total S count, max count) in K_{a,n-a}."""
    out = {}
    for s in range(2, n + 1, 2):
        counts = [kab_count(n, a, set(S))
                  for S in itertools.combinations(range(n), s)]
        out[s] = (sum(1 for c in counts if c == 0), len(counts), max(counts))
    return out


def split_graph(n, c):
    """Clique on c vertices joined completely to an independent set."""
    edges = list(itertools.combinations(range(c), 2))
    edges += [(i, j) for i in range(c) for j in range(c, n)]
    return edges


def two_cliques_share(n, a):
    """Cliques on {0..a-1} and {0} u {a..n-1} sharing vertex 0."""
    edges = set(itertools.combinations(range(a), 2))
    edges |= set(itertools.combinations([0] + list(range(a, n)), 2))
    return sorted(edges)


def family_summary(n, edges):
    counts = counts_in_graph(n, edges)
    out = {}
    for s in range(2, n + 1, 2):
        vals = [c for s_set, c in counts.items() if len(s_set) == s]
        out[s] = (sum(1 for c in vals if c == 0), len(vals), min(vals), max(vals))
    return out


# --------------------------- Moon-type formula + inclusion-exclusion counting
def count_containing_forest(n, forest, allowed):
    """Trees of K_n containing `forest`, degree of v in allowed[v].

    Contract forest components (k of them).  With e_v = d_v - f_v the
    number of inter-component edges at v and D_i = sum of e over a
    component, contracted-tree enumeration times endpoint assignment
    gives (k-2)! prod(D_i) / prod(e_v!), summed over degree assignments
    with sum e_v = 2k-2 (coefficient extraction over components).
    """
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    f = [0] * n
    for i, j in forest:
        f[i] += 1
        f[j] += 1
        ri, rj = find(i), find(j)
        if ri == rj:
            return 0  # cyclic: no tree contains it
        parent[ri] = rj
    comps = defaultdict(list)
    for v in range(n):
        comps[find(v)].append(v)
    comps = list(comps.values())
    k = len(comps)
    if k == 1:
        return 1 if all(f[v] in allowed[v] for v in range(n)) else 0
    poly = [Fraction(1)]
    for comp in comps:
        pc = defaultdict(Fraction)
        for ds in itertools.product(*[sorted(allowed[v]) for v in comp]):
            es = [ds[t] - f[comp[t]] for t in range(len(comp))]
            if any(e < 0 for e in es):
                continue
            big_d = sum(es)
            term = Fraction(big_d)
            for e in es:
                term /= math.factorial(e)
            pc[big_d] += term
        new = [Fraction(0)] * (len(poly) + max(pc.keys(), default=0))
        for a, ca in enumerate(poly):
            if ca:
                for big_d, cd in pc.items():
                    new[a + big_d] += ca * cd
        poly = new
    total = Fraction(math.factorial(k - 2)) * (
        poly[2 * k - 2] if 2 * k - 2 < len(poly) else Fraction(0))
    assert total.denominator == 1
    return int(total)


def count_avoiding_complement(n, comp_edges, s_set):
    """Valid trees for S in G = K_n minus comp_edges, by inclusion-exclusion."""
    allowed = [{1, 3} if v in s_set else {2} for v in range(n)]
    total = 0
    edges = [(min(i, j), max(i, j)) for i, j in comp_edges]
    for r in range(len(edges) + 1):
        for sub in itertools.combinations(edges, r):
            total += (-1) ** r * count_containing_forest(n, list(sub), allowed)
    return total


def complement_cycle_edges(n):
    return [(min(i, (i + 1) % n), max(i, (i + 1) % n)) for i in range(n)]


def complement_disjoint_cycles(sizes):
    edges = []
    v = 0
    for k in sizes:
        vs = list(range(v, v + k))
        edges += [(min(vs[i], vs[(i + 1) % k]), max(vs[i], vs[(i + 1) % k]))
                  for i in range(k)]
        v += k
    return edges


# ------------------------------------------------------------- S empty / odd
def ham_cycle_count(n, comp_edges):
    """Undirected Hamiltonian cycles in K_n minus comp_edges (S empty case:
    every vertex degree 2)."""
    forbidden = {(min(i, j), max(i, j)) for i, j in comp_edges}
    cnt = 0
    for perm in itertools.permutations(range(1, n)):
        seq = (0,) + perm
        if all((min(seq[i], seq[(i + 1) % n]), max(seq[i], seq[(i + 1) % n]))
               not in forbidden for i in range(n)):
            cnt += 1
    return cnt // 2


# ------------------------------------------------------------------ heuristic
def _penalty(deg, s_set):
    total = 0
    for v, d in enumerate(deg):
        if v in s_set:
            total += 0 if d in (1, 3) else min(abs(d - 1), abs(d - 3))
        else:
            total += abs(d - 2)
    return total


def heuristic_search(n, edges, s_set, seed=0, restarts=20, steps=4000):
    """Local search by tree edge swaps.  Returns (found, swaps_used).

    Start from a random spanning tree; repeatedly add a non-tree edge and
    remove a random other edge of the created cycle, keeping moves that
    do not increase the degree penalty (with occasional random restarts).
    This is a lab heuristic, not the authors' O(n^4) construction.
    """
    rng = random.Random(seed)
    adj = [set() for _ in range(n)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    s_set = set(s_set)
    swaps = 0
    for _ in range(restarts):
        # random spanning tree by random-order Prim attachment
        order = list(range(n))
        rng.shuffle(order)
        in_tree = {order[0]}
        tree = set()
        for v in order[1:]:
            nbrs = [u for u in adj[v] if u in in_tree]
            if not nbrs:
                break
            u = rng.choice(nbrs)
            tree.add((min(u, v), max(u, v)))
            in_tree.add(v)
        if len(tree) != n - 1:
            continue
        deg = degrees_of(n, tree)
        pen = _penalty(deg, s_set)
        if pen == 0:
            return True, swaps
        edge_list = [(min(i, j), max(i, j)) for i, j in edges]
        for _step in range(steps):
            swaps += 1
            cand = [e for e in edge_list if e not in tree]
            if not cand:
                break
            u, v = rng.choice(cand)
            # path u..v in tree (BFS parent)
            tree_adj = [[] for _ in range(n)]
            for a, b in tree:
                tree_adj[a].append(b)
                tree_adj[b].append(a)
            parent = {u: None}
            stack = [u]
            while stack:
                x = stack.pop()
                if x == v:
                    break
                for y in tree_adj[x]:
                    if y not in parent:
                        parent[y] = x
                        stack.append(y)
            if v not in parent:
                continue
            path = []
            x = v
            while parent[x] is not None:
                path.append((min(x, parent[x]), max(x, parent[x])))
                x = parent[x]
            remove = rng.choice(path)
            new_tree = (tree | {(u, v)}) - {remove}
            new_deg = degrees_of(n, new_tree)
            new_pen = _penalty(new_deg, s_set)
            if new_pen <= pen:
                tree, deg, pen = new_tree, new_deg, new_pen
                if pen == 0:
                    return True, swaps
    return False, swaps


def random_threshold_graph(n, seed):
    """G = K_n minus a random 2-regular-ish complement (random cycle cover
    when possible, else random matching+paths): delta at/near threshold."""
    rng = random.Random(seed)
    perm = list(range(n))
    rng.shuffle(perm)
    comp = [(min(perm[i], perm[(i + 1) % n]), max(perm[i], perm[(i + 1) % n]))
            for i in range(n)]
    comp_set = set(comp)
    edges = [p for p in pairs(n) if p not in comp_set]
    return edges
