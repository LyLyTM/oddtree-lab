"""Benchmark tables for oddtree-lab (exact, stdlib only)."""
import itertools
import math
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from oddtreelab.core import (  # noqa: E402
    branch_leaf_counts, census_small, complement_cycle_edges,
    complement_disjoint_cycles, complete_bipartite, count_avoiding_complement,
    count_complete_per_S, degrees_of, family_summary, ham_cycle_count,
    heuristic_search, kab_bad_by_s, kab_count, pairs, random_threshold_graph,
    split_graph, threshold, two_cliques_share, type_census, valid_trees_by_S,
)


def table1():
    print("== 1. Bookkeeping + K_n counts (formula vs Pruefer enumeration) ==")
    for n in range(3, 10):
        row = []
        for s in range(2, n + 1, 2):
            t, leaves = branch_leaf_counts(s)
            row.append(f"s={s}: branch={t} leaves={leaves} per-S={count_complete_per_S(n, s)}")
        print(f" n={n} thresh={threshold(n)} | " + " | ".join(row))
    for n in range(3, 9):
        by_s = valid_trees_by_S(n)
        ok = all(len(trees) == count_complete_per_S(n, len(s_set))
                 for s_set, trees in by_s.items())
        print(f" n={n}: enumeration matches formula: {ok}, total valid trees "
              f"{sum(len(t) for t in by_s.values())}")


def table2():
    print("== 2. Full labelled census n<=6 by delta (thresh-1 and up) ==")
    for n in range(3, 7):
        stats = census_small(n)
        for delta in sorted(stats):
            st = stats[delta]
            print(f" n={n} thresh={threshold(n)} delta={delta}: graphs={st['graphs']} "
                  f"with_bad_S={st.get('graphs_with_bad', 0)} bad_pairs={st.get('bad_pairs', 0)} "
                  f"min_count={st['min_count']}")


def table3():
    print("== 3. Type census n=7 (delta>=4) and n=8 (delta>=5), complement maxdeg<=2 ==")
    for n in (7, 8):
        res = type_census(n)
        print(f" n={n}: labelled={res['labelled']} bad={res['bad_labelled']} "
              f"min_count={res['min_count']} argmin_types={res['argmin_types']}")
        print(f"   min_by_s={ {s: v[0] for s, v in res['min_by_s'].items()} }")
        for s, (ms, types) in sorted(res['min_by_s'].items()):
            print(f"   s={s} min={ms} types={types}")


def table4():
    print("== 4. Sharpness: K_{floor(n/2),ceil(n/2)}, delta = thresh-1, parity obstruction ==")
    for n in range(4, 13):
        a = n // 2
        edges = complete_bipartite(n, a)
        print(f" n={n} K_{a},{n-a} delta={min(degrees_of(n, edges))} thresh={threshold(n)} "
              f"bad/total/max by s: {kab_bad_by_s(n, a)}")
    # formula vs enumeration
    for n, a in [(6, 3), (7, 3), (8, 4)]:
        from oddtreelab.core import counts_in_graph
        counts = counts_in_graph(n, complete_bipartite(n, a))
        ok = all(c == kab_count(n, a, set(s_set)) for s_set, c in counts.items())
        print(f" K_{a},{n-a} count formula matches enumeration: {ok}")


def table5():
    print("== 5. Other delta=thresh-1 families only fail for small s (contrast) ==")
    for name, n, edges in [
        ("split c=3", 7, split_graph(7, 3)),
        ("split c=4", 8, split_graph(8, 4)),
        ("two cliques share", 7, two_cliques_share(7, 4)),
        ("K3,4 + B edge", 7, complete_bipartite(7, 3) + [(3, 4)]),
        ("K4,4 + matching in A", 8, complete_bipartite(8, 4) + [(0, 1), (2, 3)]),
    ]:
        print(f" {name}: degs={degrees_of(n, edges)} (bad,total,min,max) by s: "
              f"{family_summary(n, edges)}")


def table6():
    print("== 6. Weaker degree-sum conditions, n=7 exact type census ==")
    res = type_census(7, extra_star=True)
    print(" Ore deg(u)+deg(v)>=8 for nonadjacent (complement P/C/K1,3): "
          f"labelled={res['labelled']} bad={res['bad_labelled']} min={res['min_count']}")
    print(" (this includes delta>=4 census and d1+d2>=8, both subsets)")
    print(" K3,4 has min nonadjacent degree sum 6 and bad S; K3,4+B-edge min sum 6, still bad s=2")


def table7():
    print("== 7. Extremal complement-cycle families at threshold (inclusion-exclusion) ==")
    for n in range(7, 11):
        comp = complement_cycle_edges(n)
        # min/max over S: counts are invariant under dihedral symmetry of
        # the complement cycle, so evaluate orbit representatives only
        def canon(S):
            s_set = set(S)
            forms = []
            for refl in (False, True):
                base = {(-x) % n if refl else x for x in s_set}
                for r in range(n):
                    forms.append(tuple(sorted((x + r) % n for x in base)))
            return min(forms)
        best = {}
        for s in range(2, n + 1, 2):
            reps = {canon(S) for S in itertools.combinations(range(n), s)}
            vals = [count_avoiding_complement(n, comp, set(S)) for S in reps]
            best[s] = (min(vals), max(vals), len(reps))
        print(f" comp C{n} (delta={n-3}): min/max/reps by s {best}")
    for sizes in [(3, 4), (3, 5), (4, 4), (3, 6), (4, 5)]:
        n = sum(sizes)
        comp = complement_disjoint_cycles(sizes)
        best = {}
        for s in range(2, n + 1, 2):
            vals = [count_avoiding_complement(n, comp, set(S))
                    for S in itertools.combinations(range(n), s)]
            best[s] = min(vals)
        print(f" comp cycles {sizes} (n={n}): min by s {best}")


def table8():
    print("== 8. S empty (Hamiltonian cycle) and S odd ==")
    from oddtreelab.core import component_types, labelled_count, representative
    res = []
    for comps in component_types(7):
        res.append((ham_cycle_count(7, representative(comps)), comps,
                    labelled_count(7, comps)))
    print(f" n=7 delta>=4: ham cycles min={min(res)} max={max(res)}")
    print(" S odd: impossible in any graph (odd-degree set is always even); "
          "S empty forces all degrees 2 = Hamiltonian cycle")


def table9():
    print("== 9. Heuristic edge-swap search on random threshold graphs ==")
    for n in (12, 20, 30, 40):
        for s in (2, n // 2 if (n // 2) % 2 == 0 else n // 2 + 1, n if n % 2 == 0 else n - 1):
            ok = 0
            trials = 10
            swaps = []
            for seed in range(trials):
                edges = random_threshold_graph(n, seed * 100 + n)
                s_set = set(range(s))
                found, used = heuristic_search(n, edges, s_set, seed=seed,
                                               restarts=8, steps=2000)
                ok += found
                swaps.append(used)
            print(f" n={n} s={s}: found {ok}/{trials}, median swaps "
                  f"{sorted(swaps)[len(swaps)//2]}")


def table10():
    print("== 10. Ablations ==")
    # parity is load-bearing: relaxing degree caps in K_{a,b} cannot help
    print(" K_{3,4}: odd set of any spanning tree meets A in even count "
          "(sum_A deg = n-1 = 6); S with |S cap A| odd impossible at ANY degree cap")
    # allowing two S vertices degree 2 (odd set S delta {u,v}) rescues:
    # one flip is impossible, odd-degree sets are always even
    n, a = 7, 3
    rescued = 0
    total_bad = 0
    for s in range(2, n + 1, 2):
        for S in itertools.combinations(range(n), s):
            if kab_count(n, a, set(S)) == 0:
                total_bad += 1
                if any(kab_count(n, a, set(S) ^ {u, v}) > 0
                       for u, v in itertools.combinations(range(n), 2)
                       if len(set(S) ^ {u, v}) >= 2):
                    rescued += 1
    print(f" K_{{3,4}} bad S: {total_bad}, rescued by flipping two vertex parities: {rescued}")
    # delta threshold is exactly where census flips
    for n in range(4, 9):
        bad = kab_bad_by_s(n, n // 2)
        print(f" n={n}: thresh={threshold(n)}, K_{n//2},{n-n//2} delta={n//2} "
              f"(one below), bad S for every even 0<s<n: "
              f"{all(v[0] > 0 for s, v in bad.items() if s < n)}"
              + (f", s=n bad={bad[n][0]}" if n % 2 == 0 else ""))


if __name__ == "__main__":
    t0 = time.time()
    for fn in [table1, table2, table3, table4, table5, table6, table7,
               table8, table9, table10]:
        fn()
    print(f"total {time.time()-t0:.1f}s")
