import itertools
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from oddtreelab.core import (  # noqa: E402
    branch_leaf_counts, census_small, complement_cycle_edges,
    complement_disjoint_cycles, complete_bipartite, count_avoiding_complement,
    count_complete_per_S, count_containing_forest, counts_in_graph,
    degrees_of, family_summary, ham_cycle_count, heuristic_search,
    kab_bad_by_s, kab_count, random_threshold_graph, split_graph,
    threshold, two_cliques_share, type_census, valid_trees_by_S,
)


class TestBookkeeping(unittest.TestCase):
    def test_branch_leaf(self):
        self.assertEqual(branch_leaf_counts(2), (0, 2))
        self.assertEqual(branch_leaf_counts(4), (1, 3))
        self.assertEqual(branch_leaf_counts(8), (3, 5))
        with self.assertRaises(ValueError):
            branch_leaf_counts(3)

    def test_threshold(self):
        self.assertEqual([threshold(n) for n in range(3, 11)],
                         [2, 3, 3, 4, 4, 5, 5, 6])

    def test_complete_formula_vs_enumeration(self):
        for n in range(3, 9):
            by_s = valid_trees_by_S(n)
            for s_set, trees in by_s.items():
                self.assertEqual(len(trees),
                                 count_complete_per_S(n, len(s_set)))

    def test_total_valid_trees(self):
        totals = {n: sum(len(t) for t in valid_trees_by_S(n).values())
                  for n in range(3, 9)}
        self.assertEqual(totals, {3: 3, 4: 16, 5: 120, 6: 1170,
                                  7: 14070, 8: 201600})


class TestCensus(unittest.TestCase):
    def test_small_census(self):
        stats6 = census_small(6)
        self.assertEqual(stats6[4]["graphs"], 75)
        self.assertEqual(stats6[4].get("graphs_with_bad", 0), 0)
        self.assertEqual(stats6[4]["min_count"], 8)
        self.assertEqual(stats6[3]["graphs_with_bad"], 240)
        stats5 = census_small(5)
        self.assertEqual(stats5[3]["graphs"], 25)
        self.assertEqual(stats5[3]["min_count"], 2)
        self.assertEqual(stats5[2]["graphs_with_bad"], stats5[2]["graphs"])

    def test_type_census_n7(self):
        res = type_census(7)
        self.assertEqual(res["labelled"], 15796)
        self.assertEqual(res["bad_labelled"], 0)
        self.assertEqual(res["min_count"], 8)
        self.assertEqual({s: v[0] for s, v in res["min_by_s"].items()},
                         {2: 8, 4: 18, 6: 27})
        # every argmin complement type contains a C4 component
        for comps in res["argmin_types"]:
            self.assertIn(('C', 4), comps)

    def test_type_census_n8(self):
        res = type_census(8)
        self.assertEqual(res["labelled"], 152219)
        self.assertEqual(res["bad_labelled"], 0)
        self.assertEqual(res["min_count"], 60)
        self.assertEqual({s: v[0] for s, v in res["min_by_s"].items()},
                         {2: 60, 4: 120, 6: 208, 8: 352})

    def test_ore_n7(self):
        res = type_census(7, extra_star=True)
        self.assertEqual(res["labelled"], 16916)
        self.assertEqual(res["bad_labelled"], 0)
        self.assertEqual(res["min_count"], 8)


class TestSharpness(unittest.TestCase):
    def test_kab_formula_vs_enumeration(self):
        for n, a in [(6, 3), (7, 3), (8, 4)]:
            counts = counts_in_graph(n, complete_bipartite(n, a))
            for s_set, c in counts.items():
                self.assertEqual(c, kab_count(n, a, set(s_set)))

    def test_kab_bad_every_s_below_n(self):
        for n in range(4, 13):
            a = n // 2
            self.assertEqual(min(degrees_of(n, complete_bipartite(n, a))),
                             threshold(n) - 1)
            for s, (bad, total, _mx) in kab_bad_by_s(n, a).items():
                if s < n:
                    self.assertGreater(bad, 0, (n, s))

    def test_kab_s_equals_n_exception(self):
        # n = 2 mod 4: S = all vertices is NOT obstructed in K_{n/2,n/2}
        self.assertEqual(kab_bad_by_s(6, 3)[6], (0, 1, 9))
        self.assertEqual(kab_bad_by_s(10, 5)[10][0], 0)
        # n divisible by 4: obstructed
        self.assertEqual(kab_bad_by_s(8, 4)[8], (1, 1, 0))
        self.assertEqual(kab_bad_by_s(12, 6)[12][0], 1)

    def test_other_families_fail_only_small_s(self):
        self.assertEqual(family_summary(7, split_graph(7, 3))[6][0], 0)
        self.assertGreater(family_summary(7, split_graph(7, 3))[2][0], 0)
        self.assertEqual(family_summary(8, split_graph(8, 4))[8][0], 0)
        self.assertEqual(family_summary(7, two_cliques_share(7, 4))[6][0], 0)
        self.assertGreater(family_summary(7, two_cliques_share(7, 4))[4][0], 0)


class TestInclusionExclusion(unittest.TestCase):
    def test_containing_forest_vs_bruteforce(self):
        import random
        rng = random.Random(1)
        n = 6
        by_s = valid_trees_by_S(n)
        from oddtreelab.core import edge_mask
        for _ in range(60):
            perm = list(range(n))
            rng.shuffle(perm)
            forest = []
            for idx, v in enumerate(perm[1:], 1):
                if rng.random() < 0.6:
                    u = rng.choice(perm[:idx])
                    forest.append((min(u, v), max(u, v)))
            forest = sorted(set(forest))
            s = rng.choice([2, 4, 6])
            s_set = set(rng.sample(range(n), s))
            allowed = [{1, 3} if v in s_set else {2} for v in range(n)]
            fmask = edge_mask(n, forest)
            brute = sum(1 for t in by_s[frozenset(s_set)] if t & fmask == fmask)
            self.assertEqual(count_containing_forest(n, forest, allowed), brute)

    def test_avoiding_complement_vs_enumeration(self):
        for n, comp in [(7, complement_cycle_edges(7)),
                        (8, complement_disjoint_cycles([4, 4])),
                        (8, complement_disjoint_cycles([3, 5]))]:
            comp_set = set(comp)
            from oddtreelab.core import pairs
            edges = [p for p in pairs(n) if p not in comp_set]
            counts = counts_in_graph(n, edges)
            for s_set, c in counts.items():
                self.assertEqual(
                    count_avoiding_complement(n, comp, set(s_set)), c)

    def test_complement_cycle_mins(self):
        comp = complement_cycle_edges(7)
        vals = [count_avoiding_complement(7, comp, set(S))
                for S in itertools.combinations(range(7), 2)]
        self.assertEqual((min(vals), max(vals)), (10, 12))
        comp34 = complement_disjoint_cycles([3, 4])
        vals = [count_avoiding_complement(7, comp34, set(S))
                for S in itertools.combinations(range(7), 2)]
        self.assertEqual(min(vals), 8)


class TestEmptyAndHeuristic(unittest.TestCase):
    def test_ham_cycle_min_n7(self):
        self.assertEqual(ham_cycle_count(7, complement_cycle_edges(7)), 23)
        self.assertEqual(ham_cycle_count(7, []), 360)

    def test_heuristic_finds(self):
        for n, s in [(12, 2), (12, 6), (20, 10), (20, 20)]:
            edges = random_threshold_graph(n, 42 + n)
            found, _ = heuristic_search(n, edges, set(range(s)), seed=3,
                                        restarts=8, steps=2000)
            self.assertTrue(found, (n, s))


if __name__ == "__main__":
    unittest.main()
