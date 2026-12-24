import itertools
import random
import unittest

from c4freelab.core import (
    GF,
    best_deletion,
    can_add,
    codegree_deficit,
    count_c4,
    degree_profile,
    degree_sequences,
    delete_vertices,
    edge_count,
    ex_exact,
    friendship_graph,
    heuristic_lower_bound,
    incidence_graph,
    is_c4_free,
    is_maximal_c4_free,
    max_codegree,
    min_saturated_exact,
    polarity_graph,
    random_greedy,
    reiman_bound,
    zarankiewicz_bound,
    zarankiewicz_exact,
)


def brute_c4_count(adj):
    n = len(adj)
    total = 0
    for quad in itertools.combinations(range(n), 4):
        a, b, c, d = quad
        # three ways to choose the pair of opposite vertices
        for (x, z), (y, w) in [((a, c), (b, d)), ((a, b), (c, d)), ((a, d), (b, c))]:
            if (adj[x] >> y & 1 and adj[y] >> z & 1
                    and adj[z] >> w & 1 and adj[w] >> x & 1):
                total += 1
    return total


class TestCodegreeCriterion(unittest.TestCase):
    def test_count_c4_matches_brute(self):
        rng = random.Random(1)
        for n in range(4, 9):
            for _ in range(200):
                adj = [0] * n
                for u, v in itertools.combinations(range(n), 2):
                    if rng.random() < 0.4:
                        adj[u] |= 1 << v
                        adj[v] |= 1 << u
                self.assertEqual(count_c4(adj), brute_c4_count(adj))
                self.assertEqual(is_c4_free(adj), brute_c4_count(adj) == 0)

    def test_can_add_matches_brute(self):
        rng = random.Random(2)
        for n in range(4, 10):
            for _ in range(100):
                adj = random_greedy(n, rng)
                for u, v in itertools.combinations(range(n), 2):
                    if adj[u] >> v & 1:
                        continue
                    adj2 = list(adj)
                    adj2[u] |= 1 << v
                    adj2[v] |= 1 << u
                    self.assertEqual(can_add(adj, u, v), is_c4_free(adj2))

    def test_random_greedy_is_maximal(self):
        rng = random.Random(3)
        for n in [5, 9, 14, 20]:
            adj = random_greedy(n, rng)
            self.assertTrue(is_maximal_c4_free(adj))


class TestBounds(unittest.TestCase):
    def test_reiman_values(self):
        self.assertEqual(
            [reiman_bound(n) for n in range(1, 14)],
            [0, 1, 3, 4, 6, 8, 10, 12, 15, 17, 20, 23, 26],
        )

    def test_reiman_exact_floor(self):
        for n in range(2, 500):
            m = reiman_bound(n)
            self.assertLessEqual((4 * m - n) ** 2, n * n * (4 * n - 3))
            self.assertGreater((4 * (m + 1) - n) ** 2, n * n * (4 * n - 3))


class TestFiniteFieldsAndPolarity(unittest.TestCase):
    def test_gf_axioms(self):
        for q in [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 25, 27]:
            F = GF(q)
            for a in range(q):
                self.assertEqual(F.add(a, 0), a)
                self.assertEqual(F.mul(a, 1), a)
                for b in range(q):
                    self.assertEqual(F.add(a, b), F.add(b, a))
                    self.assertEqual(F.mul(a, b), F.mul(b, a))
            # multiplicative group cyclic / every nonzero has inverse
            for a in range(1, q):
                self.assertTrue(any(F.mul(a, b) == 1 for b in range(1, q)))

    def test_polarity_graphs(self):
        expected = {2: (7, 9), 3: (13, 24), 4: (21, 50), 5: (31, 90),
                    7: (57, 224), 8: (73, 324), 9: (91, 450)}
        for q, (n, e) in expected.items():
            adj, absolute = polarity_graph(q)
            self.assertEqual(len(adj), n)
            self.assertEqual(edge_count(adj), e)
            self.assertTrue(is_c4_free(adj))
            self.assertEqual(len(absolute), q + 1)
            degs = degree_profile(adj)
            self.assertEqual(degs[0], q + 1)
            self.assertEqual(degs[-1], q)
            self.assertEqual(codegree_deficit(adj), q * (q + 1))

    def test_absolute_points_independent(self):
        for q in [2, 3, 4, 5, 7, 8, 9]:
            adj, absolute = polarity_graph(q)
            for a, b in itertools.combinations(absolute, 2):
                self.assertFalse(adj[a] >> b & 1)

    def test_incidence_graphs(self):
        for q in [2, 3, 4, 5, 7]:
            adj = incidence_graph(q)
            n = q * q + q + 1
            self.assertEqual(len(adj), 2 * n)
            self.assertEqual(edge_count(adj), (q + 1) * n)
            self.assertTrue(is_c4_free(adj))
            self.assertTrue(all(d == q + 1 for d in degree_profile(adj)))


class TestExactEx(unittest.TestCase):
    def test_ex_small(self):
        # lower bounds from explicit constructions / heuristic, upper by
        # exhaustive degree-sequence refutation
        expected = {4: 4, 5: 6, 6: 7, 7: 9, 8: 11, 9: 13, 10: 16, 11: 18}
        for n, ex in expected.items():
            got, adj, refuted = ex_exact(n, ex, node_limit=2_000_000)
            self.assertEqual(got, ex, n)
            self.assertEqual(edge_count(adj), ex)
            self.assertTrue(is_c4_free(adj))
            self.assertEqual(refuted, list(range(reiman_bound(n), ex, -1)))

    def test_degree_sequences_respect_codegree_budget(self):
        for n, m in [(10, 17), (13, 25)]:
            for degs in degree_sequences(n, m):
                self.assertEqual(sum(degs), 2 * m)
                self.assertLessEqual(
                    sum(d * (d - 1) // 2 for d in degs), n * (n - 1) // 2)


class TestDeletion(unittest.TestCase):
    def test_best_deletion_beats_absolute_only(self):
        adj, absolute = polarity_graph(8)
        left, removed = best_deletion(adj, 4)
        self.assertEqual(left, 294)
        self.assertGreater(left, edge_count(adj) - 4 * 8)
        sub = delete_vertices(adj, removed)
        self.assertTrue(is_c4_free(sub))
        self.assertEqual(edge_count(sub), left)

    def test_best_deletion_small_d(self):
        adj, _ = polarity_graph(7)
        for d in range(3):
            left, _ = best_deletion(adj, d)
            self.assertEqual(left, edge_count(adj) - d * 7)


class TestSaturationAndZarankiewicz(unittest.TestCase):
    def test_min_saturated(self):
        expected = {3: 3, 4: 4, 5: 5, 6: 6, 7: 8}
        for n, sat in expected.items():
            best, adj, _ = min_saturated_exact(n)
            self.assertEqual(best, sat)
            self.assertTrue(is_maximal_c4_free(adj))

    def test_friendship_maximal_not_minimal_at_7(self):
        adj = friendship_graph(3)
        self.assertEqual(len(adj), 7)
        self.assertEqual(edge_count(adj), 9)
        self.assertTrue(is_maximal_c4_free(adj))

    def test_zarankiewicz_bound_tight_to_7(self):
        for m in range(2, 8):
            for n in range(2, 8):
                z, rows = zarankiewicz_exact(m, n)
                self.assertEqual(z, zarankiewicz_bound(m, n), (m, n))
                for a, b in itertools.combinations(rows, 2):
                    self.assertLessEqual(bin(a & b).count("1"), 1)


class TestHeuristic(unittest.TestCase):
    def test_heuristic_recovers_exact_small(self):
        for n, ex in [(10, 16), (13, 24)]:
            _, improved, adj = heuristic_lower_bound(
                n, seed=20261225 + n, greedy_trials=60, ls_iters=600)
            self.assertEqual(improved, ex)
            self.assertTrue(is_c4_free(adj))
            self.assertLessEqual(max_codegree(adj), 1)


if __name__ == "__main__":
    unittest.main()
