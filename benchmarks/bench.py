"""Benchmark tables for c4free-lab.  Run: python3 -m benchmarks.bench

Exact tables are exhaustive; heuristic tables use fixed seeds and only
produce lower bounds.  Total runtime is dominated by the exact ex(13)
refutation (about a minute).
"""

import random
import statistics
import time

from c4freelab.core import (
    best_deletion,
    codegree_deficit,
    degree_profile,
    edge_count,
    ex_exact,
    friendship_graph,
    greedy_deletion,
    heuristic_lower_bound,
    incidence_graph,
    is_c4_free,
    is_maximal_c4_free,
    min_saturated_exact,
    polarity_graph,
    random_greedy,
    reiman_bound,
    zarankiewicz_bound,
    zarankiewicz_exact,
)


def table1_exact_ex():
    print("== 1. ex(n,C4) exact (degree-sequence refutation above the value) ==")
    print(" n  ex  Reiman  gap  extremal degree profile  deficit")
    lowers = {1: 0, 2: 1, 3: 3, 4: 4, 5: 6, 6: 7, 7: 9, 8: 11,
              9: 13, 10: 16, 11: 18, 12: 21, 13: 24}
    for n in range(1, 14):
        ex, adj, refuted = ex_exact(n, lowers[n], node_limit=5_000_000)
        assert ex == lowers[n] and is_c4_free(adj)
        print(f"{n:2d} {ex:3d} {reiman_bound(n):6d} {reiman_bound(n)-ex:4d}  "
              f"{degree_profile(adj)}  {codegree_deficit(adj)}")


def table2_polarity():
    print("\n== 2. Polarity graphs ER_q ==")
    print(" q   n  edges  degrees        Reiman  gap  deficit  edges/(n^1.5/2)")
    for q in [2, 3, 4, 5, 7, 8, 9, 11, 13]:
        adj, absolute = polarity_graph(q)
        n, e = len(adj), edge_count(adj)
        assert is_c4_free(adj)
        print(f"{q:2d} {n:3d} {e:6d}  {q}..{q+1} ({len(absolute)} absolute) "
              f"{reiman_bound(n):6d} {reiman_bound(n)-e:4d}  "
              f"{codegree_deficit(adj):6d}  {e/(0.5*n**1.5):.4f}")


def table3_deletion_band():
    print("\n== 3. The abstract's band n = q^2-q+1+c, 3q/2 <= c <= 2q ==")
    print("   (delete d=2q-c vertices from ER_q; exact best deletion for q<=9,")
    print("    greedy deletion for larger q)")
    print(" q  c  d   n  edges  Reiman  gap  vs absolute-only deletion")
    for q in [4, 5, 7, 8, 9, 11, 13]:
        adj, absolute = polarity_graph(q)
        N, E = len(adj), edge_count(adj)
        c_min = -(-3 * q // 2)
        for c in range(c_min, 2 * q + 1):
            d = 2 * q - c
            n = N - d
            if q <= 9:
                left, _ = best_deletion(adj, d)
            else:
                left = edge_count(greedy_deletion(adj, d))
            abs_only = E - d * q
            print(f"{q:2d} {c:2d} {d:2d} {n:3d} {left:6d} {reiman_bound(n):6d} "
                  f"{reiman_bound(n)-left:4d}  {left-abs_only:+d}")


def table4_incidence_vs_polarity():
    print("\n== 4. Incidence graph (bipartite, 2(q^2+q+1) vertices) vs ER_q ==")
    print(" q  inc_n inc_edges inc/Reiman   ER_n ER_edges ER/Reiman")
    for q in [2, 3, 4, 5, 7, 8, 9]:
        inc = incidence_graph(q)
        er, _ = polarity_graph(q)
        print(f"{q:2d} {len(inc):6d} {edge_count(inc):9d} "
              f"{edge_count(inc)/reiman_bound(len(inc)):.4f}   "
              f"{len(er):4d} {edge_count(er):8d} "
              f"{edge_count(er)/reiman_bound(len(er)):.4f}")


def table5_heuristic():
    print("\n== 5. Heuristic lower bounds (fixed seed; NOT exact) ==")
    print(" n  greedy_best  local_search  Reiman  gap")
    for n in [14, 15, 16, 17, 18, 20, 22, 24, 26, 28, 30]:
        g, imp, adj = heuristic_lower_bound(
            n, seed=20261225 + n, greedy_trials=120, ls_iters=1500)
        assert is_c4_free(adj)
        print(f"{n:2d} {g:11d} {imp:13d} {reiman_bound(n):6d} {reiman_bound(n)-imp:4d}")


def table6_greedy_distribution():
    print("\n== 6. Random greedy maximal graphs: edge-count distribution ==")
    print(" n  min  mean  max   (200 trials, fixed seed; every output maximal)")
    for n in [10, 13, 20, 30, 40]:
        rng = random.Random(7 + n)
        vals = []
        for _ in range(200):
            adj = random_greedy(n, rng)
            assert is_maximal_c4_free(adj)
            vals.append(edge_count(adj))
        print(f"{n:2d} {min(vals):4d} {statistics.mean(vals):6.2f} {max(vals):4d}")


def table7_saturation():
    print("\n== 7. Saturation: fewest edges in a maximal C4-free graph (exact) ==")
    print(" n  sat  labelled minimisers  profile        friendship edges")
    for n in range(3, 8):
        best, adj, count = min_saturated_exact(n)
        fr = ""
        if n % 2 == 1:
            fr = str(edge_count(friendship_graph((n - 1) // 2)))
        print(f"{n:2d} {best:4d} {count:19d}  {degree_profile(adj)}  {fr}")


def table8_zarankiewicz():
    print("\n== 8. Zarankiewicz z(m,n;2,2) exact vs degree-sequence bound ==")
    print("    ", "  ".join(f"n={n}" for n in range(2, 8)))
    for m in range(2, 8):
        cells = []
        for n in range(2, 8):
            z, _ = zarankiewicz_exact(m, n)
            cells.append(f"{z}/{zarankiewicz_bound(m, n)}")
        print(f"m={m} ", "  ".join(cells))


def table9_deficit():
    print("\n== 9. Codegree deficit C(n,2)-sum C(d,2) of constructions ==")
    print("construction                 n  edges  deficit  deficit/C(n,2)")
    rows = []
    for q in [3, 5, 7, 9]:
        adj, _ = polarity_graph(q)
        rows.append((f"ER_{q}", adj))
        rows.append((f"incidence q={q}", incidence_graph(q)))
    for k in [3, 5, 10]:
        rows.append((f"friendship F_{k}", friendship_graph(k)))
    rng = random.Random(99)
    rows.append(("random greedy n=31", random_greedy(31, rng)))
    _, _, adj = heuristic_lower_bound(31, seed=20261256, greedy_trials=60, ls_iters=800)
    rows.append(("local search n=31", adj))
    for name, adj in rows:
        n = len(adj)
        print(f"{name:28s} {n:2d} {edge_count(adj):6d} {codegree_deficit(adj):8d}  "
              f"{codegree_deficit(adj)/(n*(n-1)/2):.4f}")


def table10_degree_deficiency():
    print("\n== 10. Degree deficiency in the band: sum (sqrt(n)-d(v)) style check ==")
    print("   For ER_q minus best d deletions: min/mean degree vs sqrt(n)")
    for q in [5, 7, 8, 9]:
        adj, _ = polarity_graph(q)
        for d in range(0, q // 2 + 1):
            left, removed = best_deletion(adj, d)
            from c4freelab.core import delete_vertices, degrees
            sub = delete_vertices(adj, removed)
            degs = degrees(sub)
            n = len(sub)
            print(f"q={q} d={d} n={n:3d} edges={left:4d} min_deg={min(degs)} "
                  f"mean_deg={statistics.mean(degs):.3f} sqrt(n)={n**0.5:.3f} "
                  f"deficit={codegree_deficit(sub)}")


if __name__ == "__main__":
    t0 = time.time()
    table1_exact_ex()
    table2_polarity()
    table3_deletion_band()
    table4_incidence_vs_polarity()
    table5_heuristic()
    table6_greedy_distribution()
    table7_saturation()
    table8_zarankiewicz()
    table9_deficit()
    table10_degree_deficiency()
    print(f"\ntotal {time.time()-t0:.1f}s")
