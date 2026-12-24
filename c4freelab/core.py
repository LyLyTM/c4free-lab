"""Exact experiments on C4-free graphs and ex(n, C4).

Graphs are tuples/lists of adjacency bitmasks (bit j of adj[i] set iff i-j
is an edge).  A graph is C4-free iff every pair of vertices has at most one
common neighbour (codegree <= 1); that single criterion is used everywhere
and cross-checked against brute-force 4-cycle enumeration in the tests.

Only the Python standard library is used.  Counts that are claimed exact
come from exhaustive search; heuristic searches are labelled as such and
only ever produce lower bounds.
"""

from __future__ import annotations

import itertools
import math
import random
from fractions import Fraction


# --------------------------------------------------------------------------
# Basic graph utilities
# --------------------------------------------------------------------------

def edge_count(adj) -> int:
    return sum(bin(a).count("1") for a in adj) // 2


def degrees(adj) -> list[int]:
    return [bin(a).count("1") for a in adj]


def degree_profile(adj) -> tuple[int, ...]:
    return tuple(sorted(degrees(adj), reverse=True))


def max_codegree(adj) -> int:
    n = len(adj)
    return max(
        (bin(adj[i] & adj[j]).count("1") for i, j in itertools.combinations(range(n), 2)),
        default=0,
    )


def is_c4_free(adj) -> bool:
    return max_codegree(adj) <= 1


def count_c4(adj) -> int:
    """Number of (not necessarily induced) 4-cycles, each counted once."""
    n = len(adj)
    total = 0
    for i, j in itertools.combinations(range(n), 2):
        c = bin(adj[i] & adj[j]).count("1")
        total += c * (c - 1) // 2
    return total // 2  # each C4 has two pairs of opposite vertices


def codegree_pairs_used(adj) -> int:
    """sum_v C(d(v), 2): pairs of vertices that already share a neighbour."""
    return sum(d * (d - 1) // 2 for d in degrees(adj))


def codegree_deficit(adj) -> int:
    """C(n,2) - sum C(d,2); zero iff every pair has exactly one common
    neighbour (a friendship-type / finite-geometry equality case)."""
    n = len(adj)
    return n * (n - 1) // 2 - codegree_pairs_used(adj)


def can_add(adj, u: int, v: int) -> bool:
    """True iff adding edge u-v to a C4-free graph keeps it C4-free.

    A new C4 through u-v needs a in N(u), b in N(v) with a-b an edge.
    """
    if adj[u] >> v & 1:
        return False
    union = 0
    m = adj[u]
    while m:
        lsb = m & -m
        union |= adj[lsb.bit_length() - 1]
        m -= lsb
    return union & adj[v] == 0


def is_maximal_c4_free(adj) -> bool:
    """C4-free and no single edge can be added (saturated)."""
    n = len(adj)
    if not is_c4_free(adj):
        return False
    return all(
        (adj[u] >> v & 1) or not can_add(adj, u, v)
        for u, v in itertools.combinations(range(n), 2)
    )


def delete_vertices(adj, removed) -> list[int]:
    removed = set(removed)
    keep = [i for i in range(len(adj)) if i not in removed]
    pos = {v: i for i, v in enumerate(keep)}
    out = [0] * len(keep)
    for v in keep:
        mask = 0
        m = adj[v]
        while m:
            lsb = m & -m
            w = lsb.bit_length() - 1
            if w in pos:
                mask |= 1 << pos[w]
            m -= lsb
        out[pos[v]] = mask
    return out


def add_isolated(adj, k: int) -> list[int]:
    return list(adj) + [0] * k


# --------------------------------------------------------------------------
# Classical bounds
# --------------------------------------------------------------------------

def reiman_bound(n: int) -> int:
    """floor(n/4 * (1 + sqrt(4n-3))): Reiman / Kovari-Sos-Turan bound."""
    if n <= 1:
        return 0
    # exact integer floor: largest m with (4m/n - 1)^2 <= 4n-3, m >= 0
    m = int(n / 4 * (1 + math.sqrt(4 * n - 3))) + 2
    while m > 0 and (4 * m - n) ** 2 > n * n * (4 * n - 3):
        m -= 1
    while (4 * (m + 1) - n) ** 2 <= n * n * (4 * n - 3):
        m += 1
    return m


def degree_sequence_bound(n: int, m: int) -> bool:
    """Necessary condition: some degree sequence with sum 2m satisfies
    sum C(d,2) <= C(n,2).  Returns False only when m is impossible."""
    # sum C(d,2) is minimised by the most even degree sequence.
    base, extra = divmod(2 * m, n)
    min_cost = extra * (base + 1) * base // 2 + (n - extra) * base * (base - 1) // 2
    return min_cost <= n * (n - 1) // 2


# --------------------------------------------------------------------------
# Finite fields GF(q), q a prime power, and polarity / incidence graphs
# --------------------------------------------------------------------------

def _prime_power(q: int) -> tuple[int, int]:
    for p in range(2, q + 1):
        if all(p % d for d in range(2, p)):
            s, v = 1, p
            while v < q:
                v *= p
                s += 1
            if v == q:
                return p, s
    raise ValueError(f"{q} is not a prime power")


class GF:
    """GF(p^s) with elements encoded as integers in base p."""

    def __init__(self, q: int):
        self.q = q
        self.p, self.s = _prime_power(q)
        self.mod = None
        if self.s > 1:
            self.mod = self._find_irreducible()

    def _digits(self, a: int) -> list[int]:
        d = []
        for _ in range(self.s):
            d.append(a % self.p)
            a //= self.p
        return d

    def _from_digits(self, d) -> int:
        v = 0
        for x in reversed(d):
            v = v * self.p + (x % self.p)
        return v

    def _find_irreducible(self):
        p, s = self.p, self.s
        for coeffs in itertools.product(range(p), repeat=s):
            mod = list(coeffs) + [1]
            # s <= 3 in every use here, so "no root" implies irreducible;
            # verify generally by checking no factor of degree <= s//2.
            if self._is_irreducible(mod):
                return mod
        raise ValueError("no irreducible polynomial found")

    def _poly_mod(self, a, mod):
        a = list(a)
        p = self.p
        while len(a) >= len(mod):
            coeff = a[-1] % p
            if coeff:
                shift = len(a) - len(mod)
                for i in range(len(mod)):
                    a[shift + i] = (a[shift + i] - coeff * mod[i]) % p
            a.pop()
        return a

    def _is_irreducible(self, mod) -> bool:
        p, s = self.p, self.s
        for deg in range(1, s // 2 + 1):
            for coeffs in itertools.product(range(p), repeat=deg):
                factor = list(coeffs) + [1]
                if all(c % p == 0 for c in self._poly_mod(mod, factor)):
                    return False
        return True

    def add(self, a: int, b: int) -> int:
        if self.s == 1:
            return (a + b) % self.p
        return self._from_digits([x + y for x, y in zip(self._digits(a), self._digits(b))])

    def mul(self, a: int, b: int) -> int:
        if self.s == 1:
            return a * b % self.p
        da, db = self._digits(a), self._digits(b)
        c = [0] * (2 * self.s)
        for i, x in enumerate(da):
            for j, y in enumerate(db):
                c[i + j] = (c[i + j] + x * y) % self.p
        r = self._poly_mod(c, self.mod)
        r += [0] * (self.s - len(r))
        return self._from_digits(r)

    def dot(self, a, b) -> int:
        d = 0
        for x, y in zip(a, b):
            d = self.add(d, self.mul(x, y))
        return d


def projective_points(q: int):
    """Normalised points of PG(2,q): (1,x,y), (0,1,y), (0,0,1)."""
    pts = [(1, x, y) for x in range(q) for y in range(q)]
    pts += [(0, 1, y) for y in range(q)]
    pts.append((0, 0, 1))
    return pts


def polarity_graph(q: int):
    """ER_q: points of PG(2,q), adjacent iff orthogonal (dot product 0),
    loops at absolute points removed.  Returns (adj, absolute_points)."""
    F = GF(q)
    pts = projective_points(q)
    n = len(pts)
    adj = [0] * n
    absolute = []
    for i, a in enumerate(pts):
        if F.dot(a, a) == 0:
            absolute.append(i)
        for j, b in enumerate(pts):
            if i != j and F.dot(a, b) == 0:
                adj[i] |= 1 << j
    return adj, absolute


def incidence_graph(q: int):
    """Bipartite point-line incidence graph of PG(2,q) (girth 6)."""
    F = GF(q)
    pts = projective_points(q)
    n = len(pts)
    adj = [0] * (2 * n)
    for i, p in enumerate(pts):
        for j, line in enumerate(pts):
            if F.dot(p, line) == 0:
                adj[i] |= 1 << (n + j)
                adj[n + j] |= 1 << i
    return adj


def best_deletion(adj, k: int):
    """Exact: delete k vertices minimising lost edges (brute force over
    combinations; only call with small k / n).  Returns (edges_left, removed)."""
    n = len(adj)
    degs = degrees(adj)
    best = None
    total = edge_count(adj)
    for removed in itertools.combinations(range(n), k):
        lost = sum(degs[v] for v in removed)
        internal = sum(
            1 for a, b in itertools.combinations(removed, 2) if adj[a] >> b & 1
        )
        left = total - lost + internal
        if best is None or left > best[0]:
            best = (left, removed)
    return best


def greedy_deletion(adj, k: int):
    """Delete k vertices one at a time, always a current minimum degree."""
    cur = list(adj)
    for _ in range(k):
        degs = degrees(cur)
        v = min(range(len(cur)), key=lambda i: degs[i])
        cur = delete_vertices(cur, [v])
    return cur


# --------------------------------------------------------------------------
# Exact ex(n, C4) by degree-sequence enumeration + realisation backtracking
# --------------------------------------------------------------------------

def degree_sequences(n: int, m: int):
    """Nonincreasing degree sequences, sum 2m, sum C(d,2) <= C(n,2)."""
    res = []
    cap = n * (n - 1) // 2

    def rec(i, rem, maxd, cur, cost):
        if i == n:
            if rem == 0:
                res.append(tuple(cur))
            return
        left = n - i
        for d in range(min(maxd, rem, n - 1), -1, -1):
            if rem - d > d * (left - 1):
                continue
            c = cost + d * (d - 1) // 2
            if c > cap:
                continue
            cur.append(d)
            rec(i + 1, rem - d, d, cur, c)
            cur.pop()

    rec(0, 2 * m, n - 1, [], 0)
    return res


def realise_c4_free(n: int, degs, node_limit: int = 2_000_000):
    """Backtracking search for a C4-free graph with the given degree
    sequence (vertices in the given order).  Returns (adj or None, nodes);
    adj is None also when node_limit is exceeded -- check nodes."""
    adj = [0] * n
    rem = list(degs)
    nodes = [0]

    def rec(v: int) -> bool:
        nodes[0] += 1
        if nodes[0] > node_limit:
            raise TimeoutError
        if v == n:
            return all(r == 0 for r in rem)
        if rem[v] < 0:
            return False
        cand = [u for u in range(v + 1, n) if rem[u] > 0]
        if len(cand) < rem[v]:
            return False
        # forward check: every later vertex must still have enough
        # undecided potential neighbours
        for u in range(v + 1, n):
            if rem[u] > n - v - 1:
                return False
        # symmetry breaking: candidates with equal remaining degree and
        # equal adjacency to earlier vertices are interchangeable, so in a
        # canonical choice each equivalence class is taken as a prefix.
        groups = {}
        for u in cand:
            groups.setdefault((rem[u], adj[u]), []).append(u)
        prefix_of = {}
        for members in groups.values():
            for i, u in enumerate(members):
                prefix_of[u] = members[:i]
        # neighbours of v already fixed from earlier rows
        earlier = adj[v]
        for S in itertools.combinations(cand, rem[v]):
            sset = set(S)
            if any(any(w not in sset for w in prefix_of[u]) for u in S):
                continue
            mask = 0
            for u in S:
                mask |= 1 << u
            full = earlier | mask
            ok = True
            # codegree(v, x) for x < v
            for x in range(v):
                if bin(adj[x] & full).count("1") > 1:
                    ok = False
                    break
            if not ok:
                continue
            # pairs inside S gain v as a common neighbour: they must have none yet
            for a, b in itertools.combinations(S, 2):
                if adj[a] & adj[b]:
                    ok = False
                    break
            if not ok:
                continue
            # pairs (u in S, x in N(v), x < v) gain v as common neighbour
            m = earlier
            while m and ok:
                lsb = m & -m
                x = lsb.bit_length() - 1
                m -= lsb
                for u in S:
                    if adj[u] & adj[x]:
                        ok = False
                        break
            if not ok:
                continue
            adj[v] = full
            for u in S:
                adj[u] |= 1 << v
                rem[u] -= 1
            saved = rem[v]
            rem[v] = 0
            if rec(v + 1):
                return True
            rem[v] = saved
            for u in S:
                adj[u] &= ~(1 << v)
                rem[u] += 1
            adj[v] = earlier
        return False

    try:
        if rec(0):
            return list(adj), nodes[0]
    except TimeoutError:
        return None, nodes[0]
    return None, nodes[0]


def ex_exact(n: int, lower: int, node_limit: int = 2_000_000):
    """Prove ex(n,C4) by trying m = reiman_bound(n) downwards until a
    realisation is found; every m above the answer must be refuted by
    exhausting all degree sequences.  `lower` is a known construction size
    used only as a stopping floor.  Returns (ex, adj, refuted_ms) or
    (None, None, refuted_ms) if the node limit blocks a refutation."""
    refuted = []
    for m in range(reiman_bound(n), lower - 1, -1):
        if not degree_sequence_bound(n, m):
            refuted.append(m)
            continue
        found = None
        blocked = False
        for degs in degree_sequences(n, m):
            adj, nodes = realise_c4_free(n, degs, node_limit)
            if adj is not None:
                found = adj
                break
            if nodes > node_limit:
                blocked = True
                break
        if found is not None:
            return m, found, refuted
        if blocked:
            return None, None, refuted
        refuted.append(m)
    return lower, None, refuted


# --------------------------------------------------------------------------
# Heuristic lower bounds: random greedy + perturbation local search
# --------------------------------------------------------------------------

def random_greedy(n: int, rng: random.Random):
    edges = list(itertools.combinations(range(n), 2))
    rng.shuffle(edges)
    adj = [0] * n
    for u, v in edges:
        if can_add(adj, u, v):
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return adj


def local_search(n: int, adj, rng: random.Random, iters: int):
    """Perturbation hill-climbing: refill greedily, keep the best, delete
    1-3 random edges from the incumbent and repeat."""
    best = list(adj)
    best_m = edge_count(best)
    cur = list(adj)
    pairs = list(itertools.combinations(range(n), 2))
    for _ in range(iters):
        while True:
            cand = [(u, v) for u, v in pairs if can_add(cur, u, v)]
            if not cand:
                break
            u, v = rng.choice(cand)
            cur[u] |= 1 << v
            cur[v] |= 1 << u
        m = edge_count(cur)
        if m > best_m:
            best, best_m = list(cur), m
        cur = list(best)
        es = [(u, v) for u, v in pairs if cur[u] >> v & 1]
        if not es:
            break
        k = rng.choice([1, 1, 2, 2, 3])
        for u, v in rng.sample(es, min(k, len(es))):
            cur[u] &= ~(1 << v)
            cur[v] &= ~(1 << u)
    return best


def heuristic_lower_bound(n: int, seed: int, greedy_trials: int, ls_iters: int):
    rng = random.Random(seed)
    best, best_m = None, -1
    greedy_best = -1
    for _ in range(greedy_trials):
        adj = random_greedy(n, rng)
        m = edge_count(adj)
        greedy_best = max(greedy_best, m)
        if m > best_m:
            best, best_m = adj, m
    improved = local_search(n, best, rng, ls_iters)
    return greedy_best, edge_count(improved), improved


# --------------------------------------------------------------------------
# Saturation: smallest maximal C4-free graphs (exact for small n)
# --------------------------------------------------------------------------

def min_saturated_exact(n: int):
    """Exhaustive over all labelled graphs; only feasible for n <= 8."""
    edges = list(itertools.combinations(range(n), 2))
    best = None
    best_adj = None
    count_best = 0
    for mask in range(1 << len(edges)):
        m = bin(mask).count("1")
        if best is not None and m > best:
            continue
        adj = [0] * n
        for k, (u, v) in enumerate(edges):
            if mask >> k & 1:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        if is_maximal_c4_free(adj):
            if best is None or m < best:
                best, best_adj, count_best = m, adj, 1
            elif m == best:
                count_best += 1
    return best, best_adj, count_best


def friendship_graph(k: int):
    """k triangles sharing one vertex: n = 2k+1, edges 3k, C4-free."""
    n = 2 * k + 1
    adj = [0] * n
    for i in range(k):
        a, b = 1 + 2 * i, 2 + 2 * i
        for u, v in [(0, a), (0, b), (a, b)]:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return adj


# --------------------------------------------------------------------------
# Bipartite Zarankiewicz z(m, n; 2, 2), exact by row-subset backtracking
# --------------------------------------------------------------------------

def zarankiewicz_exact(m: int, n: int):
    """Max edges in C4-free bipartite graph K_{m,n} subgraph, exact.

    Rows are subsets of an n-set; two rows may share at most one column.
    Branch and bound over rows in nonincreasing size order."""
    subsets = sorted(range(1 << n), key=lambda s: -bin(s).count("1"))
    best = [-1]
    best_rows = [None]

    def rec(row: int, rows: list[int], total: int, max_size: int):
        if row == m:
            if total > best[0]:
                best[0] = total
                best_rows[0] = list(rows)
            return
        # upper bound: remaining rows at most max_size each
        if total + (m - row) * max_size <= best[0]:
            return
        for s in subsets:
            sz = bin(s).count("1")
            if sz > max_size:
                continue
            if total + sz + (m - row - 1) * sz <= best[0]:
                break  # subsets sorted by size descending
            if all(bin(s & r).count("1") <= 1 for r in rows):
                rows.append(s)
                rec(row + 1, rows, total + sz, sz)
                rows.pop()

    rec(0, [], 0, n)
    return best[0], best_rows[0]


def zarankiewicz_bound(m: int, n: int) -> int:
    """floor( m/2 * (1 + sqrt(4n-3)) ) style bound via row pairs, and the
    symmetric one; returns the smaller (both valid for z(m,n;2,2))."""
    def one(a: int, b: int) -> int:
        # sum_rows C(d,2) <= C(b,2), sum d = z  ->  z <= a/2 (1+sqrt(4b-3))... 
        # solve exactly by scanning z downwards from a*b
        for z in range(a * b, -1, -1):
            base, extra = divmod(z, a)
            min_cost = extra * (base + 1) * base // 2 + (a - extra) * base * (base - 1) // 2
            if min_cost <= b * (b - 1) // 2:
                return z
        return 0

    return min(one(m, n), one(n, m))


def ratio_fraction(num: int, den: int) -> Fraction:
    return Fraction(num, den)
