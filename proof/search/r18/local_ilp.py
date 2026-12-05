r"""COMPUTED cross-check of the LOCAL form of Theorem 1_kappa (proof/F5_GE_124_2026-12-05.md, section 2).

Local data of a tight pair: T[R] kappa-regular on 2kappa+1 vertices; each outside vertex y contributes the set
S_y = R \ Q_y of vertices of R that y beats, with |S_y| <= kappa + 1 (q_y >= kappa); every triple U of R must have
dom_R(U) + #{y : U subset of S_y} >= kappa. Then j_r = #{y : r in S_y} - (3kappa + 5) and J = sum_y |S_y| - (2kappa+1)(3kappa+5).
Theorem 1_kappa (hand proof) says J >= 3, i.e.  min sum_S |S| x_S >= (2kappa+1)(3kappa+5) + 3  over integer x >= 0.
Sets with |S| <= 2 cover no triple and only add cost, so they are omitted.
This script solves that ILP (HiGHS via scipy.milp) and its LP relaxation for several kappa-regular T[R].
Usage: python local_ilp.py [kappa ...]   (default kappa = 3; the exact minimum is slow from kappa = 4 on,
use local_ilp_feas.py there). Log of the kappa = 3 run: local_ilp_k3.log.
"""
import itertools, random, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def rotational(m, kappa):
    return [[(j - i) % m in range(1, kappa + 1) for j in range(m)] for i in range(m)]

def paley(p):
    sq = set((x * x) % p for x in range(1, p))
    return [[i != j and (j - i) % p in sq for j in range(p)] for i in range(p)]

def shuffle_regular(adj, rng, steps):
    m = len(adj)
    adj = [row[:] for row in adj]
    for _ in range(steps):
        x, y, z = rng.sample(range(m), 3)
        if adj[x][y] and adj[y][z] and adj[z][x]:
            adj[x][y], adj[y][x] = False, True
            adj[y][z], adj[z][y] = False, True
            adj[z][x], adj[x][z] = False, True
    return adj

def solve(adj, kappa, time_limit=600):
    m = len(adj)
    assert all(sum(row) == kappa for row in adj)
    triples = list(itertools.combinations(range(m), 3))
    need = {}
    for U in triples:
        dom = sum(1 for w in range(m) if all(adj[w][u] for u in U))
        if dom < kappa:
            need[U] = kappa - dom
    sets = [S for size in range(3, kappa + 2) for S in itertools.combinations(range(m), size)]
    rows = list(need)
    idx = {U: i for i, U in enumerate(rows)}
    A = lil_matrix((len(rows), len(sets)))
    for jx, S in enumerate(sets):
        for U in itertools.combinations(S, 3):
            if U in idx:
                A[idx[U], jx] = 1
    cost = np.array([len(S) for S in sets], dtype=float)
    lb = np.array([need[U] for U in rows], dtype=float)
    cons = LinearConstraint(A.tocsr(), lb, np.inf)
    lp = milp(cost, constraints=cons, integrality=np.zeros(len(sets)), bounds=Bounds(0, np.inf))
    ip = milp(cost, constraints=cons, integrality=np.ones(len(sets)), bounds=Bounds(0, np.inf),
              options={"time_limit": time_limit})
    return lp, ip

if __name__ == "__main__":
    rng = random.Random(902)
    for kappa in ([int(a) for a in sys.argv[1:]] or [3]):
        m = 2 * kappa + 1
        base = (2 * kappa + 1) * (3 * kappa + 5)
        cands = [("rotational", rotational(m, kappa))]
        if m % 4 == 3 and all(m % p for p in range(2, m)):
            cands.append((f"QR_{m}", paley(m)))
        for t in range(3 if kappa <= 5 else 1):
            cands.append((f"random#{t}", shuffle_regular(rotational(m, kappa), rng, 2000)))
        for name, adj in cands:
            lp, ip = solve(adj, kappa)
            ipv = ip.fun if ip.status == 0 else None
            print(f"kappa={kappa} T[R]={name:11s} LP min J = {lp.fun - base:8.3f}   "
                  f"ILP status={ip.status} min J = {ipv - base if ipv is not None else 'n/a'}   (theorem: J >= 3)",
                  flush=True)
