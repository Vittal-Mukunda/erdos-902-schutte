r"""COMPUTED: feasibility form of the local Theorem 1_kappa (see local_ilp.py for the model).
Adds the budget  sum_S |S| x_S <= (2kappa+1)(3kappa+5) + 2  (i.e. J <= 2) and asks HiGHS whether any integer x exists.
The theorem predicts infeasible (status 2). status 1 = time limit (no information).
Usage: python local_ilp_feas.py [time_limit_seconds]
"""
import sys, random, itertools
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, vstack, csr_matrix
from local_ilp import rotational, paley, shuffle_regular

def feas(adj, kappa, tl):
    m = len(adj)
    need = {}
    for U in itertools.combinations(range(m), 3):
        dom = sum(1 for w in range(m) if all(adj[w][u] for u in U))
        if dom < kappa:
            need[U] = kappa - dom
    sets = [S for size in range(3, kappa + 2) for S in itertools.combinations(range(m), size)]
    rows = list(need); idx = {U: i for i, U in enumerate(rows)}
    A = lil_matrix((len(rows), len(sets)))
    for jx, S in enumerate(sets):
        for U in itertools.combinations(S, 3):
            if U in idx:
                A[idx[U], jx] = 1
    cost = np.array([len(S) for S in sets], dtype=float)
    base = (2 * kappa + 1) * (3 * kappa + 5)
    c1 = LinearConstraint(A.tocsr(), np.array([need[U] for U in rows], dtype=float), np.inf)
    c2 = LinearConstraint(csr_matrix(cost.reshape(1, -1)), -np.inf, base + 2)
    res = milp(np.zeros(len(sets)), constraints=[c1, c2], integrality=np.ones(len(sets)),
               bounds=Bounds(0, np.inf), options={"time_limit": tl})
    return res.status, len(sets), len(rows)

if __name__ == "__main__":
    tl = float(sys.argv[1]) if len(sys.argv) > 1 else 240
    rng = random.Random(902)
    for kappa in (3, 4, 5):
        m = 2 * kappa + 1
        cands = [("rotational", rotational(m, kappa))]
        if kappa in (3, 5):
            cands.append((f"QR_{m}", paley(m)))
        cands.append(("random#0", shuffle_regular(rotational(m, kappa), rng, 2000)))
        for name, adj in cands:
            st, nv, nc = feas(adj, kappa, tl)
            print(f"kappa={kappa} T[R]={name:11s} vars={nv} cons={nc}  J<=2 feasible? status={st} "
                  f"({'INFEASIBLE, agrees with Theorem 1' if st == 2 else 'FEASIBLE: CONTRADICTS' if st == 0 else 'time limit / other'})",
                  flush=True)
