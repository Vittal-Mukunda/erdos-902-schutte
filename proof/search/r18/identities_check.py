r"""COMPUTED sanity check of the counting identities used in proof/F5_GE_124_2026-12-05.md.

Random planted instances: R = rotational kappa-regular tournament on 2kappa+1 vertices, a pair P = {a, b}
beaten by all of R, and |O| outside vertices y, each with a random Q_y = R n N^-(y) of size >= kappa
(sizes drawn from the whole range kappa .. 2kappa+1) and never beating both a and b (so D(P) = R exactly).
Arcs inside O are random. The identities are pure counting, so P_kappa is NOT assumed here.

Checked, for every u != v in R:
  (I1)  #{y in O : u not in Q_y} = d^-(u) - kappa
  (PS)  sum_v (|D(u,v)| - 2kappa - 2) + sum_{y: u not in Q_y} (q_y - kappa) = kappa * j_u,  j_u = d^-(u) - 4kappa - 5
  (R1)  s(u,v) = (kappa-1)|D(u,v)| - c(u,v) - E(u,v) - kappa(2kappa-1)
  (R2)  sum_v s(u,v) = kappa(kappa-3) + kappa(kappa-1) j_u - 2 sum_{y: u not in Q_y} lambda(q_y)
  (PHI) 2 lambda(q) - (q-kappa)(2kappa-q) = (kappa-1)(q-kappa)
  (CNG) sum_y |R \ Q_y| = (2kappa+1)(3kappa+5) + J
  (I2)  if |O| = 6kappa+8:  sum_y (q_y - kappa) = kappa + 3 - J
Usage: python identities_check.py
"""
import itertools, random
from math import comb

def C2(n):
    return n * (n - 1) // 2

def build(kappa, nO, rng):
    m = 2 * kappa + 1
    N = 2 + m + nO
    a, b = 0, 1
    R = list(range(2, 2 + m))
    O = list(range(2 + m, N))
    adj = [[False] * N for _ in range(N)]
    adj[a][b] = True
    for i in range(m):
        for d in range(1, kappa + 1):
            adj[R[i]][R[(i + d) % m]] = True
        adj[R[i]][a] = adj[R[i]][b] = True
    for y in O:
        q = rng.randint(kappa, m)
        Q = set(rng.sample(R, q))
        for r in R:
            if r in Q:
                adj[r][y] = True
            else:
                adj[y][r] = True
        t = rng.randrange(3)  # 0: a->y,b->y ; 1: y->a,b->y ; 2: a->y,y->b
        adj[a][y] = t in (0, 2)
        adj[y][a] = not adj[a][y]
        adj[b][y] = t in (0, 1)
        adj[y][b] = not adj[b][y]
    for y, z in itertools.combinations(O, 2):
        if rng.random() < 0.5:
            adj[y][z] = True
        else:
            adj[z][y] = True
    return N, adj, R, O, a, b

def check(kappa, nO, seed):
    rng = random.Random(seed)
    N, adj, R, O, a, b = build(kappa, nO, rng)
    V = range(N)
    indeg = [sum(adj[w][v] for w in V) for v in V]
    def D(X):
        return [w for w in V if w not in X and all(adj[w][x] for x in X)]
    assert sorted(D([a, b])) == sorted(R)
    Q = {y: set(r for r in R if adj[r][y]) for y in O}
    q = {y: len(Q[y]) for y in O}
    lam = lambda qq: C2(kappa) - C2(2 * kappa - qq)
    j = {u: indeg[u] - 4 * kappa - 5 for u in R}
    J = sum(j.values())
    for qq in range(kappa, 2 * kappa + 1):
        assert 2 * lam(qq) - (qq - kappa) * (2 * kappa - qq) == (kappa - 1) * (qq - kappa)
    for u in R:
        miss = [y for y in O if u not in Q[y]]
        assert len(miss) == indeg[u] - kappa, "I1"
        tot = 0
        ssum = 0
        for v in R:
            if v == u:
                continue
            Duv = D([u, v])
            c = sum(1 for w in R if adj[w][u] and adj[w][v])
            K = [y for y in O if u not in Q[y] and v not in Q[y]]
            assert len(Duv) == c + len(K)
            E = sum(q[y] - kappa for y in K)
            s = sum(len(D([u, v, w])) - kappa for w in R if w not in (u, v))
            assert s == (kappa - 1) * len(Duv) - c - E - kappa * (2 * kappa - 1), "R1"
            tot += len(Duv) - 2 * kappa - 2
            ssum += s
        assert tot + sum(q[y] - kappa for y in miss) == kappa * j[u], "PS"
        assert ssum == kappa * (kappa - 3) + kappa * (kappa - 1) * j[u] - 2 * sum(lam(q[y]) for y in miss), "R2"
    assert sum(len(R) - q[y] for y in O) == (2 * kappa + 1) * (3 * kappa + 5) + J, "CNG"
    if nO == 6 * kappa + 8:
        assert sum(q[y] - kappa for y in O) == kappa + 3 - J, "I2"
    return J

if __name__ == "__main__":
    for kappa in (3, 4, 5, 14):
        for nO in (6 * kappa + 8, 3 * kappa + 2, 7 * kappa):
            for seed in range(3 if kappa == 14 else 6):
                J = check(kappa, nO, 1000 * kappa + 10 * nO + seed)
        print(f"kappa={kappa}: all identities hold (|O| in {{6k+8, 3k+2, 7k}}, several seeds)")
