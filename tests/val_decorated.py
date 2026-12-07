"""Validate ctpair against admcycles: generator counts (vs DR.all_strata, compact type) and
sampled pairings <a,b> (vs product of decstrata times lambda_g, evaluated)."""
import sys, time, random
sys.path.insert(0, '/path/to/admcycles'); sys.path.insert(0, '.')
from sage.all import QQ
from admcycles import StableGraph, lambdaclass
from admcycles.admcycles import decstratum
from admcycles.DR import MODULI_CT
from admcycles.DR.graph import all_strata
from ctpair import *

def to_adm(k):
    T = flat_from_key(k)
    H = T.halfedges_at()
    gr = StableGraph(list(T.vg), [list(h) for h in H], list(T.edges))
    kap = []
    for v in range(len(T.vg)):
        m = max(T.kap[v], default=0)
        kap.append([T.kap[v].count(i) for i in range(1, m + 1)])
    return decstratum(gr, kappa=kap, psi=dict(T.psi)).to_tautological_class()

cases = [(1, 2), (1, 3), (1, 4), (2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2)]
NS = int(sys.argv[1]) if len(sys.argv) > 1 else 40
bad = tot = 0
for (g, n) in cases:
    d = 2 * g - 3 + n
    lam = lambdaclass(g, g, n)
    for r in range(0, d + 1):
        s = d - r
        GA, GB = generators(g, n, r), generators(g, n, s)
        nDR = len(all_strata(g, r, tuple(range(1, n + 1)), MODULI_CT))
        if nDR != len(GA):
            print('COUNT MISMATCH', (g, n, r), len(GA), nDR)
            bad += 1
        random.seed(1000 * g + 100 * n + r)
        t0 = time.time()
        rows = {}
        sample = []
        for _ in range(NS):
            a = random.choice(GA)
            if a not in rows:
                rows[a] = pairing_row(flat_from_key(a), s)
            # half of the samples from the support of the row, half uniformly
            if rows[a] and random.random() < 0.6:
                b = random.choice(sorted(rows[a]))
            else:
                b = random.choice(GB)
            sample.append((a, b))
        t1 = time.time()
        for a in rows:
            assert all(b in set(GB) for b in rows[a]), 'row key not a generator'
        nz = 0
        for a, b in sample:
            ref = (to_adm(a) * to_adm(b) * lam).evaluate()
            mine = rows[a].get(b, 0)
            tot += 1
            nz += bool(ref)
            if QQ(mine) != ref:
                bad += 1
                if bad < 8:
                    print('MISMATCH', (g, n, r), a, b, mine, ref)
        print((g, n, r, s), '#gens', len(GA), len(GB), 'checked', len(sample), 'nonzero', nz,
              'mine %.1fs adm %.1fs' % (t1 - t0, time.time() - t1), flush=True)
print('TOTAL checked', tot, 'failures', bad)
assert bad == 0, 'validation failed'
