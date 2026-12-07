"""Compare pairing_row with admcycles (product of decorated strata * lambda_g, evaluate).
The conversion key -> admcycles is written here from the nested key directly (does not use
ctpair.flat_from_key).  mode 'all' = all pairs, else number of sampled rows (all entries of
each sampled row vs all b, i.e. full rows including zeros).
Usage: sage -python ref_adm.py g n r [all|NROWS]"""
import sys, time, random
sys.path.insert(0, '/path/to/admcycles')
sys.path.insert(0, '.')
from sage.all import QQ
from admcycles import StableGraph, lambdaclass
from admcycles.admcycles import decstratum
from ctpair import generators, pairing_row, flat_from_key


def to_adm(k):
    genera, legs, edges, psi, kap = [], [], [], {}, []
    cnt = [500]
    def rec(nd, ph):
        v = len(genera)
        genera.append(nd[0]); legs.append([]); kap.append(list(nd[2]))
        for (m, e) in nd[1]:
            legs[v].append(m)
            if e: psi[m] = e
        if ph is not None:
            legs[v].append(ph[0])
            if ph[1]: psi[ph[0]] = ph[1]
        for (ea, eb, c) in nd[3]:
            a, b = cnt[0], cnt[0] + 1; cnt[0] += 2
            legs[v].append(a)
            if ea: psi[a] = ea
            edges.append((a, b))
            rec(c, (b, eb))
    rec(k, None)
    kv = [[ks.count(i) for i in range(1, max(ks, default=0) + 1)] for ks in kap]
    return decstratum(StableGraph(genera, legs, edges), kappa=kv, psi=psi).to_tautological_class()


g, n, r = map(int, sys.argv[1:4])
mode = sys.argv[4] if len(sys.argv) > 4 else 'all'
s = 2 * g - 3 + n - r
GA, GB = generators(g, n, r), generators(g, n, s)
lam = lambdaclass(g, g, n)
random.seed(12345 + g * 100 + n * 10 + r)
As = GA if mode == 'all' else random.sample(GA, min(len(GA), int(mode)))
Bt = {b: to_adm(b) for b in GB}
bad = tot = nz = 0
t0 = time.time()
for a in As:
    row = pairing_row(flat_from_key(a), s)
    al = to_adm(a) * lam
    for b in GB:
        ref = (al * Bt[b]).evaluate()
        tot += 1; nz += bool(ref)
        if QQ(row.get(b, 0)) != ref:
            bad += 1
            if bad < 6: print('MISMATCH', a, b, row.get(b, 0), ref, flush=True)
print((g, n, r, s), 'rows', len(As), 'of', len(GA), 'pairs', tot, 'nonzero', nz, 'failures', bad,
      '%.0fs' % (time.time() - t0), flush=True)
