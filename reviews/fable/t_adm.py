"""Direct comparison with admcycles for large cases, stratified by number of edges of a and b and
biased towards special shapes (unmarked genus-1 tails, kappa decorations, psi at edges).
Usage: t_adm.py g n r seed budget_seconds"""
import sys, time, random
sys.path.insert(0, '/path/to/admcycles'); sys.path.insert(0, '.')
from sage.all import QQ
from admcycles import StableGraph, lambdaclass
from admcycles.admcycles import decstratum
from ctpair import *

def to_adm(k):
    # own conversion from the key (not via flat_from_key)
    vg, legs, edges, psi, kap = [], [], [], {}, []
    cnt = [50]
    def rec(nd, ph):
        v = len(vg); vg.append(nd[0]); legs.append([]); kap.append(nd[2])
        if ph is not None: legs[v].append(ph)
        for (m, e) in nd[1]:
            legs[v].append(m)
            if e: psi[m] = e
        for (ea, eb, c) in nd[3]:
            a, b = cnt[0], cnt[0] + 1; cnt[0] += 2
            legs[v].append(a); edges.append((a, b))
            if ea: psi[a] = ea
            if eb: psi[b] = eb
            rec(c, b)
    rec(k, None)
    gr = StableGraph(vg, legs, edges)
    kl = []
    for v in range(len(vg)):
        m = max(kap[v], default=0)
        kl.append([kap[v].count(i) for i in range(1, m + 1)])
    return decstratum(gr, kappa=kl, psi=psi).to_tautological_class()

def ne(k): return sum(1 + ne(c[2]) for c in k[3])
def tails(k):
    # number of unmarked leaf vertices (g>=1, no markings, no children) below
    return sum((1 if (not c[2][1] and not c[2][3]) else 0) + tails(c[2]) for c in k[3])
def haskap(k): return bool(k[2]) or any(haskap(c[2]) for c in k[3])

g, n, r, seed, budget = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
s = 2 * g - 3 + n - r
lam = lambdaclass(g, g, n)
GA = generators(g, n, r); GB = GA if r == s else generators(g, n, s)
random.seed(seed)
cls = {}
for a in GA:
    cls.setdefault((ne(a), min(tails(a), 2), haskap(a)), []).append(a)
print((g, n, r, s), len(GA), len(GB), 'classes', sorted((c, len(v)) for c, v in cls.items()), flush=True)
t00 = time.time(); bad = tot = nz = 0
order = sorted(cls)
while time.time() - t00 < budget:
    for c in order:
        if time.time() - t00 > budget: break
        a = random.choice(cls[c])
        row = pairing_row(flat_from_key(a), s)
        bs = (random.sample(sorted(row), min(2, len(row))) if row else []) + [random.choice(GB)]
        # prefer b with special shapes too
        sp = [b for b in row if tails(b) == 2 or haskap(b)]
        if sp: bs.append(random.choice(sorted(sp)))
        ca = to_adm(a)
        for b in bs:
            t0 = time.time()
            ref = (ca * to_adm(b) * lam).evaluate()
            mine = row.get(b, 0)
            tot += 1; nz += bool(ref)
            if QQ(mine.numerator) / QQ(mine.denominator) != ref if mine else ref != 0:
                bad += 1
                print('MISMATCH', a, b, mine, ref, flush=True)
            print(c, 'edges b', ne(b), 'val', ref, 'ok' , '%.1fs' % (time.time() - t0), flush=True)
print('TOTAL checked', tot, 'nonzero', nz, 'failures', bad)
