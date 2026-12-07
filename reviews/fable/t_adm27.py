"""Target case (2,7,4), entries with MANY edges, against admcycles (product of decstrata times
lambda_2, evaluated).  Generators are built directly (random tree + random capped decoration),
the 10^6 generators are never enumerated.
Usage (sage -python): t_adm27.py budget_seconds seed min_edges_a"""
import sys, time, random
sys.path.insert(0, '/path/to/admcycles'); sys.path.insert(0, '.')
from sage.all import QQ
from admcycles import StableGraph, lambdaclass
from admcycles.admcycles import decstratum
import ctpair

budget, seed, mina = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
g, n, r = 2, 7, 4
legs = tuple(range(1, n + 1))
random.seed(seed)


def to_adm(k):
    vg, lg, edges, psi, kap = [], [], [], {}, []
    cnt = [50]

    def rec(nd, ph):
        v = len(vg); vg.append(nd[0]); lg.append([]); kap.append(nd[2])
        if ph is not None:
            lg[v].append(ph)
        for (m, e) in nd[1]:
            lg[v].append(m)
            if e:
                psi[m] = e
        for (ea, eb, c) in nd[3]:
            a, b = cnt[0], cnt[0] + 1; cnt[0] += 2
            lg[v].append(a); edges.append((a, b))
            if ea:
                psi[a] = ea
            if eb:
                psi[b] = eb
            rec(c, b)
    rec(k, None)
    gr = StableGraph(vg, lg, edges)
    kl = []
    for v in range(len(vg)):
        m = max(kap[v], default=0)
        kl.append([kap[v].count(i) for i in range(1, m + 1)])
    return decstratum(gr, kappa=kl, psi=psi).to_tautological_class()


def ne(k): return sum(1 + ne(c[2]) for c in k[3])
def tails(k): return sum((1 if (not c[2][1] and not c[2][3]) else 0) + tails(c[2]) for c in k[3])
def haskap(k): return bool(k[2]) or any(haskap(c[2]) for c in k[3])


def random_gen(e, want_tails=None):
    for _ in range(3000):
        nd = random.choice(ctpair.trees(g, legs, e))
        T = ctpair.flat_from_nested(nd)
        decs = ctpair.decorations(T, r - e)
        if not decs:
            continue
        kap, psi = random.choice(decs)
        k = ctpair.key(ctpair.FT(T.vg, T.hv, T.edges, psi, kap))
        if want_tails is None or tails(k) == want_tails:
            return k
    return None


lam = lambdaclass(g, g, n)
t00 = time.time()
bad = tot = nz = 0
stats = {}
plan = [(ea, wt) for ea in range(mina, 5) for wt in (None, 1, 2)]
while time.time() - t00 < budget:
    for (ea, wt) in plan:
        if time.time() - t00 > budget:
            break
        a = random_gen(ea, wt)
        if a is None:
            continue
        row = ctpair.pairing_row(ctpair.flat_from_key(a), 4)
        sup = sorted(b for b in row if ne(b) >= 2)
        bs = random.sample(sup, min(2, len(sup)))
        sp = [b for b in sup if tails(b) == 2 or haskap(b) or ne(b) == 4]
        if sp:
            bs.append(random.choice(sp))
        b = random_gen(random.randint(2, 4))
        if b is not None:
            bs.append(b)
        ca = to_adm(a)
        for b in bs:
            t1 = time.time()
            ref = (ca * to_adm(b) * lam).evaluate()
            mine = row.get(b, 0)
            tot += 1
            nz += bool(ref)
            kk = (ea, ne(b))
            stats[kk] = stats.get(kk, 0) + 1
            ok = (QQ(mine.numerator) / QQ(mine.denominator) == ref) if mine else (ref == 0)
            if not ok:
                bad += 1
                print('MISMATCH', a, b, mine, ref, flush=True)
            print('edges', kk, 'tails a/b', tails(a), tails(b), 'val', ref, 'ok' if ok else 'BAD', '%.1fs' % (time.time() - t1), flush=True)
            if time.time() - t00 > budget:
                break
print('pairs by (edges a, edges b):', sorted(stats.items()))
print('(2,7,4) admcycles TOTAL checked', tot, 'nonzero', nz, 'failures', bad, flush=True)
