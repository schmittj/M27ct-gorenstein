"""Target case (2,7,4), entries where a AND b have many edges (up to 4 + 4), against the
brute-force GP reference.  To make the sum over ALL stable trees Gamma (up to 8 edges)
feasible, the trees (own enumerator of gp_ref) are streamed once and a Gamma is only examined
for a pair (a,b) if every edge-split (marks, genus on the side away from marking 1) of A and of
B occurs among the edge-splits of Gamma -- a necessary condition for Gamma to carry an
A-structure and a B-structure, since contraction preserves the splits of the surviving edges.
Usage: t_gp27b.py npairs_rows seed min_edges_a [maxk]"""
import sys, time, random
from fractions import Fraction
sys.path.insert(0, '.')
sys.path.insert(0, 'reviews/fable')
import ctpair
import gp_ref

nrows, seed, mina = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
g, n, r = 2, 7, 4
MINB = int(sys.argv[5]) if len(sys.argv) > 5 else 3
legs = tuple(range(1, n + 1))
random.seed(seed)


def ne(k): return sum(1 + ne(c[2]) for c in k[3])
def tails(k): return sum((1 if (not c[2][1] and not c[2][3]) else 0) + tails(c[2]) for c in k[3])
def haskap(k): return bool(k[2]) or any(haskap(c[2]) for c in k[3])


def splits_nested(nd, out):
    """returns (marks, genus) of the subtree; appends the split of every edge to out"""
    ms, gg = frozenset(nd[1]), nd[0]
    for c in nd[2]:
        m2, g2 = splits_nested(c, out)
        out.append((m2, g2))
        ms |= m2
        gg += g2
    return ms, gg


def splits_key(k, out):
    ms, gg = frozenset(m for m, _ in k[1]), k[0]
    for (_, _, c) in k[3]:
        m2, g2 = splits_key(c, out)
        out.append((m2, g2))
        ms |= m2
        gg += g2
    return ms, gg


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


# ---- choose pairs
pairs = []      # (a, b, value from ctpair)
plan = [(ea, wt) for ea in range(mina, 5) for wt in (None, 1, 2)]
i = 0
while len({p[0] for p in pairs}) < nrows:
    ea, wt = plan[i % len(plan)]
    i += 1
    a = random_gen(ea, wt)
    if a is None:
        continue
    row = ctpair.pairing_row(ctpair.flat_from_key(a), 4)
    sup = sorted(b for b in row if ne(b) >= MINB)
    bs = random.sample(sup, min(2, len(sup)))
    sp = [b for b in sup if ne(b) == 4 and (tails(b) >= 1 or True)]
    if sp:
        bs.append(random.choice(sp))
    sp2 = [b for b in sup if tails(b) == 2]
    if sp2:
        bs.append(random.choice(sp2))
    b = random_gen(random.randint(MINB, 4))
    if b is not None:
        bs.append(b)
    for b in bs:
        pairs.append((a, b, row.get(b, 0)))
print('pairs chosen:', len(pairs), 'nonzero (ctpair):', sum(1 for p in pairs if p[2]), flush=True)

data = []
for (a, b, v) in pairs:
    A, B = gp_ref.from_key(a), gp_ref.from_key(b)
    sa, sb = [], []
    splits_key(a, sa)
    splits_key(b, sb)
    data.append([A, B, frozenset(sa) | frozenset(sb), Fraction(0), 0])
kmin = min(max(len(d[0].E), len(d[1].E)) for d in data)
kmax = max(len(d[0].E) + len(d[1].E) for d in data)
if len(sys.argv) > 4:
    kmax = min(kmax, int(sys.argv[4]))

t0 = time.time()
for k in range(kmin, kmax + 1):
    cnt = 0
    level = gp_ref.top_trees(g, legs, k)
    for nd in level:
        cnt += 1
        sp = []
        splits_nested(nd, sp)
        sps = frozenset(sp)
        G = None
        for d in data:
            A, B, need = d[0], d[1], d[2]
            eA, eB = len(A.E), len(B.E)
            if not (max(eA, eB) <= k <= eA + eB) or not need <= sps:
                continue
            if G is None:
                G = gp_ref.from_nested(nd)
                au = len(gp_ref.isos(G.V, G.E, G.V, G.E))
            d[4] += 1
            sA = gp_ref.structures(G, A)
            if not sA:
                continue
            sB = gp_ref.structures(G, B)
            for (SA, pA, kA) in sA:
                for (SB, pB, kB) in sB:
                    if len(set(SA) | set(SB)) != k:
                        continue
                    psi = dict(pA)
                    for h, e in pB.items():
                        psi[h] = psi.get(h, 0) + e
                    d[3] += gp_ref.integrate(G, psi, kA + kB, sorted(set(SA) & set(SB))) / au
    del level
    print('k =', k, 'own trees (2,7,k):', cnt, '%.0fs' % (time.time() - t0), flush=True)

bad = 0
stats = {}
for (a, b, v), d in zip(pairs, data):
    kk = (ne(a), ne(b))
    stats[kk] = stats.get(kk, 0) + 1
    if d[3] != v:
        bad += 1
        print('MISMATCH', a, b, v, d[3], flush=True)
print('pairs by (edges a, edges b):', sorted(stats.items()))
print('candidate Gammas examined per pair: min %d max %d' % (min(d[4] for d in data), max(d[4] for d in data)))
print('(2,7,4) many-edge TOTAL checked', len(pairs), 'nonzero', sum(1 for d in data if d[3]), 'failures', bad, flush=True)
