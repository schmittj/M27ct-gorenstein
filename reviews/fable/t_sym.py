"""Internal consistency that the asymmetric algorithm must satisfy:
 (a) G(a,b) computed from the a side (pairing_row(a, s)[b]) equals G(b,a) computed from the b side
     (pairing_row(b, r)[a]);  full matrices for small cases, samples for large ones.
 (b) S_n invariance G(sigma a, sigma b) = G(a, b), with an independent relabelling acting on keys.
Usage: t_sym.py g n r mode [nsamples]   mode = full | sample"""
import sys, time, random
sys.path.insert(0, '.')
from ctpair import *

def myrelabel(k, perm):
    """independent relabelling directly on canonical keys; perm dict"""
    def rec(nd):
        g, at, kap, ch = nd
        at2 = tuple(sorted((perm[m], e) for (m, e) in at))
        ch2 = tuple(sorted((ea, eb, rec(c)) for (ea, eb, c) in ch))
        return (g, at2, kap, ch2), min([m for m, _ in at2] + [x for x in []])
    # need re-rooting at the vertex with the smallest leg: do it via generic unrooted rebuild
    V = []; E = []
    def flat(nd, parent, pe):
        i = len(V); V.append((nd[0], tuple(sorted((perm[m], e) for (m, e) in nd[1])), nd[2]))
        if parent is not None:
            E.append((parent, i, pe[0], pe[1]))
        for (ea, eb, c) in nd[3]:
            flat(c, i, (ea, eb))
    flat(k, None, None)
    adj = {i: [] for i in range(len(V))}
    for (u, v, ea, eb) in E:
        adj[u].append((v, ea, eb)); adj[v].append((u, eb, ea))
    root = [i for i in range(len(V)) if any(m == 1 for m, _ in V[i][1])][0]
    def build(i, par):
        ch = sorted((ea, eb, build(j, i)) for (j, ea, eb) in adj[i] if j != par)
        return (V[i][0], V[i][1], V[i][2], tuple(ch))
    return build(root, None)

g, n, r = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
mode = sys.argv[4]
s = 2 * g - 3 + n - r
GA = generators(g, n, r); GB = generators(g, n, s)
SA, SB = set(GA), set(GB)
print((g, n, r, s), len(GA), len(GB), flush=True)
random.seed(7)
bad = cnt = 0
if mode == 'full':
    t0 = time.time()
    RA = {a: pairing_row(flat_from_key(a), s) for a in GA}
    RB = {b: pairing_row(flat_from_key(b), r) for b in GB} if r != s else RA
    print('rows %.0fs' % (time.time() - t0), flush=True)
    for a in GA:
        assert set(RA[a]) <= SB
        for b, v in RA[a].items():
            cnt += 1
            if RB[b].get(a, 0) != v:
                bad += 1
                if bad < 5: print('ASYM', a, b, v, RB[b].get(a, 0))
    for b in GB:
        for a, v in RB[b].items():
            if RA[a].get(b, 0) != v:
                bad += 1
    print('symmetry: nonzero entries', cnt, 'failures', bad, flush=True)
    # invariance, all rows, random permutation each
    bi = 0
    for a in random.sample(GA, min(len(GA), 300)):
        p = list(range(1, n + 1)); random.shuffle(p); perm = {i + 1: p[i] for i in range(n)}
        a2 = myrelabel(a, perm)
        assert a2 in SA
        img = {myrelabel(b, perm): v for b, v in RA[a].items()}
        if img != RA[a2]:
            bi += 1
    print('invariance failures', bi)
else:
    NS = int(sys.argv[5])
    def ne(k): return sum(1 + ne(c[2]) for c in k[3])
    byA = {}
    for a in GA: byA.setdefault(ne(a), []).append(a)
    cacheB = {}
    for e in sorted(byA):
        for a in random.sample(byA[e], min(NS, len(byA[e]))):
            t0 = time.time()
            ra = pairing_row(flat_from_key(a), s)
            t1 = time.time() - t0
            assert set(ra) <= SB
            # invariance
            p = list(range(1, n + 1)); random.shuffle(p); perm = {i + 1: p[i] for i in range(n)}
            a2 = myrelabel(a, perm)
            ra2 = pairing_row(flat_from_key(a2), s)
            inv = ({myrelabel(b, perm): v for b, v in ra.items()} == ra2)
            # symmetry on sampled b: 6 from support, 3 outside
            bs = random.sample(sorted(ra), min(6, len(ra))) + random.sample(GB, 3)
            ok = True
            for b in bs:
                if b not in cacheB:
                    cacheB[b] = pairing_row(flat_from_key(b), r)
                cnt += 1
                if cacheB[b].get(a, 0) != ra.get(b, 0):
                    ok = False; bad += 1
                    print('ASYM', a, b, ra.get(b, 0), cacheB[b].get(a, 0))
            if not inv:
                bad += 1; print('NOT INVARIANT', a)
            print('edges', e, 'nnz', len(ra), 'row %.1fs' % t1, 'sym', ok, 'inv', inv, flush=True)
    print('entries checked', cnt, 'failures', bad)
