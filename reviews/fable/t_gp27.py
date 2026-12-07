"""Target case (2,7,4) without enumerating the 10^6 generators: random generators a (built from
a random tree with e_a edges and a random capped decoration of degree 4-e_a), the full row
pairing_row(a, 4), and comparison of entries G(a,b) with the brute-force GP reference for b in
the support with e_a + e_b <= LIM (plus random b, mostly outside the support).
Usage: t_gp27.py LIM budget_seconds seed"""
import sys, time, random
sys.path.insert(0, '.')
sys.path.insert(0, 'reviews/fable')
import ctpair
import gp_ref

LIM, budget, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
g, n, r = 2, 7, 4
legs = tuple(range(1, n + 1))
random.seed(seed)


def ne(k): return sum(1 + ne(c[2]) for c in k[3])
def tails(k): return sum((1 if (not c[2][1] and not c[2][3]) else 0) + tails(c[2]) for c in k[3])
def haskap(k): return bool(k[2]) or any(haskap(c[2]) for c in k[3])


def random_gen(e, want_tails=None):
    for _ in range(2000):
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


t0 = time.time()
for k in range(0, LIM + 1):
    print('own trees (2,7,%d):' % k, len(gp_ref.gammas(g, n, k)), 'ctpair:', len(ctpair.trees(g, legs, k)),
          '%.0fs' % (time.time() - t0), flush=True)
    assert {ctpair.canon(x) for x in gp_ref.mytrees(g, n, k)} == set(ctpair.trees(g, legs, k))

t00 = time.time()
bad = tot = nz = 0
stats = {}
plan = [(ea, wt) for ea in range(0, LIM + 1) for wt in (None, 1, 2)]
while time.time() - t00 < budget:
    for (ea, wt) in plan:
        if time.time() - t00 > budget:
            break
        if wt and ea < wt:
            continue
        a = random_gen(ea, wt)
        if a is None:
            continue
        t1 = time.time()
        row = ctpair.pairing_row(ctpair.flat_from_key(a), 4)
        sup = sorted(b for b in row if ne(b) + ea <= LIM)
        bs = random.sample(sup, min(3, len(sup)))
        sp = [b for b in sup if tails(b) == 2 or haskap(b)]
        if sp:
            bs.append(random.choice(sp))
        eb = random.randint(0, LIM - ea)
        b = random_gen(eb)
        if b is not None:
            bs.append(b)
        for b in bs:
            ref = gp_ref.pairing(a, b, g, n)
            tot += 1
            nz += bool(ref)
            kk = (ea, ne(b))
            stats[kk] = stats.get(kk, 0) + 1
            if ref != row.get(b, 0):
                bad += 1
                print('MISMATCH', a, b, row.get(b, 0), ref, flush=True)
        print('a edges', ea, 'tails', tails(a), 'kappa', haskap(a), 'nnz', len(row), 'checked', len(bs),
              '%.0fs' % (time.time() - t1), flush=True)
print('pairs by (edges a, edges b):', sorted(stats.items()))
print('(2,7,4) TOTAL checked', tot, 'nonzero', nz, 'failures', bad, flush=True)
