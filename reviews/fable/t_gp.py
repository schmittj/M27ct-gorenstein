"""Compare ctpair.pairing_row with the independent brute-force GP reference (gp_ref.py).
Usage: t_gp.py g n r mode budget_seconds [seed]
  mode=full: all pairs (a, b);  mode=sample: random rows a, b from support + random b,
  stratified by number of edges and special shapes."""
import sys, time, random
sys.path.insert(0, '.')
sys.path.insert(0, 'reviews/fable')
import ctpair
import gp_ref

g, n, r, mode, budget = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], float(sys.argv[5])
seed = int(sys.argv[6]) if len(sys.argv) > 6 else 1
s = 2 * g - 3 + n - r
GA = ctpair.generators(g, n, r)
GB = GA if r == s else ctpair.generators(g, n, s)
print((g, n, r, s), len(GA), len(GB), flush=True)


def ne(k): return sum(1 + ne(c[2]) for c in k[3])
def tails(k): return sum((1 if (not c[2][1] and not c[2][3]) else 0) + tails(c[2]) for c in k[3])
def haskap(k): return bool(k[2]) or any(haskap(c[2]) for c in k[3])


t00 = time.time()
bad = tot = nz = 0
if mode == 'full':
    for a in GA:
        row = ctpair.pairing_row(ctpair.flat_from_key(a), s)
        assert set(row) <= set(GB)
        for b in GB:
            ref = gp_ref.pairing(a, b, g, n)
            tot += 1
            nz += bool(ref)
            if ref != row.get(b, 0):
                bad += 1
                if bad < 6:
                    print('MISMATCH', a, b, row.get(b, 0), ref, flush=True)
        if time.time() - t00 > budget:
            print('budget exhausted (rows are in sorted order)')
            break
else:
    random.seed(seed)
    cls = {}
    for a in GA:
        cls.setdefault((ne(a), min(tails(a), 2), haskap(a)), []).append(a)
    order = sorted(cls)
    stats = {}
    while time.time() - t00 < budget:
        for c in order:
            if time.time() - t00 > budget:
                break
            a = random.choice(cls[c])
            row = ctpair.pairing_row(ctpair.flat_from_key(a), s)
            sup = sorted(row)
            bs = random.sample(sup, min(3, len(sup))) + [random.choice(GB)]
            sp = [b for b in sup if tails(b) == 2 or haskap(b)]
            if sp:
                bs.append(random.choice(sp))
            for b in bs:
                ref = gp_ref.pairing(a, b, g, n)
                tot += 1
                nz += bool(ref)
                key = (ne(a), ne(b))
                stats[key] = stats.get(key, 0) + 1
                if ref != row.get(b, 0):
                    bad += 1
                    if bad < 6:
                        print('MISMATCH', a, b, row.get(b, 0), ref, flush=True)
    print('pairs by (edges a, edges b):', sorted(stats.items()))
print((g, n, r, s), 'TOTAL checked', tot, 'nonzero', nz, 'failures', bad, '%.0fs' % (time.time() - t00), flush=True)
