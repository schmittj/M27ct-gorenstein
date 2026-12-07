"""Verification of the (2,7,4) lower-bound data.  usage: python stage4_verify.py CODEDIR RUN1 RUN2 NPROC
(a) Specht modules for n=7: Coxeter relations, End = F_p, Hom = 0 between different lambda (p in PRIMES)
(b) exhaustive symmetry check: every stored entry G(x_i, sigma x_j) equals the stored G(x_j, sigma^-1 x_i)
(c) blocks rebuilt for every prime; rank by Sage and by an independent plain elimination (numpy)."""
import sys, os, time, pickle
if not __debug__:
    raise SystemExit('refusing to run with assertions disabled')
sys.path.insert(0, sys.argv[1])
run1, run2, nproc = sys.argv[2], sys.argv[3], int(sys.argv[4])
import numpy as np
from multiprocessing import Pool
import iso
PRIMES = [65521, 65519]
RANKS = {}
n = 7
O = pickle.load(open(os.path.join(run1, 'orbits274.pkl'), 'rb'))
where = {b: (oi, pi) for oi, o in enumerate(O) for pi, b in enumerate(o[0])}
ROWS = {}

def load_rows():
    for i in range(len(O)):
        dat = pickle.load(open(os.path.join(run2, 'rows/%05d.pkl' % i), 'rb'))
        assert len(dat) == 5 and dat[4] == O[i][0][0], 'row file does not belong to this orbit list'
        o, pos, num, den = dat[:4]
        assert len(o) == len(pos) == len(num) == len(den) == len(set(zip(o, pos))), 'malformed row file'
        ROWS[i] = {(a, b): (x, y) for a, b, x, y in zip(o, pos, num, den)}

def inverse_perms(orb):
    """for each point b_k of the orbit the inverse of sigma_k (sigma_k x = b_k), as tuples"""
    cg = iso.coxeter_gens(n)
    pts, words, _ = orb
    sig = [tuple(range(1, n + 1))]
    for k in range(1, len(pts)):
        j, t = words[k]
        g = cg[t]
        sig.append(tuple(g[sig[j][m] - 1] for m in range(n)))      # s_t o sigma_j
    inv = []
    for s in sig:
        v = [0] * n
        for m in range(n):
            v[s[m] - 1] = m + 1
        inv.append(tuple(v))
    return sig, inv

def stabiliser_generators(orb):
    """a small generating set of the stabiliser of the representative of the orbit, as permutation
    tuples (from the Schreier generators sigma_{i2}^-1 s_t sigma_k of all non-tree edges)"""
    cg = iso.coxeter_gens(n)
    sig, inv = inverse_perms(orb)
    mul = lambda a, b: tuple(a[b[m] - 1] for m in range(n))          # a o b
    ident = tuple(range(1, n + 1))
    schreier = {mul(inv[i2], mul(cg[t], sig[k])) for (k, t, i2) in orb[2]}
    schreier.discard(ident)
    gens, group = [], {ident}
    for h in sorted(schreier):
        if h in group:
            continue
        gens.append(h)
        frontier = list(group)
        while frontier:                                             # closure under left multiplication
            new = []
            for x in frontier:
                for g_ in gens:
                    y = mul(g_, x)
                    if y not in group:
                        group.add(y); new.append(y)
            frontier = new
    assert len(group) * len(orb[0]) == 5040, 'orbit-stabiliser check failed'
    return gens


def check_row(i):
    xi = O[i][0][0]
    bad = 0; cnt = 0
    # invariance of the row under the stabiliser of its representative: G(x_i, h b) = G(x_i, b)
    hg = stabiliser_generators(O[i])
    bad_stab = 0
    for h in hg:
        assert iso.relabel(xi, h, n) == xi
        for (oj, pos), val in ROWS[i].items():
            if ROWS[i].get(where[iso.relabel(O[oj][0][pos], h, n)]) != val:
                bad_stab += 1
    invcache = {}
    for (oj, pos), val in ROWS[i].items():
        if oj not in invcache:
            sig, inv = inverse_perms(O[oj])
            invcache[oj] = (sig, inv)
        sig, inv = invcache[oj]
        if cnt < 3:   # sanity of the transporter itself
            assert iso.relabel(O[oj][0][0], sig[pos], n) == O[oj][0][pos]
        y = iso.relabel(xi, inv[pos], n)
        oi2, pos2 = where[y]
        assert oi2 == i
        if ROWS[oj].get((i, pos2)) != val:
            bad += 1
        cnt += 1
    return i, cnt, bad + bad_stab

plain_rank = iso.plain_rank

def do_block(arg):
    lam, p = arg
    t0 = time.time()
    srows = []
    for i in range(len(O)):
        it = sorted(ROWS[i].items())
        srows.append((np.array([k[0] for k, _ in it], dtype=np.int64), np.array([k[1] for k, _ in it], dtype=np.int64),
                      np.array([v[0] % p * pow(v[1], -1, p) % p for _, v in it], dtype=np.int64)))
    M, d = iso.isotypic_block(srows, O, O, lam, p, True)
    from sage.all import matrix, GF
    r1 = matrix(GF(p), M).rank() if M.size else 0
    r2 = plain_rank(M, p) if M.size else 0
    return lam, p, d, M.shape, int(r1), int(r2), time.time() - t0

if __name__ == '__main__':
    import sage.all
    from sage.all import Partitions
    lams = [tuple(l) for l in Partitions(n)]
    for p in PRIMES:
        irr = {lam: iso.specht_matrices(lam, p) for lam in lams}
        assert sum(irr[l][0].shape[0] ** 2 for l in lams) == 5040
        for l1 in lams:
            for l2 in lams:
                assert iso.hom_dim(irr[l1], irr[l2], p) == (1 if l1 == l2 else 0), (p, l1, l2)
        print('(a) p =', p, ': Coxeter relations, End = F_p, Hom = 0 verified for all 15 modules; sum dim^2 = 5040', flush=True)
    load_rows()
    print('rows loaded, total entries', sum(len(r) for r in ROWS.values()), flush=True)
    t0 = time.time(); tot = bad = 0
    with Pool(nproc) as pool:
        for i, cnt, b in pool.imap_unordered(check_row, range(len(O)), chunksize=8):
            tot += cnt; bad += b
    print('(b) mirror-symmetry and stabiliser-invariance check: entries', tot, 'mismatches', bad, 'time %.0fs' % (time.time() - t0), flush=True)
    assert bad == 0
    for p in PRIMES:
        total = 0; mult = 0; agree = True
        with Pool(min(nproc, 15)) as pool:
            for lam, pp, d, shape, r1, r2, t in pool.imap_unordered(do_block, [(lam, p) for lam in lams]):
                total += d * r1; mult += d * shape[1]; agree = agree and r1 == r2
                RANKS[pp, lam] = (d, shape[1], int(r1))
                print('(c) p', pp, 'lambda', lam, 'dim', d, 'block', shape, 'rank sage', r1, 'rank plain', r2, 'time %.0fs' % t, flush=True)
        assert mult == len(where) and agree
        print('(c) p =', p, ': sum dim*mult =', mult, ' TOTAL RANK LOWER BOUND =', total, flush=True)
    assert all(RANKS[PRIMES[0], lam] == RANKS[PRIMES[1], lam] for lam in lams)
    pickle.dump({lam: RANKS[PRIMES[0], lam] for lam in lams}, open('pair_ranks.pkl', 'wb'))
    print('pairing ranks agree for both primes; written to pair_ranks.pkl', flush=True)
    lb = sum(RANKS[PRIMES[0], lam][0] * RANKS[PRIMES[0], lam][2] for lam in lams)
    if bad != 0 or len(lams) != 15 or any(RANKS[PRIMES[0], lam] != RANKS[PRIMES[1], lam] for lam in lams):
        raise SystemExit('lower bound checks failed')
    print('CERTIFIED LOWER BOUND %d primes %d %d generators %d' % (lb, PRIMES[0], PRIMES[1], len(where)), flush=True)
    print('DONE', flush=True)
