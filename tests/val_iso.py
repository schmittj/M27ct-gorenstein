"""Check sum_lam dim(lam) * rank(block_lam) against the rank of the full pairing matrix and
against the known dimension of R^r(M_{g,n}^ct)."""
import sys, time
sys.path.insert(0, '.')
from sage.all import matrix, GF, Partitions
from ctpair import *
from iso import *
p = 65521
known = {(2, 3, 2): 24, (2, 4, 2): 101, (2, 3, 1): 11, (2, 4, 1): 23, (2, 5, 3): 769, (2, 5, 2): 384, (1, 4, 1): None, (1, 5, 2): None}
for (g, n, r) in [(1, 4, 1), (2, 3, 1), (2, 3, 2), (2, 4, 1), (2, 4, 2), (1, 5, 2), (2, 5, 2), (2, 5, 3)][:int(sys.argv[1])]:
    s = 2 * g - 3 + n - r
    t0 = time.time()
    GA, GB = generators(g, n, r), generators(g, n, s)
    oA, oB = orbits(GA, n), orbits(GB, n)
    assert sum(len(o[0]) for o in oB) == len(GB)
    t1 = time.time()
    rows_all = {a: pairing_row(flat_from_key(a), s) for a in GA}
    t2 = time.time()
    ib = {b: i for i, b in enumerate(GB)}
    M = matrix(GF(p), len(GA), len(GB), sparse=False)
    for i, a in enumerate(GA):
        for b, v in rows_all[a].items():
            M[i, ib[b]] = GF(p)(v.numerator) / GF(p)(v.denominator)
    full = M.rank()
    t3 = time.time()
    reps = [o[0][0] for o in oA]
    tot = 0; mult = 0; parts = []
    irr = {tuple(lam): specht_matrices(tuple(lam), p) for lam in Partitions(n)}
    for l1 in irr:
        for l2 in irr:
            assert hom_dim(irr[l1], irr[l2], p) == (1 if l1 == l2 else 0)
    for lam in irr:
        rk, m, d = isotypic_rank(rows_all, reps, oB, lam, p)
        tot += d * rk; mult += d * m
        parts.append((lam, d, m, rk))
    assert mult == len(GB), (mult, len(GB))
    print((g, n, r, s), 'gens', len(GA), len(GB), 'orbits', len(oA), len(oB), 'full rank', full, 'isotypic rank', tot,
          'known', known[(g, n, r)], 'OK' if full == tot and known[(g, n, r)] in (None, full) else 'FAIL',
          'times: gens %.0fs rows %.0fs full %.0fs iso %.0fs' % (t1 - t0, t2 - t1, t3 - t2, time.time() - t3), flush=True)
    print('   (lam, dim, mult, rank):', parts, flush=True)
    assert full == tot and known[(g, n, r)] in (None, full), 'validation failed'
