import sys
sys.path.insert(0, '.')
from sage.all import matrix, GF, Partitions
import numpy as np
from ctpair import *
from iso import *
p = 65521
for (g, n, r) in [(2, 4, 2), (1, 5, 2), (2, 3, 2)]:
    s = 2 * g - 3 + n - r
    GA, GB = generators(g, n, r), generators(g, n, s)
    oA, oB = orbits(GA, n), orbits(GB, n)
    where = {b: (oi, pi) for oi, o in enumerate(oB) for pi, b in enumerate(o[0])}
    reps = [o[0][0] for o in oA]
    rows = {x: pairing_row(flat_from_key(x), s) for x in reps}
    srows = []
    for x in reps:
        it = sorted(rows[x].items())
        srows.append((np.array([where[b][0] for b, _ in it], dtype=np.int64), np.array([where[b][1] for b, _ in it], dtype=np.int64),
                      np.array([v.numerator % p * pow(v.denominator, -1, p) % p for _, v in it], dtype=np.int64)))
    for lam in Partitions(n):
        lam = tuple(lam)
        rk, m, d = isotypic_rank(rows, reps, oB, lam, p)
        for compress in (False, True):
            M, d2 = isotypic_block(srows, oA, oB, lam, p, compress)
            rk2 = matrix(GF(p), M).rank() if M.size else 0
            assert (rk2, d2) == (rk, d), (lam, rk, rk2, compress)
            assert M.shape[1] == m
    print((g, n, r), 'fast block agrees with slow block for all lambda')
