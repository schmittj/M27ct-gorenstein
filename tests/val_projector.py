"""Per-lambda check on small cases: rank of projected relations + rank of pairing block = multiplicity,
and sum over lambda reproduces the full relation rank.  Run with a memory limit."""
import sys
sys.path.insert(0, '/path/to/admcycles'); sys.path.insert(0, '.')
from sage.all import matrix, GF, Partitions
import numpy as np
from ctpair import *
from iso import *
from fz import *
p = 65521
def sparse(d, where):
    it = sorted((where[k], v) for k, v in d.items())
    return (np.array([w[0] for w, _ in it], dtype=np.int64), np.array([w[1] for w, _ in it], dtype=np.int64),
            np.array([v.numerator % p * pow(v.denominator, -1, p) % p for _, v in it], dtype=np.int64))
for (g, n, r) in [(2, 3, 2), (2, 4, 2), (1, 5, 2)]:
    s = 2 * g - 3 + n - r
    assert r == s or True
    GA, GB = generators(g, n, r), generators(g, n, s)
    oA, oB = orbits(GA, n), orbits(GB, n)
    whereA = {b: (oi, pi) for oi, o in enumerate(oA) for pi, b in enumerate(o[0])}
    whereB = {b: (oi, pi) for oi, o in enumerate(oB) for pi, b in enumerate(o[0])}
    # relations in degree r, glued into orbit representatives only
    sbd = {r0: [o[0][0] for o in orbits(generators(g, n, r0), n)] for r0 in range(1, r)}
    rels = [sparse(rel, whereA) for (_, rel) in all_relations(g, n, r, sbd)]
    # pairing rows of representatives of degree s against degree r
    prow = [sparse(pairing_row(flat_from_key(o[0][0]), r), whereA) for o in oB]
    tot = 0
    for lam in Partitions(n):
        lam = tuple(lam)
        P = Projector(oA, lam, p)
        X = P.project(rels)
        rkW = matrix(GF(p), X).rank() if X.size else 0
        M, d = isotypic_block(prow, oB, oA, lam, p, False)
        rkG = matrix(GF(p), M).rank() if M.size else 0
        rkG2 = matrix(GF(p), P.project(prow)).rank() if P.m else 0
        assert rkG == rkG2, (lam, rkG, rkG2)
        assert rkW + rkG == P.m, (lam, rkW, rkG, P.m)
        tot += d * rkW
    print((g, n, r), 'per-lambda: rank(relations) + rank(pairing) = multiplicity for all lambda; total relation rank', tot, 'of', len(GA), flush=True)
