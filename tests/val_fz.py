"""Relations from fz.py: rank must be (#generators - dim R^r) and every relation must be
orthogonal to all generators of complementary degree under the pairing of ctpair."""
import sys, time
sys.path.insert(0, '/path/to/admcycles'); sys.path.insert(0, '.')
from sage.all import matrix, GF, QQ
from ctpair import *
from fz import *
p = 65521
known = {(2, 3, 1): 11, (2, 3, 2): 24, (2, 3, 3): 11, (2, 4, 2): 101, (2, 4, 3): 101, (2, 5, 2): 384, (2, 5, 3): 769, (1, 4, 2): 11, (1, 5, 2): 71, (2, 2, 2): 5, (3, 2, 2): 24, (3, 2, 3): 24}
for (g, n, r) in [(2, 2, 2), (1, 4, 2), (2, 3, 1), (2, 3, 2), (2, 3, 3), (1, 5, 2), (3, 2, 2), (3, 2, 3), (2, 4, 2), (2, 4, 3), (2, 5, 2), (2, 5, 3)][:int(sys.argv[1])]:
    s = 2 * g - 3 + n - r
    t0 = time.time()
    GA = generators(g, n, r)
    ia = {a: i for i, a in enumerate(GA)}
    sbd = {r0: generators(g, n, r0) for r0 in range(1, r)}
    rels = [rel for (_, rel) in all_relations(g, n, r, sbd)]
    t1 = time.time()
    M = matrix(GF(p), len(rels), len(GA), sparse=True)
    for i, rel in enumerate(rels):
        for k, c in rel.items():
            M[i, ia[k]] = GF(p)(c.numerator) / GF(p)(c.denominator)
    rk = M.rank()
    t2 = time.time()
    # orthogonality: G^T-pairing of every relation with rows of generators of degree s
    GB = generators(g, n, s)
    import random; random.seed(7)
    test_b = GB if len(GB) <= 400 else random.sample(GB, 400)
    worst = 0
    for b in test_b:
        row = pairing_row(flat_from_key(b), r)        # {a: <b, a>}
        for rel in rels:
            val = sum(c * row.get(k, 0) for k, c in rel.items())
            if val != 0:
                worst += 1
    exp = len(GA) - known[(g, n, r)]
    print((g, n, r), 'gens', len(GA), 'relations', len(rels), 'rank', rk, 'expected', exp,
          'non-orthogonal pairs', worst, 'of', len(test_b) * len(rels),
          'OK' if rk == exp and worst == 0 else 'FAIL',
          'times %.0fs %.0fs %.0fs' % (t1 - t0, t2 - t1, time.time() - t2), flush=True)
    assert rk == exp and worst == 0, 'validation failed'
