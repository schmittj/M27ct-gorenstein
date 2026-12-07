"""(2,7,4) target case, sampled: symmetry G(a,b)=G(b,a) (r=s=4), S_7 invariance
(G(sa,sb)=G(a,b), random s), invariance of row(a) under Stab(a) (all 5040 permutations
checked by brute force), and keys returned are generators (degree cap, stable trees).
Usage: python t274.py NA NB seed"""
import sys, time, random, itertools
sys.path.insert(0, '.')
sys.path.insert(0, './reviews/opus')
from ctpair import trees, flat_from_nested, decorations, key, FT, pairing_row, flat_from_key
from sym_util import relabel_key, check_generator

g, n, r = 2, 7, 4
NA, NB, seed = map(int, sys.argv[1:4])
random.seed(seed)
legs = tuple(range(1, n + 1))
def random_gen(e):
    while True:
        nd = random.choice(trees(g, legs, e))
        T = flat_from_nested(nd)
        decs = decorations(T, r - e)
        if decs:
            kap, psi = random.choice(decs)
            return key(FT(T.vg, T.hv, T.edges, psi, kap))
perms = list(itertools.permutations(range(1, n + 1)))
bad = 0
cache = {}
def row(k):
    if k not in cache:
        cache[k] = pairing_row(flat_from_key(k), 4)
    return cache[k]
for it in range(NA):
    e = it % 5
    a = random_gen(e)
    t0 = time.time(); ra = row(a); ta = time.time() - t0
    for b in ra:
        ok, msg = check_generator(b, g, n, 4)
        if not ok:
            bad += 1; print('BAD KEY', msg, b)
    stab = [p for p in perms if relabel_key(a, p) == a]
    for p in stab:
        if {relabel_key(b, p): v for b, v in ra.items()} != ra:
            bad += 1; print('STAB NONINVARIANT', a, p); break
    # symmetry on NB entries: half from support, half zeros among random generators
    sup = sorted(ra)
    tests = random.sample(sup, min(NB, len(sup))) + [random_gen(random.randrange(5)) for _ in range(2)]
    for b in tests:
        if row(b).get(a, 0) != ra.get(b, 0):
            bad += 1; print('ASYM', a, b, ra.get(b, 0), row(b).get(a, 0))
    p = list(random.choice(perms))
    sa = relabel_key(a, p)
    if {relabel_key(b, p): v for b, v in ra.items()} != row(sa):
        bad += 1; print('NOT S7 INVARIANT', a, p)
    print('a edges', e, 'nnz', len(ra), '|Stab|', len(stab), 'row time %.1fs' % ta, 'failures so far', bad, flush=True)
print('DONE failures', bad)
