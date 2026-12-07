"""Brute-force check of iso.Projector (Claim 6) on small permutation modules.
For a list of vectors (fz relations glued into orbit representatives, plus random sparse vectors),
W = span of all S_n-translates over F_p is computed explicitly (own relabelling code, all n!
permutations), and for each lambda the multiplicity of V_lambda in W is computed from the
central idempotent e_lam = sum_g chi_lam(g) g (characters from symmetric functions,
p_mu = sum_lam chi^lam(mu) s_lam): mult = rank(W e_lam) / dim(lam).  Compared with
rank(Projector.project(vectors)) and Projector.m vs multiplicity in the whole module.
usage: sage -python proj_brute.py g n r [nrandom]"""
import sys, time, random, itertools
sys.path.insert(0, '/path/to/admcycles')
sys.path.insert(0, '.')
import numpy as np
from sage.all import matrix, GF, Partitions, SymmetricFunctions, QQ, Partition
from ctpair import generators, key, FT, flat_from_key
from fz import all_relations
import iso

p = 65521
g, n, r = map(int, sys.argv[1:4])
nrand = int(sys.argv[4]) if len(sys.argv) > 4 else 5
random.seed(11)
t0 = time.time()
GA = generators(g, n, r)
N = len(GA)
ia = {x: i for i, x in enumerate(GA)}


def my_relabel(k, s):
    T = flat_from_key(k)
    f = lambda h: s[h - 1] if 1 <= h <= n else h
    return key(FT(T.vg, {f(h): v for h, v in T.hv.items()}, [(f(a), f(b)) for a, b in T.edges],
                  {f(h): e for h, e in T.psi.items()}, T.kap))


perms = list(itertools.permutations(range(1, n + 1)))
PG = {s: np.array([ia[my_relabel(x, s)] for x in GA]) for s in perms}


def cyctype(s):
    seen = set(); ct = []
    for i in range(1, n + 1):
        if i in seen:
            continue
        L = 0; j = i
        while j not in seen:
            seen.add(j); j = s[j - 1]; L += 1
        ct.append(L)
    return Partition(sorted(ct, reverse=True))


Sym = SymmetricFunctions(QQ); sch = Sym.schur(); pw = Sym.powersum()
ctypes = {s: cyctype(s) for s in perms}
chitab = {}
for mu in set(ctypes.values()):
    e = sch(pw(mu))
    for lam in Partitions(n):
        chitab[lam, mu] = int(e.coefficient(lam))

# vectors: relations (as in production: glued into orbit representatives) + random sparse vectors
oA = iso.orbits(GA, n)
where = {b: (oi, pi) for oi, o in enumerate(oA) for pi, b in enumerate(o[0])}
sbd = {r0: [o[0][0] for o in iso.orbits(generators(g, n, r0), n)] for r0 in range(1, r)}
vecs = [rel for (_, rel) in all_relations(g, n, r, sbd)]
for _ in range(nrand):
    vecs.append({x: random.randrange(1, p) for x in random.sample(GA, min(4, N))})


def fp(c):
    if isinstance(c, int):
        return c % p
    return c.numerator % p * pow(c.denominator, -1, p) % p


dense = np.zeros((len(vecs), N), dtype=np.int64)
for i, v in enumerate(vecs):
    for k, c in v.items():
        dense[i, ia[k]] = fp(c)
# all translates
trans = np.zeros((len(vecs) * len(perms), N), dtype=np.int64)
for j, s in enumerate(perms):
    trans[j * len(vecs):(j + 1) * len(vecs), PG[s]] = dense
Wm = matrix(GF(p), trans)
Wb = Wm.row_space().basis_matrix()
print((g, n, r), 'gens', N, 'vectors', len(vecs), 'dim W', Wb.nrows(), 'time %.0fs' % (time.time() - t0), flush=True)
sparse = []
for v in vecs:
    it = sorted((where[k], fp(c)) for k, c in v.items())
    sparse.append((np.array([w[0] for w, _ in it], dtype=np.int64), np.array([w[1] for w, _ in it], dtype=np.int64),
                   np.array([c for _, c in it], dtype=np.int64)))
ok = True; totW = 0; totV = 0
for lam in Partitions(n):
    E = np.zeros((N, N), dtype=np.int64)
    for s in perms:
        E[np.arange(N), PG[s]] += chitab[lam, ctypes[s]]
    E %= p
    Em = matrix(GF(p), E)
    d = chitab[lam, Partition([1] * n)]
    rW = (Wb * Em).rank(); rV = Em.rank()
    assert rW % d == 0 and rV % d == 0
    P = iso.Projector(oA, tuple(lam), p)
    X = P.project(sparse)
    rP = matrix(GF(p), X).rank() if X.size else 0
    good = (rP == rW // d) and (P.m == rV // d) and P.d == d
    ok = ok and good
    totW += rW; totV += rV
    print('  lam', tuple(lam), 'dim', d, 'mult in V brute', rV // d, 'Projector.m', P.m, '| mult in W brute', rW // d,
          'Projector rank', rP, 'OK' if good else 'MISMATCH', flush=True)
print((g, n, r), 'sum dim*mult(W) =', totW, '= dim W' if totW == Wb.nrows() else '!= dim W', '; sum over V', totV, 'of', N,
      'ALL OK' if ok and totW == Wb.nrows() and totV == N else 'FAIL', 'time %.0fs' % (time.time() - t0), flush=True)
