"""Round 2, test of iso.Projector against a brute-force isotypic decomposition.

Reference side (independent of specht_matrices / orbit_data / Schreier data):
  - the permutation action of every sigma in S_n on the generators as an index array
    (relabel applied directly with the permutation tuple),
  - W = F_p-span of all translates sigma(r) of the test vectors r,
  - central idempotent e_lam = d_lam/n! sum_sigma chi_lam(sigma) sigma with chi from the
    symmetric function change of basis s -> p,
  - mult_lam(W) = rank(e_lam restricted to W) / d_lam, mult_lam(V) = <chi_lam, perm char>.
Test side: rank of Projector.project(vectors), Projector.m.
usage: t_proj.py ADMPATH g n r [mode]   mode = fz | rand | both
"""
import sys, time, random, itertools
ADM = sys.argv[1]
sys.path.insert(0, ADM); sys.path.insert(0, '.')
from sage.all import matrix, GF, Partitions, SymmetricFunctions, QQ, factorial, Permutation
import numpy as np
from ctpair import generators
import iso
p = 65521
g, n, r = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
mode = sys.argv[5] if len(sys.argv) > 5 else 'both'

GA = generators(g, n, r)
N = len(GA)
idx = {a: i for i, a in enumerate(GA)}
t0 = time.time()
perms = list(itertools.permutations(range(1, n + 1)))
PA = np.zeros((len(perms), N), dtype=np.int64)       # PA[s, a] = index of sigma_s(a)
for si, s in enumerate(perms):
    for a, k in enumerate(GA):
        PA[si, a] = idx[iso.relabel(k, s, n)]
    assert sorted(PA[si]) == list(range(N))
print((g, n, r), 'generators', N, 'perm arrays %.0fs' % (time.time() - t0), flush=True)

# characters
s_ = SymmetricFunctions(QQ).s(); p_ = SymmetricFunctions(QQ).p()
lams = [tuple(int(x) for x in l) for l in Partitions(n)]
chi = {}
for lam in lams:
    f = p_(s_[list(lam)])
    for mu in Partitions(n):
        chi[lam, tuple(mu)] = int(f.coefficient(mu) * mu.centralizer_size())
cyc = [tuple(int(x) for x in Permutation(list(s)).cycle_type()) for s in perms]
dim = {lam: chi[lam, tuple([1] * n)] for lam in lams}
assert sum(d * d for d in dim.values()) == factorial(n)
fixpts = [int((PA[si] == np.arange(N)).sum()) for si in range(len(perms))]
multV = {}
for lam in lams:
    tot = sum(chi[lam, cyc[si]] * fixpts[si] for si in range(len(perms)))
    assert tot % factorial(n) == 0
    multV[lam] = tot // factorial(n)
assert sum(dim[l] * multV[l] for l in lams) == N

orbs = iso.orbits(GA, n)
where = {b: (oi, pi) for oi, o in enumerate(orbs) for pi, b in enumerate(o[0])}


def to_sparse(vec):
    """dense numpy vector (mod p) -> sparse row for Projector"""
    nz = np.flatnonzero(vec)
    it = sorted((where[GA[i]], int(vec[i])) for i in nz)
    return (np.array([w[0] for w, _ in it], dtype=np.int64), np.array([w[1] for w, _ in it], dtype=np.int64),
            np.array([v for _, v in it], dtype=np.int64))


def brute_mult(vecs):
    """{lam: mult_lam(W)} for W = span of all translates of the dense vectors vecs (mod p)"""
    rows = []
    for v in vecs:
        for si in range(len(perms)):
            w = np.zeros(N, dtype=np.int64)
            w[PA[si]] = v                      # sigma(e_a) = e_{sigma a}
            rows.append(w)
    M = matrix(GF(p), np.array(rows) % p)
    B = M.row_space().basis_matrix()
    B = np.array(B.rows(), dtype=np.int64).reshape(B.nrows(), N)
    res = {}
    for lam in lams:
        acc = np.zeros_like(B)
        for si in range(len(perms)):
            c = chi[lam, cyc[si]] % p
            if c:
                T = np.zeros_like(B)
                T[:, PA[si]] = B
                acc = (acc + c * T) % p
        rk = int(matrix(GF(p), acc).rank()) if acc.size else 0
        assert rk % dim[lam] == 0, (lam, rk, dim[lam])
        res[lam] = rk // dim[lam]
    assert sum(dim[l] * res[l] for l in lams) == B.shape[0], 'isotypic pieces do not add up'
    return res, B.shape[0]


def run(name, vecs):
    t0 = time.time()
    ref, dimW = brute_mult(vecs)
    sp_rows = [to_sparse(v) for v in vecs]
    bad = 0
    for lam in lams:
        P = iso.Projector(orbs, lam, p)
        if P.m != multV[lam]:
            bad += 1; print('  MULT MISMATCH', lam, P.m, multV[lam])
        X = P.project(sp_rows)
        rk = int(matrix(GF(p), X).rank()) if X.size else 0
        rk2 = iso.plain_rank(X, p) if X.size else 0
        if rk != ref[lam] or rk2 != rk:
            bad += 1; print('  RANK MISMATCH', lam, 'projector', rk, 'plain', rk2, 'brute force', ref[lam])
        if rk > ref[lam]:
            print('  !!! projector rank EXCEEDS true multiplicity (would be unsound)')
    print(' ', name, 'vectors', len(vecs), 'dim W', dimW, 'per-lambda mult',
          [(l, ref[l]) for l in lams if ref[l]], 'mismatches', bad, '%.0fs' % (time.time() - t0), flush=True)
    return bad


bad = 0
if mode in ('rand', 'both'):
    rnd = random.Random(12345 + 100 * g + 10 * n + r)
    # single basis vectors of orbits with nontrivial stabilisers, sparse random vectors, a dense one
    by_size = sorted(orbs, key=lambda o: len(o[0]))
    for o in by_size[:3] + by_size[-2:]:
        v = np.zeros(N, dtype=np.int64); v[idx[rnd.choice(o[0])]] = 1
        bad += run('basis vector of orbit of size %d' % len(o[0]), [v])
    for k, cnt in [(2, 1), (5, 2), (30, 3)]:
        vecs = []
        for _ in range(cnt):
            v = np.zeros(N, dtype=np.int64)
            for i in rnd.sample(range(N), min(k, N)):
                v[i] = rnd.randrange(1, p)
            vecs.append(v)
        bad += run('random vectors with %d entries' % k, vecs)
    # a vector invariant under a subgroup: sum over a Young subgroup orbit of a basis vector
    v = np.zeros(N, dtype=np.int64)
    a0 = idx[by_size[-1][0][0]]
    for si, s in enumerate(perms):
        if all((s[i] <= 2) == (i < 2) for i in range(n)):       # S_2 x S_{n-2}
            v[PA[si, a0]] += 1
    bad += run('Young-subgroup symmetrised vector', [v % p])
if mode in ('fz', 'both'):
    from fz import all_relations
    sbd = {r0: [o[0][0] for o in iso.orbits(generators(g, n, r0), n)] for r0 in range(1, r)}
    vecs = []
    for (_, rel) in all_relations(g, n, r, sbd):
        v = np.zeros(N, dtype=np.int64)
        for k, c in rel.items():
            v[idx[k]] = c.numerator % p * pow(c.denominator, -1, p) % p
        vecs.append(v)
    # keep the brute force affordable: the relations in chunks give different W's
    rnd = random.Random(7)
    rnd.shuffle(vecs)
    bad += run('fz relations (first 3)', vecs[:3])
    bad += run('fz relations (next 12)', vecs[3:15])
    if len(vecs) * len(perms) <= 60000:
        bad += run('fz relations (all %d)' % len(vecs), vecs)
print((g, n, r), 'TOTAL MISMATCHES', bad, flush=True)
assert bad == 0
