"""Round 2 small checks.
(1) fz.pushforward_to_monomials vs admcycles.DR.algebra.kappa_conversion and vs an own set-partition sum.
(2) iso.plain_rank vs Sage rank and vs an own Fraction-free elimination on random / structured matrices
    for both production primes (including entries p-1, rank-deficient, wide, tall, zero matrices).
(3) explicit int64 bounds for Projector.project and the stage3c accumulation for n = 7.
(4) contragredient: for the transposed Coxeter matrices, rho*(sigma) = rho(sigma^-1)^T on all of S_n (n <= 5),
    and the pairing formula <z_i, v*> = n! sum_b r[b] (rho*(sigma_b) f)(e_i) by brute force on a small module.
usage: t_misc.py ADMPATH
"""
import sys, itertools, random
ADM = sys.argv[1]
sys.path.insert(0, ADM); sys.path.insert(0, '.')
import numpy as np
from sage.all import matrix, GF, Partitions, SetPartitions, factorial, ZZ
import iso
from fz import pushforward_to_monomials
from admcycles.DR.algebra import kappa_conversion
from admcycles.DR.graph import X

# (1)
cnt = 0
for tot in range(0, 8):
    for b in Partitions(tot):
        b = tuple(sorted(int(x) for x in b))
        mine = {k: v for k, v in pushforward_to_monomials(b).items() if v}
        ref = {}
        for poly, c in kappa_conversion(b):
            mono = []
            for j in range(1, tot + 1):
                mono += [j] * int(poly[j])
            ref[tuple(mono)] = ref.get(tuple(mono), 0) + int(c)
        own = {}
        if b:
            for sp in SetPartitions(range(len(b))):
                c = 1; mono = []
                for B in sp:
                    c *= factorial(len(B) - 1); mono.append(sum(b[i] for i in B))
                own[tuple(sorted(mono))] = own.get(tuple(sorted(mono)), 0) + int(c)
        else:
            own = {(): 1}
        assert mine == ref == own, (b, mine, ref, own)
        cnt += 1
print('(1) pushforward_to_monomials == kappa_conversion == set-partition formula for', cnt, 'multisets (total degree <= 7)')


# (2)
def own_rank(M, p):
    rows = [[int(x) % p for x in row] for row in M]
    rk = 0
    ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c]), None)
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][c], p - 2, p)
        for i in range(len(rows)):
            if i != rk and rows[i][c]:
                f = rows[i][c] * inv % p
                rows[i] = [(a - f * b) % p for a, b in zip(rows[i], rows[rk])]
        rk += 1
    return rk


rng = np.random.default_rng(5)
nt = 0
for p in (65521, 65519):
    for trial in range(120):
        nr, nc = int(rng.integers(1, 40)), int(rng.integers(1, 40))
        kind = trial % 6
        if kind == 0:
            M = rng.integers(0, p, size=(nr, nc))
        elif kind == 1:      # low rank
            k = int(rng.integers(0, min(nr, nc) + 1))
            M = (rng.integers(0, p, size=(nr, k)) @ rng.integers(0, p, size=(k, nc)).astype(object)) % p
            M = np.array(M, dtype=np.int64)
        elif kind == 2:      # extreme entries
            M = np.full((nr, nc), p - 1, dtype=np.int64); M[rng.integers(0, nr), rng.integers(0, nc)] = 1
        elif kind == 3:      # sparse
            M = rng.integers(0, p, size=(nr, nc)) * (rng.random((nr, nc)) < 0.1)
        elif kind == 4:      # zero columns first, int32 input, unreduced entries
            M = rng.integers(0, p, size=(nr, nc)).astype(np.int32); M[:, :nc // 2] = 0
        else:                # entries not reduced / negative
            M = rng.integers(-3 * p, 3 * p, size=(nr, nc))
        a = iso.plain_rank(np.array(M), p)
        b = int(matrix(GF(p), [[int(x) for x in row] for row in M]).rank())
        c = own_rank(M.tolist(), p)
        assert a == b == c, (p, trial, a, b, c)
        nt += 1
    assert iso.plain_rank(np.zeros((5, 7), dtype=np.int64), p) == 0
print('(2) plain_rank == Sage rank == own elimination on', nt, 'matrices')

# (3)
for p in (65521, 65519):
    proj = 5040 * (p - 1) ** 2                       # entry of A @ Phi before reduction: <= |orbit| * (p-1)^2
    dmax = 35
    nn = 200 * dmax                                  # rows of X per chunk
    acc = 3 * nn * (p - 1) ** 2                      # entry of R @ X: all 3*nn random entries in one row
    fixed = dmax * (p - 1) ** 2                      # mats[t] @ R[j]
    print('(3) p = %d: project <= %.3e, stage3c R@X <= %.3e, orbit_data <= %.3e, int64 max %.3e, margins %.0fx / %.0fx'
          % (p, proj, acc, fixed, 2 ** 63 - 1, (2 ** 63 - 1) / proj, (2 ** 63 - 1) / acc))
    assert max(proj, acc, fixed) < 2 ** 62

# (4)
p = 65521
for n in (3, 4, 5):
    cg = iso.coxeter_gens(n)
    for lam in Partitions(n):
        lam = tuple(int(x) for x in lam)
        mats = iso.specht_matrices(lam, p)
        d = mats[0].shape[0]
        mT = [A.T.copy() for A in mats]
        # BFS over S_n: rho(sigma), rho'(sigma) built from words
        ident = tuple(range(1, n + 1))
        rho = {ident: np.eye(d, dtype=np.int64)}; rhoT = {ident: np.eye(d, dtype=np.int64)}
        todo = [ident]
        while todo:
            s = todo.pop()
            for t, gt in enumerate(cg):
                s2 = tuple(gt[s[m] - 1] for m in range(n))       # s_t o s
                A, B = mats[t] @ rho[s] % p, mT[t] @ rhoT[s] % p
                if s2 not in rho:
                    rho[s2], rhoT[s2] = A, B; todo.append(s2)
                else:
                    assert (rho[s2] == A).all() and (rhoT[s2] == B).all()
        assert len(rho) == factorial(n)
        for s in rho:
            inv = [0] * n
            for m in range(n):
                inv[s[m] - 1] = m + 1
            assert (rhoT[s] == rho[tuple(inv)].T).all()
            assert ((rhoT[s].T @ rho[s]) % p == np.eye(d, dtype=np.int64)).all()
print('(4a) transposed Coxeter matrices give rho*(sigma) = rho(sigma^-1)^T on all of S_n, n = 3, 4, 5, all lambda')

# (4b) brute-force pairing on the permutation module of S_4 on 2-subsets x extra orbit (coset actions)
from ctpair import generators
n = 4
GA = generators(1, n, 1)
orbs = iso.orbits(GA, n)
where = {b: (oi, pi) for oi, o in enumerate(orbs) for pi, b in enumerate(o[0])}
idx = {a: i for i, a in enumerate(GA)}
N = len(GA)
rnd = random.Random(3)
perms = list(itertools.permutations(range(1, n + 1)))
cg = iso.coxeter_gens(n)
nchk = 0
for lam in Partitions(n):
    lam = tuple(int(x) for x in lam)
    mats = iso.specht_matrices(lam, p)
    d = mats[0].shape[0]
    mT = [A.T.copy() for A in mats]
    ident = tuple(range(1, n + 1))
    rho = {ident: np.eye(d, dtype=np.int64)}
    todo = [ident]
    while todo:
        s = todo.pop()
        for t, gt in enumerate(cg):
            s2 = tuple(gt[s[m] - 1] for m in range(n))
            if s2 not in rho:
                rho[s2] = mats[t] @ rho[s] % p; todo.append(s2)
    P = iso.Projector(orbs, lam, p)
    vec = {k: rnd.randrange(1, p) for k in rnd.sample(GA, min(9, N))}
    it = sorted((where[k], v) for k, v in vec.items())
    X = P.project([(np.array([w[0] for w, _ in it], dtype=np.int64), np.array([w[1] for w, _ in it], dtype=np.int64),
                    np.array([v for _, v in it], dtype=np.int64))])
    # v*_{o,f} as explicit element of V (x) V_lam^*: dict generator -> functional (length d vector)
    for oi, orb in enumerate(orbs):
        Phi = iso.orbit_data(orb, mT, p)            # |o| x d x k
        for f in range(Phi.shape[2]):
            vstar = {b: Phi[bi, :, f] for bi, b in enumerate(orb[0])}
            # invariance of v* under every sigma: functional at sigma(b) must be rho*(sigma) functional at b
            for s in perms:
                inv = [0] * n
                for m in range(n):
                    inv[s[m] - 1] = m + 1
                rs = rho[tuple(inv)].T % p
                for b in orb[0]:
                    assert ((rs @ vstar[b]) % p == vstar[iso.relabel(b, s, n)]).all()
            for i in range(d):
                # z_i = sum_sigma sigma(vec) (x) rho(sigma) e_i, paired with v*
                tot = 0
                for s in perms:
                    col = rho[s][:, i]
                    for k, c in vec.items():
                        k2 = iso.relabel(k, s, n)
                        if k2 in vstar:
                            tot += c * int(vstar[k2] @ col % p)
                assert tot % p == int(factorial(n)) * int(X[i, P.offsets[oi] + f]) % p
                nchk += 1
print('(4b) brute-force <z_i, v*_{o,f}> == n! * Projector entry, and S_n-invariance of every v*_{o,f}:', nchk, 'entries, generators', N)
print('ALL PASS')
