"""Checks of the iso.py path at n = 7 (the target n), p = 65521:
 (H) Sage's Specht matrices have integer entries (iso.py reduces them with int(x) % p, which
     would silently truncate rationals); Hom dimensions between all lambda |- 7 of equal dimension
     (1 on the diagonal, 0 otherwise) -> irreducible, pairwise non-isomorphic (not checked in
     stage2.py, only in val_iso.py for n <= 5).
 (C) multiplicities m_lambda = number of columns of isotypic_block, vs the character formula
     m_lambda = 1/|G| sum_mu |C_mu| #Fix(sigma_mu) chi_lambda(mu), with chi from symmetric functions
     and #Fix counted with my own relabelling (sym_util), independent of iso.py.
 (R) full F_p rank of the pairing matrix (all rows, all generators) vs sum dim * rank of the
     compressed isotypic blocks built from representative rows only (exact stage2 code path).
Usage: sage -python iso7.py g n r [g n r ...]"""
import sys, time
sys.path.insert(0, '.')
sys.path.insert(0, './reviews/opus')
import numpy as np
from sage.all import (SymmetricGroupRepresentation, Partition, Partitions, ZZ, QQ, matrix, GF,
                      SymmetricFunctions, factorial, Permutation)
from ctpair import generators, pairing_row, flat_from_key
import iso
from sym_util import relabel_key

p = 65521
args = list(map(int, sys.argv[1:]))
cases = [tuple(args[i:i + 3]) for i in range(0, len(args), 3)]
ns = sorted({c[1] for c in cases})
Sym = SymmetricFunctions(QQ)
s_, p_ = Sym.schur(), Sym.powersum()
for n in ns:
    lams = [tuple(l) for l in Partitions(n)]
    mats = {}
    for lam in lams:
        rep = SymmetricGroupRepresentation(Partition(lam), 'specht')
        for i in range(1, n):
            perm = list(range(1, n + 1)); perm[i - 1], perm[i] = perm[i], perm[i - 1]
            M = rep(perm)
            assert all(x in ZZ for x in M.list()), ('non-integer Specht entry', lam)
        mats[lam] = iso.specht_matrices(lam, p)
    t0 = time.time()
    for l1 in lams:
        for l2 in lams:
            if mats[l1][0].shape[0] == mats[l2][0].shape[0]:
                h = iso.hom_dim(mats[l1], mats[l2], p)
                assert h == (1 if l1 == l2 else 0), (l1, l2, h)
    print('n =', n, ': Specht entries integral, Coxeter relations ok, Hom dims ok for',
          len(lams), 'partitions (%.0fs)' % (time.time() - t0), flush=True)

for (g, n, r) in cases:
    s = 2 * g - 3 + n - r
    t0 = time.time()
    GA, GB = generators(g, n, r), generators(g, n, s)
    oA, oB = iso.orbits(GA, n), iso.orbits(GB, n)
    # (C) character check of multiplicities in V_s
    lams = [tuple(l) for l in Partitions(n)]
    fix = {}
    for mu in Partitions(n):
        # permutation of cycle type mu as a list sig (m -> sig[m-1])
        sig, start = [0] * n, 1
        for part in mu:
            cyc = list(range(start, start + part))
            for j, m in enumerate(cyc):
                sig[m - 1] = cyc[(j + 1) % part]
            start += part
        fix[tuple(mu)] = sum(1 for b in GB if relabel_key(b, sig) == b)
    mult_char = {}
    for lam in lams:
        tot = 0
        for mu in Partitions(n):
            chi = s_(Partition(lam)).scalar(p_(Partition(mu)))
            csize = factorial(n) / Partition(mu).aut()
            tot += csize * fix[tuple(mu)] * chi
        mult_char[lam] = ZZ(tot / factorial(n))
    # (R) full rank
    rows_all = {a: pairing_row(flat_from_key(a), s) for a in GA}
    ib = {b: i for i, b in enumerate(GB)}
    M = matrix(GF(p), len(GA), len(GB), sparse=True)
    for i, a in enumerate(GA):
        for b, v in rows_all[a].items():
            M[i, ib[b]] = GF(p)(v.numerator) / GF(p)(v.denominator)
    full = M.rank()
    where = {b: (oi, pi) for oi, o in enumerate(oB) for pi, b in enumerate(o[0])}
    srows = []
    for o in oA:
        it = sorted((where[b], v) for b, v in rows_all[o[0][0]].items())
        srows.append((np.array([w[0] for w, _ in it], dtype=np.int64),
                      np.array([w[1] for w, _ in it], dtype=np.int64),
                      np.array([v.numerator % p * pow(v.denominator, -1, p) % p for _, v in it],
                               dtype=np.int64)))
    tot, bad = 0, 0
    parts = []
    for lam in lams:
        Mb, d = iso.isotypic_block(srows, oA, oB, lam, p, True)
        rk = matrix(GF(p), Mb).rank() if Mb.size else 0
        m = Mb.shape[1]   # (a compressed block can have 0 rows but m > 0 columns)
        if m != mult_char[lam]:
            bad += 1
            print('MULT MISMATCH', lam, m, mult_char[lam])
        tot += d * rk
        parts.append((lam, m, rk))
    print((g, n, r, s), 'gens', len(GA), len(GB), 'orbits', len(oA), len(oB), 'full rank', full,
          'isotypic sum', tot, 'mult mismatches', bad,
          'OK' if (full == tot and not bad) else 'FAIL', '%.0fs' % (time.time() - t0), flush=True)
    print('   (lam, mult, rank):', parts, flush=True)
