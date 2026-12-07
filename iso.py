r"""
Isotypic decomposition of the S_n-equivariant pairing matrix.

V_r = permutation module on generators of degree r, phi: V_s -> V_r, phi(e_b) = sum_a G(a,b) e_a.
For an irreducible representation rho: S_n -> GL(V_lam) over F_p (p > n), the space
(V (x) V_lam)^{S_n} has the basis  v_{o,w} = sum_{b in o} e_b (x) rho(sigma_b) w  (o an orbit with
representative x_o, sigma_b x_o = b, w in a basis of V_lam^{Stab(x_o)}), and
rank(phi) = sum_lam dim(V_lam) * rank(phi (x) 1 restricted to (V_s (x) V_lam)^{S_n}).
The coordinate of (phi (x) 1) v_{o,w} at e_{x'} (x' an orbit representative in V_r) is
sum_{b in o} G(x', b) rho(sigma_b) w.  The matrix of these coordinates is what we build here.
"""
import numpy as np
from ctpair import flat_from_key, key, FT


def relabel(k, g, n):
    """apply the permutation g (tuple, marking m -> g[m-1]) to the decorated tree with key k"""
    T = flat_from_key(k)
    f = lambda h: g[h - 1] if h <= n else h
    return key(FT(T.vg, {f(h): v for h, v in T.hv.items()}, [(f(a), f(b)) for a, b in T.edges],
                  {f(h): e for h, e in T.psi.items()}, T.kap))


def coxeter_gens(n):
    res = []
    for i in range(n - 1):
        g = list(range(1, n + 1))
        g[i], g[i + 1] = g[i + 1], g[i]
        res.append(tuple(g))
    return res


def orbits(gens_list, n):
    """decompose a list of keys into S_n-orbits.  Returns list of orbits; each orbit is
    (points, words, nontree): points[0] is the representative; words[i] = (j, t) meaning
    points[i] = s_t points[j] (BFS tree; words[0] = None); nontree = list of (i, t, i2) with
    s_t points[i] = points[i2] not a tree edge."""
    cg = coxeter_gens(n)
    todo = set(gens_list)
    res = []
    for x in gens_list:
        if x not in todo:
            continue
        pts, words, nontree = [x], [None], []
        pos = {x: 0}
        i = 0
        while i < len(pts):
            for t, g in enumerate(cg):
                y = relabel(pts[i], g, n)
                if y not in pos:
                    pos[y] = len(pts)
                    pts.append(y)
                    words.append((i, t))
                else:
                    nontree.append((i, t, pos[y]))
            i += 1
        for y in pts:
            todo.remove(y)
        res.append((pts, words, nontree))
    return res


def specht_matrices(lam, p):
    """matrices (numpy int64 mod p) of the Coxeter generators s_1..s_{n-1} on the Specht
    module of lam; the Coxeter relations are verified here."""
    from sage.all import SymmetricGroupRepresentation, Partition
    n = sum(lam)
    rep = SymmetricGroupRepresentation(Partition(lam), 'specht')
    mats = []
    for i in range(1, n):
        perm = list(range(1, n + 1))
        perm[i - 1], perm[i] = perm[i], perm[i - 1]
        M = rep(perm)
        mats.append(np.array([[int(x) % p for x in row] for row in M.rows()], dtype=np.int64).reshape(M.nrows(), M.ncols()))
    d = mats[0].shape[0] if mats else 1
    I = np.eye(d, dtype=np.int64)
    for i, A in enumerate(mats):
        assert ((A @ A) % p == I).all()
        for j in range(i + 1, len(mats)):
            B = mats[j]
            if j == i + 1:
                assert ((A @ B % p) @ A % p == (B @ A % p) @ B % p).all()
            else:
                assert (A @ B % p == B @ A % p).all()
    return mats


def hom_dim(matsA, matsB, p):
    """dimension of {X : X A_i = B_i X for all i} over F_p"""
    from sage.all import matrix, GF
    dA, dB = matsA[0].shape[0], matsB[0].shape[0]
    rows = []
    for A, B in zip(matsA, matsB):
        # X (dB x dA) flattened row-major: (X A - B X)[r, c]
        blk = np.zeros((dB * dA, dB * dA), dtype=np.int64)
        for r in range(dB):
            for c in range(dA):
                eq = r * dA + c
                for k in range(dA):
                    blk[eq, r * dA + k] += A[k, c]
                for k in range(dB):
                    blk[eq, k * dA + c] -= B[r, k]
        rows.append(blk % p)
    M = matrix(GF(p), np.vstack(rows))
    return dB * dA - M.rank()


def nullspace_mod(D, p):
    """basis (columns) of the right kernel of the integer matrix D mod p, as numpy array"""
    from sage.all import matrix, GF
    K = matrix(GF(p), D % p).right_kernel_matrix()
    return np.array([[int(x) for x in row] for row in K.rows()], dtype=np.int64).reshape(K.nrows(), D.shape[1]).T


def orbit_data(orb, mats, p):
    """for one orbit: Phi (array |o| x d x k) with Phi[i] = rho(sigma_i) W, where W is a basis
    of the fixed space of the stabiliser of the representative (k = its dimension)"""
    pts, words, nontree = orb
    d = mats[0].shape[0] if mats else 1
    assert d * (p - 1) ** 2 < 2 ** 62, 'int64 overflow: prime too large'
    R = np.zeros((len(pts), d, d), dtype=np.int64)
    R[0] = np.eye(d, dtype=np.int64)
    for i in range(1, len(pts)):
        j, t = words[i]
        R[i] = mats[t] @ R[j] % p
    W = np.eye(d, dtype=np.int64)
    for (i, t, i2) in nontree:
        if W.shape[1] == 0:
            break
        D = ((mats[t] @ R[i] - R[i2]) % p) @ W % p
        if D.any():
            W = W @ nullspace_mod(D, p) % p
    # final verification pass (W only shrank, so re-check all conditions)
    for (i, t, i2) in nontree:
        assert not (((mats[t] @ R[i] - R[i2]) % p) @ W % p).any()
    return (R @ W) % p


def isotypic_rank(rows, rep_keys, orbs_s, lam, p):
    """rank over F_p of the lam-block.  rows[x'] = {b: G(x', b)} for the representatives
    x' in rep_keys (of the orbits of V_r); orbs_s = orbits of the generators of degree s.
    Returns (rank, multiplicity m_lam of V_lam in V_s, dim V_lam)."""
    from sage.all import matrix, GF
    mats = specht_matrices(lam, p)
    d = mats[0].shape[0]
    cols = []
    for orb in orbs_s:
        Phi = orbit_data(orb, mats, p)          # |o| x d x k
        k = Phi.shape[2]
        if k == 0:
            continue
        pos = {b: i for i, b in enumerate(orb[0])}
        blk = np.zeros((len(rep_keys), d, k), dtype=np.int64)
        for ri, x in enumerate(rep_keys):
            acc = np.zeros((d, k), dtype=np.int64)
            for b, val in rows[x].items():
                i = pos.get(b)
                if i is not None:
                    c = val.numerator % p * pow(val.denominator, -1, p) % p
                    acc = (acc + c * Phi[i]) % p
            blk[ri] = acc
        cols.append(blk.reshape(len(rep_keys) * d, k))
    if not cols:
        return 0, 0, d
    M = np.hstack(cols)
    return matrix(GF(p), M).rank(), M.shape[1], d


def pivot_rows_mod(W, p):
    """indices I (len = number of columns) with W[I, :] invertible mod p (W of full column rank)"""
    from sage.all import matrix, GF
    I = list(matrix(GF(p), W % p).pivot_rows())
    assert len(I) == W.shape[1]
    return I


def isotypic_block(sparse_rows, orbs_r, orbs_s, lam, p, compress=True):
    """vectorised version of the block matrix of isotypic_rank.

    sparse_rows[i] = (oidx, pos, val): numpy int64 arrays describing the row G(x_i, .) of the
    representative x_i = orbs_r[i][0][0]: entry val (mod p) at the generator orbs_s[oidx][0][pos].
    Returns the integer matrix (numpy, mod p) whose rank is the rank of the lam-block, and
    dim V_lam.  If compress, the d coordinates of each row block are reduced to coordinates at
    pivot positions of the fixed space of the stabiliser of x_i (in which the block lies)."""
    import scipy.sparse as sp
    mats = specht_matrices(lam, p)
    d = mats[0].shape[0]
    nrep = len(orbs_r)
    assert max(len(o[0]) for o in orbs_s) * (p - 1) ** 2 < 2 ** 62, 'int64 overflow: prime too large'
    # group entries by column orbit
    allo = np.concatenate([r[0] for r in sparse_rows])
    allp = np.concatenate([r[1] for r in sparse_rows])
    allv = np.concatenate([r[2] for r in sparse_rows]) % p
    alli = np.concatenate([np.full(len(r[0]), i, dtype=np.int64) for i, r in enumerate(sparse_rows)])
    order = np.argsort(allo, kind='stable')
    allo, allp, allv, alli = allo[order], allp[order], allv[order], alli[order]
    bounds = np.searchsorted(allo, np.arange(len(orbs_s) + 1))
    cols = []
    for oi, orb in enumerate(orbs_s):
        Phi = orbit_data(orb, mats, p)
        k = Phi.shape[2]
        if k == 0:
            continue
        lo, hi = bounds[oi], bounds[oi + 1]
        A = sp.csr_matrix((allv[lo:hi], (alli[lo:hi], allp[lo:hi])), shape=(nrep, len(orb[0])), dtype=np.int64)
        blk = np.asarray(A @ Phi.reshape(len(orb[0]), d * k)) % p
        cols.append(blk.reshape(nrep * d, k))
    if not cols:
        return np.zeros((0, 0), dtype=np.int64), d
    M = np.hstack(cols)
    if compress:
        keep = []
        for i, orb in enumerate(orbs_r):
            W = orbit_data(orb, mats, p)[0]
            if W.shape[1]:
                keep.extend(i * d + j for j in pivot_rows_mod(W, p))
        M = M[keep, :]
    return M, d


class Projector:
    """Pairs S_n-symmetrised vectors with the invariant basis of the dual block.

    For a vector r in V (sparse: entries val at generators orbs[oidx][0][pos]) and the standard
    basis vectors e_i of V_lam, the invariant z_i = sum_sigma sigma(r (x) e_i) of V (x) V_lam is
    paired with the basis v*_{o,f} = sum_{b in o} e_b (x) rho*(sigma_b) f of (V (x) V_lam^*)^{S_n}
    (rho* = contragredient, f in a basis F_o of the fixed space of Stab(x_o) in V_lam^*):
        <z_i, v*_{o,f}> = n! * sum_{b in o} r[b] * (rho*(sigma_b) F_o)[i, f].
    project() returns these numbers without the factor n!, as a (len(rows)*d) x m matrix mod p.
    Its rank is a lower bound for the multiplicity of V_lam in the span of the S_n-orbits of
    the vectors r (the pairing between V (x) V_lam and V (x) V_lam^* is S_n-invariant)."""

    def __init__(self, orbs, lam, p):
        self.p = p
        mats = [A.T.copy() for A in specht_matrices(lam, p)]     # contragredient on Coxeter generators
        self.d = mats[0].shape[0]
        self.phis = []
        self.offsets = []
        m = 0
        for orb in orbs:
            Phi = orbit_data(orb, mats, p)
            self.offsets.append(m)
            m += Phi.shape[2]
            self.phis.append(Phi.reshape(len(orb[0]), self.d * Phi.shape[2]) if Phi.shape[2] else None)
        self.m = m
        self.sizes = [len(orb[0]) for orb in orbs]
        assert max(self.sizes) * (p - 1) ** 2 < 2 ** 62, 'int64 overflow: prime too large'

    def project(self, sparse_rows):
        import scipy.sparse as sp
        p, d = self.p, self.d
        n = len(sparse_rows)
        X = np.zeros((n * d, self.m), dtype=np.int64)
        if n == 0:
            return X
        allo = np.concatenate([r[0] for r in sparse_rows])
        allp = np.concatenate([r[1] for r in sparse_rows])
        allv = np.concatenate([r[2] for r in sparse_rows]) % p
        alli = np.concatenate([np.full(len(r[0]), i, dtype=np.int64) for i, r in enumerate(sparse_rows)])
        order = np.argsort(allo, kind='stable')
        allo, allp, allv, alli = allo[order], allp[order], allv[order], alli[order]
        uo, starts = np.unique(allo, return_index=True)
        ends = list(starts[1:]) + [len(allo)]
        for oi, lo, hi in zip(uo, starts, ends):
            Phi = self.phis[oi]
            if Phi is None:
                continue
            k = Phi.shape[1] // d
            A = sp.csr_matrix((allv[lo:hi], (alli[lo:hi], allp[lo:hi])), shape=(n, self.sizes[oi]), dtype=np.int64)
            blk = np.asarray(A @ Phi) % p
            X[:, self.offsets[oi]:self.offsets[oi] + k] = blk.reshape(n * d, k)
        return X


def plain_rank(M, p):
    """rank mod p by straightforward elimination (independent of Sage/LinBox)"""
    assert (p - 1) ** 2 < 2 ** 62, 'int64 overflow: prime too large'
    A = (M.astype(np.int64) % p).copy()
    nr, nc = A.shape
    rank = 0
    rowsleft = np.arange(nr)
    for c in range(nc):
        if rank == nr:
            break
        col = A[rank:, c]
        nzr = np.flatnonzero(col)
        if len(nzr) == 0:
            continue
        piv = rank + nzr[0]
        if piv != rank:
            A[[rank, piv]] = A[[piv, rank]]
        inv = pow(int(A[rank, c]), -1, p)
        A[rank] = A[rank] * inv % p
        below = np.flatnonzero(A[rank + 1:, c]) + rank + 1
        if len(below):
            A[below] = (A[below] - np.outer(A[below, c], A[rank])) % p
        rank += 1
        if not A[rank:].any():
            break
    return rank
