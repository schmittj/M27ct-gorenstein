"""Checks around Claim 4 / iso.py (run with sage -python).
 A. n = 7, p = 65521 (and a second prime): the Specht matrices used in production
    (iso.specht_matrices) satisfy the Coxeter relations (asserted inside), have End = F_p and
    Hom = 0 between different lambda -- computed with an OWN Hom solver (Kronecker form), and
    compared with iso.hom_dim; sum of dim^2 = 7!; p is prime.
 B. small (g,n,r): for every orbit and lambda, dim of the fixed space found by iso.orbit_data
    equals (1/|Stab|) sum_{h in Stab} chi_lambda(h) with Stab found by brute force over all n!
    permutations using an own relabelling of keys and Sage's character table; and every
    v_{o,w} is invariant under all n! permutations (own action, rho(sigma) from Sage directly).
 C. small (g,n,r): rank(G * P_lambda) = dim(lambda) * rank(block_lambda), where P_lambda is the
    central idempotent (d/n!) sum chi(sigma) sigma acting on columns via the own relabelling.
Usage: t_rep.py A | B g n r | C g n r"""
import sys, time
from itertools import permutations
sys.path.insert(0, '.')
import numpy as np
from sage.all import matrix, GF, Partitions, is_prime, SymmetricGroupRepresentation, Partition, identity_matrix, QQ, factorial
import ctpair
import iso


def myrelabel(k, perm):
    """independent relabelling on canonical keys (perm: dict), re-rooted at marking 1"""
    V, E = [], []

    def flat(nd, parent, pe):
        i = len(V)
        V.append((nd[0], tuple(sorted((perm[m], e) for (m, e) in nd[1])), nd[2]))
        if parent is not None:
            E.append((parent, i, pe[0], pe[1]))
        for (ea, eb, c) in nd[3]:
            flat(c, i, (ea, eb))
    flat(k, None, None)
    adj = {i: [] for i in range(len(V))}
    for (u, v, ea, eb) in E:
        adj[u].append((v, ea, eb))
        adj[v].append((u, eb, ea))
    root = [i for i in range(len(V)) if any(m == 1 for m, _ in V[i][1])][0]

    def build(i, par):
        ch = sorted((ea, eb, build(j, i)) for (j, ea, eb) in adj[i] if j != par)
        return (V[i][0], V[i][1], V[i][2], tuple(ch))
    return build(root, None)


def own_hom_dim(mA, mB, p):
    F = GF(p)
    dA, dB = mA[0].shape[0], mB[0].shape[0]
    blocks = []
    for A, B in zip(mA, mB):
        A_, B_ = matrix(F, A), matrix(F, B)
        # X A = B X, vec row-major: (I_dB (x) A^T - B (x) I_dA) vec(X) = 0
        blocks.append(identity_matrix(F, dB).tensor_product(A_.transpose()) - B_.tensor_product(identity_matrix(F, dA)))
    M = blocks[0].stack(blocks[1]) if len(blocks) > 1 else blocks[0]
    for b in blocks[2:]:
        M = M.stack(b)
    return dA * dB - M.rank()


mode = sys.argv[1]
if mode == 'A':
    n = 7
    for p in (65521, 65519, 32749):
        if not is_prime(p):
            print(p, 'is not prime, skipped')
            continue
        lams = [tuple(l) for l in Partitions(n)]
        irr = {l: iso.specht_matrices(l, p) for l in lams}
        assert sum(irr[l][0].shape[0] ** 2 for l in lams) == factorial(n)
        bad = 0
        for l1 in lams:
            for l2 in lams:
                h = own_hom_dim(irr[l1], irr[l2], p)
                h2 = iso.hom_dim(irr[l1], irr[l2], p)
                if h != (1 if l1 == l2 else 0) or h != h2:
                    bad += 1
                    print('BAD', l1, l2, h, h2)
        print('p =', p, 'prime; n = 7: 15 Specht modules, Coxeter relations ok, sum dim^2 = 5040,',
              'Hom dims (own solver and iso.hom_dim) = delta: failures', bad, flush=True)
else:
    g, n, r = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    p = 65521
    s = 2 * g - 3 + n - r
    GA, GB = ctpair.generators(g, n, r), ctpair.generators(g, n, s)
    oA, oB = iso.orbits(GA, n), iso.orbits(GB, n)
    perms = [dict(zip(range(1, n + 1), q)) for q in permutations(range(1, n + 1))]
    lams = [tuple(l) for l in Partitions(n)]
    if mode == 'B':
        bad = cnt = 0
        reps = {l: SymmetricGroupRepresentation(Partition(l), 'specht') for l in lams}
        F = GF(p)
        chi = {l: [QQ(reps[l]([q[i] for i in range(1, n + 1)]).trace()) for q in perms] for l in lams}
        cg = iso.coxeter_gens(n)
        for orb in oB + (oA if r != s else []):
            x = orb[0][0]
            # orbit closed under all perms and equal to the brute-force orbit
            img = [myrelabel(x, q) for q in perms]
            if set(img) != set(orb[0]):
                bad += 1
                print('ORBIT MISMATCH', x)
            stab = [j for j, y in enumerate(img) if y == x]
            if len(stab) * len(orb[0]) != len(perms):
                bad += 1
                print('ORBIT-STABILISER MISMATCH', x)
            for l in lams:
                mats = iso.specht_matrices(l, p)
                Phi = iso.orbit_data(orb, mats, p)
                k = Phi.shape[2]
                m = sum(chi[l][j] for j in stab) / len(stab)
                cnt += 1
                if k != m:
                    bad += 1
                    print('FIXED SPACE DIM MISMATCH', x, l, k, m)
                # full invariance of v = sum_i e_{pts[i]} (x) Phi[i] under the Coxeter generators acting
                # by the OWN relabelling on points and by the production matrices on V_lambda
                pos = {y: i for i, y in enumerate(orb[0])}
                for t, gperm in enumerate(cg):
                    q = dict(zip(range(1, n + 1), gperm))
                    for i, y in enumerate(orb[0]):
                        i2 = pos[myrelabel(y, q)]
                        if ((mats[t] @ Phi[i] - Phi[i2]) % p).any():
                            bad += 1
        print((g, n, r, s), 'orbits', len(oB) + (len(oA) if r != s else 0), 'fixed-space checks', cnt, 'failures', bad, flush=True)
    else:
        F = GF(p)
        t0 = time.time()
        ib = {b: i for i, b in enumerate(GB)}
        rows_all = {a: ctpair.pairing_row(ctpair.flat_from_key(a), s) for a in GA}
        M = matrix(F, len(GA), len(GB))
        for i, a in enumerate(GA):
            for b, v in rows_all[a].items():
                M[i, ib[b]] = F(v.numerator) / F(v.denominator)
        full = M.rank()
        reps_k = [o[0][0] for o in oA]
        # permutation action on columns (own relabelling): sigma e_b = e_{sigma b}
        imgs = [np.array([ib[myrelabel(b, q)] for b in GB]) for q in perms]
        tot = 0
        bad = 0
        Mn = np.array([[int(x) for x in rw] for rw in M.rows()], dtype=np.int64)
        for l in lams:
            rep = SymmetricGroupRepresentation(Partition(l), 'specht')
            d = rep([i for i in range(1, n + 1)]).nrows()
            # G * P_lambda, P = d/n! sum chi(sigma) sigma  (chi real, class function, sigma^-1 ~ sigma)
            acc = np.zeros_like(Mn)
            for q, im in zip(perms, imgs):
                c = int(rep([q[i] for i in range(1, n + 1)]).trace()) % p
                if c:
                    # (G sigma)[a, b] = G[a, sigma b]
                    acc = (acc + c * Mn[:, im]) % p
            rkP = matrix(F, acc).rank()
            rk, m, d2 = iso.isotypic_rank(rows_all, reps_k, oB, l, p)
            tot += d * rk
            ok = (rkP == d * rk and d == d2)
            bad += not ok
            print('  lambda', l, 'dim', d, 'mult', m, 'block rank', rk, 'rank(G P_lambda)', rkP, 'OK' if ok else 'FAIL', flush=True)
        print((g, n, r, s), 'gens', len(GA), len(GB), 'full rank', full, 'sum dim*rank', tot, 'failures', bad + (full != tot),
              '%.0fs' % (time.time() - t0), flush=True)
