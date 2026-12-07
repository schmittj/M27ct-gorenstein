"""Independent brute-force reference for G(a,b) = int a*b*lambda_g, using the SYMMETRIC
Graber-Pandharipande formula literally:

   [A,alpha][B,beta] = sum_{Gamma} 1/|Aut Gamma| sum_{(f_A,f_B) generic}
                       xi_Gamma_*( f_A^* alpha * f_B^* beta * prod_{e in E_A cap E_B} (-psi-psi') )

Gamma runs over ALL isomorphism classes of stable trees (own bottom-up enumerator, not
ctpair.trees), an A-structure is (subset S of E(Gamma), isomorphism Gamma/(E-S) -> A) found by
brute-force backtracking, Aut(Gamma) by the same backtracking, vertex integrals by an own
recursion (pi^*kappa_a = kappa_a - psi^a) with b_g from Bernoulli numbers.
Nothing from ctpair is used here; keys are only parsed (own parser).
"""
import sys
from fractions import Fraction
from math import factorial, comb
from itertools import combinations, product
from functools import lru_cache

# ---------------------------------------------------------------- vertex integrals


def bernoulli(m):
    B = [Fraction(0)] * (m + 1)
    B[0] = Fraction(1)
    for k in range(1, m + 1):
        B[k] = -sum(comb(k + 1, j) * B[j] for j in range(k)) / (k + 1)
    return B[m]


@lru_cache(maxsize=None)
def bg(g):
    if g == 0:
        return Fraction(1)
    return Fraction(2 ** (2 * g - 1) - 1, 2 ** (2 * g - 1)) * abs(bernoulli(2 * g)) / factorial(2 * g)


@lru_cache(maxsize=None)
def vint(g, n, exps, kappas):
    """exps: tuple of length n; kappas: tuple"""
    if not kappas:
        D = 2 * g - 3 + n
        if D < 0 or sum(exps) != D:
            return Fraction(0)
        r = factorial(D)
        for e in exps:
            r //= factorial(e)
        return bg(g) * r
    a1, rest = kappas[0], kappas[1:]
    tot = Fraction(0)
    m = len(rest)
    for mask in range(1 << m):
        add = sum(rest[i] for i in range(m) if mask >> i & 1)
        kk = tuple(rest[i] for i in range(m) if not mask >> i & 1)
        tot += (-1) ** bin(mask).count('1') * vint(g, n + 1, tuple(sorted(exps + (a1 + 1 + add,))), kk)
    return tot

# ---------------------------------------------------------------- own tree enumeration


def set_partitions(items):
    items = list(items)
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for k in range(len(rest) + 1):
        for cmb in combinations(rest, k):
            remaining = [x for x in rest if x not in cmb]
            for sp in set_partitions(remaining):
                yield [[first] + list(cmb)] + sp


def _dist(total, k):
    if k == 0:
        if total == 0:
            yield ()
        return
    for i in range(total + 1):
        for r in _dist(total - i, k - 1):
            yield (i,) + r


def _gen(g, marks, k, extra, need):
    """yields (with repetitions) all canonical nested trees (g0, marks0, children) of total genus g,
    mark set ``marks``, k edges, the root having ``extra`` further half-edges; if need is not
    None the root must carry the mark ``need``"""
    for g0 in range(g + 1):
        for j in range(len(marks) + 1):
            for M0 in combinations(marks, j):
                if need is not None and need not in M0:
                    continue
                rest = [m for m in marks if m not in M0]
                for sp in set_partitions(rest):
                    nb = len(sp)
                    for nch in range(nb, k + 1):
                        if 2 * g0 - 2 + len(M0) + nch + extra <= 0:
                            continue
                        for gd in _dist(g - g0, nch):
                            for kd in _dist(k - nch, nch):
                                opts = []
                                for i in range(nch):
                                    mk = tuple(sorted(sp[i])) if i < nb else ()
                                    o = subtrees(gd[i], mk, kd[i], 1)
                                    if not o:
                                        break
                                    opts.append(sorted(o))
                                else:
                                    for ch in product(*opts):
                                        yield (g0, tuple(sorted(M0)), tuple(sorted(ch)))


@lru_cache(maxsize=None)
def subtrees(g, marks, k, extra):
    return frozenset(_gen(g, marks, k, extra, None))


def top_trees(g, legs, k):
    """set of all stable trees of genus g with leg set legs and k edges, rooted at the vertex
    carrying legs[0] (not cached)"""
    return set(_gen(g, tuple(legs), k, 0, legs[0]))


def mytrees(g, n, k):
    return sorted(top_trees(g, tuple(range(1, n + 1)), k))

# ---------------------------------------------------------------- flat trees, isomorphisms


class Tr:
    """V: list of (genus, frozenset marks); E: list of (u, v); kap[v] tuple;
    psiL {mark: e}; psiE {(edge index, endpoint vertex): e}"""

    def __init__(self):
        self.V, self.E, self.kap, self.psiL, self.psiE = [], [], [], {}, {}


def from_nested(nd):
    T = Tr()

    def rec(x, par):
        i = len(T.V)
        T.V.append((x[0], frozenset(x[1])))
        T.kap.append(())
        if par is not None:
            T.E.append((par, i))
        for c in x[2]:
            rec(c, i)
    rec(nd, None)
    return T


def from_key(k):
    """parse a ctpair key (g, ((mark, psi),..), kappas, ((psi_parent_side, psi_child_side, child),..))"""
    T = Tr()

    def rec(x, par, pe):
        i = len(T.V)
        T.V.append((x[0], frozenset(m for m, _ in x[1])))
        T.kap.append(tuple(x[2]))
        for m, e in x[1]:
            if e:
                T.psiL[m] = e
        if par is not None:
            j = len(T.E)
            T.E.append((par, i))
            if pe[0]:
                T.psiE[(j, par)] = pe[0]
            if pe[1]:
                T.psiE[(j, i)] = pe[1]
        for (ea, eb, c) in x[3]:
            rec(c, i, (ea, eb))
    rec(k, None, None)
    return T


def isos(V1, E1, V2, E2):
    """all bijections pi (list) of vertices with V1[i] == V2[pi[i]] mapping edges onto edges"""
    n = len(V1)
    if n != len(V2) or len(E1) != len(E2):
        return []
    S2 = {frozenset(e) for e in E2}
    adj1 = [[] for _ in range(n)]
    for a, b in E1:
        adj1[a].append(b)
        adj1[b].append(a)
    res = []
    pi = [None] * n
    used = [False] * n

    def rec(i):
        if i == n:
            res.append(list(pi))
            return
        for j in range(n):
            if used[j] or V1[i] != V2[j]:
                continue
            if any(pi[w] is not None and frozenset((pi[w], j)) not in S2 for w in adj1[i]):
                continue
            pi[i] = j
            used[j] = True
            rec(i + 1)
            pi[i] = None
            used[j] = False
    rec(0)
    return res


def contract(G, S):
    """contract the edges of G not in S (S tuple of edge indices).  Returns (cls, V', E')
    where cls[v] = class index, E' lists (c1, c2) for the edges in S (same order)."""
    n = len(G.V)
    rep = list(range(n))

    def find(x):
        while rep[x] != x:
            x = rep[x]
        return x
    Ss = set(S)
    for i, (a, b) in enumerate(G.E):
        if i not in Ss:
            rep[find(a)] = find(b)
    roots = sorted({find(v) for v in range(n)})
    idx = {r: i for i, r in enumerate(roots)}
    cls = [idx[find(v)] for v in range(n)]
    Vp = []
    for c in range(len(roots)):
        mem = [v for v in range(n) if cls[v] == c]
        Vp.append((sum(G.V[v][0] for v in mem), frozenset().union(*[G.V[v][1] for v in mem])))
    Ep = [(cls[G.E[i][0]], cls[G.E[i][1]]) for i in S]
    return cls, Vp, Ep


def structures(G, A):
    """all A-structures on G: list of (S, pullback) with pullback = (psi dict on half-edges of
    G keyed ('L', m) / ('E', i, v), list of kappa factors (vertex list, index))"""
    out = []
    eA = len(A.E)
    tgt = sorted((g, sorted(m)) for g, m in A.V)
    for S in combinations(range(len(G.E)), eA):
        cls, Vp, Ep = contract(G, S)
        if sorted((g, sorted(m)) for g, m in Vp) != tgt:
            continue
        for pi in isos(Vp, Ep, A.V, A.E):
            psi = {('L', m): e for m, e in A.psiL.items()}
            emap = {frozenset(e): j for j, e in enumerate(A.E)}
            for pos, i in enumerate(S):
                c1, c2 = Ep[pos]
                j = emap[frozenset((pi[c1], pi[c2]))]
                for v in G.E[i]:
                    e = A.psiE.get((j, pi[cls[v]]), 0)
                    if e:
                        psi[('E', i, v)] = e
            kf = []
            for c in range(len(Vp)):
                mem = [v for v in range(len(G.V)) if cls[v] == c]
                for a in A.kap[pi[c]]:
                    kf.append((mem, a))
            out.append((S, psi, kf))
    return out


def integrate(G, psi, kfs, excess_edges):
    """int over prod_v Mbar_{g_v,n_v} of lambda * psi monomial * prod(sum kappa) * prod(-psi-psi')"""
    nv = len(G.V)
    hat = [[('L', m) for m in sorted(G.V[v][1])] for v in range(nv)]
    hv = {}
    for v in range(nv):
        for h in hat[v]:
            hv[h] = v
    for i, (a, b) in enumerate(G.E):
        hat[a].append(('E', i, a))
        hat[b].append(('E', i, b))
        hv[('E', i, a)] = a
        hv[('E', i, b)] = b
    D = [2 * G.V[v][0] - 3 + len(hat[v]) for v in range(nv)]
    tot = Fraction(0)
    kchoices = [mem for mem, _ in kfs]
    echoices = [[('E', i, G.E[i][0]), ('E', i, G.E[i][1])] for i in excess_edges]
    for kc in product(*kchoices):
        kl = [[] for _ in range(nv)]
        for v, (_, a) in zip(kc, kfs):
            kl[v].append(a)
        for ec in product(*echoices):
            ex = dict(psi)
            for h in ec:
                ex[h] = ex.get(h, 0) + 1
            deg = [sum(kl[v]) for v in range(nv)]
            for h, e in ex.items():
                deg[hv[h]] += e
            if deg != D:
                continue
            r = Fraction(1)
            for v in range(nv):
                r *= vint(G.V[v][0], len(hat[v]), tuple(sorted(ex.get(h, 0) for h in hat[v])),
                          tuple(sorted(kl[v])))
                if not r:
                    break
            tot += r * (-1) ** len(excess_edges)
    return tot


_GAM = {}


def gammas(g, n, k):
    if (g, n, k) not in _GAM:
        res = []
        for nd in mytrees(g, n, k):
            G = from_nested(nd)
            res.append((G, len(isos(G.V, G.E, G.V, G.E))))
        _GAM[(g, n, k)] = res
    return _GAM[(g, n, k)]


def pairing(ka, kb, g, n):
    A, B = from_key(ka), from_key(kb)
    eA, eB = len(A.E), len(B.E)
    tot = Fraction(0)
    for k in range(max(eA, eB), eA + eB + 1):
        for (G, au) in gammas(g, n, k):
            sA = structures(G, A)
            if not sA:
                continue
            sB = structures(G, B)
            for (SA, pA, kA) in sA:
                for (SB, pB, kB) in sB:
                    if len(set(SA) | set(SB)) != k:
                        continue
                    psi = dict(pA)
                    for h, e in pB.items():
                        psi[h] = psi.get(h, 0) + e
                    common = sorted(set(SA) & set(SB))
                    tot += integrate(G, psi, kA + kB, common) / au
    return tot
