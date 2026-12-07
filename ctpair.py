r"""
lambda_g-pairing of decorated boundary strata of compact type (pure Python, exact arithmetic).

Generators: [Gamma, gamma] = xi_{Gamma *}(gamma), Gamma a stable tree of genus g with markings
1..n, gamma a monomial in kappa classes (Arbarello-Cornalba convention, kappa_a =
pi_*(psi^{a+1}), as in admcycles) at vertices and psi classes at half-edges and markings.

Pairing: <a, b> = int_{Mbar_{g,n}} a * b * lambda_g.

Formula used (Graber-Pandharipande product of strata, organised from the A side).  For
a = [A, alpha]:

  [A,alpha] * [B,beta] = sum over tuples (Gamma_u)_{u in V(A)} of isomorphism classes of stable
     trees Gamma_u of genus g(u) whose legs are the (labelled) half-edges of A at u,
     with weight prod_u 1/|Aut(Gamma_u)|; let Gamma = A with every u replaced by Gamma_u;
     sum over subsets C of E(A) ("common edges"); E_B = (new edges) u C; B' = Gamma/(E(A) - C);
     sum over decorations beta' of B' with (B', beta') isomorphic to (B, beta),
     with weight |Aut(B', beta')|;
     xi_{Gamma *}( alpha|_Gamma * beta'|_Gamma * prod_{e in C} (-psi_h - psi_h') ).

Restriction to Gamma: psi_h -> psi_h; kappa_a at a vertex u -> sum of kappa_a(v) over the
vertices v of Gamma lying over u.  lambda_g restricts to the product of lambda_{g(v)} on a
tree.  Vertex integrals: int_{Mbar_{g,n}} lambda_g psi^a = binom(2g-3+n; a) * b_g, and kappa
classes are removed by the forgetful pushforward formula.

Data structures
  nested tree  (g, marks, children)           undecorated, rooted at vertex with smallest leg
  FT (flat tree)  see class below             decorated, half-edges have integer ids
  key             canonical nested tuple of a decorated tree, rooted at marking 1
"""
from itertools import combinations, product
from math import factorial
from fractions import Fraction
from collections import Counter
from functools import lru_cache

# ----------------------------------------------------------------------------------------
# undecorated rooted trees with labelled legs
# ----------------------------------------------------------------------------------------


def canon(node):
    g, marks, ch = node
    return (g, tuple(sorted(marks)), tuple(sorted(canon(c) for c in ch)))


def aut(node):
    """order of the automorphism group (fixing all legs) of a nested tree"""
    r = 1
    for c, m in Counter(node[2]).items():
        r *= factorial(m) * aut(c) ** m
    return r


def _subsets(k):
    for j in range(k + 1):
        yield from combinations(range(k), j)


def _degenerations(node, anchor, isroot=True):
    g, marks, ch = node
    out = set()
    movable = [m for m in marks if not (isroot and m == anchor)]
    fixed = [m for m in marks if (isroot and m == anchor)]
    for gw in range(g + 1):
        for ms in _subsets(len(movable)):
            wm = tuple(movable[i] for i in ms)
            vm = tuple(fixed + [movable[i] for i in range(len(movable)) if i not in ms])
            for cs in _subsets(len(ch)):
                wc = tuple(ch[i] for i in cs)
                if 2 * gw - 2 + len(wm) + len(wc) + 1 <= 0:
                    continue
                vc = tuple(ch[i] for i in range(len(ch)) if i not in cs)
                if 2 * (g - gw) - 2 + len(vm) + len(vc) + 1 + (0 if isroot else 1) <= 0:
                    continue
                out.add(canon((g - gw, vm, vc + ((gw, wm, wc),))))
    for i, c in enumerate(ch):
        for c2 in _degenerations(c, anchor, False):
            out.add(canon((g, marks, ch[:i] + (c2,) + ch[i + 1:])))
    return out


@lru_cache(maxsize=None)
def trees(g, legs, k):
    """sorted list of all isomorphism classes of stable trees of genus g with leg set ``legs``
    (a sorted tuple of distinct integers, nonempty) and exactly k edges, as nested trees"""
    assert legs and tuple(sorted(legs)) == legs
    if k == 0:
        return [(g, legs, ())] if 2 * g - 2 + len(legs) > 0 else []
    s = set()
    for t in trees(g, legs, k - 1):
        s |= _degenerations(t, legs[0])
    return sorted(s)


# ----------------------------------------------------------------------------------------
# flat decorated trees
# ----------------------------------------------------------------------------------------

class FT:
    """vg[v] genus; hv[h] vertex of half-edge/leg h; edges list of (h, h'); psi {h: e>0};
    kap[v] sorted tuple of kappa indices (with repetition) at v.  Legs are the half-edges
    not occurring in an edge."""
    __slots__ = ('vg', 'hv', 'edges', 'psi', 'kap')

    def __init__(self, vg, hv, edges, psi=None, kap=None):
        self.vg = list(vg)
        self.hv = dict(hv)
        self.edges = list(edges)
        self.psi = dict(psi or {})
        self.kap = list(kap) if kap is not None else [()] * len(self.vg)

    def halfedges_at(self):
        res = [[] for _ in self.vg]
        for h in sorted(self.hv):
            res[self.hv[h]].append(h)
        return res

    def legs(self):
        inedge = {h for e in self.edges for h in e}
        return sorted(h for h in self.hv if h not in inedge)

    def degree(self):
        return len(self.edges) + sum(self.psi.values()) + sum(sum(k) for k in self.kap)


def flat_from_nested(node, first_id=1000):
    """flat tree from an undecorated nested tree; new half-edges get ids first_id, ..."""
    vg, hv, edges = [], {}, []
    cnt = [first_id]

    def rec(nd, ph):
        v = len(vg)
        vg.append(nd[0])
        for m in nd[1]:
            assert m not in hv and not (first_id <= m < first_id + 1000), 'leg label collides with new half-edge ids'
            hv[m] = v
        if ph is not None:
            hv[ph] = v
        for c in nd[2]:
            a, b = cnt[0], cnt[0] + 1
            cnt[0] += 2
            hv[a] = v
            edges.append((a, b))
            rec(c, b)
    rec(node, None)
    return FT(vg, hv, edges)


def _rooted(T):
    """adjacency helper: for each vertex the list of (own half-edge, other half-edge, other vertex)"""
    adj = [[] for _ in T.vg]
    for (a, b) in T.edges:
        adj[T.hv[a]].append((a, b, T.hv[b]))
        adj[T.hv[b]].append((b, a, T.hv[a]))
    return adj


def key(T):
    """canonical form of the decorated tree T (complete isomorphism invariant, as all
    legs are distinct and the root is the vertex carrying the smallest leg)"""
    adj = _rooted(T)
    legs = T.legs()
    at = [[] for _ in T.vg]
    for m in legs:
        at[T.hv[m]].append((m, T.psi.get(m, 0)))
    psi = T.psi

    def rec(v, parent_h):
        ch = []
        for (a, b, w) in adj[v]:
            if a == parent_h:
                continue
            ch.append((psi.get(a, 0), psi.get(b, 0), rec(w, b)))
        ch.sort()
        return (T.vg[v], tuple(at[v]), tuple(T.kap[v]), tuple(ch))
    return rec(T.hv[legs[0]], None)


def key_aut(k):
    """order of the automorphism group of the decorated tree with canonical form k"""
    r = 1
    for c, m in Counter(k[3]).items():
        r *= factorial(m) * key_aut(c[2]) ** m
    return r


def flat_from_key(k, first_id=1000):
    vg, hv, edges, psi, kap = [], {}, [], {}, []
    cnt = [first_id]

    def rec(nd, ph):
        v = len(vg)
        vg.append(nd[0])
        kap.append(tuple(nd[2]))
        for (m, e) in nd[1]:
            hv[m] = v
            if e:
                psi[m] = e
        if ph is not None:
            hv[ph] = v
        for (ea, eb, c) in nd[3]:
            a, b = cnt[0], cnt[0] + 1
            cnt[0] += 2
            hv[a] = v
            if ea:
                psi[a] = ea
            if eb:
                psi[b] = eb
            edges.append((a, b))
            rec(c, b)
    rec(k, None)
    return FT(vg, hv, edges, psi, kap)


# ----------------------------------------------------------------------------------------
# decorations and generators
# ----------------------------------------------------------------------------------------

@lru_cache(maxsize=None)
def partitions(d, maxpart=None):
    """partitions of d into parts >= 1, as sorted (increasing) tuples"""
    if maxpart is None:
        maxpart = d
    if d == 0:
        return ((),)
    res = []
    for p in range(min(d, maxpart), 0, -1):
        for rest in partitions(d - p, p):
            res.append(tuple(sorted(rest + (p,))))
    return tuple(res)


@lru_cache(maxsize=None)
def compositions(d, k):
    """all k-tuples of nonnegative integers with sum d"""
    if k == 0:
        return ((),) if d == 0 else ()
    return tuple((i,) + c for i in range(d + 1) for c in compositions(d - i, k - 1))


def vertex_decorations(d, halfedges):
    """all (kappa tuple, psi dict) of total degree d at a vertex with the given half-edges"""
    res = []
    for dk in range(d + 1):
        for kp in partitions(dk):
            for comp in compositions(d - dk, len(halfedges)):
                res.append((kp, {h: e for h, e in zip(halfedges, comp) if e}))
    return res


def decorations(T, d, cap=True):
    """all decorations (kap list, psi dict) of total degree d on the undecorated flat tree T.
    If cap, the degree at each vertex v is at most 2 g(v) - 3 + n(v) (classes of higher
    degree vanish on the compact type locus)."""
    H = T.halfedges_at()
    nv = len(T.vg)
    caps = [2 * T.vg[v] - 3 + len(H[v]) if cap else d for v in range(nv)]
    out = []
    for dist in compositions(d, nv):
        if any(dist[v] > caps[v] for v in range(nv)):
            continue
        choices = [vertex_decorations(dist[v], H[v]) for v in range(nv)]
        for ch in product(*choices):
            psi = {}
            for (_, ps) in ch:
                psi.update(ps)
            out.append(([c[0] for c in ch], psi))
    return out


def generators(g, n, r, cap=True):
    """sorted list of canonical keys of all decorated compact type strata of degree r"""
    legs = tuple(range(1, n + 1))
    res = set()
    for e in range(r + 1):
        for nd in trees(g, legs, e):
            T = flat_from_nested(nd)
            for (kap, psi) in decorations(T, r - e, cap):
                res.add(key(FT(T.vg, T.hv, T.edges, psi, kap)))
    return sorted(res)


# ----------------------------------------------------------------------------------------
# vertex integrals
# ----------------------------------------------------------------------------------------

_BG = {0: Fraction(1), 1: Fraction(1, 24), 2: Fraction(7, 5760), 3: Fraction(31, 967680)}
# b_g = int_{Mbar_{g,1}} psi^{2g-2} lambda_g = (2^{2g-1}-1)/2^{2g-1} |B_{2g}|/(2g)!   (g >= 1)


def _lambda_psi(g, N, exps):
    """int_{Mbar_{g,N}} lambda_g prod psi_i^{e_i}; exps lists the nonzero exponents"""
    D = 2 * g - 3 + N
    if D < 0 or sum(exps) != D or len(exps) > N:
        return Fraction(0)
    r = factorial(D)
    for e in exps:
        r //= 1  # keep integer type; division done below
    den = 1
    for e in exps:
        den *= factorial(e)
    return _BG[g] * (r // den)


@lru_cache(maxsize=None)
def vertex_integral(g, n, psis, kappas):
    """int_{Mbar_{g,n}} lambda_g * prod psi^{psis} * prod kappa_{kappas}.
    psis: sorted tuple of the nonzero psi exponents (at distinct markings);
    kappas: sorted tuple of kappa indices (>= 1) with repetition."""
    return _F(g, n, psis, kappas, ())


@lru_cache(maxsize=None)
def _F(g, n, psis, K, b):
    # integral of lambda_g psi^psis kappa_K R(b), where R(b) = pi_*(prod psi_{n+j}^{b_j+1})
    # recursion: kappa_k R(b) = R(b + [k]) - sum_j R(b with b_j += k)
    if not K:
        return _lambda_psi(g, n + len(b), psis + tuple(x + 1 for x in b))
    k, rest = K[0], K[1:]
    val = _F(g, n, psis, rest, tuple(sorted(b + (k,))))
    for j in range(len(b)):
        val -= _F(g, n, psis, rest, tuple(sorted(b[:j] + (b[j] + k,) + b[j + 1:])))
    return val


# ----------------------------------------------------------------------------------------
# integral over a tree of a product of psi's, distributed kappas and excess classes
# ----------------------------------------------------------------------------------------

def tree_integral(vg, nval, psi_at, kappa_factors, excess):
    """int over prod_v Mbar_{g_v, nval_v} of lambda * prod psi * prod (sum of kappas) * prod excess.

    psi_at: {half-edge: (vertex, exponent)}; kappa_factors: list of (vertices, index a),
    meaning the factor sum_{v in vertices} kappa_a(v); excess: list of ((h, v), (h', v'))
    meaning the factor (-psi_h - psi_h')."""
    nv = len(vg)
    D = [2 * vg[v] - 3 + nval[v] for v in range(nv)]
    deg = [0] * nv
    pe = {}
    for h, (v, e) in psi_at.items():
        pe[h] = e
        deg[v] += e
    if any(deg[v] > D[v] for v in range(nv)):
        return Fraction(0)
    hvert = {h: v for h, (v, e) in psi_at.items()}
    kl = [[] for _ in range(nv)]
    total = Fraction(0)
    nk = len(kappa_factors)
    nf = nk + len(excess)

    def finish():
        if deg != D:
            return Fraction(0)
        byv = [[] for _ in range(nv)]
        for h, e in pe.items():
            if e:
                byv[hvert[h]].append(e)
        r = Fraction(1)
        for v in range(nv):
            r *= vertex_integral(vg[v], nval[v], tuple(sorted(byv[v])), tuple(sorted(kl[v])))
            if not r:
                break
        return r

    def rec(i):
        nonlocal total
        if i == nf:
            total += finish() * (-1) ** len(excess)
            return
        if i < nk:
            verts, a = kappa_factors[i]
            for v in verts:
                if deg[v] + a <= D[v]:
                    deg[v] += a
                    kl[v].append(a)
                    rec(i + 1)
                    kl[v].pop()
                    deg[v] -= a
        else:
            for (h, v) in excess[i - nk]:
                if deg[v] + 1 <= D[v]:
                    deg[v] += 1
                    old = pe.get(h, 0)
                    pe[h] = old + 1
                    hvert[h] = v
                    rec(i + 1)
                    pe[h] = old
                    deg[v] -= 1
    rec(0)
    return total


# ----------------------------------------------------------------------------------------
# rows of the pairing matrix
# ----------------------------------------------------------------------------------------

def blowups(A, jmax):
    """all (Gamma, over, weight, new_edges): Gamma an undecorated flat tree obtained from A
    by replacing each vertex u by a tree with j_u edges, sum j_u <= jmax; half-edge ids of A
    are kept; over[v] = u; weight = prod 1/|Aut|; new_edges = number of new edges (they
    come last in Gamma.edges, after the edges of A in their original order)."""
    H = A.halfedges_at()
    nu = len(A.vg)
    res = []
    assert all(h < 100000 for h in A.hv), 'half-edge ids of A must be < 100000 (namespace of new edges)'
    for js in product(range(jmax + 1), repeat=nu):
        if sum(js) > jmax:
            continue
        opts = [trees(A.vg[u], tuple(H[u]), js[u]) for u in range(nu)]
        if any(not o for o in opts):
            continue
        for choice in product(*opts):
            vg, hv, over, newedges = [], {}, [], []
            w = Fraction(1)
            nid = 100000
            for u, nd in enumerate(choice):
                w /= aut(nd)
                sub = flat_from_nested(nd, nid)
                nid += 2 * len(sub.edges) + 2
                off = len(vg)
                vg.extend(sub.vg)
                over.extend([u] * len(sub.vg))
                for h, v in sub.hv.items():
                    hv[h] = v + off
                newedges.extend(sub.edges)
            res.append((FT(vg, hv, list(A.edges) + newedges), over, w, len(newedges)))
    return res


def pairing_row(A, s, cap=True):
    """{key(b): <a, b>} over all generators b of degree s with nonzero pairing, where a is
    the decorated flat tree A.  (No assumption deg a + s = 2g-3+n is needed: other entries
    vanish for degree reasons.)"""
    row = {}
    eA = len(A.edges)
    for (Gam, over, w, j) in blowups(A, s):
        nv = len(Gam.vg)
        HG = Gam.halfedges_at()
        nval = [len(x) for x in HG]
        fibre = [[v for v in range(nv) if over[v] == u] for u in range(len(A.vg))]
        kfA = [(fibre[u], a) for u in range(len(A.vg)) for a in A.kap[u]]
        new = Gam.edges[eA:]
        for c in range(0, min(eA, s - j) + 1):
            for C in combinations(range(eA), c):
                Cs = set(C)
                # contract the edges of A not in C
                rep = list(range(nv))

                def find(x):
                    while rep[x] != x:
                        x = rep[x]
                    return x
                for i in range(eA):
                    if i not in Cs:
                        a_, b_ = Gam.edges[i]
                        ra, rb = find(Gam.hv[a_]), find(Gam.hv[b_])
                        rep[ra] = rb
                roots = sorted({find(v) for v in range(nv)})
                idx = {r_: i for i, r_ in enumerate(roots)}
                cls = [idx[find(v)] for v in range(nv)]
                Bedges = [Gam.edges[i] for i in C] + list(new)
                keep = {h for e in Bedges for h in e} | set(Gam.legs())
                Bvg = [0] * len(roots)
                for v in range(nv):
                    Bvg[cls[v]] += Gam.vg[v]
                Bhv = {h: cls[Gam.hv[h]] for h in keep}
                Bp = FT(Bvg, Bhv, Bedges)
                members = [[v for v in range(nv) if cls[v] == i] for i in range(len(roots))]
                excess = [((Gam.edges[i][0], Gam.hv[Gam.edges[i][0]]),
                           (Gam.edges[i][1], Gam.hv[Gam.edges[i][1]])) for i in C]
                for (kap, psi) in decorations(Bp, s - j - c, cap):
                    psi_at = {}
                    for h, e in A.psi.items():
                        psi_at[h] = (Gam.hv[h], e)
                    for h, e in psi.items():
                        psi_at[h] = (Gam.hv[h], psi_at.get(h, (0, 0))[1] + e)
                    kf = kfA + [(members[i], a) for i in range(len(roots)) for a in kap[i]]
                    val = tree_integral(Gam.vg, nval, psi_at, kf, excess)
                    if val:
                        kb = key(FT(Bvg, Bhv, Bedges, psi, kap))
                        row[kb] = row.get(kb, 0) + w * key_aut(kb) * val
    return {k: v for k, v in row.items() if v}
