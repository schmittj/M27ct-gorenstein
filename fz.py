r"""
3-spin (Faber-Zagier / Pixton) relations on M_{g,n}^ct in the generators of ctpair.

The only input taken from admcycles is the *interior* relation of Pixton's formula on a
single moduli space M_{g2,d}^ct with distinct markings: FZ_coeff(num, param, g2, r, markings,
MODULI_CT) for all strata num.  Strata of the DR module carry kappa decorations in the
pushforward basis R(b) = pi_*(prod psi^{b_j+1}) = sum over set partitions of b of
prod_{blocks B} (|B|-1)! kappa_{sum B}; they are converted to kappa monomials here.
All relations used here are then obtained by gluing interior relations into an undecorated
vertex of a decorated stratum (done here with our own tree code).
"""
from functools import lru_cache
from fractions import Fraction
from ctpair import FT, key, flat_from_key


@lru_cache(maxsize=None)
def pushforward_to_monomials(b):
    """R(b) as {sorted tuple of kappa indices: coefficient}"""
    if not b:
        return {(): 1}
    k, rest = b[-1], b[:-1]
    res = {}
    # R(rest + [k]) = kappa_k R(rest) + sum_j R(rest with rest_j += k)
    for mono, c in pushforward_to_monomials(rest).items():
        m2 = tuple(sorted(mono + (k,)))
        res[m2] = res.get(m2, 0) + c
    for j in range(len(rest)):
        b2 = tuple(sorted(rest[:j] + (rest[j] + k,) + rest[j + 1:]))
        for mono, c in pushforward_to_monomials(b2).items():
            res[mono] = res.get(mono, 0) + c
    return res


def dr_graph_terms(G):
    """the class of a DR-module Graph (tree, distinct markings) as [(key, coeff)] in the
    monomial kappa basis"""
    from itertools import product
    M = G.M
    nv = M.nrows() - 1
    vg, hv, edges, psi, sig = [], {}, [], {}, []
    for i in range(1, nv + 1):
        P = M[i, 0]
        vg.append(int(P[0]))
        s = []
        for j in range(1, P.degree() + 1):
            s.extend([j] * int(P[j]))
        sig.append(tuple(s))
    nid = 1000
    for j in range(1, M.ncols()):
        mark = int(M[0, j])
        inc = [i for i in range(1, nv + 1) if M[i, j] != 0]
        if mark:
            assert len(inc) == 1 and M[inc[0], j][0] == 1
            hv[mark] = inc[0] - 1
            if M[inc[0], j][1]:
                psi[mark] = int(M[inc[0], j][1])
            assert M[inc[0], j].degree() <= 1
        else:
            assert len(inc) == 2, 'not a tree (loop)'
            hs = []
            for i in inc:
                assert M[i, j][0] == 1 and M[i, j].degree() <= 1
                hv[nid] = i - 1
                if M[i, j][1]:
                    psi[nid] = int(M[i, j][1])
                hs.append(nid)
                nid += 1
            edges.append(tuple(hs))
    assert len(edges) == nv - 1
    res = {}
    for choice in product(*[list(pushforward_to_monomials(s).items()) for s in sig]):
        c = 1
        for (_, cc) in choice:
            c *= cc
        k = key(FT(vg, hv, edges, psi, [m for (m, _) in choice]))
        res[k] = res.get(k, 0) + c
    return list(res.items())


def interior_relations(g2, d, r, verbose=False):
    """list of interior 3-spin relations of M_{g2,d}^ct in degree r, each a dict {key: coeff}
    (keys with legs 1..d), one for each parameter of FZ_param_list"""
    from admcycles.DR.graph import all_strata, num_strata
    from admcycles.DR.relations import FZ_param_list, FZ_coeff
    from admcycles.DR.moduli import MODULI_CT
    marks = tuple(range(1, d + 1))
    if 3 * r - g2 - 1 < 0:
        return []
    strata = all_strata(g2, r, marks, MODULI_CT)
    terms = [dr_graph_terms(G) for G in strata]
    rels = []
    for param in FZ_param_list(3 * r - g2 - 1, marks):
        rel = {}
        for num in range(len(strata)):
            c = FZ_coeff(num, param, g2, r, marks, MODULI_CT)
            if c:
                c = Fraction(int(c.numerator()), int(c.denominator()))
                for k, cc in terms[num]:
                    rel[k] = rel.get(k, 0) + c * cc
        rel = {k: v for k, v in rel.items() if v}
        if rel:
            rels.append(rel)
    return rels


def good_vertices(T):
    """vertices of the decorated flat tree T without kappa and without psi at their half-edges"""
    H = T.halfedges_at()
    return [v for v in range(len(T.vg)) if not T.kap[v] and not any(T.psi.get(h) for h in H[v])]


def glue(T, v, rel):
    """glue the relation rel (on M_{g(v), n(v)}, legs 1..d identified in increasing order with
    the sorted half-edges of T at v) into vertex v of T; returns {key: coeff}"""
    H = T.halfedges_at()[v]
    assert not T.kap[v] and not any(T.psi.get(h) for h in H), 'vertex must be undecorated'
    others = [u for u in range(len(T.vg)) if u != v]
    newidx = {u: i for i, u in enumerate(others)}
    base_vg = [T.vg[u] for u in others]
    base_kap = [T.kap[u] for u in others]
    base_hv = {h: newidx[u] for h, u in T.hv.items() if u != v}
    res = {}
    off = len(others)
    for k, c in rel.items():
        S = flat_from_key(k, first_id=500000)
        f = lambda h: H[h - 1] if h <= len(H) else h
        hv = dict(base_hv)
        for h, u in S.hv.items():
            hv[f(h)] = u + off
        psi = dict(T.psi)
        for h, e in S.psi.items():
            psi[f(h)] = psi.get(f(h), 0) + e
        kk = key(FT(base_vg + S.vg, hv, list(T.edges) + [(f(a), f(b)) for a, b in S.edges],
                    psi, base_kap + S.kap))
        res[kk] = res.get(kk, 0) + c
    return {k: x for k, x in res.items() if x}


def all_relations(g, n, r, strata_by_degree, interior=None):
    """generator: relations of M_{g,n}^ct in degree r as dicts.  strata_by_degree[r0] = list of
    keys of the decorated strata of degree r0 (1 <= r0 < r) into which interior relations are
    glued (all generators, or orbit representatives).  Yields (label, relation)."""
    if interior is None:
        interior = {}

    def inter(g2, d, rr):
        if (g2, d, rr) not in interior:
            interior[g2, d, rr] = interior_relations(g2, d, rr)
        return interior[g2, d, rr]
    for i, rel in enumerate(inter(g, n, r)):
        yield (('int', i), rel)
    for r0 in range(1, r):
        for kG in strata_by_degree[r0]:
            T = flat_from_key(kG)
            H = T.halfedges_at()
            for v in good_vertices(T):
                g2, d = T.vg[v], len(H[v])
                if 3 * (r - r0) < g2 + 1 or 2 * g2 - 3 + d < r - r0:
                    continue
                for i, rel in enumerate(inter(g2, d, r - r0)):
                    yield ((kG, v, i), glue(T, v, rel))
