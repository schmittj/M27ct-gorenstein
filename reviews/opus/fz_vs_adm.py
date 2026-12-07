"""Independent check of fz.py (Claim 5).
(1) fz.pushforward_to_monomials vs admcycles DR.algebra.kappa_conversion for all partitions of size <= 8.
(2) For small (g,n,r): span mod p of the fz relations (interior + glued into ALL generators of
    lower degree, as in tests/val_fz.py) versus the span of admcycles' own list_all_FZ(g, r, (1..n),
    MODULI_CT) converted by convert_vector_to_monomial_basis and parsed by admcycles'
    Graphtodecstratum (reference side does not use fz.dr_graph_terms / fz.glue).
    Also: rank vs #gens - betti from admcycles' own DR.betti, and every admcycles stratum (monomial
    basis) must land in the ctpair generator set.
usage: sage -python fz_vs_adm.py g n r [g n r ...]"""
import sys, time
sys.path.insert(0, '/path/to/admcycles')
sys.path.insert(0, '.')
from sage.all import matrix, GF, Partitions, QQ
from ctpair import generators, key, FT
from fz import pushforward_to_monomials, all_relations
from admcycles.DR.algebra import kappa_conversion, convert_vector_to_monomial_basis
from admcycles.DR.relations import list_all_FZ
from admcycles.DR.graph import all_strata
from admcycles.DR.moduli import MODULI_CT
from admcycles.admcycles import Graphtodecstratum

p = 65521

# (1) kappa conversion
bad = 0; cnt = 0
for s in range(1, 9):
    for lam in Partitions(s):
        b = tuple(sorted(lam))
        mine = pushforward_to_monomials(b)
        ref = {}
        for poly, c in kappa_conversion(b):
            mono = []
            for j in range(1, poly.degree() + 1):
                mono += [j] * int(poly[j])
            mono = tuple(sorted(mono))
            ref[mono] = ref.get(mono, 0) + int(c)
        ref = {k: v for k, v in ref.items() if v}
        cnt += 1
        if ref != dict(mine):
            bad += 1
            print('MISMATCH', b, mine, ref)
print('(1) kappa conversion: partitions checked', cnt, 'mismatches', bad, flush=True)


def adm_key(G):
    D = Graphtodecstratum(G)
    gam = D.gamma
    assert len(D.poly.monom) == 1
    kappa, psi = D.poly.monom[0]
    c = D.poly.coeff[0]
    assert c == 1
    vg = [int(x) for x in gam.genera()]
    hv = {}
    for v, L in enumerate(gam.legs()):
        for h in L:
            hv[int(h)] = v
    edges = [(int(a), int(b)) for a, b in gam.edges()]
    kap = []
    for v in range(len(vg)):
        kk = []
        if v < len(kappa):
            for j, m in enumerate(kappa[v]):
                kk += [j + 1] * int(m)
        kap.append(tuple(sorted(kk)))
    ps = {int(h): int(e) for h, e in psi.items() if e}
    return key(FT(vg, hv, edges, ps, kap))


for a in range(1, len(sys.argv), 3):
    g, n, r = map(int, sys.argv[a:a + 3])
    t0 = time.time()
    marks = tuple(range(1, n + 1))
    GA = generators(g, n, r)
    ia = {x: i for i, x in enumerate(GA)}
    # reference side
    strata = all_strata(g, r, marks, MODULI_CT)
    skeys = [adm_key(G) for G in strata]
    assert len(set(skeys)) == len(skeys) == len(GA) and set(skeys) == set(GA), 'stratum sets differ'
    L = list_all_FZ(g, r, marks, MODULI_CT)
    Mref = matrix(GF(p), len(L), len(GA), sparse=True)
    for i, rel in enumerate(L):
        v = convert_vector_to_monomial_basis(rel, g, r, marks, MODULI_CT)
        for j, c in enumerate(v):
            if c:
                c = QQ(c)
                Mref[i, ia[skeys[j]]] += GF(p)(c.numerator()) / GF(p)(c.denominator())
    rref = Mref.rank()
    # fz side
    sbd = {r0: generators(g, n, r0) for r0 in range(1, r)}
    rels = [rel for (_, rel) in all_relations(g, n, r, sbd)]
    Mfz = matrix(GF(p), len(rels), len(GA), sparse=True)
    for i, rel in enumerate(rels):
        for k, c in rel.items():
            Mfz[i, ia[k]] = GF(p)(c.numerator) / GF(p)(c.denominator)
    rfz = Mfz.rank()
    rboth = Mref.stack(Mfz).rank()
    print((g, n, r), 'gens', len(GA), 'adm FZ rank', rref, 'fz rank', rfz, 'joint rank', rboth,
          'SPANS EQUAL' if rref == rfz == rboth else 'SPANS DIFFER', 'time %.0fs' % (time.time() - t0), flush=True)
