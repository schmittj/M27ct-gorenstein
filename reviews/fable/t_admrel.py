"""Round 2: are the vectors of fz.all_relations relations of R^r(M_{g,n}^ct) according to the
admcycles main module?  Reference side does not use fz.dr_graph_terms / DR Graph parsing:
each key is converted by an own routine to a StableGraph + decstratum (monomial kappas), and
  (A) TautologicalClass.is_zero(moduli='ct') must hold for every relation (admcycles' own FZ
      machinery and basis conversion), with negative controls (perturbed relations, single
      generators),
  (B) rank of the fz relations = #generators - dim R^r(M^ct) (TautologicalRing.dimension),
  (C) [optional, tiny cases] the full Gram matrix <a,b> = int a b lambda_g computed with
      admcycles products is orthogonal to every relation and rank(Gram) + rank(rels) = #gens.
usage: t_admrel.py ADMPATH g n r [gram] [maxrels]
"""
import sys, time, random
ADM = sys.argv[1]
sys.path.insert(0, ADM); sys.path.insert(0, '.')
from sage.all import QQ, matrix, GF
import admcycles
assert admcycles.__file__.startswith(ADM), admcycles.__file__
from admcycles import StableGraph, lambdaclass, TautologicalRing
from admcycles.admcycles import decstratum, set_online_lookup_default
set_online_lookup_default(False)
from ctpair import generators
from fz import all_relations

g, n, r = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
gram = len(sys.argv) > 5 and sys.argv[5] == 'gram'
maxrels = int(sys.argv[6]) if len(sys.argv) > 6 else 10 ** 9


def to_adm(k):
    # own conversion from the nested key (not via flat_from_key)
    vg, legs, edges, psi, kap = [], [], [], {}, []
    cnt = [50]

    def rec(nd, ph):
        v = len(vg); vg.append(nd[0]); legs.append([]); kap.append(nd[2])
        if ph is not None:
            legs[v].append(ph)
        for (m, e) in nd[1]:
            legs[v].append(m)
            if e:
                psi[m] = e
        for (ea, eb, c) in nd[3]:
            a, b = cnt[0], cnt[0] + 1; cnt[0] += 2
            legs[v].append(a); edges.append((a, b))
            if ea:
                psi[a] = ea
            if eb:
                psi[b] = eb
            rec(c, b)
    rec(k, None)
    gr = StableGraph(vg, legs, edges)
    kl = []
    for v in range(len(vg)):
        m = max(kap[v], default=0)
        kl.append([kap[v].count(i) for i in range(1, m + 1)])
    return decstratum(gr, kappa=kl, psi=psi).to_tautological_class()


t0 = time.time()
GA = generators(g, n, r)
ia = {a: i for i, a in enumerate(GA)}
sbd = {r0: generators(g, n, r0) for r0 in range(1, r)}
rels = list(all_relations(g, n, r, sbd))
R = TautologicalRing(g, n)
Rct = TautologicalRing(g, n, moduli='ct')
dimR = Rct.dimension(r)
p = 65521
M = matrix(GF(p), len(rels), len(GA), sparse=True)
for i, (_, rel) in enumerate(rels):
    for k, c in rel.items():
        M[i, ia[k]] = GF(p)(c.numerator) / GF(p)(c.denominator)
rk = M.rank()
print((g, n, r), 'gens', len(GA), 'fz relations', len(rels), 'rank', rk, '#gens - dim R^r(ct) [admcycles] =', len(GA) - dimR,
      'OK' if rk == len(GA) - dimR else 'FAIL', flush=True)
okB = rk == len(GA) - dimR

cls = {}
def C(k):
    if k not in cls:
        cls[k] = to_adm(k)
    return cls[k]

rnd = random.Random(99)
labels = {}
for lab, rel in rels:
    labels.setdefault('int' if lab[0] == 'int' else 'glue', []).append((lab, rel))
todo = []
for kind in sorted(labels):
    L = labels[kind]
    todo += L if len(L) <= maxrels else rnd.sample(L, maxrels)
nbad = 0
t1 = time.time()
for lab, rel in todo:
    c = sum((QQ(x.numerator) / QQ(x.denominator)) * C(k) for k, x in rel.items())
    if not c.is_zero(moduli='ct'):
        nbad += 1
        print('NOT A RELATION:', lab, flush=True)
print('  (A) relations tested with admcycles is_zero(ct):', len(todo), '(interior %d, glued %d available)' % (len(labels.get('int', [])), len(labels.get('glue', []))),
      'failures', nbad, '%.0fs' % (time.time() - t1), flush=True)
# negative controls
ctrl = 0; ctrl_bad = 0
for lab, rel in rnd.sample(todo, min(6, len(todo))):
    ks = sorted(rel)
    k0 = rnd.choice(ks)
    c = sum((QQ(x.numerator) / QQ(x.denominator)) * C(k) for k, x in rel.items()) + C(k0)
    # perturbing the coefficient of k0: this is a relation iff the generator k0 itself is zero on M^ct
    z1 = c.is_zero(moduli='ct'); z0 = C(k0).is_zero(moduli='ct')
    ctrl += 1
    if z1 != z0:
        ctrl_bad += 1
    # replace k0 by a different random generator with the same coefficient
    k1 = rnd.choice(GA)
    c2 = sum((QQ(x.numerator) / QQ(x.denominator)) * C(k) for k, x in rel.items()) + C(k1) - C(k0)
    z2 = c2.is_zero(moduli='ct'); z3 = (C(k1) - C(k0)).is_zero(moduli='ct')
    ctrl += 1
    if z2 != z3:
        ctrl_bad += 1
    print('  control: perturbed relation zero?', z1, '(generator zero?', z0, ');  swapped zero?', z2, '(difference zero?', z3, ')', flush=True)
print('  negative controls', ctrl, 'inconsistent', ctrl_bad, flush=True)
okC = True
if gram:
    s = 2 * g - 3 + n - r
    GB = generators(g, n, s)
    lam = lambdaclass(g, g, n)
    t2 = time.time()
    Gm = matrix(QQ, len(GB), len(GA))
    Lb = [to_adm(b) * lam for b in GB]
    for j, a in enumerate(GA):
        ca = C(a)
        for i in range(len(GB)):
            Gm[i, j] = (Lb[i] * ca).evaluate()
    MQ = matrix(QQ, len(rels), len(GA))
    for i, (_, rel) in enumerate(rels):
        for k, c in rel.items():
            MQ[i, ia[k]] = QQ(c.numerator) / QQ(c.denominator)
    prod = Gm * MQ.transpose()
    rG = Gm.rank()
    okC = prod.is_zero() and rG <= dimR
    print('  (C) admcycles Gram', Gm.dimensions(), 'rank', rG, 'dim R', dimR, 'rank rels', MQ.rank(), 'Gram * rels^T == 0:', prod.is_zero(),
          'rank(G)+rank(rels) = #gens:', rG + MQ.rank() == len(GA), '%.0fs' % (time.time() - t2), flush=True)
print((g, n, r), 'RESULT', 'PASS' if (okB and nbad == 0 and ctrl_bad == 0 and okC) else 'FAIL', 'total %.0fs' % (time.time() - t0), flush=True)
assert okB and nbad == 0 and ctrl_bad == 0 and okC
