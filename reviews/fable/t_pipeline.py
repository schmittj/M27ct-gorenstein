"""Round 2: single-process emulation of the production relation pipeline on a small case, using the
production functions themselves (jobs/stage3a.work, jobs/stage3b.work, jobs/stage3c.do_lam) with the
same file formats, and comparing with independent expectations:
  - stage3a.work (chunked, per-parameter accumulation) == fz.interior_relations for every vertex type,
  - S_n-sorted parameters: orbits of their relations span the same space as all parameters,
  - stage3c.do_lam: relation rank == mult - pairing rank for every lambda, sum dim*(mult - rank) = known
    dim R^r(M^ct), and equals the rank of the uncompressed Projector matrix,
  - skipping a vertex type (as 1_8_3 in production) only lowers ranks.
No multiprocessing is used.  usage: t_pipeline.py ADMPATH CODEDIR WORKDIR g n r knowndim [skiptype]
"""
import sys, os, pickle, importlib, time
ADM, CODE, WORK = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
g, n, r, known = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
skip = sys.argv[8] if len(sys.argv) > 8 else None
sys.path.insert(0, ADM); sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, 'jobs'))
import numpy as np
from sage.all import matrix, GF, Partitions
import sage.all
from fractions import Fraction
from ctpair import generators, flat_from_key, pairing_row
import iso, fz
p = 65521
run1, run3 = os.path.join(WORK, 's1'), os.path.join(WORK, 's3')
for d_ in (run1, run3, os.path.join(run3, 'types'), os.path.join(run3, 'glued')):
    os.makedirs(d_, exist_ok=True)
assert not os.listdir(os.path.join(run3, 'glued')), 'work dir must be fresh'
t0 = time.time()
GA = generators(g, n, r)
O = iso.orbits(GA, n)
pickle.dump(O, open(os.path.join(run1, 'orbits274.pkl'), 'wb'))
where = {b: (oi, pi) for oi, o in enumerate(O) for pi, b in enumerate(o[0])}
low = {r0: [o[0][0] for o in iso.orbits(generators(g, n, r0), n)] for r0 in range(1, r)}
pickle.dump(low, open(os.path.join(run3, 'lowgens.pkl'), 'wb'))
print((g, n, r), 'generators', len(GA), 'orbits', len(O), 'low reps', {k: len(v) for k, v in low.items()}, flush=True)

# ---- stage3a (functions of the production file, no Pool)
os.chdir(run3)
sys.argv = ['stage3a.py', CODE, run1, '1']
s3a = importlib.import_module('stage3a')
from admcycles.DR.graph import all_strata
from admcycles.DR.relations import FZ_param_list
from admcycles.DR.moduli import MODULI_CT


def compute_type_serial(g2, d, rr, sorted_only=False, keymap=None, chunk=7):
    marks = tuple(range(1, d + 1))
    S = all_strata(g2, rr, marks, MODULI_CT)
    params = FZ_param_list(3 * rr - g2 - 1, marks)
    if sorted_only:
        params = [P for P in params if all(P[1][i][1] >= P[1][i + 1][1] for i in range(len(P[1]) - 1))]
    s3a.STATE.update(type=(g2, d, rr), S=S, params=params, keymap=keymap)
    rels = [dict() for _ in params]
    for i in range(0, len(S), chunk):          # same merging as compute_type
        out = s3a.work(range(i, min(i + chunk, len(S))))
        for pi, o in enumerate(out):
            for k, c in o.items():
                rels[pi][k] = rels[pi].get(k, 0) + c
    return [{k: c for k, c in rel.items() if c} for rel in rels]


types = set()
for r0, L in low.items():
    for kG in L:
        T = flat_from_key(kG)
        H = T.halfedges_at()
        for v in fz.good_vertices(T):
            g2, d = T.vg[v], len(H[v])
            if 3 * (r - r0) >= g2 + 1 and 2 * g2 - 3 + d >= r - r0:
                types.add((g2, d, r - r0))
print('vertex types', sorted(types), flush=True)
nt = 0
for (g2, d, rr) in sorted(types):
    rels = [x for x in compute_type_serial(g2, d, rr) if x]
    ref = fz.interior_relations(g2, d, rr)
    assert rels == ref, ('stage3a.work differs from fz.interior_relations', (g2, d, rr))
    if skip == '%d_%d_%d' % (g2, d, rr):
        print('  SKIPPING type', (g2, d, rr), flush=True)
        continue
    pickle.dump(rels, open('types/%d_%d_%d.pkl' % (g2, d, rr), 'wb'))
    nt += len(rels)
print('types: stage3a.work == fz.interior_relations for all', len(types), 'types; relations', nt, flush=True)
rels_sorted = compute_type_serial(g, n, r, sorted_only=True, keymap=where)
out = []
for rel in rels_sorted:
    it = sorted(rel.items())
    if it:
        out.append(([w[0] for w, _ in it], [w[1] for w, _ in it], [c.numerator for _, c in it], [c.denominator for _, c in it]))
pickle.dump(out, open('int274.pkl', 'wb'))
int_all = fz.interior_relations(g, n, r)
print('interior: sorted-parameter relations', len(out), 'all-parameter relations', len(int_all), flush=True)

# ---- stage3b
sys.argv = ['stage3b.py', CODE, run1, run3, '1']
s3b = importlib.import_module('stage3b')
s3b.r = r
tot = 0
for r0 in sorted(low, reverse=True):
    for idx in range(len(low[r0])):
        job, cnt = s3b.work((r0, idx))
        tot += cnt
print('glued relations', tot, flush=True)
# as in the __main__ block of stage3b (version of commit a8d9b7f): declared shard list, checked by stage3c
pickle.dump(sorted('%d_%05d.pkl' % (r0, idx) for r0 in low for idx in range(len(low[r0]))), open('glued_list.pkl', 'wb'))

# ---- expectations: pairing ranks per lambda (ctpair rows, iso.isotypic_block), uncompressed projector ranks
s = 2 * g - 3 + n - r
GB = generators(g, n, s)
oB = iso.orbits(GB, n)


def sparse(dct):
    it = sorted((where[k], v) for k, v in dct.items())
    return (np.array([w[0] for w, _ in it], dtype=np.int64), np.array([w[1] for w, _ in it], dtype=np.int64),
            np.array([v.numerator % p * pow(v.denominator, -1, p) % p for _, v in it], dtype=np.int64))


prow = [sparse(pairing_row(flat_from_key(o[0][0]), r)) for o in oB]
lams = [tuple(int(x) for x in l) for l in Partitions(n)]
PR = {}
allrel = [sparse(rel) for rel in int_all]
for fn in sorted(os.listdir('glued')):
    for x in pickle.load(open(os.path.join('glued', fn), 'rb')):
        allrel.append((np.array(x[1], dtype=np.int64), np.array(x[2], dtype=np.int64),
                       np.array([a % p * pow(b, -1, p) % p for a, b in zip(x[3], x[4])], dtype=np.int64)))
UNC = {}
for lam in lams:
    M, d = iso.isotypic_block(prow, oB, O, lam, p, False)
    rk = int(matrix(GF(p), M).rank()) if M.size else 0
    PR[lam] = (d, M.shape[1] if M.size else 0, rk)
    P = iso.Projector(O, lam, p)
    X = P.project(allrel)
    UNC[lam] = int(matrix(GF(p), X).rank()) if X.size else 0
pickle.dump(PR, open(os.path.join(WORK, 'pair_ranks.pkl'), 'wb'))
print('lower bound sum dim*pairing rank =', sum(d * rk for d, m, rk in PR.values()), 'known dim', known, flush=True)

# ---- stage3c.do_lam
sys.argv = ['stage3c.py', CODE, run1, run3, '1', str(p), os.path.join(WORK, 'pair_ranks.pkl')]
s3c = importlib.import_module('stage3c')
ub = 0; ok = True; mult = 0
for lam in lams:
    lam_, d, m, rk, target, nrel, t = s3c.do_lam(lam)
    ub += d * (m - rk); mult += d * m
    good = (rk == target) if not skip else (rk <= target)
    ok = ok and good and rk <= UNC[lam] and (m == PR[lam][1])
    if not skip:
        ok = ok and rk == UNC[lam]
    print('  lambda', lam, 'dim', d, 'mult', m, 'stage3c rank', rk, 'target', target, 'uncompressed (all params) rank', UNC[lam],
          'relations', nrel, 'OK' if good else 'BAD', flush=True)
assert mult == len(GA)
print((g, n, r), 'UPPER BOUND', ub, 'known dim', known, 'skip', skip,
      'PASS' if ok and (ub == known if not skip else ub >= known) else 'FAIL', 'total %.0fs' % (time.time() - t0), flush=True)
assert ok and (ub == known if not skip else ub >= known)
