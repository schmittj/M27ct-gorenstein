"""(2,7,4) relations, part a: interior 3-spin relations for all needed vertex types.
usage: python stage3a.py CODEDIR RUN1DIR NPROC
Writes lowgens.pkl (orbit representatives of generators of degree 1..3), types/<g>_<d>_<r>.pkl
(list of relations {key: Fraction} on M_{g,d}^ct, all parameters) and int274.pkl (interior
relations of (2,7,4) for S_7-sorted parameters, as (orbit idx, pos, num, den) lists)."""
import sys, os, time, pickle
if not __debug__:
    raise SystemExit('refusing to run with assertions disabled')
from fractions import Fraction
sys.path.insert(0, sys.argv[1])
run1, nproc = sys.argv[2], int(sys.argv[3])
SKIP = set(sys.argv[4].split(',')) if len(sys.argv) > 4 else set()   # types 'g_d_r' to postpone
from multiprocessing import Pool
from ctpair import generators, flat_from_key
from iso import orbits
from fz import dr_graph_terms, good_vertices
from admcycles.DR.graph import all_strata
from admcycles.DR import relations as DRrel
from admcycles.DR.relations import FZ_param_list, FZ_coeff
from admcycles.DR.moduli import MODULI_CT

import admcycles.DR.graph as _DRgraph, admcycles.DR.algebra as _DRalg
_expected = os.path.join(os.path.realpath(os.environ['G27_ADMCYCLES']), 'admcycles', 'DR')
for _m in (DRrel, _DRgraph, _DRalg):
    if os.path.dirname(os.path.realpath(_m.__file__)) != _expected:
        raise SystemExit('admcycles DR module loaded from an unexpected place: ' + _m.__file__)

STATE = {}

def clear_caches():
    for name in dir(DRrel):
        f = getattr(DRrel, name)
        if hasattr(f, 'clear_cache') and name.startswith('FZ_'):
            f.clear_cache()

def work(chunk):
    g2, d, r = STATE['type']
    S, params, keymap = STATE['S'], STATE['params'], STATE['keymap']
    marks = tuple(range(1, d + 1))
    out = [dict() for _ in params]
    for num in chunk:
        terms = None
        for pi, P in enumerate(params):
            c = FZ_coeff(num, P, g2, r, marks, MODULI_CT)
            if c:
                if terms is None:
                    terms = dr_graph_terms(S[num])
                    if keymap is not None:
                        terms = [(keymap[k], cc) for k, cc in terms]
                c = Fraction(int(c.numerator()), int(c.denominator()))
                o = out[pi]
                for k, cc in terms:
                    o[k] = o.get(k, 0) + c * cc
    clear_caches()
    return out

def compute_type(g2, d, r, sorted_only=False, keymap=None):
    marks = tuple(range(1, d + 1))
    S = all_strata(g2, r, marks, MODULI_CT)
    params = FZ_param_list(3 * r - g2 - 1, marks)
    if sorted_only:
        params = [P for P in params if all(P[1][i][1] >= P[1][i + 1][1] for i in range(len(P[1]) - 1))]
    STATE.update(type=(g2, d, r), S=S, params=params, keymap=keymap)
    cs = max(1, min(2000, len(S) // (4 * nproc) + 1))
    chunks = [range(i, min(i + cs, len(S))) for i in range(0, len(S), cs)]
    rels = [dict() for _ in params]
    with Pool(nproc) as pool:
        for out in pool.imap_unordered(work, chunks):
            for pi, o in enumerate(out):
                tgt = rels[pi]
                for k, c in o.items():
                    tgt[k] = tgt.get(k, 0) + c
    return [{k: c for k, c in rel.items() if c} for rel in rels]

if __name__ == '__main__':
    print('admcycles DR modules loaded from', _expected, flush=True)
    os.makedirs('types')        # fresh directory required: nothing is reused
    g, n, r = 2, 7, 4
    if True:
        low = {r0: [o[0][0] for o in orbits(generators(g, n, r0), n)] for r0 in range(1, r)}
        pickle.dump(low, open('lowgens.pkl', 'wb'))
    low = pickle.load(open('lowgens.pkl', 'rb'))
    print('orbit representatives of low degree generators', {r0: len(v) for r0, v in low.items()}, flush=True)
    types = set()
    for r0, L in low.items():
        for kG in L:
            T = flat_from_key(kG)
            H = T.halfedges_at()
            for v in good_vertices(T):
                g2, d = T.vg[v], len(H[v])
                if 3 * (r - r0) >= g2 + 1 and 2 * g2 - 3 + d >= r - r0:
                    types.add((g2, d, r - r0))
    print('vertex types', sorted(types), flush=True)
    for (g2, d, rr) in sorted(types, key=lambda t: (t[2], t[1], t[0])):
        fn = 'types/%d_%d_%d.pkl' % (g2, d, rr)
        if '%d_%d_%d' % (g2, d, rr) in SKIP:
            print('SKIPPING type', (g2, d, rr), flush=True)
            continue
        t0 = time.time()
        rels = compute_type(g2, d, rr)
        rels = [x for x in rels if x]
        pickle.dump(rels, open(fn + '.tmp', 'wb')); os.rename(fn + '.tmp', fn)
        print('type', (g2, d, rr), 'relations', len(rels), 'max support', max((len(x) for x in rels), default=0), 'time %.0fs' % (time.time() - t0), flush=True)
    if True:
        t0 = time.time()
        O = pickle.load(open(os.path.join(run1, 'orbits274.pkl'), 'rb'))
        keymap = {b: (oi, pi) for oi, o in enumerate(O) for pi, b in enumerate(o[0])}
        del O
        nDR = len(all_strata(2, 4, tuple(range(1, 8)), MODULI_CT))
        assert nDR == len(keymap) == 1036115, 'generator count differs from the DR module'
        print('generator count agrees with admcycles DR.all_strata:', nDR, flush=True)
        rels = compute_type(2, 7, 4, sorted_only=True, keymap=keymap)
        out = []
        for rel in rels:
            it = sorted(rel.items())
            if it:
                out.append(([w[0] for w, _ in it], [w[1] for w, _ in it], [c.numerator for _, c in it], [c.denominator for _, c in it]))
        pickle.dump(out, open('int274.pkl.tmp', 'wb')); os.rename('int274.pkl.tmp', 'int274.pkl')
        print('interior (2,7,4): relations', len(out), 'time %.0fs' % (time.time() - t0), flush=True)
    print('DONE', flush=True)
