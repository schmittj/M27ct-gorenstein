"""(2,7,4) relations, part b: glue interior relations of vertex types into orbit representatives
of decorated strata of degree 1..3.  usage: python stage3b.py CODEDIR RUN1DIR RUN3DIR NPROC
Writes shards glued/<r0>_<idx>.pkl: list of (label, oidx, pos, num, den)."""
import sys, os, time, pickle
if not __debug__:
    raise SystemExit('refusing to run with assertions disabled')
sys.path.insert(0, sys.argv[1])
run1, run3, nproc = sys.argv[2], sys.argv[3], int(sys.argv[4])
from multiprocessing import Pool
from ctpair import flat_from_key
from fz import good_vertices, glue
r = 4
low = pickle.load(open(os.path.join(run3, 'lowgens.pkl'), 'rb'))
O = pickle.load(open(os.path.join(run1, 'orbits274.pkl'), 'rb'))
where = {b: (oi, pi) for oi, o in enumerate(O) for pi, b in enumerate(o[0])}
del O
TYPES = {}
def gettype(t):
    if t not in TYPES:
        fn = os.path.join(run3, 'types/%d_%d_%d.pkl' % t)
        TYPES[t] = pickle.load(open(fn, 'rb')) if os.path.exists(fn) else None
    return TYPES[t]

def work(job):
    r0, idx = job
    fn = 'glued/%d_%05d.pkl' % (r0, idx)
    assert not os.path.exists(fn), 'shard exists: run in a fresh directory'
    T = flat_from_key(low[r0][idx])
    H = T.halfedges_at()
    out = []
    for v in good_vertices(T):
        g2, d = T.vg[v], len(H[v])
        if 3 * (r - r0) < g2 + 1 or 2 * g2 - 3 + d < r - r0:
            continue
        rels = gettype((g2, d, r - r0))
        if rels is None:      # type postponed in stage3a: fewer relations, still a valid bound
            continue
        for i, rel in enumerate(rels):
            gl = glue(T, v, rel)
            it = sorted((where[k], c) for k, c in gl.items())
            if it:
                out.append(((r0, idx, v, i), [w[0] for w, _ in it], [w[1] for w, _ in it], [c.numerator for _, c in it], [c.denominator for _, c in it]))
    pickle.dump(out, open(fn + '.tmp', 'wb')); os.rename(fn + '.tmp', fn)
    return job, len(out)

if __name__ == '__main__':
    os.makedirs('glued')
    jobs = [(r0, idx) for r0 in (3, 2, 1) for idx in range(len(low[r0]))]
    t0 = time.time(); tot = 0
    with Pool(nproc) as pool:
        for k, (job, cnt) in enumerate(pool.imap_unordered(work, jobs)):
            tot += max(cnt, 0)
            if (k + 1) % 200 == 0:
                print('glue jobs done', k + 1, 'of', len(jobs), 'relations', tot, 'elapsed %.0fs' % (time.time() - t0), flush=True)
    print('total glued relations', tot, flush=True)
    pickle.dump(sorted('%d_%05d.pkl' % j for j in jobs), open('glued_list.pkl', 'wb'))
    print('DONE', flush=True)
