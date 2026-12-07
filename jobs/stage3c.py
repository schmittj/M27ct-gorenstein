"""(2,7,4) relations, part c: per irreducible lambda, rank of the projected relations.
usage: python stage3c.py CODEDIR RUN1DIR RUN3DIR NPROC PRIME PAIR_RANKS_PKL
Rows are compressed by random sparse combinations into K accumulators (any combination of rows
gives a valid lower bound for the rank)."""
import sys, os, time, pickle, glob
if not __debug__:
    raise SystemExit('refusing to run with assertions disabled')
sys.path.insert(0, sys.argv[1])
run1, run3, nproc, p = sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
import numpy as np
from multiprocessing import Pool
import iso
PAIR_RANK = {lam: v[2] for lam, v in pickle.load(open(sys.argv[6], 'rb')).items()}   # from stage4_verify

def conv(o, pos, num, den):
    return (np.array(o, dtype=np.int64), np.array(pos, dtype=np.int64),
            np.array([a % p * pow(b, -1, p) % p for a, b in zip(num, den)], dtype=np.int64))

def do_lam(lam):
    import scipy.sparse as sp
    from sage.all import matrix, GF
    t0 = time.time()
    O = pickle.load(open(os.path.join(run1, 'orbits274.pkl'), 'rb'))
    P = iso.Projector(O, lam, p)
    del O
    m, d = P.m, P.d
    if m == 0:
        return lam, d, 0, 0, 0, 0, time.time() - t0
    K = m + 200
    A = np.zeros((K, m), dtype=np.int64)
    rng = np.random.default_rng(hash(lam) % (2 ** 32))
    nrel = 0

    def feed(rows):
        nonlocal A, nrel
        for i in range(0, len(rows), 200):
            X = P.project(rows[i:i + 200])
            nz = np.flatnonzero(X.any(axis=1))
            if len(nz) == 0:
                continue
            X = X[nz]
            nn = X.shape[0]
            rr = np.repeat(np.arange(nn), 3)
            R = sp.csr_matrix((rng.integers(1, p, size=3 * nn), (rng.integers(0, K, size=3 * nn), rr)), shape=(K, nn), dtype=np.int64)
            A = (A + np.asarray(R @ X) % p) % p
        nrel += len(rows)
    feed([conv(*x) for x in pickle.load(open(os.path.join(run3, 'int274.pkl'), 'rb'))])
    target = m - PAIR_RANK[lam]
    declared = pickle.load(open(os.path.join(run3, 'glued_list.pkl'), 'rb'))
    files = sorted(glob.glob(os.path.join(run3, 'glued/*.pkl')), reverse=True)
    assert sorted(os.path.basename(f) for f in files) == declared, 'glued shards differ from the declared list'
    for fi, fn in enumerate(files):
        feed([conv(*x[1:]) for x in pickle.load(open(fn, 'rb'))])
    rk = int(matrix(GF(p), A).rank())
    assert iso.plain_rank(A, p) == rk, 'rank mismatch between Sage and plain elimination'
    return lam, d, m, rk, target, nrel, time.time() - t0

if __name__ == '__main__':
    import sage.all   # import in the main thread before the pool starts
    from sage.all import Partitions
    assert set(PAIR_RANK) == {tuple(l) for l in Partitions(7)}, 'rank file must contain all 15 partitions'
    NGEN = sum(len(o[0]) for o in pickle.load(open(os.path.join(run1, 'orbits274.pkl'), 'rb')))
    MULT = 0; RELRANK = 0
    lams = sorted(PAIR_RANK, key=lambda l: PAIR_RANK[l])
    tot = 0; ok = True; DR = []
    with Pool(min(nproc, 15)) as pool:
        for lam, d, m, rk, target, nrel, t in pool.imap_unordered(do_lam, lams):
            tot += d * (m - rk); DR.append((d, PAIR_RANK[lam]))
            MULT += d * m; RELRANK += d * rk
            ok = ok and rk == target
            print('lambda', lam, 'dim', d, 'mult', m, 'relation rank', rk, 'target', target, 'OK' if rk == target else 'SHORT by %d' % (target - rk),
                  'relations used', nrel, 'time %.0fs' % t, flush=True)
    print('UPPER BOUND for dim R^4 = sum dim*(mult - relation rank) =', tot, '; all targets met:', ok, flush=True)
    assert MULT == NGEN, 'multiplicities of the dual blocks do not add up to the number of generators'
    print('generators', NGEN, '; weighted relation rank', RELRANK, '; UPPER BOUND = generators - weighted relation rank =', NGEN - RELRANK, flush=True)
    assert ok and tot == sum(d_ * r_ for d_, r_ in DR), (tot, ok)
    if not (ok and MULT == NGEN and tot == NGEN - RELRANK):
        raise SystemExit('upper bound checks failed')
    print('CERTIFIED UPPER BOUND %d prime %d generators %d' % (NGEN - RELRANK, p, NGEN), flush=True)
    print('DONE', flush=True)
