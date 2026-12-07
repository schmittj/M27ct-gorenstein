"""(2,7,4): pairing rows of all orbit representatives (parallel, checkpointed), then ranks of
all isotypic blocks.  usage: python stage2.py CODEDIR RUN1DIR NPROC PRIME"""
import sys, os, time, pickle
if not __debug__:
    raise SystemExit('refusing to run with assertions disabled')
sys.path.insert(0, sys.argv[1])
run1, nproc, p = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
import numpy as np
from multiprocessing import Pool
from ctpair import pairing_row, flat_from_key
import iso

O = pickle.load(open(os.path.join(run1, 'orbits274.pkl'), 'rb'))
where = {b: (oi, pi) for oi, o in enumerate(O) for pi, b in enumerate(o[0])}
print('orbits', len(O), 'generators', len(where), flush=True)

def do_row(i):
    fn = 'rows/%05d.pkl' % i
    assert not os.path.exists(fn), 'row file exists: run in a fresh directory'
    t0 = time.time()
    row = pairing_row(flat_from_key(O[i][0][0]), 4)
    it = sorted((where[b], v) for b, v in row.items())
    dat = ([w[0] for w, _ in it], [w[1] for w, _ in it], [v.numerator for _, v in it], [v.denominator for _, v in it], O[i][0][0])
    pickle.dump(dat, open(fn + '.tmp', 'wb'))
    os.rename(fn + '.tmp', fn)
    return i, time.time() - t0

def do_lam(lam):
    t0 = time.time()
    srows = []
    for i in range(len(O)):
        o, pos, num, den = pickle.load(open('rows/%05d.pkl' % i, 'rb'))[:4]
        val = np.array([nn % p * pow(dd, -1, p) % p for nn, dd in zip(num, den)], dtype=np.int64)
        srows.append((np.array(o, dtype=np.int64), np.array(pos, dtype=np.int64), val))
    M, d = iso.isotypic_block(srows, O, O, lam, p, True)
    np.save('blocks/block_%s_p%d.npy' % ('-'.join(map(str, lam)), p), M.astype(np.int32))
    from sage.all import matrix, GF
    rk = matrix(GF(p), M).rank() if M.size else 0
    return lam, d, M.shape, rk, time.time() - t0

if __name__ == '__main__':
    os.makedirs('rows')
    t0 = time.time()
    # big rows (few edges) first
    order = sorted(range(len(O)), key=lambda i: sum(1 for _ in str(O[i][0][0])))
    with Pool(nproc) as pool:
        done = 0
        for i, t in pool.imap_unordered(do_row, order, chunksize=4):
            done += 1
            if done % 250 == 0:
                print('rows done', done, 'elapsed %.0fs' % (time.time() - t0), flush=True)
    print('ALL ROWS DONE %.0fs' % (time.time() - t0), flush=True)
    # symmetry check on representatives: G(x_i, x_j) = G(x_j, x_i)
    rr = {}
    for i in range(len(O)):
        o, pos, num, den = pickle.load(open('rows/%05d.pkl' % i, 'rb'))[:4]
        for a, b, nn, dd in zip(o, pos, num, den):
            if b == 0:
                rr[i, a] = (nn, dd)
    assert all(rr.get((j, i)) == v for (i, j), v in rr.items()), 'symmetry check failed'
    print('symmetry check on representatives passed,', len(rr), 'entries', flush=True)
    print('DONE', flush=True)
