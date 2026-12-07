"""Corroboration (not part of the proof): every relation vector used for the upper bound is orthogonal
to every stored pairing row, i.e. sum_b G(x_i, b) rho[b] = 0 for all 4570 representatives x_i.
Since G is S_7-invariant and the relation space is spanned by translates, this is the statement that the
relations lie in the kernel of the pairing.  Computed mod both primes.
usage: python stage5_orthogonality.py S1DIR S2DIR S3DIR"""
import sys, os, pickle, glob, time
if not __debug__:
    raise SystemExit('refusing to run with assertions disabled')
import numpy as np
import scipy.sparse as sp
s1, s2, s3 = sys.argv[1:4]
PRIMES = [65521, 65519]
O = pickle.load(open(os.path.join(s1, 'orbits274.pkl'), 'rb'))
sizes = np.array([len(o[0]) for o in O], dtype=np.int64)
off = np.concatenate([[0], np.cumsum(sizes)])
N = int(off[-1]); nrep = len(O)
del O
rows = [pickle.load(open(os.path.join(s2, 'rows/%05d.pkl' % i), 'rb'))[:4] for i in range(nrep)]
rels = list(pickle.load(open(os.path.join(s3, 'int274.pkl'), 'rb')))
declared = pickle.load(open(os.path.join(s3, 'glued_list.pkl'), 'rb'))
for fn in declared:
    rels.extend(x[1:] for x in pickle.load(open(os.path.join(s3, 'glued', fn), 'rb')))
print('generators', N, 'pairing rows', nrep, 'relations', len(rels), flush=True)

def build(data, p):
    ii = np.concatenate([np.full(len(d[0]), k, dtype=np.int64) for k, d in enumerate(data)])
    jj = np.concatenate([off[np.array(d[0], dtype=np.int64)] + np.array(d[1], dtype=np.int64) for d in data])
    vv = np.concatenate([np.array([a % p * pow(b, -1, p) % p for a, b in zip(d[2], d[3])], dtype=np.int64) for d in data])
    return sp.csr_matrix((vv, (ii, jj)), shape=(len(data), N), dtype=np.int64)

for p in PRIMES:
    t0 = time.time()
    G = build(rows, p)
    assert G.max() < p and 1000000 * (p - 1) ** 2 < 2 ** 62      # at most N terms per sum, N ~ 1.04e6
    bad = 0; nz_products = 0
    for k in range(0, len(rels), 2000):
        R = build(rels[k:k + 2000], p)
        P = (G @ R.T).tocoo()
        nz_products += P.nnz
        bad += int(np.count_nonzero(P.data % p))
    print('p =', p, ': products with a nonempty common support', nz_products, '; nonzero mod p:', bad, 'time %.0fs' % (time.time() - t0), flush=True)
    if bad:
        raise SystemExit('ORTHOGONALITY FAILED')
print('ALL RELATIONS ORTHOGONAL TO ALL PAIRING ROWS', flush=True)
