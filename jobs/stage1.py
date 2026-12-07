"""(2,7) sizing: enumerate generators of S^4, S_7-orbits, and time pairing rows of a sample of
orbit representatives.  Writes gens274.pkl / orbits274.pkl in the current directory."""
import sys, time, pickle, random
if not __debug__:
    raise SystemExit('refusing to run with assertions disabled')
sys.path.insert(0, sys.argv[1])
from ctpair import *
from iso import orbits
g, n, r = 2, 7, 4
t0 = time.time()
G = generators(g, n, r)
print('generators', len(G), 'time %.0fs' % (time.time() - t0), flush=True)
pickle.dump(G, open('gens274.pkl', 'wb'))
t0 = time.time()
O = orbits(G, n)
print('orbits', len(O), 'time %.0fs' % (time.time() - t0), flush=True)
pickle.dump(O, open('orbits274.pkl', 'wb'))
from collections import Counter
print('orbit sizes', sorted(Counter(len(o[0]) for o in O).items()), flush=True)
def ne(k): return sum(1 + ne(c[2]) for c in k[3])
print('orbits by number of edges', sorted(Counter(ne(o[0][0]) for o in O).items()), flush=True)
random.seed(1)
by = {}
for o in O:
    by.setdefault(ne(o[0][0]), []).append(o[0][0])
for e in sorted(by):
    for x in random.sample(by[e], min(6, len(by[e]))):
        t0 = time.time()
        row = pairing_row(flat_from_key(x), 4)
        print('edges', e, 'row nnz', len(row), 'time %.1fs' % (time.time() - t0), flush=True)
print('DONE', flush=True)
