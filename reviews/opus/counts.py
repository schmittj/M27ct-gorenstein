"""generator counts vs admcycles DR.all_strata (compact type), cases beyond val_decorated;
aut(nd) vs key_aut on undecorated trees."""
import sys, time
sys.path.insert(0, '/path/to/admcycles')
sys.path.insert(0, '.')
from admcycles.DR import MODULI_CT
from admcycles.DR.graph import all_strata
from ctpair import generators, trees, aut, key, flat_from_nested, key_aut
for (g, n) in [(2, 7), (3, 3), (2, 5)]:
    for k in range(4):
        for nd in trees(g, tuple(range(1, n + 1)), k):
            assert aut(nd) == key_aut(key(flat_from_nested(nd)))
print('aut ok')
for (g, n, r) in [(0, 7, 3), (1, 6, 3), (2, 5, 3), (3, 3, 3), (2, 6, 3), (2, 6, 4)]:
    t0 = time.time()
    a = len(generators(g, n, r))
    b = len(all_strata(g, r, tuple(range(1, n + 1)), MODULI_CT))
    print((g, n, r), a, b, 'OK' if a == b else 'MISMATCH', '%.0fs' % (time.time() - t0), flush=True)
