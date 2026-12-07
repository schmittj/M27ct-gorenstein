"""small test of stabiliser_generators / inverse_perms from stage4_verify on (2,4,2): generated group
order times orbit size = n!, generators fix the representative, rows are invariant."""
import sys, types
sys.path.insert(0, '.')
import iso
from ctpair import *
src = open('jobs/stage4_verify.py').read()
a = src.index('def inverse_perms'); b = src.index('def check_row')
ns = {'iso': iso, 'n': 4}
code = src[a:b].replace('== 5040', '== 24')
exec(code, ns)
G = generators(2, 4, 2)
O = iso.orbits(G, 4)
where = {x: (oi, pi) for oi, o in enumerate(O) for pi, x in enumerate(o[0])}
GB = generators(2, 4, 3); OB = iso.orbits(GB, 4)
cnt = 0
for o in O:
    hg = ns['stabiliser_generators'](o)
    x = o[0][0]
    row = pairing_row(flat_from_key(x), 3)
    for h in hg:
        assert iso.relabel(x, h, 4) == x
        for b, val in row.items():
            assert row.get(iso.relabel(b, h, 4)) == val
            cnt += 1
print('stabiliser generators ok on', len(O), 'orbits;', cnt, 'invariance checks')
