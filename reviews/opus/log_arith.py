"""Round-3 arithmetic check of the final3 logs (pure text parsing)."""
import re, sys
base = sys.argv[1]
s4 = open(base + '/s4/stage4.log').read()
dims = {(1,1,1,1,1,1,1):1,(2,1,1,1,1,1):6,(2,2,1,1,1):14,(3,1,1,1,1):15,(2,2,2,1):14,(4,1,1,1):20,(3,2,2):21,(3,2,1,1):35,(3,3,1):21,(7,):1,(5,1,1):15,(4,3):14,(4,2,1):35,(6,1):6,(5,2):14}
assert sum(d*d for d in dims.values()) == 5040
pair = {}
for m in re.finditer(r'\(c\) p (\d+) lambda (\([^)]*\)) dim (\d+) block \((\d+), (\d+)\) rank sage (\d+) rank plain (\d+)', s4):
    p, lam, d, a, b, r1, r2 = m.groups(); lam = eval(lam)
    assert int(d) == dims[lam] and a == b and r1 == r2
    pair[int(p), lam] = (int(b), int(r1))
for p in (65521, 65519):
    assert len([k for k in pair if k[0] == p]) == 15
    print(p, 'sum dim*mult', sum(dims[l]*pair[p,l][0] for l in dims), 'sum dim*rank', sum(dims[l]*pair[p,l][1] for l in dims))
assert all(pair[65521,l] == pair[65519,l] for l in dims)
for p in (65521, 65519):
    s3 = open(base + '/s3/stage3c_%d.log' % p).read()
    rel = {}
    for m in re.finditer(r'lambda (\([^)]*\)) dim (\d+) mult (\d+) relation rank (\d+) target (\d+) (OK|SHORT by \d+) relations used (\d+)', s3):
        lam, d, mu, rk, tg, st, nr = m.groups(); lam = eval(lam)
        d, mu, rk, tg = map(int, (d, mu, rk, tg))
        assert d == dims[lam] and mu == pair[p, lam][0] and tg == mu - pair[p, lam][1] and rk == tg and st.startswith('OK')
        assert int(nr) in (0, 46517) and (int(nr) == 0) == (mu == 0)
        rel[lam] = rk
    assert len(rel) == 15
    W = sum(dims[l]*rel[l] for l in dims)
    print(p, 'weighted relation rank', W, 'upper', 1036115 - W)
