"""Consistency checks of pairing_row that do not need a reference implementation:
 (S) symmetry G(a,b) = G(b,a) when r = s (rows are organised from the A side, so this
     exchanges the roles of A and B completely);
 (P) S_n-invariance G(sigma a, sigma b) = G(a, b) for random sigma (relabelling done here
     by my own code on nested keys, not by iso.relabel);
 (K) every key returned by pairing_row is a generator.
Usage: python sym.py g n r   (r = s required for (S))."""
import sys, time, random
sys.path.insert(0, '.')
from ctpair import generators, pairing_row, flat_from_key


def relabel_key(k, sig):
    """own relabelling on nested keys + own canonicalisation (re-root at vertex of leg 1)."""
    # build adjacency: vertices with (genus, legs{m:psi}, kap), edges with psi on both sides
    V, E = [], []
    def rec(nd):
        v = len(V)
        V.append((nd[0], {sig[m - 1]: e for (m, e) in nd[1]}, nd[2]))
        for (ea, eb, c) in nd[3]:
            w = rec(c)
            E.append((v, w, ea, eb))
        return v
    rec(k)
    adj = {v: [] for v in range(len(V))}
    for (v, w, ea, eb) in E:
        adj[v].append((w, ea, eb))
        adj[w].append((v, eb, ea))
    root = [v for v in range(len(V)) if 1 in V[v][1]][0]
    def canon(v, par):
        ch = sorted((ea, eb, canon(w, v)) for (w, ea, eb) in adj[v] if w != par)
        return (V[v][0], tuple(sorted(V[v][1].items())), tuple(V[v][2]), tuple(ch))
    return canon(root, None)


g, n, r = map(int, sys.argv[1:4])
s = 2 * g - 3 + n - r
GA = generators(g, n, r)
GB = set(generators(g, n, s))
t0 = time.time()
rows = {a: pairing_row(flat_from_key(a), s) for a in GA}
print('rows', len(GA), '%.0fs' % (time.time() - t0), flush=True)
bad = 0
for a in GA:
    for b in rows[a]:
        if b not in GB:
            bad += 1; print('KEY NOT GENERATOR', a, b)
if r == s:
    for a in GA:
        for b, v in rows[a].items():
            if rows[b].get(a, 0) != v:
                bad += 1
                if bad < 5: print('ASYM', a, b, v, rows[b].get(a, 0))
    print('symmetry checked', sum(len(x) for x in rows.values()), 'nonzero entries', flush=True)
random.seed(7)
rowsB = {}
cnt = 0
for a in random.sample(GA, min(len(GA), 60)):
    sig = list(range(1, n + 1)); random.shuffle(sig)
    sa = relabel_key(a, sig)
    ra = rows[sa] if sa in rows else pairing_row(flat_from_key(sa), s)
    exp = {relabel_key(b, sig): v for b, v in rows[a].items()}
    if exp != ra:
        bad += 1; print('NOT INVARIANT', a, sig)
    cnt += 1
print((g, n, r, s), 'invariance checked on', cnt, 'rows; failures', bad)
