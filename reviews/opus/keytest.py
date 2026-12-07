"""key() invariance under re-presentation: random vertex order, random half-edge ids, random
edge orientation, random order of edges; and key_aut vs brute-force automorphism count."""
import sys, random, itertools
sys.path.insert(0, '.')
from ctpair import generators, flat_from_key, key, key_aut, FT
random.seed(11)
bad = tot = 0
def brute_aut(T):
    # automorphisms = permutations of vertices + half-edge bijection fixing legs; on a tree an
    # automorphism is determined by the vertex permutation: count vertex permutations pi with
    # genus, kappa preserved, legs (with psi) fixed, and edges (with psi on ends) mapped to edges
    nv = len(T.vg)
    legs = T.legs()
    E = {}
    for (a, b) in T.edges:
        E[(T.hv[a], T.hv[b])] = (T.psi.get(a, 0), T.psi.get(b, 0))
        E[(T.hv[b], T.hv[a])] = (T.psi.get(b, 0), T.psi.get(a, 0))
    cnt = 0
    for pi in itertools.permutations(range(nv)):
        if any(T.vg[v] != T.vg[pi[v]] or tuple(T.kap[v]) != tuple(T.kap[pi[v]]) for v in range(nv)):
            continue
        if any(pi[T.hv[m]] != T.hv[m] for m in legs):
            continue
        if all((pi[v], pi[w]) in E and E[(pi[v], pi[w])] == E[(v, w)] for (v, w) in E):
            cnt += 1
    return cnt
for (g, n, r) in [(2, 2, 3), (3, 1, 3), (3, 1, 4), (2, 3, 3), (1, 4, 2), (2, 7, 2), (0, 7, 3)]:
    G = generators(g, n, r)
    for k in random.sample(G, min(300, len(G))):
        T = flat_from_key(k)
        nv = len(T.vg)
        perm = list(range(nv)); random.shuffle(perm)
        ids = random.sample(range(n + 1, 10 ** 6), 2 * len(T.edges))
        hmap = {}
        i = 0
        for (a, b) in T.edges:
            hmap[a], hmap[b] = ids[i], ids[i + 1]; i += 2
        f = lambda h: hmap.get(h, h)
        edges = [((f(a), f(b)) if random.random() < .5 else (f(b), f(a))) for (a, b) in T.edges]
        random.shuffle(edges)
        vg = [0] * nv; kap = [()] * nv
        for v in range(nv):
            vg[perm[v]] = T.vg[v]; kap[perm[v]] = T.kap[v]
        T2 = FT(vg, {f(h): perm[v] for h, v in T.hv.items()}, edges, {f(h): e for h, e in T.psi.items()}, kap)
        tot += 1
        if key(T2) != k:
            bad += 1; print('KEY NOT INVARIANT', k)
        if nv <= 7 and brute_aut(T) != key_aut(k):
            bad += 1; print('AUT', k, brute_aut(T), key_aut(k))
    print((g, n, r), 'ok so far', bad, flush=True)
print('checked', tot, 'failures', bad)
