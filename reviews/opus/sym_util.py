"""own helpers (independent of ctpair): relabelling + canonical form on nested keys, and
a generator validity check (stability, degree, cap)."""


def _graph(k, sig=None):
    V, E = [], []
    def rec(nd):
        v = len(V)
        V.append((nd[0], {(sig[m - 1] if sig else m): e for (m, e) in nd[1]}, tuple(nd[2])))
        for (ea, eb, c) in nd[3]:
            w = rec(c)
            E.append((v, w, ea, eb))
        return v
    rec(k)
    return V, E


def relabel_key(k, sig):
    V, E = _graph(k, sig)
    adj = {v: [] for v in range(len(V))}
    for (v, w, ea, eb) in E:
        adj[v].append((w, ea, eb)); adj[w].append((v, eb, ea))
    root = [v for v in range(len(V)) if 1 in V[v][1]][0]
    def canon(v, par):
        ch = sorted((ea, eb, canon(w, v)) for (w, ea, eb) in adj[v] if w != par)
        return (V[v][0], tuple(sorted(V[v][1].items())), V[v][2], tuple(ch))
    return canon(root, None)


def check_generator(k, g, n, r):
    V, E = _graph(k)
    val = [len(V[v][1]) for v in range(len(V))]
    deg = [sum(V[v][1].values()) + sum(V[v][2]) for v in range(len(V))]
    for (v, w, ea, eb) in E:
        val[v] += 1; val[w] += 1; deg[v] += ea; deg[w] += eb
    if sum(x[0] for x in V) != g: return False, 'genus'
    if sorted(m for x in V for m in x[1]) != list(range(1, n + 1)): return False, 'legs'
    if len(E) + sum(deg) != r: return False, 'degree'
    for v in range(len(V)):
        if 2 * V[v][0] - 2 + val[v] <= 0: return False, 'unstable'
        if deg[v] > 2 * V[v][0] - 3 + val[v]: return False, 'cap'
        if any(x < 1 for x in V[v][2]): return False, 'kappa0'
    if relabel_key(k, list(range(1, n + 1))) != k: return False, 'not canonical'
    return True, ''
