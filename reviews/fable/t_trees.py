"""Independent enumeration of stable trees with labelled legs (bottom-up, by distributing genus
and markings to child subtrees), compared as sets with ctpair.trees, plus independent
automorphism counts (brute force over vertex permutations for small trees)."""
import sys, time
from itertools import combinations, permutations
from functools import lru_cache
sys.path.insert(0, '.')
import ctpair

def set_partitions(items):
    items = list(items)
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for k in range(len(rest) + 1):
        for comb in combinations(rest, k):
            block = [first] + list(comb)
            remaining = [x for x in rest if x not in comb]
            for sp in set_partitions(remaining):
                yield [block] + sp

@lru_cache(maxsize=None)
def subtrees(g, marks, k):
    """all rooted subtrees hanging from a parent edge: total genus g, marks (sorted tuple), k edges
    inside the subtree (not counting the parent edge).  Canonical nested form."""
    return frozenset(_build(g, marks, k, 1))

def _multisets(options, cnt, start=0):
    # multisets of size cnt from list options (nondecreasing indices)
    if cnt == 0:
        yield ()
        return
    for i in range(start, len(options)):
        for rest in _multisets(options, cnt - 1, i):
            yield (options[i],) + rest

def _dist(total, k):
    if k == 0:
        if total == 0:
            yield ()
        return
    for i in range(total + 1):
        for r in _dist(total - i, k - 1):
            yield (i,) + r

def _build(g, marks, k, extra):
    """extra = number of additional half-edges at the root (1 for parent edge, 0 for global root)"""
    out = set()
    marks = tuple(marks)
    for g0 in range(g + 1):
        for j in range(len(marks) + 1):
            for M0 in combinations(marks, j):
                rest = [m for m in marks if m not in M0]
                for sp in set_partitions(rest):
                    nb = len(sp)            # marked children
                    for nun in range(0, k - nb + 1):     # unmarked children
                        nch = nb + nun
                        if nch > k:
                            continue
                        if 2 * g0 - 2 + len(M0) + nch + extra <= 0:
                            continue
                        # distribute genus g-g0 and edges k-nch among children (ordered: marked blocks
                        # then unmarked ones; dedupe by canonical form at the end)
                        for gd in _dist(g - g0, nch):
                            for kd in _dist(k - nch, nch):
                                opts = []
                                ok = True
                                for i in range(nch):
                                    mk = tuple(sorted(sp[i])) if i < nb else ()
                                    o = sorted(subtrees(gd[i], mk, kd[i]))
                                    if not o:
                                        ok = False
                                        break
                                    opts.append(o)
                                if not ok:
                                    continue
                                from itertools import product
                                for ch in product(*opts):
                                    out.add((g0, tuple(sorted(M0)), tuple(sorted(ch))))
    return out

def mytrees(g, legs, k):
    # root = vertex containing legs[0]
    res = set()
    for t in _build(g, legs, k, 0):
        pass
    # need root to contain legs[0]: filter
    return {t for t in _build(g, legs, k, 0) if legs[0] in t[1]}

# brute force automorphisms: flatten and try all vertex bijections
def flat(node):
    V = []; E = []
    def rec(nd, parent):
        i = len(V); V.append((nd[0], nd[1]))
        if parent is not None:
            E.append((parent, i))
        for c in nd[2]:
            rec(c, i)
    rec(node, None)
    return V, E

def brute_aut(node):
    V, E = flat(node)
    n = len(V)
    Es = {frozenset(e) for e in E}
    cnt = 0
    for p in permutations(range(n)):
        if any(V[i] != V[p[i]] for i in range(n)):
            continue
        if all(frozenset((p[a], p[b])) in Es for a, b in E):
            cnt += 1
    return cnt

cases = [(0, 6), (0, 7), (1, 3), (1, 5), (2, 1), (2, 2), (2, 3), (2, 5), (2, 7), (3, 1), (3, 2), (3, 3), (4, 1)]
bad = 0
for (g, n) in cases:
    legs = tuple(range(1, n + 1))
    for k in range(0, 5 if (g, n) != (2, 7) else 5):
        t0 = time.time()
        mine = mytrees(g, legs, k)
        theirs = ctpair.trees(g, legs, k)
        ok = (mine == set(theirs)) and len(theirs) == len(set(theirs))
        # also legs that are not 1..n (as used in blowups): shifted labels
        legs2 = tuple([3] + [1000 + 2 * i for i in range(n - 1)])
        m2 = mytrees(g, legs2, k); t2 = ctpair.trees(g, legs2, k)
        ok2 = (m2 == set(t2)) and len(t2) == len(theirs)
        na = 0
        for t in theirs:
            if len(flat(t)[0]) <= 7 and (len(theirs) < 3000 or hash(t) % 50 == 0):
                na += 1
                if brute_aut(t) != ctpair.aut(t):
                    ok = False
                    print('AUT MISMATCH', t)
        bad += (not ok) + (not ok2)
        print((g, n, k), len(theirs), 'OK' if ok and ok2 else 'FAIL', 'aut checked', na, '%.1fs' % (time.time() - t0), flush=True)
print('failures', bad)
