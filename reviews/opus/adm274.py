"""Semi-independent check of (2,7,4) pairing entries (the target case; existing tests stop at
g <= 3, n <= 4).  Reference side: admcycles computes the product [A,alpha]*[B,beta] (its own
Graber-Pandharipande implementation, pullbacks and excess classes); I then integrate lambda_g
against every term myself: non-trees are dropped, trees give a product of vertex integrals,
computed by my own closed formula (lambda_g psi formula + kappa removal by the set-partition
formula  kappa_{b_1}..kappa_{b_m} = sum_P (-1)^{m-|P|} pi_*(prod_{B in P} psi^{b_B + 1}) ), which is
checked against admcycles on small (g,n) first.  Nothing from ctpair is used on the reference side
except generators() to pick test pairs and the key format.
Usage: sage -python adm274.py NPAIRS seed EMAX"""
import sys, time, random
from math import factorial
from fractions import Fraction
from functools import lru_cache
sys.path.insert(0, '/path/to/admcycles')
sys.path.insert(0, '.')
from sage.all import QQ
from admcycles import StableGraph, lambdaclass, psiclass, kappaclass
from admcycles.admcycles import decstratum
from ctpair import trees, flat_from_nested, decorations, key, FT, pairing_row, flat_from_key

BG = {0: Fraction(1), 1: Fraction(1, 24), 2: Fraction(7, 5760), 3: Fraction(31, 967680)}


def set_partitions(lst):
    if not lst:
        yield []
        return
    first, rest = lst[0], lst[1:]
    for P in set_partitions(rest):
        yield [[first]] + P
        for i in range(len(P)):
            yield P[:i] + [[first] + P[i]] + P[i + 1:]


@lru_cache(maxsize=None)
def my_vint(g, n, psis, kap):
    """int_{Mbar_{g,n}} lambda_g prod psi^{psis} prod kappa_{kap} (kap = tuple of indices)."""
    tot = Fraction(0)
    for P in set_partitions(list(kap)):
        ex = list(psis) + [sum(B) + 1 for B in P]
        N = n + len(P)
        D = 2 * g - 3 + N
        if sum(ex) != D or D < 0:
            continue
        v = Fraction(factorial(D))
        for e in ex:
            v /= factorial(e)
        tot += (-1) ** (len(kap) - len(P)) * v * BG[g]
    return tot


def to_adm(k):
    genera, legs, edges, psi, kap = [], [], [], {}, []
    cnt = [500]
    def rec(nd, ph):
        v = len(genera)
        genera.append(nd[0]); legs.append([]); kap.append(list(nd[2]))
        for (m, e) in nd[1]:
            legs[v].append(m)
            if e: psi[m] = e
        if ph is not None:
            legs[v].append(ph[0])
            if ph[1]: psi[ph[0]] = ph[1]
        for (ea, eb, c) in nd[3]:
            a, b = cnt[0], cnt[0] + 1; cnt[0] += 2
            legs[v].append(a)
            if ea: psi[a] = ea
            edges.append((a, b))
            rec(c, (b, eb))
    rec(k, None)
    kv = [[ks.count(i) for i in range(1, max(ks, default=0) + 1)] for ks in kap]
    return decstratum(StableGraph(genera, legs, edges), kappa=kv, psi=psi).to_tautological_class()


def lam_integral(cls):
    """int lambda_g * cls, cls a TautologicalClass on Mbar_{g,n}; my own evaluation."""
    tot = Fraction(0)
    for ds in cls._terms.values():
        gam = ds.gamma
        nv = gam.num_verts()
        if len(gam.edges()) != nv - 1:
            continue                      # not a tree: lambda_g restricts to 0
        for (kappa, psi), c in zip(ds.poly.monom, ds.poly.coeff):
            val = Fraction(1)
            for v in range(nv):
                L = gam.legs(v)
                ps = tuple(sorted(psi[h] for h in L if psi.get(h, 0)))
                ks = tuple(sorted(i + 1 for i, m in enumerate(kappa[v]) for _ in range(m)))
                val *= my_vint(gam.genera(v), len(L), ps, ks)
                if not val:
                    break
            tot += Fraction(int(QQ(c).numerator()), int(QQ(c).denominator())) * val
    return tot


# --- check my_vint against admcycles on small (g, n)
import itertools
from sage.all import Partitions
bad = 0
for (g, n) in [(0, 5), (0, 6), (1, 3), (1, 4), (2, 1), (2, 2), (2, 3)]:
    D = 2 * g - 3 + n
    for dk in range(D + 1):
        for kp in Partitions(dk):
            for comp in itertools.product(range(D - dk + 1), repeat=n):
                if sum(comp) != D - dk or random.random() > 0.3:
                    continue
                c = lambdaclass(g, g, n)
                for i, e in enumerate(comp):
                    if e: c = c * psiclass(i + 1, g, n) ** e
                for a in kp:
                    c = c * kappaclass(a, g, n)
                ref = c.evaluate()
                mine = my_vint(g, n, tuple(sorted(e for e in comp if e)), tuple(sorted(kp)))
                if QQ(mine) != ref:
                    bad += 1; print('MY_VINT WRONG', g, n, kp, comp, mine, ref)
print('my_vint vs admcycles: failures', bad, flush=True)

g, n, r = 2, 7, 4
NP, seed = int(sys.argv[1]), int(sys.argv[2])
random.seed(seed)
legs = tuple(range(1, n + 1))


def random_gen(e):
    while True:
        nd = random.choice(trees(g, legs, e))
        T = flat_from_nested(nd)
        decs = decorations(T, r - e)
        if decs:
            kap, psi = random.choice(decs)
            return key(FT(T.vg, T.hv, T.edges, psi, kap))


bad = tot = nz = 0
EMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 3   # |E(A)| + |E(B)| <= EMAX (admcycles limit)


def ne(k):
    return sum(1 + ne(c[2]) for c in k[3])


for it in range(NP):
    ea = random.randint(0, EMAX)
    a = random_gen(ea)
    row = pairing_row(flat_from_key(a), 4)
    sup = sorted(b for b in row if ne(b) <= EMAX - ea)
    b = random.choice(sup) if (sup and random.random() < 0.7) else random_gen(random.randint(0, EMAX - ea))
    t0 = time.time()
    ref = lam_integral(to_adm(a) * to_adm(b))
    tot += 1; nz += bool(ref)
    ok = (ref == row.get(b, 0))
    if not ok:
        bad += 1
    print('pair', it, 'ok' if ok else 'MISMATCH', row.get(b, 0), ref, 'adm %.1fs' % (time.time() - t0),
          '' if ok else (a, b), flush=True)
print('(2,7,4) pairs checked', tot, 'nonzero', nz, 'failures', bad)
