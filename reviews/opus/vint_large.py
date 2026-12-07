"""Large-n check of vertex_integral via the forward formula
 int lambda_g psi^e prod_j psi_{N+j}^{b_j+1} over Mbar_{g,N+m}
   = sum_{sigma in S_m} int lambda_g psi^e prod_{cycles c} kappa_{sum_{j in c} b_j}
(the left side by my own closed form (2g-3+N+m)!/prod e! * b_g; right side by vertex_integral)."""
import sys, random, itertools
from math import factorial
from fractions import Fraction
sys.path.insert(0, '.')
from ctpair import vertex_integral
BG = {0: Fraction(1), 1: Fraction(1, 24), 2: Fraction(7, 5760)}
def lhs(g, N, e, b):
    ex = list(e) + [x + 1 for x in b]
    D = 2 * g - 3 + N + len(b)
    if sum(ex) != D: return 0
    r = Fraction(factorial(D))
    for x in ex: r /= factorial(x)
    return r * BG[g]
def cycles(p):
    seen, res = set(), []
    for i in range(len(p)):
        if i in seen: continue
        c, j = [], i
        while j not in seen:
            seen.add(j); c.append(j); j = p[j]
        res.append(c)
    return res
random.seed(5)
bad = tot = 0
for g in (0, 1, 2):
    for N in range(1, 10):
        D = 2 * g - 3 + N
        if D < 0 or 2 * g - 2 + N <= 0: continue
        for _ in range(25):
            m = random.randint(1, min(4, D)) if D >= 1 else 0
            if m == 0: continue
            # random b with sum <= D, b_j >= 1
            tot_k = random.randint(m, D)
            cuts = sorted(random.sample(range(1, tot_k), m - 1)) if m > 1 else []
            b = [y - x for x, y in zip([0] + cuts, cuts + [tot_k])]
            rest = D - tot_k
            e = [0] * N
            for _ in range(rest): e[random.randrange(N)] += 1
            psis = tuple(sorted(x for x in e if x))
            rhs = Fraction(0)
            for p in itertools.permutations(range(m)):
                ks = tuple(sorted(sum(b[j] for j in c) for c in cycles(p)))
                rhs += vertex_integral(g, N, psis, ks)
            tot += 1
            if rhs != lhs(g, N, e, b):
                bad += 1; print('MISMATCH', g, N, e, b, rhs, lhs(g, N, e, b))
print('checked', tot, 'failures', bad)
