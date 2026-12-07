"""vertex_integral(g, n, psis, kappas) vs admcycles: int lambda_g psi^psis kappa_kappas."""
import sys, random, itertools
sys.path.insert(0, '/path/to/admcycles')
sys.path.insert(0, '.')
from sage.all import QQ, Partitions
from admcycles import lambdaclass, psiclass, kappaclass
from ctpair import vertex_integral
bad = tot = 0
random.seed(3)
for (g, n) in [(0, 5), (0, 6), (1, 2), (1, 4), (1, 5), (2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2)]:
    D = 2 * g - 3 + n
    cases = []
    for dk in range(D + 1):
        for kp in Partitions(dk):
            kp = tuple(sorted(kp))
            # all psi exponent vectors of degree D-dk on markings 1..n
            for comp in itertools.product(range(D - dk + 1), repeat=n):
                if sum(comp) == D - dk:
                    cases.append((kp, comp))
    if len(cases) > 60:
        cases = random.sample(cases, 60)
    for kp, comp in cases:
        c = lambdaclass(g, g, n)
        for i, e in enumerate(comp):
            if e: c = c * psiclass(i + 1, g, n) ** e
        for a in kp:
            c = c * kappaclass(a, g, n)
        ref = c.evaluate()
        mine = vertex_integral(g, n, tuple(sorted(e for e in comp if e)), kp)
        tot += 1
        if QQ(mine) != ref:
            bad += 1; print('MISMATCH', g, n, kp, comp, mine, ref)
    print((g, n), 'done', flush=True)
print('vertex integrals checked', tot, 'failures', bad)
