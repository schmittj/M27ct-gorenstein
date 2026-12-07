"""Independent check of ctpair.vertex_integral.
Reference 1 (own code): int_{g,n} lam psi^e kappa_{a1} K = int_{g,n+1} lam psi^e psi_{n+1}^{a1+1} prod_{a in K}(kappa_a - psi_{n+1}^a)
 (pi^* kappa_a = kappa_a - psi_{n+1}^a, psi_i^e psi_{n+1} = pi^*psi_i^e psi_{n+1}), base case multinomial * b_g with b_g
 computed from Bernoulli numbers.
Reference 2: admcycles (lambdaclass * psi * kappa).evaluate() on a sample."""
import sys, random
from fractions import Fraction
from math import factorial, comb
from itertools import combinations_with_replacement
sys.path.insert(0, '.')
import ctpair

def bernoulli(m):
    B = [Fraction(0)] * (m + 1); B[0] = Fraction(1)
    for k in range(1, m + 1):
        B[k] = -sum(comb(k + 1, j) * B[j] for j in range(k)) / (k + 1)
    return B[m]

def bg(g):
    if g == 0:
        return Fraction(1)
    return Fraction(2 ** (2 * g - 1) - 1, 2 ** (2 * g - 1)) * abs(bernoulli(2 * g)) / factorial(2 * g)

def ref(g, n, exps, kappas):
    """exps: list of length n (exponent per marking); kappas: list"""
    if not kappas:
        D = 2 * g - 3 + n
        if sum(exps) != D or D < 0:
            return Fraction(0)
        r = factorial(D)
        for e in exps:
            r //= factorial(e)
        return bg(g) * r
    a1, rest = kappas[0], kappas[1:]
    tot = Fraction(0)
    # expand prod_{a in rest} (kappa_a - psi^a): choose subset S of rest going to psi
    m = len(rest)
    for mask in range(1 << m):
        add = sum(rest[i] for i in range(m) if mask >> i & 1)
        kk = [rest[i] for i in range(m) if not mask >> i & 1]
        sign = (-1) ** bin(mask).count('1')
        tot += sign * ref(g, n + 1, list(exps) + [a1 + 1 + add], kk)
    return tot

def parts(d, mx=None):
    if mx is None: mx = d
    if d == 0:
        yield []
        return
    for p in range(min(d, mx), 0, -1):
        for r in parts(d - p, p):
            yield [p] + r

assert bg(1) == ctpair._BG[1] and bg(2) == ctpair._BG[2] and bg(3) == ctpair._BG[3]
print('b_g ok', bg(1), bg(2), bg(3))
bad = tot = 0
for g in range(0, 4):
    for n in range(1, 10):
        D = 2 * g - 3 + n
        if D < 0 or 2 * g - 2 + n <= 0:
            continue
        for dk in range(0, D + 1):
            for kp in parts(dk):
                # psi exponent vectors: partitions of D-dk into at most n parts (sorted), as vertex_integral wants
                for pp in parts(D - dk):
                    if len(pp) > n:
                        continue
                    ex = pp + [0] * (n - len(pp))
                    r = ref(g, n, ex, kp)
                    m = ctpair.vertex_integral(g, n, tuple(sorted(pp)), tuple(sorted(kp)))
                    tot += 1
                    if r != m:
                        bad += 1
                        if bad < 10: print('MISMATCH', g, n, pp, kp, r, m)
print('own reference: checked', tot, 'failures', bad)
# wrong-degree inputs must give 0
z = 0
for g in range(3):
    for n in range(1, 7):
        if 2 * g - 2 + n <= 0: continue
        D = 2 * g - 3 + n
        for dd in list(range(0, D)) + [D + 1, D + 2]:
            for dk in range(dd + 1):
                for kp in parts(dk):
                    for pp in parts(dd - dk):
                        if len(pp) <= n and ctpair.vertex_integral(g, n, tuple(sorted(pp)), tuple(sorted(kp))) != 0:
                            z += 1
print('nonzero at wrong degree:', z)
if len(sys.argv) > 1:
    sys.path.insert(0, '/path/to/admcycles')
    from admcycles import lambdaclass, psiclass, kappaclass
    random.seed(5)
    allc = []
    for g in range(1, 4):
        for n in range(1, 7 if g < 3 else 3):
            D = 2 * g - 3 + n
            for dk in range(1, D + 1):
                for kp in parts(dk):
                    for pp in parts(D - dk):
                        if len(pp) <= n:
                            allc.append((g, n, pp, kp))
    random.shuffle(allc)
    b2 = 0
    for (g, n, pp, kp) in allc[:int(sys.argv[1])]:
        c = lambdaclass(g, g, n)
        for i, e in enumerate(pp):
            c = c * psiclass(i + 1, g, n) ** e
        for a in kp:
            c = c * kappaclass(a, g, n)
        r = c.evaluate()
        m = ctpair.vertex_integral(g, n, tuple(sorted(pp)), tuple(sorted(kp)))
        if Fraction(int(r.numerator()), int(r.denominator())) != m:
            b2 += 1; print('ADM MISMATCH', g, n, pp, kp, r, m)
    print('admcycles: checked', min(len(allc), int(sys.argv[1])), 'failures', b2)
