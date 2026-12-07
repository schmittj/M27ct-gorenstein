import sys, time, random
from admcycles.DR.graph import all_strata
from admcycles.DR.relations import FZ_param_list, FZ_coeff
from admcycles.DR.moduli import MODULI_CT
for (g, d, r, ns, npar) in [(2, 5, 3, 2000, 6), (1, 7, 3, 2000, 6), (0, 8, 3, 2000, 6), (2, 7, 4, 3000, 8)]:
    marks = tuple(range(1, d + 1))
    t0 = time.time()
    S = all_strata(g, r, marks, MODULI_CT)
    params = FZ_param_list(3 * r - g - 1, marks)
    # S_d-orbit representatives of parameters: exponents non-increasing in the marking
    reps = [P for P in params if all(P[1][i][1] >= P[1][i + 1][1] for i in range(len(P[1]) - 1))]
    print((g, d, r), 'strata', len(S), 'params', len(params), 'sorted reps', len(reps), 'setup %.0fs' % (time.time() - t0), flush=True)
    random.seed(3)
    nums = random.sample(range(len(S)), min(ns, len(S)))
    for P in random.sample(reps, min(npar, len(reps))):
        t0 = time.time()
        nz = sum(1 for num in nums if FZ_coeff(num, P, g, r, marks, MODULI_CT) != 0)
        print('   param', P[0], [x[1][0] for x in P[1]], 'nonzero %d/%d' % (nz, len(nums)), '%.2f ms/call' % (1000 * (time.time() - t0) / len(nums)), flush=True)
print('DONE')
