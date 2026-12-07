"""Round 2: does the check 'relation rank == mult - pairing rank' in stage3c detect a false relation?
Takes a copy of a work dir produced by t_pipeline.py, corrupts one coefficient of one interior relation (or
moves one entry to a different generator of the same orbit), and runs the production stage3c.do_lam for
every lambda.  usage: t_teeth.py ADMPATH CODEDIR WORKDIR n mode   (mode = coeff | shift)"""
import sys, os, pickle, importlib
ADM, CODE, WORK, n, mode = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
sys.path.insert(0, ADM); sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, 'jobs'))
import sage.all
from sage.all import Partitions
run1, run3 = os.path.join(WORK, 's1'), os.path.join(WORK, 's3')
O = pickle.load(open(os.path.join(run1, 'orbits274.pkl'), 'rb'))
L = pickle.load(open(os.path.join(run3, 'int274.pkl'), 'rb'))
o, pos, num, den = [list(x) for x in L[0]]
j = max(range(len(o)), key=lambda i: len(O[o[i]][0]))
if mode == 'coeff':
    num[j] += den[j]
else:
    used = set(zip(o, pos))
    free = [q for q in range(len(O[o[j]][0])) if (o[j], q) not in used]
    pos[j] = free[0]
L[0] = (o, pos, num, den)
pickle.dump(L, open(os.path.join(run3, 'int274.pkl'), 'wb'))
sys.argv = ['stage3c.py', CODE, run1, run3, '1', '65521', os.path.join(WORK, 'pair_ranks.pkl')]
s3c = importlib.import_module('stage3c')
det = 0
for lam in Partitions(n):
    lam = tuple(int(x) for x in lam)
    _, d, m, rk, target, nrel, t = s3c.do_lam(lam)
    det += rk != target
    print('  lambda', lam, 'mult', m, 'rank', rk, 'target', target, 'EXCEEDS' if rk > target else ('short' if rk < target else 'equal'))
print('corruption mode', mode, ': lambdas where the stage3c equality check fails:', det, 'DETECTED' if det else 'NOT DETECTED')
