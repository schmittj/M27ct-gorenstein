import sys, time, random
sys.path.insert(0, '.')
from ctpair import *
t0=time.time()
for k in range(6):
    print(k, len(trees(2, tuple(range(1,8)), k)), '%.1f'%(time.time()-t0), flush=True)
for (g,n,r) in [(2,5,3),(2,6,3)]:
    t0=time.time(); G=generators(g,n,r); print((g,n,r), len(G), '%.1f'%(time.time()-t0), flush=True)
