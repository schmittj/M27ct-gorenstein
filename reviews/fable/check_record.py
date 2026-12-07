"""Round-3 consistency check of results/final3 (pure python, no sage). Run from the investigation root."""
import re, subprocess, hashlib, sys
from math import factorial
R = 'results/final3/final3/'
C = '9c3c2c4'
ok = True
def chk(c, msg):
    global ok
    print(('PASS ' if c else 'FAIL ') + msg)
    ok = ok and bool(c)
# hashes
man = open(R + 'manifest.txt').read().splitlines()
end = open(R + 'manifest_end.txt').read().splitlines()
chk(man[:len(end)] == end, 'manifest_end equals head of manifest (%d lines)' % len(end))
tracked = subprocess.run(['git', 'ls-tree', '-r', '--name-only', C], capture_output=True, text=True).stdout.split()
codefiles = {}
for l in man:
    m = re.fullmatch(r'([0-9a-f]{64}) (\S+\.(?:py|sh))', l)
    if m:
        codefiles[m.group(2)] = m.group(1)
for f, h in sorted(codefiles.items()):
    blob = subprocess.run(['git', 'show', C + ':' + f], capture_output=True).stdout
    chk(hashlib.sha256(blob).hexdigest() == h, 'sha256 %s' % f)
print('manifest code files:', sorted(codefiles))
print('tracked .py/.sh at commit not in manifest:', [f for f in tracked if f.endswith(('.py', '.sh')) and f not in codefiles])
chk(open('results/final3/code_final3/GIT_COMMIT.txt').read().strip() == subprocess.run(['git', 'rev-parse', C], capture_output=True, text=True).stdout.strip(), 'GIT_COMMIT')
orb = [l for l in man if l.startswith('orbit list sha256')][0].split()[-1]
chk(any(l == orb + '  s1/orbits274.pkl' for l in man), 'orbit digest repeated at end')
fl = open(R + 'final.log').read()
print('manifest sha256', hashlib.sha256(open(R + 'manifest.txt', 'rb').read()).hexdigest(), '(final.log cites', fl.split()[-1], ')')
chk(hashlib.sha256(open(R + 'manifest.txt', 'rb').read()).hexdigest() == fl.split()[-1], 'final.log manifest digest (may fail only through line-ending conversion)')
# hook lengths
def parts(n, m=None):
    m = m or n
    if n == 0:
        yield ()
        return
    for k in range(min(n, m), 0, -1):
        for r in parts(n - k, k):
            yield (k,) + r
def dim(lam):
    conj = [sum(1 for x in lam if x > j) for j in range(lam[0])]
    h = 1
    for i, x in enumerate(lam):
        for j in range(x):
            h *= (x - j) + (conj[j] - i) - 1
    return factorial(sum(lam)) // h
P7 = list(parts(7))
chk(len(P7) == 15 and sum(dim(l)**2 for l in P7) == 5040, '15 partitions, sum dim^2 = 5040 (hook formula)')
s4 = open(R + 's4/stage4.log').read()
pair = {}
for p in (65521, 65519):
    d = {}
    for m in re.finditer(r'\(c\) p %d lambda \(([\d, ]+)\) dim (\d+) block \((\d+), (\d+)\) rank sage (\d+) rank plain (\d+)' % p, s4):
        lam = tuple(int(x) for x in m.group(1).replace(' ', '').split(',') if x)
        d[lam] = tuple(int(m.group(i)) for i in range(2, 7))
    chk(set(d) == set(P7), 'stage4 p=%d: all 15 partitions once' % p)
    chk(len(re.findall(r'\(c\) p %d lambda' % p, s4)) == 15, 'stage4 p=%d exactly 15 lines' % p)
    chk(all(v[0] == dim(l) for l, v in d.items()), 'stage4 p=%d dims = hook formula' % p)
    chk(all(v[1] == v[2] and v[3] == v[4] for v in d.values()), 'stage4 p=%d square blocks, sage rank = plain rank' % p)
    chk(sum(v[0] * v[1] for v in d.values()) == 1036115, 'stage4 p=%d sum dim*mult = 1036115' % p)
    chk(sum(v[0] * v[3] for v in d.values()) == 52330, 'stage4 p=%d sum dim*rank = 52330' % p)
    pair[p] = d
chk(pair[65521] == pair[65519], 'stage4 primes agree')
for p in (65521, 65519):
    s3 = open(R + 's3/stage3c_%d.log' % p).read()
    d = {}
    for m in re.finditer(r'lambda \(([\d, ]+)\) dim (\d+) mult (\d+) relation rank (\d+) target (\d+) (\S+) relations used (\d+)', s3):
        lam = tuple(int(x) for x in m.group(1).replace(' ', '').split(',') if x)
        d[lam] = tuple(int(m.group(i)) for i in range(2, 6)) + (m.group(6), int(m.group(7)))
    chk(set(d) == set(P7) and s3.count('lambda (') == 15, 'stage3c p=%d: all 15 partitions once' % p)
    chk(all(v[4] == 'OK' for v in d.values()), 'stage3c p=%d all OK' % p)
    chk(all(v[0] == dim(l) == pair[p][l][0] and v[1] == pair[p][l][1] for l, v in d.items()), 'stage3c p=%d dim, mult agree with stage4' % p)
    chk(all(v[2] == v[3] == v[1] - pair[p][l][3] for l, v in d.items()), 'stage3c p=%d relation rank = target = mult - pairing rank' % p)
    chk(sum(v[0] * v[2] for v in d.values()) == 983785, 'stage3c p=%d weighted relation rank 983785' % p)
    chk(sum(v[0] * (v[1] - v[2]) for v in d.values()) == 52330, 'stage3c p=%d upper bound 52330' % p)
    chk(all(v[5] == 46517 or v[1] == 0 for v in d.values()), 'stage3c p=%d relations used 46517 whenever mult > 0' % p)
s1 = open(R + 's1/stage1.log').read()
sizes = eval(re.search(r'orbit sizes (\[.*\])', s1).group(1))
chk(sum(a * b for a, b in sizes) == 1036115 and sum(b for a, b in sizes) == 4570, 'stage1 orbit sizes sum to 1036115, count 4570')
chk(all(5040 % a == 0 for a, b in sizes), 'orbit sizes divide 5040')
ed = eval(re.search(r'orbits by number of edges (\[.*\])', s1).group(1))
chk(sum(b for a, b in ed) == 4570, 'orbits by edges sum to 4570')
chk(pair[65521][(7,)][1] == 4570, 'mult of trivial rep = number of orbits')
s3a = open(R + 's3/stage3a.log').read(); s3b = open(R + 's3/stage3b.log').read(); s5 = open(R + 's5/stage5.log').read()
low = eval(re.search(r'low degree generators (\{.*\})', s3a).group(1))
chk(sum(low.values()) == 954 and 'of 954' in s3b, 'glue jobs 954 = number of low-degree orbit reps')
glued = int(re.search(r'total glued relations (\d+)', s3b).group(1)); inter = int(re.search(r'interior \(2,7,4\): relations (\d+)', s3a).group(1))
chk(glued + inter == 46517, 'glued %d + interior %d = 46517' % (glued, inter))
chk('relations 46517' in s5 and 'pairing rows 4570' in s5 and s5.count('nonzero mod p: 0 ') == 2, 'stage5 counts and zero products at both primes')
allt = open(R + 's1/stage1.log').read() + open(R + 's2/stage2.log').read() + s3a + s3b + s4 + s5 + open(R + 's3/stage3c_65519.log').read() + open(R + 's3/stage3c_65521.log').read()
bad = [l for l in allt.splitlines() if re.search(r'(?i)error|traceback|fail|warn|skip|mismatch|not |killed|exception|assert', l)]
print('lines matching warning patterns:'); [print('   ', l) for l in bad]
types = eval(re.search(r'vertex types (\[.*\])', s3a).group(1))
done = set(tuple(int(x) for x in m.groups()) for m in re.finditer(r'^type \((\d+), (\d+), (\d+)\) relations', s3a, re.M))
print('vertex types', len(types), 'computed', len(done), 'missing', sorted(set(types) - done))
print('ALL PASS' if ok else 'SOME FAILED')
