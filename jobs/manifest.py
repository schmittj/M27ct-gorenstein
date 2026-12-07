"""print sha256 of all code files and versions of the software stack; fail if the admcycles checkout is not the
expected clean commit or is not the imported package.  usage: python manifest.py CODEDIR ADMCYCLESDIR COMMIT"""
import sys, os, hashlib, subprocess, platform
if not __debug__:
    raise SystemExit('refusing to run with assertions disabled')
code, adm, commit = sys.argv[1], sys.argv[2], sys.argv[3]
for root, _, files in sorted(os.walk(code)):
    for f in sorted(files):
        if f.endswith(('.py', '.sh')):
            fn = os.path.join(root, f)
            print(hashlib.sha256(open(fn, 'rb').read()).hexdigest(), os.path.relpath(fn, code))
import sage.version, numpy, scipy, admcycles
head = subprocess.run(['git', '-C', adm, 'rev-parse', 'HEAD'], capture_output=True, text=True, check=True).stdout.strip()
dirty = subprocess.run(['git', '-C', adm, 'status', '--porcelain', '--untracked-files=no'], capture_output=True, text=True, check=True).stdout.strip()
if head != commit or dirty:
    raise SystemExit('admcycles checkout is not the expected clean commit: %s dirty=%r' % (head, dirty))
if os.path.realpath(os.path.dirname(admcycles.__file__)) != os.path.realpath(os.path.join(adm, 'admcycles')):
    raise SystemExit('imported admcycles is not the expected checkout: ' + admcycles.__file__)
print('python', platform.python_version(), '| sage', sage.version.version, '| numpy', numpy.__version__, '| scipy', scipy.__version__)
print('admcycles commit', head, '| imported from', os.path.dirname(admcycles.__file__))
print('host', platform.node())
