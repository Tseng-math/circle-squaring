"""Rebuild and execute the certificate in a fresh temporary directory.

Python 3.10+ and GNU C++ with OpenMP are required. No network or packages.
Times and approximate decimals in the logs do not enter the tests.
"""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
inputs = ['constants.py', 'local.cpp', 'weights.txt', 'near.cpp', 'ntt.h',
          'fixed.h', 'far.cpp', 'fixed_fft.h', 'verify.py']


def digest_check():
    expected = {}
    for line in (ROOT/'INPUTS.sha256').read_text('ascii').splitlines():
        digest, name = line.split()
        if name in expected:
            raise ValueError('duplicate checksum')
        expected[name] = digest
    if sorted(expected) != sorted(inputs):
        raise ValueError('incomplete checksum list')
    for name in inputs:
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest() != expected[name]:
            raise ValueError('digest mismatch for '+name)
    print('Input hashes PASS', flush=True)


def execute(args, log, end):
    print('Running', *args, flush=True)
    lines = []
    with subprocess.Popen(args, cwd=ROOT, text=True, stdout=subprocess.PIPE) as p:
        for line in p.stdout:
            print(line, end='', flush=True)
            lines.append(line)
        if p.wait():
            raise RuntimeError('nonzero status for '+str(args))
    text = ''.join(lines)
    if not text.rstrip().endswith(end):
        raise ValueError('incomplete verifier output')
    if log:
        log.write_text(text, encoding='utf8')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers', type=int, default=4, choices=range(1,9))
    ap.add_argument('--logs', type=Path, help='new directory for plain text logs')
    ap.add_argument('--quick', action='store_true', help='check constants and local transportation only')
    ap.add_argument('--portable', action='store_true', help='omit -march=native')
    ap.add_argument('--ubsan', action='store_true', help='enable undefined behavior checks (slower)')
    options = ap.parse_args()
    digest_check()
    if options.logs:
        options.logs.mkdir(exist_ok=False,parents=True)
    def logfile(name):
        return options.logs/(name+'.txt') if options.logs else None
    execute([sys.executable, '-I', 'constants.py'], logfile('constants'), 'final budget PASS')
    jobs=[('local',['weights.txt'],'LOCAL PASS')]
    if not options.quick:
        jobs += [('far',['0','14',str(options.workers)],'FAR FINITE PASS'),
                 ('near',['0','64',str(options.workers)],'NEAR PASS')]
    flags=['g++','-std=c++20','-O3','-fopenmp','-Wall','-Wextra','-D_GLIBCXX_ASSERTIONS']
    if not options.portable:
        flags.append('-march=native')
    if options.ubsan:
        flags += ['-fsanitize=undefined','-fno-sanitize-recover=all']
    with tempfile.TemporaryDirectory(prefix='tarski-verify-') as d:
        for name,args,last in jobs:
            exe = str(Path(d)/name)
            subprocess.run(flags+[name+'.cpp','-o',exe], cwd=ROOT, check=True)
            execute([exe]+args, logfile(name), last)
    print('Partial verification only.' if options.quick else 'ALL CHECKS PASS', flush=True)


if __name__=='__main__':
    main()
