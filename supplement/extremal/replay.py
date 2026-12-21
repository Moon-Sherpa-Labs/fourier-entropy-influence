"""Reproduce the extremal and finite checks locally, in a fresh directory."""
import difflib
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import shutil
import os
import argparse

HOME=Path(__file__).resolve().parent
REC=HOME/'records'
ENV={**os.environ,**{k:'1' for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS')}}

def raw(p):
    return gzip.decompress(p.read_bytes()) if p.name.endswith('.gz') else p.read_bytes()

def same(p,q):
    if raw(p)!=raw(q):raise ValueError('nonmatching record '+p.name)

def run(script,record=None,args=()):
    p=subprocess.run([sys.executable,'-B','-W','error',script+'.py',*map(str,args)],
                     env=ENV,cwd=HOME,stdout=subprocess.PIPE,check=True,text=True)
    if record is not None:
        saved=record.read_text()
        if p.stdout!=saved:
            print(''.join(difflib.unified_diff(saved.splitlines(True),p.stdout.splitlines(True))))
            raise ValueError('output mismatch '+script)
    print(script,'OK',p.stdout.strip().splitlines()[-1],flush=True)

def reproduce(home,full):
    if full:
        run('disposition',args=['build',home])
        for p in ['classes.csv','index.json']+[f'kept-{n}.bin.gz' for n in range(7)]:
            same(home/p,REC/p)
        run('run_direct',args=[home])
        run('run_six',args=[home])
        same(home/'six-cross.txt',REC/'six-cross.txt')
    else:
        for path in REC.iterdir():
            if path.name not in ('observed.csv','point-ties.json'):shutil.copyfile(path,home/path.name)
    for n in range(6):
        p=f'direct-{n}.txt.gz'
        same(home/p,REC/p)
        same(home/p,HOME/'strengthened'/p)
    same(REC/'verification.txt',HOME/'strengthened'/'verification.txt')
    run('normalization',REC/'normalization.txt')
    run('verify',REC/'verification.txt',[home])
    for p in ['observed.csv','point-ties.json']:same(home/p,REC/p)
    run('moves',REC/'moves.txt',[home])
    run('skew_checks',HOME/'skew-checks.txt')
    run('block_checks',REC/'blocks.txt')
    print('PASS. '+('Full regeneration including the direct and screened scans.' if full else
                    'Saved streams and fresh arithmetic checks. Use --full to regenerate scans.'))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    cli=parser.parse_args()
    # Retain a failed comparison for inspection. On success remove only our temp output.
    tmp=Path(tempfile.mkdtemp(prefix='fei-six-'))
    try:
        reproduce(tmp,cli.full)
    except BaseException:
        print('Comparison output retained in',tmp,flush=True)
        raise
    else:
        shutil.rmtree(tmp)
