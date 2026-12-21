"""Regenerate all raw direct enumeration records, dimensions zero through five."""
from pathlib import Path
import gzip
import subprocess
import tempfile
import sys
import shutil

ROOT=Path(__file__).resolve().parent

def log_table(n):
    N=1<<n
    # floor(4096 log2(N^2 / w)) via bit lengths of exact integer quotients.
    p=(N*N)**4096
    out=[0]
    for a in range(1,N+1):
        w=a*a
        b=w**4096
        e=(p//b).bit_length()-1
        if not ((b<<e)<=p<(b<<(e+1))):raise ValueError('bad floor')
        out.append(w*e)
    return out

def sweep(target):
    target.mkdir(exist_ok=True,parents=True)
    compiler=shutil.which('clang++') or shutil.which('c++')
    if not compiler:raise RuntimeError('C++17 compiler needed')
    with tempfile.TemporaryDirectory(dir=target) as td:
        tmp=Path(td)
        exe=tmp/'direct'
        subprocess.run([compiler,'-std=c++17','-O3','-Wall','-Wextra','-Werror',
                        str(ROOT/'direct.cpp'),'-o',str(exe)],check=True)
        for d in range(6):
            fn=target/('direct-'+str(d)+'.txt.gz')
            if fn.exists():raise FileExistsError(fn)
            data=' '.join(map(str,[d]+log_table(d)))+'\n'
            path=tmp/'raw'
            with path.open('wb') as output:
                subprocess.run([str(exe)],input=data.encode(),stdout=output,check=True)
            record=path.read_bytes()
            end=record.splitlines()[-1].decode()
            if not end.startswith(f'end {d} {1<<(1<<d)} '):raise ValueError('coverage')
            fn.write_bytes(gzip.compress(record,compresslevel=8,mtime=0))
            print(end,flush=True)
if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('Give a fresh output directory')
    sweep(Path(sys.argv[1]).resolve())
