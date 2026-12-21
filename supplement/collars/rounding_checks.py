"""Exact checks of slices, clipping and counting, with illustrative log estimates."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'leveled'))
from walklib import *

from math import isqrt

def clip(x,y):
    return (1 if x*y>=0 else -1)*min(abs(x),abs(y))

def clips():
    c=0
    for M in range(1,9):
        r=range(-M,M+1)
        for x,y,z in product(r,repeat=3):
            a=clip(x,y)
            need(a in r and a==clip(y,x)==-clip(x,-y))
            need(abs(a)==min(abs(x),abs(y)))
            need(abs(a-clip(z,y))<=abs(x-z))
            need(abs(a+clip(z,y))<=abs(x+z))
            need(abs(a-clip(x,z))<=abs(y-z))
            c+=1
    need(clip(1,1)==1 and Fr(1,2)**2 not in [Fr(i,2) for i in range(-2,3)])
    print('Clipping, signed and unsigned edge comparisons',c,'grid product failure M=2')

def forced():
    c=0
    for r,M in [(2,1),(3,1),(4,1),(4,2)]:
        heights=[min(M,-M+x.bit_count()) for x in cube(r)]
        holes=[x for x,a in enumerate(heights) if abs(a)<M]
        best=r
        for w in product((-1,1),repeat=len(holes)):
            b=[a//M for a in heights]
            for x,y in zip(holes,w):b[x]=y
            sm=max(sum(a!=b[x^(1<<i)] for i in range(r)) for x,a in enumerate(b))
            need(sm>=r-2*M+1)
            best=min(best,sm)
            c+=1
        print('Origin slice r M holes exact minimum lower bound',r,M,len(holes),best,r-2*M+1)
    print('All completions on these slices',c)

def rates():
    for d in [10**6,10**8,10**12,10**16,10**22,10**36]:
        M=1+isqrt(d-1)
        w=M*log(d)
        r=floor(20*M*w)
        le(r+d,d*d)
        le(r/M,20*w)
        logball=log(2*M+1)+2*M*log(r)-r*log(2)
        le(logball,-log(d)**1.5)
        w0=sqrt(d)*log(d)**.875
        rp=floor(20*M*(w-w0))
        le(20*w0+rp/M,20*w)
        need(rp>2*M)
        print('Illustrative d, basic lower upper and seed lower per d ln d',d,
              *(round(x/(d*log(d)),6) for x in [r-2*M+1,r+d,rp-2*M+1]))

if __name__=='__main__':
    clips()
    forced()
    rates()
