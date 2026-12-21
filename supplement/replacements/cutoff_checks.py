"""Edge-case diagnostics and two-parameter taper estimates."""
from common29 import *
from math import isqrt

def witnesses(c):
    F=[((par(t&1)+par(t&2))*par(t&4)+(par(t&1)-par(t&2))*par(t&8))//2 for t in cube(4)]
    N=len(F)
    d=2
    A={x:[x^(1<<i) for i in range(4) if F[x]!=F[x^(1<<i)]] for x in cube(4)}
    B={x:[x^(1<<i) for i in range(4) if F[x]==F[x^(1<<i)]] for x in cube(4)}
    need(sum(F)==0)
    for x in range(N):
        need(len(A[x])==len(B[x])==d)
        need(sum(abs(F[x]+F[y]) for y in A[x])+sum(abs(F[x]-F[y]) for y in B[x])==0)
        need(sum(F[x]-F[y] for y in B[x])==0)
    left=set(range(N))
    sizes=[]
    while left:
        todo=[min(left)]
        w=0
        while todo:
            i=todo.pop()
            if i not in left:continue
            left.remove(i)
            todo.extend(B[i])
            w+=1
        sizes.append(w)
    need(len(sizes)>=2)
    need(influence(F)==N*d)
    eq(H(weights(F))/d,log(2))
    print('d=2 heavy component sizes',sizes,'both exact tests T/d = ln 2, I =',d)
    for n in range(1,11):
        n0=2**n
        f=[par(y&1) for y in cube(n)]
        need(influence(f)==n0 and H(weights(f))==0)
        for a in (2,7):
            g=[a-1]+[a]*(n0-1)
            need(wht(g)==[n0*a-1]+[-1]*(n0-1))
            need(sum(abs(g[i]-g[i^(1<<j)]) for i in cube(n) for j in range(n))==2*n)
            c['one-vertex tables']+=1
    for k in range(1,14,2):
        l=k//2
        f=[1 if size(x)<=l else -1 for x in cube(k)]
        corr=Fr(sum(par(x)*y for x,y in enumerate(f)),2**k)
        B=Fr(comb(2*l,l),4**l)
        need(corr==(-1)**l*B and Fr(influence(f),2**k)==k*B)
        need(max(sum(y!=f[x^(1<<i)] for i in range(k)) for x,y in enumerate(f))==l+1)
        for a in (k+1,k*k+1):
            err=Fr(sum((a*y-a*par(x)-k+2*size(x))**2 for x,y in enumerate(f)),a*a*2**k)
            eq(err,2-2*corr-2*B*k/a+Fr(k,a*a)+(Fr(2,a) if k==1 else 0))
            c['majority and parity']+=1

def parameters(c):
    def samples(center,w,M,k,upper):
        s={0,1,upper,round(center)}
        for sign in (-1,1):
            for j in (0,M//2,M):
                v=floor(center+sign*(w+j*k))
                for u in range(v-k-1,v+k+2):
                    if 0<=u<=upper:s.add(u)
        return sorted(s)
    for d in (10**8,10**10,10**12):
        M=1+isqrt(d-1)
        w=sqrt(d)*log(d)
        for k,I in ((1,1.),(2,1.),(3,.75),(3,1.5)):
            j=floor((d-4*w-1)/I)
            mu=1+j*I
            for alpha in (.5,2.,3.):
                for full in (False,True):
                    l=floor((alpha*d/2-20*w)/I) if full else 0
                    mu2=l*I
                    need(l>=0 and 1+(j+l)*k+d<=d*d)
                    first=samples(mu,w,M,k,1+j*k)
                    extra=samples(mu2,w,M,k,l*k) if full else [0]
                    base=(1+(j+l)*k)/M
                    def amp(s,t):
                        return max(0,M-ceil(max(0,abs(s-mu)-w,abs(t-mu2)-w)/k))
                    for s,t in product(first,extra):
                        z=amp(s,t)
                        if z:
                            need(d-7*w<=s<=d-k)
                            if full:need(t<=alpha*d/2-18*w)
                            le(base+2*(d-s)+2*t,alpha*d)
                        else:
                            le(base,alpha*d)
                            c['zero vertices']+=1
                        for h in (-k,-1,1,k):
                            for y in ([amp(s+h,t),amp(s,t+h)] if full else [amp(s+h,t)]):
                                need(abs(z-y)<=1)
                                if min(z,y)==0 and z!=y:c['zero crossings']+=1
                        c['sensitivity pairs']+=1
                    tail=log(4)-2*w*w/(max(j,l)*k*k)
                    c['tail certified numerically' if tail<=-log(d)**1.5 else 'tail not certified']+=1
                    c['parameter rows']+=1

if __name__=='__main__':
    c=Counter()
    witnesses(c)
    parameters(c)
    print('Cutoff and comparison diagnostics',dict(c))
