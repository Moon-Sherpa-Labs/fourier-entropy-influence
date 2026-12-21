"""Check the retained terms of the corrected arbitrary completion bound."""
from common31 import *

def paired(h,k):
    z=2*h
    ell=tuple(prod(-1 if ((s>>(2*i))&3)==3 else 1 for i in range(h)) for s in cube(z))
    f=ell+(1,)*(len(ell)*((1<<k)-1))
    positive=trials=0
    for X in (biases(z),tuple(Q(0) for _ in range(z)),tuple(Q(1,3) for _ in range(z))):
        for C in (biases(k),(Q(0),)*k,(Q(-1,2),)*k):
            m=prod((1+t)/2 for t in C)
            for i in range(z):
                x=list(X+C)
                x[i]=Q(0)
                b,u,p=tab(f,x)
                v=0
                for s in cube(z+k):
                    if s>>i&1 or s<1<<z or not (s>>(i^1)&1):continue
                    need(abs(b[s])==abs(b[s+(1<<i)]))
                    v+=u[s]*b[s+(1<<i)]**2
                need(v==m*(1-m)*(1-X[i^1]**2)/4)
                positive+=int(v>0)
                trials+=1
    return positive,trials

if __name__=='__main__':
    total=0
    for h,k in ((1,1),(1,3),(2,2),(3,1),(3,3)):
        a,b=paired(h,k)
        need(a==b)
        total+=b
    print('Corrected sibling plus nonempty control label, positive rational comparisons',total)
    print('PASS. Conditioning on a nonempty control label alone is not used.')
