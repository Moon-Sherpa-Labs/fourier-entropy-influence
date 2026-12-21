"""Changing the sign and thinning the correlated part in all ordered pairs up to 3 bits."""
from common28 import *

def check(f,g,c):
    n=len(f).bit_length()-1
    N=len(f)
    a,b=wht(f),wht(g)
    dot=abs(sum(x*y for x,y in zip(f,g)))
    need(abs(sum(x*y for x,y in zip(a,b)))==N*dot)
    c['ordered pairs']+=1
    if not dot:
        c['orthogonal']+=1
        return
    for k in range(1,n+1):
        M=sum(comb(size(s),k)*x*x for s,x in enumerate(b))/N**2
        for D in range(k,n+1):
            good=[s for s in cube(n) if a[s] and k<=size(s)<=D]
            excluded=N**2-sum(a[s]**2 for s in good)
            if excluded>=dot**2:
                c['no positive gamma']+=1
                continue
            L=-log(max(a[s]**2 for s in good)/N**2)
            eps=(dot-sqrt(excluded))/N
            G=-log(eps)
            scores={s:abs(a[s]*b[s]) for s in good if b[s]}
            Z=sum(scores.values())
            le(eps,Z/N**2)
            if Z>abs(sum(a[s]*b[s] for s in good)):c['cancellations in window']+=1
            S=H(scores.values())
            le(L-2*G,S)
            le(fsum(x/Z*log(x*N**2/(Z*b[s]**2)) for s,x in scores.items()),2*G)
            u=Counter()
            for s,x in scores.items():
                for T in subsets(s):
                    if size(T)==k:u[T]+=x/(Z*comb(size(s),k))
            U=H(u.values())
            eq(sum(u.values()),1)
            le(k/D*(S-log(D-k+1)),U)
            W=R=0.
            for T,x in u.items():
                full=[s for s in cube(n) if T&s==T]
                r=sum(b[s]**2 for s in full)
                rt=sum(b[s]**2 for s in full if size(s)<=D)
                w=sum(b[s]**2/comb(size(s),k) for s in full if size(s)<=D)
                le(w,rt)
                W-=x*log(w/N**2)
                R-=x*log(r/N**2)
                for j in [2,4]:
                    need(rt**j*(N**2)**(j-1)<=
                          (2*j-1)**((D-k)*j)*4**((j-1)*(k-1))*r**(2*j-1))
                    c['exact derivative inequalities']+=1
            le(W,U+2*G)
            le(U,log(M)+R)
            for j in [2,4]:
                beta=2-1/j
                z=(D-k)*log(2*j-1)+(1-1/j)*(k-1)*log(4)
                le(R,(W+z)/beta)
                bound=(1-1/beta)*k/D*(L-2*G-log(D-k+1))-(2*G+z)/beta
                le(bound,log(M))
                c['correlation inequalities']+=1
            c['positive gamma windows']+=1

if __name__=='__main__':
    c=Counter()
    for n in range(1,4):
        for f in signs(n):
            for g in signs(n):check(f,g,c)
    print('Sign pairs and moments',dict(c))
    print('Formula alone on hypothetical scales. No such signs constructed.')
    for R in [20,50,100,300]:
        D=R**3
        L=R*D
        k=ceil(12*D/R)
        G=log(4)
        bound=(k/D*(L-2*G-log(D-k+1))-2*(2*G+(D-k)*log(3)+(k-1)*log(2)))/3
        print('R, k/D, log moment lower / D, log(norm/D) lower / R',
              R,round(k/D,6),round(bound/D,6),round((bound/k+log(k/D)-1)/R,6))
