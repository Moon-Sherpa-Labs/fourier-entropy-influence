"""Verify critical-point formulas off the maximum against exact polynomial interpolation."""
from jets import *

def L2(t):
    return 2*lq(abs(t))

def remainder(r,t):
    # integral of 2(1-s)*ln|r+st|^2 via second antiderivative
    def V(x):
        return x*x*(L2(x)-3) if x else 0.
    return (V(r+t)-V(r)-float(2*r*t)*(L2(r)-2))/float(t*t)

def check(f,x,K):
    b,u,p=tab(f,x)
    n=len(x)
    N=len(p)
    G,I=raw31(f,x)
    F=G-K*float(I)
    A=[-L2(t)-K*s.bit_count() if t else 0. for s,t in enumerate(b)]
    diag=[]
    D=ent31(p)
    L=0.
    B=0.
    stats=Counter()
    for j,v in enumerate(x):
        i=1<<j
        m=[s for s in cube(n) if not s&i]
        active=[s for s in m if b[s+i]]
        need(all(b[s] for s in active))
        pi=sum(u[s]*b[s+i]**2 for s in active)
        need(sum(u[s]*b[s+i]*b[s] for s in active)==v*pi)
        D+=ent31([p[s]+p[s+i] for s in m])-ent31(p)
        B+=fsum(float(p[s]+p[s+i])*lq((p[s]+p[s+i])/p[s]) for s in active)
        r={s:b[s]/b[s+i] for s in active}
        w={s:float(u[s]*b[s+i]**2) for s in active}
        gp=2*fsum(w[s]*(float(r[s])*(A[s]-1)-float(v)*A[s+i]) for s in active)
        gpp=-2*fsum(w[s]*(3+L2(r[s])-K) for s in active)
        a,h=GH(*jet(f,x,[int(z==j) for z in range(n)]),K)
        eq(a,gp);eq(h,gpp)
        L+=float(u[i])*h/2
        diag.append(h)
        if pi:
            E=fsum(w[s]*L2(r[s]) for s in active)/float(pi)
            le(E,lq((1-u[i]*pi)/pi))
        for t in (-1-v,1-v):
            y=list(x)
            y[j]+=t
            Y,J=raw31(f,y)
            g=fsum(w[s]*(3+remainder(r[s],t)-K) for s in active)
            eq(Y-K*float(J),F+float(t)*gp-float(t*t)*g)
            stats['endpoint secants']+=1
            for s in active:
                stats['interior crossings']+=int(r[s]*(r[s]+t)<0)
                stats['zero at endpoint']+=int(r[s]+t==0)
        stats['diagonals']+=1
    eq(L,D+B-3*float(I)-F)
    for j,v in enumerate(x):
        i=1<<j
        for k in range(j):
            l=1<<k
            ans=[]
            for s,w in enumerate(p):
                if not w:continue
                if s&i and s&l:
                    a=2*v*x[k]/(u[i]*u[l])*A[s]
                elif s&i:
                    a=-2*v/u[i]*(A[s]-1)*b[s+l]/b[s]
                elif s&l:
                    a=-2*x[k]/u[l]*(A[s]-1)*b[s+i]/b[s]
                else:
                    a=(A[s]-3)*float(b[s+i]*b[s+l]/b[s]**2)+(A[s]-1)*float(b[s+i+l]/b[s])
                ans.append(float(w)*a)
            a,h=GH(*jet(f,x,[int(z in (j,k)) for z in range(n)]),K)
            eq(h,diag[j]+diag[k]+4*fsum(ans),f,j,k)
            stats['mixed entries']+=1
    return stats

if __name__=='__main__':
    total=Counter()
    for z,(f,x) in enumerate(regular31()):
        total.update(check(f,x,(z%17)/3))
    # A zero not hereditary at the fair bias. For a dictator G(t)=-t^2 ln t^2.
    for k in (2,8,24):
        t=Q(1,2**k)
        g0,_=raw31((1,-1),[Q(0)])
        g1,_=raw31((1,-1),[t])
        g2,_=raw31((1,-1),[-t])
        eq((g1+g2-2*g0)/float(t*t),4*k*log(2))
    print('Bias computations',sorted(total.items()))
    print('Dictator symmetric increments after division by t^2 agree with 4k ln2 for t=2^-k, k=2,8,24.')
    print('PASS. Rational jets, numerical logs. No critical point or universal maximum certified.')
