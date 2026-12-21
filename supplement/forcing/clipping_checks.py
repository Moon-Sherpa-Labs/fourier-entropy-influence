from common30 import *

def integral(v):
    a=sorted(v)
    return fsum((y-x)*sqrt(i*(len(a)-i))/len(a) for i,(x,y) in enumerate(zip(a,a[1:]),1))

def isolated():
    for n,B in examples():
        N=1<<n
        vals=eigen(N,B)
        # Handle the degenerate second eigenvalue by constructing its centered vector.
        if connected(N,B)==2:
            v=[sqrt(N-1)]+[-1/sqrt(N-1)]*(N-1)
            beta=0
            eq(energy(v,B),0)
        else:beta,v=vals[1]
        gamma=vals[2][0]
        if gamma-beta>1e-8:yield n,B,beta,gamma,v

def differences(v):
    return [(x-y)/sqrt(2) for x in v for y in v]

def scale(U):
    lo,hi=0,max(map(abs,U))
    for _ in range(60):
        t=(lo+hi)/2
        if fsum(abs(x)*min(t,abs(x)) for x in U)>.5*len(U):hi=t
        else:lo=t
    return hi

def S(x):
    return (1+2**(-x))/(1-2**(-x))

if __name__=='__main__':
    checks=products=twovalue=zero=graphs=0
    peak=1
    for n,B,beta,gamma,v in isolated():
        N=1<<n
        graphs+=1
        zero+=int(beta==0)
        eta=beta/gamma
        a=1-eta
        U=differences(v)
        Z=list(map(abs,U))
        eq(inner(U,U),1)
        t0=scale(U)
        if n<=4:
            squareB=[(x*N+i,y*N+i) for i in range(N) for x,y in B]+[(i*N+x,i*N+y) for i in range(N) for x,y in B]
            eq(norm(diff(lap(U,squareB),[beta*x for x in U])),0)
        for j in range(-12,13):
            t=t0*2**j
            u=[max(-t,min(t,x)) for x in U]
            C=inner(u,U)
            if j==0:eq(C,.5)
            p=sum(z>t for z in Z)/len(Z)
            deriv=fsum(z for z in Z if z>t)/len(Z)
            err=inner(u,u)-C*C
            le(err,eta*C*(1-C))
            eq(t*deriv,C-inner(u,u)+t*t*p)
            le(a*C*(1-C)+t*t*p,t*deriv)
            le(t*t*p,4*2**(-a*abs(j)))
            if n<=4:
                E=energy(u,squareB)
                le(beta*C*C+gamma*err,E)
                le(E,beta*C)
                products+=1
            checks+=1
        # All ordered nontrivial splits, including an arbitrary sort for numerical ties.
        best=max(abs(fsum(sorted(v)[:i]))/sqrt(i*(N-i)) for i in range(1,N))
        le(1-eta,best**2)
        L=integral(v)
        le(1,L)
        le(L,4*sqrt(2)*S(a/2))
        if eta<=1/128:
            le(L,1+2*sqrt(2)*(160*eta)**.25*S(.125))
            twovalue+=1
        peak=max(peak,L)
    print('isolated graphs, zero cases, clips, product tests',graphs,zero,checks,products)
    print('small ratio cases, max observed integral',twovalue,round(peak,7))
    # An exact two-lobe model with incompatible side sizes, joined by a single
    # edge between unit-weight cliques. Dense but small. Third mode is explicit or numeric.
    for a,b in [(5,24),(7,27),(11,38),(14,42)]:
        B=list(combinations(range(a),2))+list(combinations(range(a,a+b),2))+[(0,a)]
        vals=eigen(a+b,B)
        beta,v=vals[1]
        r=beta/vals[2][0]
        print('unequal cliques eta L',a,b,round(r,7),round(integral(v),7))
        if r<=1/128:le(integral(v),1+2*sqrt(2)*(160*r)**.25*S(.125))
    print('PASS. Numerical checks including zero and unequal classes, no uniform limit inferred.')
