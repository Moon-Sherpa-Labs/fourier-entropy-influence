from clipping_checks import *

def cost(v):
    return norm(v)*sqrt(2+spec(v))

rng=Random(302)
cases=0
for n in range(6):
    for j in range(95):
        f=[rng.randrange(-2,3) for x in cube(n)]
        g=[rng.randrange(-2,3) for x in cube(n)] if j%5 else [-x for x in f]
        le(cost(diff(f,g)),cost(f)+cost(g))
        le(integral(diff(f,g)),integral(f)+integral(g))
        if f!=g:le(cost(f),cost(diff(f,g))+cost(g))
        cases+=1
print('triangle tests for the two costs',cases)
graphs=levels=intervals=0
for n,B,beta,gamma,v in isolated():
    N=1<<n
    E=edges(n)
    d=n-min(Counter(z for e in B for z in e).get(i,0) for i in range(N))
    L=integral(v)
    h=sorted(v)
    t0=scale(differences(v))
    med=h[N//2]
    Z=list(map(abs,differences(v)))
    cut=[]
    a=1-beta/gamma
    for x,y in zip(h,h[1:]):
        if y<=x:continue
        z=[int(r>x) for r in v]
        p=sum(z)/N
        w=[i-p for i in z]
        f=[2*i-1 for i in z]
        la=sum(counts(f,B))//2
        edge=influence(f)//2
        le(edge-la,d*N*min(p,1-p))
        le(inner(w,w)*spec(w),spec(f)/4)
        need(edge>0)
        cut.append((x,y,p,w,la,edge,spec(f)/(2*edge/N)))
        levels+=1
    # Use the exact maximum on this particular list of cuts, not a universal estimate.
    C=max(x[-1] for x in cut)
    eq(L,fsum((y-x)*sqrt(p*(1-p)) for x,y,p,*_ in cut))
    for j,t in enumerate(v):eq(t,fsum((y-x)*w[j] for x,y,p,w,*_ in cut))
    T=fsum((y-x)*sqrt(la/(2*N)) for x,y,p,w,la,*_ in cut)
    le(cost(v),sqrt(C*d+2)*L+sqrt(C)*T)
    le(T,3*(n*beta)**.25*S(a/4))
    collected=0
    for j in range(-62,8):
        t=t0*2**j
        pz=sum(z>t for z in Z)/len(Z)
        for side in (-1,1):
            lo,hi=sorted([med+side*sqrt(2)*t,med+2*side*sqrt(2)*t])
            part=fsum(max(0,min(hi,y)-max(lo,x))*sqrt(la/(2*N))
                  for x,y,p,w,la,*_ in cut)
            le(part,2**(-.25)*(n*beta*t*t*pz)**.25)
            collected+=part
            intervals+=1
    eq(collected,T)
    graphs+=1
print('graphs levels intervals',graphs,levels,intervals)
# Counterexample to transferring L2 errors through the tail integral.
# Symmetric sign plus disjoint values +/- 2^i on masses 1/(k^3*4^i)
# for i=1..k^2 and k a power of two. The counts are dyadic.
for k in (2,4,8,16,32):
    J=k*k
    added=Fr(0)
    for i in range(1,J+1):added+=Fr(1,k**3*4**i)
    need(added<1 and added.denominator.bit_count()==1)
    print('k levels, error upper, integral lower',k,J,round(1/sqrt(k),6),round(sqrt(k)/2,6))
print('PASS. Numeric inequalities, finite cut constants only. Dyadic spike masses exact.')
