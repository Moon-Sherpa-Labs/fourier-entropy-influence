from clipping_checks import *

def terms(v,n,B,beta):
    N=len(v)
    X=cube(n)
    E=set(edges(n))
    A=E-{tuple(sorted(e)) for e in B}
    d=max(2,max(Counter(x for e in A for x in e).values(),default=0))
    p=[a*a/(N*N) for a in wht(v)]
    masks=blocks=0
    # Test each individual translation and both terms of the signed equation.
    for z in X:
        Ap={tuple(sorted((x^z,y^z))) for x,y in A}
        vp=[v[x^z] for x in X]
        u=diff(v,vp)
        L=lap(u,E)
        R=[a+beta*b-c+t for a,b,c,t in zip(lap(u,A|Ap),u,lap(v,Ap-A),lap(vp,A-Ap))]
        eq(norm(diff(L,R)),0)
        le(norm(lap(v,Ap-A))**2,2*d*beta)
        le(norm(lap(vp,A-Ap))**2,2*d*beta)
        blocks+=1
    for T in X:
        P=fsum(q for s,q in enumerate(p) if s&T)
        M=fsum(size(s)**2*q for s,q in enumerate(p) if s&T)
        I=fsum(size(s&T)*q for s,q in enumerate(p))
        le(M,2*(2*d+beta/2)**2*P+2*d*beta)
        le(I,sqrt(P*M))
        # Verify a sharper incidence inequality for each head and K.
        frac=max((sum(x^y==1<<j for x,y in A)*2/N for j in range(n) if T>>j&1),default=0.)
        for k in range(1,n+1):
            small=fsum(q*size(s&T) for s,q in enumerate(p) if size(s)<=k)
            le(small,2*3**(k-1)*sqrt(frac)*I+beta)
        if frac==0:
            le(P,2*beta)
            le(M,40*d*d*beta)
            le(I,9*d*beta)
        # Full table of the tail transform at each remaining input.
        pts=[x for x in X if x&T==x]
        word=[x for x in X if x&T==0]
        slices=[[v[x+y] for x in pts] for y in word]
        marginal=Counter()
        for s,q in enumerate(p):marginal[s&T]+=q
        Htail=H(marginal.values())
        Hslice=fsum(inner(u,u)*spec(u) for u in slices)/len(word)
        le(Htail,Hslice+hb(min(1,P))+2*sqrt(M*P))
        masks+=1
    return masks,blocks

graphs=slices=trans=0
for n,B,beta,gamma,v in isolated():
    if beta>1:continue
    a,b=terms(v,n,B,beta)
    graphs+=1
    slices+=a
    trans+=b
print('isolated graphs, tail masks, translations',graphs,slices,trans)
# Extra vectors including constants and kernels of highly disconnected graphs.
extra=0
for n in range(2,6):
    for d0 in range(1,n+1):
        f=[par(x%2**d0) for x in cube(n)]
        B=[(x,y) for x,y in edges(n) if x^y>=1<<d0]
        a,b=terms(f,n,B,0)
        extra+=a
print('extra kernel masks',extra)
print('PASS. Numerical graph identities and marginals. Tiny examples only reach the final threshold at zero missing fraction.')
