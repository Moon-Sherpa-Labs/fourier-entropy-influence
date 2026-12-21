from common30 import *

def ball(n,r):
    return tuple(x for x in cube(n) if size(x)<=r)

def test(n,d,b0):
    D=d*d
    r=2*D+1
    X=cube(n)
    s=counts(b0,edges(n))
    bad=[x for x in X if s[x]>d]
    rad=ball(n,r)
    good=[x for x in X if all(size(x^z)>r for z in bad)]
    low=ball(n,D)
    # Only selected centers for the expensive interpolation computation.
    # Evaluate on all points. Use a fast subset sum transform.
    def recon(x):
        B=[b0[x^z] for z in X]
        for i in range(n):
            for z in X:
                if z>>i&1:B[z]-=B[z^(1<<i)]
        for z in rad:
            if size(z)>D:need(B[z]==0)
        for z in X:
            if size(z)>D:B[z]=0
        for i in range(n):
            for z in X:
                if z>>i&1:B[z]+=B[z^(1<<i)]
        need(all(abs(t)==1 for t in B))
        return tuple(B[x^z] for z in X)
    reps=0
    pairs=0
    distinct=set()
    G=set(good)
    for x in good[:8]:
        f=recon(x)
        reps+=1
        distinct.add(f)
        for i in range(n):
            y=x^(1<<i)
            if y in G:
                # Uniqueness through radius D at each adjacent center.
                need(all(f[y^a]==b0[y^a] for a in low))
                pairs+=1
    V=len(rad)
    w=Fr((2*n+1)*V*len(bad),len(X))
    hypo=(n+2)*w<Fr(1,2**((d+1)*D))
    if hypo:
        need(len(distinct)==1)
        b=distinct.pop()
        need(max(counts(b,edges(n)))<=d and sum(x!=y for x,y in zip(b,b0))<=w*len(X))
    print(n,d,len(bad),len(good),reps,pairs,hypo)

print('l d bad good sampled_centers adjacent_pairs hypothesis')
for d,n in [(1,6),(1,10),(1,12),(2,10),(2,12)]:
    g=[par(x%(1<<d)) for x in cube(n)]
    test(n,d,g)
    g[0]=-g[0]
    test(n,d,g)
    g[-1]=-g[-1]
    test(n,d,g)
# Analytic one wrong value at the origin on a d-bit parity in l variables.
# For l>2d it makes the origin and precisely l-d previously inactive neighbors bad.
for d in (1,2,3,4):
    D=d*d
    r=2*D+1
    first=None
    for n in range(2*d+1,1025):
        V=sum(comb(n,j) for j in range(min(n,r)+1))
        w=Fr((2*n+1)*V*(n-d+1),2**n)
        if (n+2)*w<Fr(1,2**((d+1)*D)):
            first=n
            need(Fr(1,2**n)<=w)
            break
    print('first sufficient l in the one-error family',d,first)
    need(first is not None)
print('PASS. Last family by integer counts, no large cube built.')
