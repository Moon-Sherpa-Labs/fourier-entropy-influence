"""Exact sign and graph counts for the three obstructions, plus numerical heat rates."""
from walklib import *

# Two sheets for d=2 and 3 only, including parity variant.
for d in [2,3]:
    n=d*d
    m=n-d
    N=1<<n
    B={(x,y) for x,y,i in edges(n) if i<m}
    for a in range(0,N,2<<m):
        h=a+(1<<m)
        B.remove((a,a+1))
        B.remove((h,h+1))
        B.update([(a,h),(a+1,h+1)])
    adj=[[] for x in cube(n)]
    for x,y in B:
        adj[x].append(y)
        adj[y].append(x)
    need(all(len(S)==m for S in adj))
    unseen=set(cube(n))
    C=[]
    while unseen:
        q=[unseen.pop()]
        for x in q:
            for y in adj[x]:
                if y in unseen:
                    q.append(y)
                    unseen.remove(y)
        C.append(q)
    need(len(C)==1<<(d-1))
    for mask in (1<<m,((1<<d)-1)<<m):
        f=tuple((-1)**((mask&x).bit_count()) for x in cube(n))
        need(all(sum(f[x] for x in q)==0 for q in C))
        need(sum((f[x]-f[y])**2 for x,y in B)==N*Fr(4,1<<m))
        need(total(weights(f))==N*N*mask.bit_count() and H(weights(f))==0)
    print('Connected sheet pairs at d',d,':',len(C),'Rayleigh',Fr(4,1<<m))

# Addressed bit, explicit walk by diagonalization for r=1. For r=2
# evaluate heat in the free coordinates after an exact partial Walsh transform.
for r in [1,2]:
    M=1<<r
    n=r+M
    N=1<<n
    f=[(-1)**((x>>(r+x%M))&1) for x in cube(n)]
    B=[(x,y) for x,y,i in edges(n) if i>=r and i!=r+x%M]
    need(all(f[x]==f[y] for x,y in B))
    need(sum(f)==0 and 2*influence(f)==N*(2+r))
    support=[s for s,z in enumerate(weights(f)) if z]
    need(len(support)==M*M)
    eq(H(weights(f)),2*r*log(2))
    if r==1:D,V=eigen(rate(n,B))
    for s in support:
        need((s>>r).bit_count()==1)
        char=[(-1)**((x&s).bit_count()) for x in cube(n)]
        mass=Counter()
        for y in range(M):
            for u in range(2):
                sub=[char[x] for x in cube(n) if x%M==y and (x>>(r+y))%2==u]
                for a,z in enumerate(weights(sub)):
                    mass[a.bit_count()]+=Fr(z,len(sub)*N)
        need(mass[0]==Fr(1,M) and mass[1]==1-Fr(1,M))
        for t in (0,.3,1,3):
            q=sum(p*exp(-2*t*j) for j,p in mass.items())
            deriv=sum(2*j*p*exp(-2*t*j) for j,p in mass.items())/q
            eq(q,(1+(M-1)*exp(-2*t))/M)
            eq(deriv,2*(M-1)/(M-1+exp(2*t)))
            if r==1:eq(q,sum(dot(char,v)**2*exp(-t*u) for u,v in zip(D,V))/N)
    print('Address r',r,'support',len(support),'zero eigenmass',mass[0])

# t=2 composed row test. WHT only on 12 bits, factoring the selector,
# extra sign and disjoint parity instead of enumerating their joint cube.
t=2
k=t*t
b=2*t-1
r=2
d=k+r+1
def G(x):
    vals=[((x>>(b*i))%8).bit_count()>=2 for i in range(k)]
    return 1-2*int((vals[0] and vals[1]) or (vals[2] and vals[3]))
f=[G(x) for x in cube(k*b)]
need(max(sum(G(x)!=G(x^(1<<i)) for i in range(k*b)) for x in cube(k*b))==k)
raw=wht(f)
p=Fr(1,4**(k+r-1))*Fr(1,2)**(2*k)
z=0
for a in product(range(b),repeat=k):
    s=sum(1<<(i*b+j) for i,j in enumerate(a))
    need(Fr(raw[s]**2,(len(f)*(1<<r))**2)==p)
    need(s.bit_count()+r+1==d)
    z+=1
print('Composed row t=2. Selected degree',d,'labels',z,'each squared coefficient',p)
for t in range(2,81):
    k=t*t
    r=(k-1).bit_length()
    u=Fr(comb(2*t-2,t-1),4**(t-1))
    need(4*(t-1)*u*u>=1 and Fr(1,2)<=(2*t-1)*u*u<=1)
    need(k*(2*t-1)+k+r+1+k+r+1<=(k+r+1)**2)
print('Central coefficient and dimension checks through t=80')
