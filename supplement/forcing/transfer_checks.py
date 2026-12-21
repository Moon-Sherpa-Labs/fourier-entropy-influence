from common30 import *
from clipping_checks import isolated

def surprise(f):
    n=len(f).bit_length()-1
    E=edges(n)
    IT=[Fr(sum(f[x]!=f[y] and x^y==1<<i for x,y in E)*2,len(f)) for i in range(n)]
    I=sum(IT)
    p=[Fr(a,len(f)**2) for a in weights(f)]
    for j in range(1,n+1):
        for i,m in enumerate(IT):
            t=sum(z for s,z in enumerate(p) if (s>>i)&1 and size(s)<=j)
            need(t*t<=9**(j-1)*m**3)
    Z=fsum(float(a)*(log(float(a))/(1+size(s)))**2 for s,a in enumerate(p) if a)
    M=fsum(float(a)*size(s)**2 for s,a in enumerate(p))
    le(sqrt(Z),4*sqrt(M)+5*log(1+I)+10)
    return n*n

def Phi(w,t):
    u=min(w,t)
    return u*(1+log(w/u)) if u else 0.
def ent(t):
    return -t*log(t) if t else 0.
rng=Random(333)
count=tests=0
for n in range(7):
    for f in signs(n) if n<=3 else [tuple(rng.choice((-1,1)) for _ in cube(n)) for j in range(36)]:
        tests+=surprise(f)
        count+=1
print('signs and exact degree-incidence comparisons',count,tests)
samples=0
for i in range(-80,81):
    for j in range(-80,81):
        x,y=i/80,j/80
        le(ent((x+y)**2),ent(x*x)+ent(y*y)+(2*abs(x*y)*(1+log(2)-log(x*x)) if x else 0))
        for a,b in [(1,1),(1,-1),(-1,1),(-1,-1)]:
            for eps in (1,.1,.01):
                w=(x*x+y*y)/2
                q=(x-y)**2/4
                p=(x-y+a-b)**2/4
                g=(a-b)**2/4
                le(Phi(w,q),(1+eps)*Phi(w,p)+(1+1/eps)*Phi(w,g))
                samples+=1
print('cross-term tests and local domination comparisons',161**2,samples)
def degree_norm(v):
    return sqrt(fsum(((1+size(s))*x)**2 for s,x in enumerate(wht(v))))/len(v)
for n in (2,4,8,12,16):
    d=2
    w=[sqrt(1-1/(4*d*d))+par(z)/(2*d) for z in cube(n)]
    v=diff(w,[1]*len(w))
    le(norm(v),1/d)
    le((1+n)/(2*d),degree_norm(v))
    print('parity illustration n, L2, graph norm',n,round(norm(v),7),round(degree_norm(v),7))
print('PASS. The parity illustration does not impose the graph eigen-equation.')
