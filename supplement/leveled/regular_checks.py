"""Degree completion, entropy identities and sign sensitivity, finite checks."""
from walklib import *

def sens(f):
    n=len(f).bit_length()-1
    return [sum(f[x]!=f[x^(1<<i)] for i in range(n)) for x in cube(n)]

def completion(f,d,s):
    n=len(f).bit_length()-1
    N=len(f)
    keep=[(x,y) for x,y,_ in edges(n) if f[x]!=f[y] and max(s[x],s[y])<=d]
    deg=Counter(t for xy in keep for t in xy)
    A={(x+(z<<n),y+(z<<n)) for x,y in keep for z in cube(d)}
    for x,y,i in edges(n+d):
        if n<=i<n+d-deg[x%N]:
            A.add((x,y))
    count=Counter(t for xy in A for t in xy)
    need(all(count[x]==d for x in cube(n+d)))
    g=f*(1<<d)
    lost=sum(g[x]!=g[y] and (x,y) not in A for x,y,i in edges(n+d))
    need(lost==(sum(s)//2-len(keep))*(1<<d))
    need(lost<=sum(t for t in s if t>d)*(1<<d))
    need(influence(g)==sum(s)*(1<<d))
    eq(H(weights(f)),H(weights(g)))
    return bool(lost)

a=b=c=t=0
for n in range(4):
    N=1<<n
    for f in signs(n):
        s=sens(f)
        w=weights(f)
        a+=1
        need(sum(w)==N*N and total(w)==sum(s)*N)
        if max(s)==min(s):
            d=s[0]
            need(all(k.bit_count()==d or not p for k,p in enumerate(w)))
            if d:
                need(all((abs(z)*(1<<(d-1)))%N==0 for z in wht(f)))
                le(H(w),2*(d-1)*log(2))
            c+=1
        for d in range(n+1):
            t+=completion(f,d,s)
            b+=1
print('Signs through 3 bits including zero bits:',a,'constant sensitivity:',c)
print('All degree completions through original n+3 bits:',b,'positive discarded cost:',t)

# Both sides of the simultaneous-relation bound, small unduplicated lifts.
f=(1,-1)
for j in range(1,4):
    n=len(f).bit_length()-1
    need(set(sens(f))=={j})
    eq(H(weights(f)),2*(j-1)*log(2))
    print('Homogeneous witness degree',j,'bits',n,'atoms',sum(bool(p) for p in weights(f)))
    if j<3:
        f=tuple(((x+y)*g+(x-y)*h)//2 for x,y,g,h in product((-1,1),(-1,1),f,f))

# Check the product sensitivity law and the entropy chain for every seed up to 3.
seeds=0
for k in range(1,4):
    for f in signs(k):
        if not influence(f):continue
        m=2
        F=tuple(x*y*z for x,y,z in product(f,f,(-1,1)))
        s=sens(f)
        need(sens(F)==[1+u+v for u,v,z in product(s,s,(-1,1))])
        eq(H(weights(F)),2*H(weights(f)))
        need(sum(F)==0)
        seeds+=1
print('Two-copy balanced products, all nonconstant seeds through 3:',seeds)
