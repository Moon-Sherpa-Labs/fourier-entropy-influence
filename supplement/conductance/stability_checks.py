"""Vertex separator, power localization and six-step test. Standard library only."""
from core import *

def separator():
    count=0
    for n in range(4):
        m=1<<n
        for f in product((0,1,2),repeat=m):
            a,b,c=[f.count(i) for i in range(3)]
            g=sum(f[x]+f[y]==1 for x,y,i in edges(n))
            need(max(0,a*b-g*m)**2<=n*c*c*m*m)
            count+=1
    print('Exact vertex-edge separator cases through three bits:',count)

def subs(n):
    L={frozenset({0})}
    for x in cube(n):
        L.update({frozenset(s|{u^x for u in s}) for s in L})
    return L

def coset(v,sets):
    m=len(v)
    n=m.bit_length()-1
    s=dot(v[0],v[0])
    p=vec_weight(v)
    w=[tuple(x*y for x in row for y in row) for row in v]
    q=vec_weight(w)
    c=0
    delta=Fr(3,20)
    for x,y,i in edges(n):
        r=Fr(dot(v[x],v[y]),s)
        c+=not (Fr(-82,100)<=r<=Fr(-75,100) or Fr(97,100)<=r<=1)
    G=Fr(c,m)
    T=[sum(dot(v[x],v[x^h]) for x in range(m)) for h in range(m)]
    R=[sum(dot(v[x],v[x^h])**2 for x in range(m)) for h in range(m)]
    need(wht(T)==p and wht(R)==q)
    for L in sets:
        dual=[h for h in cube(n) if all((h&z).bit_count()%2==0 for z in L)]
        masses=[sum(p[x^z] for z in L) for x in cube(n)]
        loss=1-Fr(max(masses),sum(p))
        left=1-Fr(sum(t*t for t in masses),len(L)*sum(p)**2)
        right=1-Fr(sum(q[z] for z in L),sum(q))
        need(left==1-Fr(sum(T[h]**2 for h in dual),len(dual)*s*s*m*m))
        need(right==1-Fr(sum(R[h] for h in dual),len(dual)*s*s*m))
        need(loss<=left)
        u=max(0,left-8*G-(2+72/delta**2)*right)
        need(u*u<=n*(72*right/delta**2)**2)
        if c==0 and right==0:need(loss==0)

def six():
    u=2.8713635014455465
    c=(u*u-1)/(1+u*u)
    a=c/cos(pi/6)
    B=[]
    for j in range(7):
        t=j*pi/6
        b=a if j%2 else 1.
        B.append(tuple((-1)**j*x for x in (b*cos(t),b*sin(t),sqrt(1-b*b))))
    eq(B[-1][0],-1.)
    for i in range(6):eq(dot(B[i],B[i+1]),-c)
    print('Six steps. n, q2 outside zero, p0, upper bound on every nonempty atom.')
    for n in (7,15,31,63,127,255,511,1023):
        m=n//2
        rows=[B[max(0,min(6,j-m+2))] for j in range(n+1)]
        p=[comb(n,j)/2**n for j in range(n+1)]
        means=[dot(t,p) for t in zip(*rows)]
        p0=dot(means,means)
        vec=[tuple(x*y for x in b for y in b) for b in rows]
        means=[dot(t,p) for t in zip(*vec)]
        q=1-dot(means,means)
        mu=sum(comb(n-1,m-2+j)/2**(n-1) for j in range(6))*(1+c)/2
        le(q,20/sqrt(m+1))
        le(p0,100/(m+1))
        le(mu,6/sqrt(m+1))
        if n<=7:
            raw=[rows[x.bit_count()] for x in cube(n)]
            raw2=[vec[x.bit_count()] for x in cube(n)]
            eq(vec_weight(raw)[0]/4**n,p0)
            le(max(vec_weight(raw)[1:])/4**n,mu)
            eq(vec_weight(raw2)[0]/4**n,1-q)
        print(n,'%.9f %.9f %.9f'%(q,p0,mu))

if __name__=='__main__':
    separator()
    rng=Random(238)
    count=0
    for n in range(1,4):
        sets=subs(n)
        for f in signs(n):
            coset([(5,0) if x>0 else (-4,3) for x in f],sets)
            count+=len(sets)
        for v in vec_cases(n,rng,40):
            coset(v,sets)
            count+=len(sets)
    print('Exact coset and power identities:',count,'field and subspace pairs.')
    six()
