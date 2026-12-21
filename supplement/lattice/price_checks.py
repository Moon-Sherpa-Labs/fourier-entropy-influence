"""Control profile curvature, low-degree norm test, actual cells and sphere laws."""
from helper import *
rng=Random(20261220)
def psi(t):
    u=0.5+sqrt(t*(1-t))
    return log(2)-eta(u)-eta(1-u)
def slope(t):
    if t==0: return 2
    if t==.5: return 0
    z=2*sqrt(t*(1-t))
    return sqrt(1-z*z)*log((1+z)/(1-z))/z

q=2.125
s=q/2-1
theta=1-2/q
delta=.125
for i in range(101):
    t=i/200
    for j in range(401):
        v=j/400
        le(psi(v),psi(t)+slope(t)*(v-t))
        z=2*sqrt(v*(1-v))
        y=log(((1+z)**(1+s)+(1-z)**(1+s))/2)
        le(y/s,(1+delta)*psi(v))
        le(psi(v),2*min(v,1-v))
print('Numerical scalar tangent and one-bit moment pairs',101*401)
trials=0
for k in range(1,10):
    for m in range(1+k//2):
        for _ in range(8):
            vals=[rng.randint(-20,20) if j.bit_count()<=m else 0 for j in cube(k)]
            vals[0]=1
            v=wht(vals)
            eq(sum(x*x for x in v)/len(v),sum(x*x for x in vals))
            le(log(sum(abs(x)**q for x in v)/len(v))/q-.5*log(sum(x*x for x in vals)),
               theta/2*(1+delta)*k*psi(m/k))
            trials+=1
print('Low-degree norm samples',trials)

def cells(k,j,n):
    C=cube(k)
    N=len(C)
    B=[a for a in C if a.bit_count()==j]
    shifts=[]
    covered=set()
    assigned=[]
    # At most average intersection at each step by greedy choice among random
    # translations, with full deterministic scan as a bounded fallback.
    for i in range(n):
        for h in list(rng.randrange(N) for _ in range(24))+list(C):
            T={x^h for x in B}
            if len(T & covered)*N<=len(B)*len(covered):
                assigned.append(T-covered)
                shifts.append(h)
                covered.update(T)
                break
        else: need(False)
    V=len(covered)
    D=n*len(B)-V
    need(D*N<=comb(n,2)*len(B)**2)
    columns=[wht([int(x in R) for x in C]) for R in assigned]
    empty=wht([int(x not in covered) for x in C])
    ref=wht([int(x in B) for x in C])
    need(sum(sum(t*t for t in a) for a in columns)==V*N)
    need(sum((p-(-1)**((i&h).bit_count())*ref[i])**2
             for h,v in zip(shifts,columns) for i,p in enumerate(v))==D*N)
    need(sum(x*x for x in empty)==(N-V)*N)
    need(empty[0]==N-V)
    iy=total([x*x for x in empty])+sum(total([x*x for x in a]) for a in columns)
    need(2*iy>=k*V*N)
    TV=information=cost=0.
    for A in C:
        t=A.bit_count()/k
        w=[u[A]**2 for u in columns]
        mass=sum(w)+empty[A]**2
        TV+=sum(abs(x/(V*N)-ref[A]**2/(n*N*len(B))) for x in w)/2
        information+=sum(r/(V*N)*log(mass/r) for r in w if r)
        cost+=sum(r/(V*N)*max(log(mass/r)-k*psi(t),0) for r in w if r)
    le(TV,2*sqrt(D/(n*len(B))))
    if k+n<=16:
        owner={x:i for i,v in enumerate(assigned) for x in v}
        f=[(-1)**((x>>owner[y])&1) if y in owner else 1 for x in cube(n) for y in C]
        a=wht(f)
        need(a[:N]==[u<<n for u in empty])
        for i,u in enumerate(columns):
            need(a[N*(1<<i):N*((1<<i)+1)]==[v<<n for v in u])
        need(influence(f)*len(f)==(V*N+iy)<<(2*n))
    return D,TV,information,cost
print('k j n removed TV conditional_info/Ix curve_excess/Ix')
for args in [(4,1,3),(6,1,4),(8,1,8),(10,2,5),(12,2,8),(14,2,10)]:
    d,t,i,c=cells(*args)
    print(*args,d,*(f'{x:.6f}' for x in (t,i,c)))
def sphere(k,j):
    # Independent binomial sums for the character coefficients of the sphere.
    M=comb(k,j)
    def value(d):
        return sum((-1)**r*comb(d,r)*comb(k-d,j-r) for r in range(j+1))
    masses=[comb(k,d)*value(d)**2 for d in range(k+1)]
    need(sum(masses)==(1<<k)*M)
    # Walk without using normalized square roots. Counts paths ending at each weight.
    law={j:1}
    for t in range(11):
        need(sum(w*(k-2*d)**t for d,w in enumerate(masses))==sum(masses)*law.get(j,0))
        nxt=Counter()
        for i,u in law.items():
            if i>0: nxt[i-1]+=i*u
            if i<k: nxt[i+1]+=(k-i)*u
        law=nxt
    rho=j/k
    t=.5-sqrt(rho*(1-rho))
    c=log(2)-eta(rho)-eta(1-rho)
    eq(psi(t),c)
    mass=sum(w for d,w in enumerate(masses) if d/k<=t+.01)/sum(masses)
    return c/t,mass
print('Sphere reference laws. k j endpoint_phi/t mass_through_left_endpoint_plus_0.01')
for k,j in [(20,2),(100,10),(200,20),(400,40),(120,36),(160,64),(200,95),(200,99)]:
    print(k,j,*(f'{x:.7f}' for x in sphere(k,j)))
print('Exact control transforms and 88 walk identities. No asymptotic claim from finite samples.')
