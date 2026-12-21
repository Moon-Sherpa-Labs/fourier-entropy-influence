"""Check both cutoff parameters, counterexamples and reported endpoint objections."""
from quad import *
from averaging_checks import evaluate

def rare(L,k):
    n=2*L+k
    half=(1<<L)-1
    def value(z):
        return -1 if (z>>(2*L)==0 and (z&half).bit_count()%2 and ((z>>L)&half).bit_count()%2) else 1
    f=tuple(map(value,cube(n)))
    w=wht(f)
    N=len(w)
    piv=[sum(f[s]!=f[s^(1<<j)] for s in cube(n)) for j in range(n)]
    need(piv==[N//(1<<(k+1))]*n)
    need(sum(a!=0 for a in w)==1<<(k+2))
    need(max(sum(f[s]!=f[s^(1<<j)] for j in range(n)) for s in cube(n))==n)
    need(w[0]==N-N//(1<<(k+1)))
    need(all(abs(w[s]) in (0,N//(1<<(k+1))) for s in range(1,N)))
    q=Q(1,3*L)
    p=3*q/2
    count=0
    for i in range(2*L):
        for j in range(2*L):
            if (i<L)==(j<L):continue
            for z in range(1<<(2*L)):
                if z&((1<<i)|(1<<j)):continue
                block=[f[z+(r<<i)+(s<<j)] for s in (0,1) for r in (0,1)]
                w0=wht(block)
                need(all(abs(t)==2 for t in w0))
                count+=1
    wt=count*p*(Q(1,2)*(1-p))**(n-2)
    need(wt==2*L*L*p*(1-p)**(n-2)*Q(1,2**k))
    eq(float(wt)*smooth(1)/6,2*L*L*2**(-k)*(1-float(p))**(n-2)*float(q)*smooth(1)/4)
    return count

if __name__=='__main__':
    # Check both integration by parts identities on exact monomials.
    def av(k):return Q(1,k+1) if k%2==0 else Q(0)
    for k in range(55):
        lhs=Q(k*(k-1),2)*(av(k-2)-av(k)) if k>=2 else Q(0)
        need(lhs==int(k%2==0)-av(k))
        if k in (0,2):print('Monomial degree',k,'weighted second derivative',lhs,'rejected proposal',av(k))
    print('Exact polynomial integration by parts tests',55)
    for n in range(1,7):
        f=tuple((-1)**z.bit_count() for z in cube(n))
        x=tuple(Q(1+j,3+n) for j in range(n))
        b,u,p=tab(f,x)
        need(b[-1]==1 and influence(f)==n*len(f))
        for s in cube(n):
            need(b[s]==prod(t for j,t in enumerate(x) if not s>>j&1))
        eq(raw31(f,x)[0],fsum(phi31(t) for t in x))
    print('Parity through six bits. Mixed derivative 1, fair I=n. For two bits at fair bias V2=2.')
    for k in (1,2,5,9,13):
        q=Q(1,3**k)
        # Smooth polynomial Y with negative derivative near Q. Tests sign of the integrated error.
        top=Q(2,3)
        F=lambda x:x**2/2-x**3/(3*top)
        Y=lambda x:x*(1-x/top)
        Z=lambda x:x-Q(3,2)*x*x/top+Q(2,3)*x**3/top**2
        need(Z(q)==(1-q/top)*Y(q)+F(q)/top and Z(q)>=0)
        need(Z(top)-Z(top*Q(3,4))<0)
    print('Signed-integral tests on synthetic polynomial Y only',5)
    print('Exact rare-family two-site checks',sum(rare(L,ceil(2*log2(L))) for L in (2,3,4,5)))
    print('L   I   H/I   lower omitted error/I at epsilon=1/(3L)')
    for L in (2,4,16,128,4096,2**18,2**30):
        k=ceil(2*log2(L))
        D=2**(-k)
        I=D*(L+k/2)
        m=D*(1-D/4)
        H0=-(1-D/2)**2*2*log1p(-D/2)+m*2*(k+1)*log(2)
        eps=1/(3*L)
        lo=(1-1.5*eps)*(2*L*L*D/I)*exp((2*L+k-2)*log1p(-1.5*eps))*eps*log(2)/4
        print(L,'%.6g %.6g %.7g'%(I,H0/I,lo))
    need(abs(lo-log(2)/(6*e))<2e-8)
    p=.5
    vi=1.
    P=6.
    for j in range(160):
        need(.5<=p<=.75)
        inc=(1-p)*(1-3)-2*p*log2(p)
        le(0,inc)
        P+=inc*vi
        vi*=.5*(1+p)
        p=max(p*p,1-p*p)
    need(P-6*vi>6)
    print('160 numerical two-copy steps. Nonempty entropy/I in bits %.8f'%(P-6*vi))
    print('PASS. Tiny cubes direct. Large formulas only. No uniform sign inequality certified.')
