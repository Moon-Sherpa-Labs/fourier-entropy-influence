"""Direct finite switches, with separate asymptotic scale diagnostics."""
from common29 import *

def direct(c,t,r,m):
    # Seed sign negative only on the all-zero two-bit word, t copies.
    L=2*t+1+m*r
    b=L+1 # one unused bit
    a=next(i for i in range(1,10) if b+i<=2**i)
    n=a+b
    p=Fr(1,2**r)
    delta=Fr(1,2**a)
    def factor(x):
        V=par(gateword(x>>(1+2*t),m,r))
        return par(x&1)*V*prod(1-2*int((x>>(1+2*i))%4==0) for i in range(t))
    F=[factor(x) for x in cube(b)]
    f=[par(x) if z==0 else F[x] for z in cube(a) for x in cube(b)]
    W=wht(f)
    A=wht(F)
    need(sum(f)==0 and W[-1]==2**b and sum(F)==0)
    need(n>2**(a-1))
    for z in cube(a):
        for i,v in enumerate(A):
            ref=v*(2**a*int(z==0)-1)+2**b*int(i==2**b-1)
            need(W[i+(z<<b)]==ref)
            c['coefficients']+=1
    mu=1+t+2*r*m*p
    I=(1-delta)*mu+delta*n
    need(influence(f)==I*2**n and total([x*x for x in W])==I*4**n)
    need(influence(F)==mu*2**b)
    hv=m*(eta((1-2*p)**2)+(2**r-1)*eta(4*p*p))
    h=t*log(4)+hv
    eq(H([x*x for x in A]),h)
    J=(1-delta)**2
    eq(H([x*x for x in W]),(1-delta)*h+eta(J)+(2**(a+1)-1)*eta(delta**2))
    need(sum(W[s]**2 for s in cube(b) if s!=2**b-1)==J*4**n)
    for x,q in enumerate(f):
        if size(x>>b)<=1:continue
        v=x%(2**b)
        s=sum(q!=f[x^(1<<i)] for i in range(n))
        need(s==sum(F[v]!=F[v^(1<<i)] for i in range(L)))
        c['ordinary sensitivities']+=1
    c['toy switches']+=1

def scales():
    # Finite, unrounded scale surrogates only. K denotes ln L.
    # K above floating-point exp range uses logarithms throughout.
    print('ln L, log auxiliary tail exponent over sqrt(L), log block moment lower over target')
    for K in (16,32,64,256,1024,32768,65536,131072,1048576):
        alpha=1/12
        # r=L^alpha, lambda=L/(r log L), mu=6L/log L, u=L^.8/8
        a=K*alpha
        tail=K*(.1-alpha)-log(512)-log(6/K+exp(-K/5)/8)
        C=-2-log(80*sqrt(2))
        margin=C+.5*(log(K)-log(alpha))
        eq(margin,C-log(K)+.5*(a-log(a))-(a/2-2*log(K)))
        print(K,format(tail,'.5g'),format(margin,'.5g'),
              'insufficient' if min(tail,margin)<=0 else 'positive')
    need(margin>0 and tail>0)

if __name__=='__main__':
    c=Counter()
    for t,r,m in [(1,2,1),(1,2,2),(1,3,2),(2,2,2),(1,4,1),(1,5,1)]:
        direct(c,t,r,m)
    print('Product branch, degree, entropy, selector and full parity',dict(c))
    scales()
