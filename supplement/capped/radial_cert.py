"""Integer check of the two whole-profile prices by repeated squaring for log2.
No input certificate or switch table is read. Outputs all selected switches.
"""
from math import comb
from fractions import Fraction
from collections import Counter

def need(test,*args):
    if not test:raise ArithmeticError(args)
B=42
C=2*B+10
S=1<<B
R=1<<C
def ceildiv(a,b):
    return -((-a)//b)
# Lower bound on ln(2) via -ln(1-1/2). Thus upper bound for S/ln(2).
ell=sum(Fraction(1,i<<i) for i in range(1,B+10))
c_hi=ceildiv(S*ell.denominator,ell.numerator)
def log_bound(u,v=1,up=False):
    """Lower or upper bound on S log2(u/v) for positive integer u,v."""
    need(u>0 and v>0)
    a=u.bit_length()-v.bit_length()
    if a>=0:v<<=a
    else:u<<=-a
    if u<v:
        u*=2
        a-=1
    need(v<=u<2*v)
    x=(u*R+(v-1 if up else 0))//v
    for _ in range(B):
        y=x*x
        d=int(y>=2*R*R)
        a=2*a+d
        x=(y+((R<<d)-1 if up else 0))>>(C+d)
    need(R<=x<=2*R)
    return a+int(up and x>R)
def low_shell(n):
    # Independently enclose n h(d/n)/ln2 as one log of a positive rational.
    denom=n**n
    terms=[(d**d)*(n-d)**(n-d) for d in range(1,n+1)]
    ent=[log_bound(denom,t,True) for t in terms]
    Z=log_bound(sum(comb(n,d)*terms[d-1] for d in range(1,n+1)),denom,True)
    # Recurrence in shell index. Coefficients of
    # (1-z)^(d-1)(1+z)^(n-d), with K_{-1}=0 and K_0=1.
    m=(n+1)//2
    ms=[0]*m
    vs=[0]*m
    js=[0]*m
    for d,c in enumerate(ent,1):
        mult=4*comb(n,d)
        old,z=0,1
        for r in range(m):
            w=mult*z*z
            ms[r]+=c*w
            vs[r]+=w
            js[r]+=w*d
            q,t=divmod((n+1-2*d)*z-(n-r)*old,r+1)
            need(t==0)
            old,z=z,q
    return Z,ms,vs,js
def decisions(n):
    N=1<<n
    m=(n+1)//2
    X,Y=[],[]
    if n<=80:
        Z,ms,vs,js=low_shell(n)
    else:
        Z=log_bound(n,1,True)
    shell=1
    u=0
    for r in range(m):
        u+=shell
        v=4*u*(N-u)
        i=2*(n-r)*shell*N
        if n<=80:
            need(vs[r]==v and js[r]==i,n,r)
            price=ms[r]
        else:
            price=2*i*S+ceildiv(8*i*(c_hi-S)*(r+1)*(n-r-1),n*n)
        lv=log_bound(v)-2*n*S
        # Integers in units 1/(4^n S), costs converted to bits.
        X.append(4*i*S-v*(c_hi+n*S-lv))
        Y.append(4*i*S-price-v*(c_hi+Z-lv))
        shell,t=divmod(shell*(n-r),r+1)
        need(t==0)
    # Directly test both inequalities for each candidate switch.
    for t in range(m+1):
        if t and X[t-1]<0:break
        need(all(z>=0 for z in X[:t]))
        budget=2*sum(max(0,-y) for y in Y[:t])
        if all(y>=budget for y in Y[t:]):
            return t,m,min(X[:t]+[y-budget for y in Y[t:]])
    raise ArithmeticError(('no simultaneous switch',n))
def main():
    ledger=[]
    count=0
    for n in range(1,1024):
        t,m,gap=decisions(n)
        need(gap>=0)
        ledger.append(t)
        count+=m
    need(count==262144)
    print('PASS. All',count,'threshold representatives. Integer bounds using base-two repeated squaring.')
    print('Switch frequencies',sorted(Counter(ledger).items()))
    print('Switches in order n=1 through 1023')
    print(','.join(map(str,ledger)))
if __name__=='__main__':
    main()
