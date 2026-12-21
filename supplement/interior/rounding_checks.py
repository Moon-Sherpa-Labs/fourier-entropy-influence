"""Rational thinning, numerical tests against the local rounding objections."""
from quad import *

def energy31(f):
    return Q(sum(s.bit_count()*a*a for s,a in enumerate(wht(f))),len(f)**2)

def scalar(a,b):
    return abs(float(b))*sqrt(max(0,smooth(a/b))) if b else 0.

def scale(a,b):
    return abs(float(b))*sqrt(max(0,GM(a/b))) if b else 0.

def integrate(f,g,q):
    # Uniform replaced by a three-point law with the same first two moments, combined with endpoint atoms.
    n=len(f).bit_length()-1
    N=1<<n
    h=[a-b for a,b in zip(f,g)]
    D=Q(n,N)*sum(z*z for z in h)
    T=Q(n,N)*sum(map(abs,h))
    I=energy31(g)
    M=min(I,energy31(f))
    vals=[Q(-1),Q(0),Q(1)]
    weights=[(1-q)/2,q,(1-q)/2]
    A=B=P=R=K=0
    Y,J=[0.,0.],[0.,0.]
    for j in range(n):
        i=1<<j
        for word in product(range(3),repeat=n-1):
            mass=prod(weights[k] for k in word)
            if not mass:continue
            t=[vals[k] for k in word]
            t.insert(j,Q(0))
            f1,u,_=tab(f,t)
            f2,_,_=tab(g,t)
            for s in cube(n):
                if not u[s] or s&i:continue
                v=mass*u[s]
                a,b,c,d=f1[s],f1[s+i],f2[s],f2[s+i]
                A+=v*(a-c)**2
                B+=v*(b-d)**2
                if s:
                    w=Q(s.bit_count(),n)/q
                    P+=v*w*c*c
                    R+=v*(b-d)**2/w
                else:K+=v*abs(b-d)
                for m,(z,l) in enumerate([(a,b),(c,d)]):
                    Y[m]+=float(v)*scalar(z,l)**2
                    J[m]+=float(v)*scale(z,l)**2
    need(A+B==D and B==energy31(h) and K<=T and P<=I and R<=2*D)
    if q:
        need(P==sum(Q((n-s.bit_count())*s.bit_count(),n*N*N)*a*a for s,a in enumerate(wht(g))))
    C=0 if D==0 else sqrt(D)+sqrt(2*T+D*(2/3+log(3)+log1p(M/D)))
    le(abs(sqrt(Y[0])-sqrt(Y[1])),C)
    le(abs(sqrt(J[0])-sqrt(J[1])),2*sqrt(D))
    return Y

def checker():
    cases=0
    levels=[Q(0),Q(1,10**10),Q(1,9),Q(1,3),Q(2,3)]
    for q in levels:
        for s in range(1,44):
            z=[comb(s-1,t)*q**t*(1-q)**(s-1-t) for t in range(s)]
            need(sum(z)==1)
            ex=sum(z[t]/t for t in range(1,s))
            plus=sum(v/(t+1) for t,v in enumerate(z))
            need(ex<=2*plus and s*q*plus==1-(1-q)**s and s*q*ex<=2)
            if (s,q) in ((3,Q(2,3)),(2,Q(1,3))):
                print('Test case. E[1_{L>0}/L] actual',ex,'claimed lower bound',q*(s-1),
                      'claimed value',(1-(1-q)**(s-1))/((s-1)*q))
                if s==3:need(ex<q*(s-1))
                else:need(ex!=(1-(1-q)**(s-1))/((s-1)*q))
            cases+=1
    print('Exact binomial comparisons including q=0 and q=1e-10',cases)
    gen=Random(774)
    scalars=0
    sample=[0.,1e-10,-1e-8,-.999,.125,.25,.5,1.,10.,1e6]
    for a,b,c,d in product(sample,repeat=4):
        le(abs(scalar(a,b)-scalar(c,d)),abs(a-c)+scalar(c,b-d))
        le(abs(scale(a,b)-scale(c,d)),sqrt(2)*(abs(a-c)+abs(b-d)))
        scalars+=1
    print('Scalar Lipschitz and subadditivity comparisons',scalars)
    rows=0
    for n in (1,2,3):
        for _ in range(8):
            f=tuple(Q(gen.randint(-4,4),4) for z in cube(n))
            g=tuple(1 if v>0 else -1 for v in f)
            for q in levels:
                integrate(f,g,q)
                rows+=1
        parity=tuple((-1)**s.bit_count() for s in cube(n))
        for q in levels:
            y=integrate(parity,parity,q)
            need(y==[0.,0.])
    print('Two-moment exterior integrations on real tables',rows,'parity tests',15)
    print('Finite sharpness parameters: d, unsaturated fraction times d, lower Z(b1)/d, upper sqrt(Z(g)/d)')
    for j in (4,8,16,32,64):
        d=2**j
        n=d*d
        k=j
        m=2**(j//2)
        h=(n-d-k)//2
        D=n/d/m**2
        T=n/d/m
        lo=.5*(1/d)*(1-(5/6)**k)*h*log(2)/6/d
        hi=(sqrt(D)+sqrt(2*T+D*(2/3+log(3)+log1p(d/D))))/sqrt(d)
        print(d,1,'%.6g'%lo,'%.6g'%hi)
    print('PASS. Three-point exterior law tests the inequalities using moments, not the continuous identity.')
if __name__=='__main__':checker()
