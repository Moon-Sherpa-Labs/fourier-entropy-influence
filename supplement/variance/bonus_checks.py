"""Composition and coarea. Test all sign seeds through three bits."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'excess'))
from common import *
b2=(54+36*log2(4/3))/11

def constants():
    need((2**20000 > (3**10000)*(2**4150)) and
         2**20000 < (3**10000)*(2**4151))
    lo,hi=Q(4150,10000),Q(4151,10000)
    need(Q(6267,1000)<(54+36*lo)/11<(54+36*hi)/11<Q(6268,1000))
    need(2+36*2*lo/7>Q(6268,1000))
    need(2*sum(Q(1,(2*j+1)*3**(2*j+1)) for j in range(4))>Q(1000,1443))
    need(Q(6267,2000)-1+2*lo-2*Q(1443,1000)>0)
    need(707**2<500000<708**2)
    need(Q(707,1000)-Q(293,1000)*(Q(6268,2000)-1)>Q(81,1000))
    print('Scalar comparisons by integer powers and rationals. b2 display',f'{b2:.10f}')

def V(f):
    return 1-Q(sum(f),len(f))**2

def I(f):
    return Q(sum(active(f)),len(f))

def P(f,b=b2):
    a=walsh(f)
    return fsum(eta((z/len(f))**2) for z in a[1:])+b*float(V(f))

def one_step(f):
    if sum(f)<0:f=[-z for z in f]
    q=Q(f.count(1),len(f))
    g=[1 if a==b==1 else -1 for a in f for b in f]
    need(I(g)==2*q*I(f) and V(g)==q*(1+q)*V(f))
    Af=[int(a>0) for a in f]
    a=walsh(Af)
    need(walsh([int(z>0) for z in g])==[i*j for i in a for j in a])
    if q<1:
        inc=(1-q)*(1-b2/2)-2*q*log2(q)
        near(P(g)/I(g)-P(f)/I(f),V(f)/I(f)*inc)
        if q==Q(1,2):need(P(g)/I(g)<P(f)/I(f))
    return g

def seeds():
    n0=neg=ties=0
    for n in range(4):
        for negbits in product((-1,1),repeat=1<<n):
            n0+=1
            first=one_step(negbits)
            second=one_step(first)
            if not I(negbits):
                need(P(negbits)==P(first)==P(second)==0)
                continue
            gap=P(second)/I(second)-P(negbits)/I(negbits)
            neg+=P(first)/I(first)<P(negbits)/I(negbits)-1.e-9
            if sum(negbits)==0:
                near(gap,0)
                ties+=1
            else:
                need(gap>1.e-9)
    print('All signs through three bits',n0,'negative first changes',neg,'two-step nonconstant ties',ties)
    f=[1,-1]
    a=one_step(f)
    b=one_step(a)
    for z in (f,a,b):
        print('Balanced test, dimension',len(z).bit_length()-1,'I',I(z),'V',V(z),
              'P_b/I display',f'{P(z)/I(z):.9f}')
    need(P(b,6.3)/I(b)<P(f,6.3)/I(f))

def scalar_real():
    tests=0
    for n,k in [(0,2),(1,3),(2,2),(3,1)]:
        m=1<<k
        N=1<<n
        for a in product(range(m+1),repeat=N):
            nums=[2*z-m for z in a]
            h=walsh(nums)
            u=[Q(z,m) for z in nums]
            mu=Q(sum(z*z for z in nums),N*m*m)
            var=mu-Q(sum(nums),m*N)**2
            tv=Q(sum(abs(nums[x]-nums[x^(1<<i)]) for x in range(N) for i in range(n)),2*m*N)
            vals=[[1 if z>j else -1 for z in a] for j in range(m)]
            meanV=sum(V(f) for f in vals)/m
            need(sum(I(f) for f in vals)/m==tv and var<=meanV)
            need([sum(w) for w in zip(*(walsh(f) for f in vals))]==h)
            cost=fsum(eta(Q(z,m*N)**2) for z in h[1:])+b2*var
            below(cost+(b2-3*c)*(meanV-var),fsum(P(f) for f in vals)/m)
            if mu:
                below(mu*H([z*z for z in h])+(b2-c)*var,cost)
            tests+=1
    print('Bounded real grids',tests,'coarea and coefficient averages exact, nonlinear inequalities numerical')

def scalar_profile():
    t=0
    for n in range(5):
        for f in product((-1,1),repeat=1<<n):
            e=I(f)
            v=V(f)
            gap=e-v
            need(gap>=0 and v*(1-v)<=4*gap)
            if n:
                a=walsh(f)
                j=max(range(n),key=lambda i:abs(a[1<<i]))
                if 2*abs(a[1<<j])<=len(f):
                    need(e<=4*gap)
                else:
                    g=[-x if y>>j&1 else x for y,x in enumerate(f)]
                    need(I(g)==e+1-2*Q(active(f)[j],len(f)))
                    need(I(g)<=5*gap)
            t+=1
    print('All signs through four bits',t,'exact excess-over-variance comparison')

if __name__=='__main__':
    constants()
    seeds()
    scalar_real()
    scalar_profile()
