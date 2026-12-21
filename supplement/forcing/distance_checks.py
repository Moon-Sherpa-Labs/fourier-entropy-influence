from common30 import *

def test(n,B,beta,v,reverse=False):
    N=len(v)
    g=[1 if (z>=0 if not reverse else z>0) else -1 for z in v]
    s=counts(g,B)
    mu=sum(s)/N
    a=1/(1-beta/2)
    delta=norm(diff(g,v))
    eq(delta**2,2-2*fsum(map(abs,v))/N)
    r=[(2*i-beta)*z for i,z in zip(s,g)]
    def A(f):
        return [(w-beta*x)/n for x,w in zip(f,lap(f,B))]
    def G(f):
        return [2*a*x-y for x,y in zip(f,A(f))]
    u=diff(g,v)
    eq(2*mu-beta,n*inner(u,A(u)))
    le(norm(r),2*n*delta)
    if (beta/n)*(2*a+beta/n)<=a*a:
        le(norm(G(r)),a*a*n*delta)
    for T in range(2,n+1):
        h=[(2*min(i,T)-beta)*z for i,z in zip(s,g)]
        D=inner(h,h)
        le(0,inner(G(h),diff(r,h)))
        le(D*2*a-inner(h,A(h)),inner(h,G(r)))
        le(inner(h,A(h)),4*sum(min(i,T)**2 for i in s)/N+8*mu*T*T/n)
        for x,y,z in zip(s,G(h),g):
            if x>T:le((2*a-2+beta/n)*(2*T-beta),y*z)
    return sum(i>2 for i in s),n*delta/((1-beta/2)*sqrt(beta*(2-beta)))

Gcnt=Ec=clip=0
ratios=[]
for n,B in examples():
    Gcnt+=1
    for b,v in eigen(1<<n,B):
        if 1.e-9<b<2-1.e-9:
            q,r=test(n,B,b,v)
            ratios.append(r)
            Ec+=1
            clip+=q
print('graphs modes vertices s>2',Gcnt,Ec,clip)
print('min numerical finite ratio to asymptotic bound',round(min(ratios),8))
# Direct tests on all four-bit cube signs for the clipped-pairing sign,
# which does not require a genuine eigenvector. beta=1/2, a=4/3.
B=edges(4)
total=positive=0
for g in signs(4):
    s=counts(g,B)
    h=[(4*min(i,2)-1)*x for i,x in zip(s,g)]  # twice the clipped vector
    for i,z,x,l in zip(s,h,g,lap(h,B)):
        if i>2:
            # G=8/3 I+1/8 I-L/4
            need(((64+3)*z-6*l)*x>0)
            positive+=1
    total+=1
print('four-bit signs tail pairings exact',total,positive)
need(positive>0 and clip>0)
print('PASS. Graph eigenpairs are numeric. The last pairing signs are integer tests.')
