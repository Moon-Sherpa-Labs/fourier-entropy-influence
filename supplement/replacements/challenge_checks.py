"""Numerical checks of worked examples and exact counts at edge cases."""
from common29 import *
from kernel_checks import T

def F(x):return -x*x*log(x)-x*(1-x)*log((1-x)**2/x)
def G(x):return 2*eta(1-x)-eta(x)

for x,y in ((.55,.3),(.9,.05)):
    print('increment test',x,y,format(G(x+y)-G(x),'.9g'),'upper',format(y-y*y,'.9g'))
    le(G(x+y)-G(x),y-y*y)
print('F(.9)',format(F(.9),'.10g'))
u=[0]+[1]*7
eq(T(u),F(7/8))
print('actual 7/8 indicator T',format(T(u),'.10g'))
b=[.5]*8+[0]*8
B=Fr(1,8)
eq(T(b),B*log(2))
need(B*log(B/(8/16**2))>T(b))
print('rejected substitute',format(B*log(B/(8/16**2)),'.8g'),'actual',format(T(b),'.8g'))
Z=[x+y for x,y in signs(1)]
need(sum(z**4 for z in Z)==32 and sum(z**2 for z in Z)==8)
# Explicit stationary direction with nonzero b from a fixed, one-dimensional family.
# h=(1,0,0,0), b=(0,-r,-r,-r). L_r = T(h+b).
def value(r):
    return T([1,-r,-r,-r])
def deriv(r):
    w=4+12*r*r
    def v(z):return z*log(w/z**2) if z else 0.
    return 3*(v(1+r)-v(1-3*r))/8
a,b0=1e-4,1/3
need(deriv(a)<0<deriv(b0))
for _ in range(60):
    t=(a+b0)/2
    if deriv(t)<0:a=t
    else:b0=t
r=(a+b0)/2
eq(deriv(r),0)
Q=[x+y for x,y in zip(weights([1,0,0,0]),weights([0,1,1,1]))]
le(value(r),H(Q))
print('stationary radius',format(r,'.12g'),'T',format(value(r),'.9g'),'H(q)',format(H(Q),'.9g'))
# Orthogonal h and b in physical space but arbitrarily many coinciding
# Fourier coefficients or roots. Include endpoints with zero coefficients.
m=0
for r in (1/3,.5,.75,1.):
    for _ in range(2):
        p=[1,-r,-r,-r]
        if _:p=[1,r,r,r]
        for j in range(101):
            t=j/100
            c=[p[0]]+[y*t for y in p[1:]]
            s=weights(c)
            q=weights([0]+p[1:])
            if any(not x and y for x,y in zip(s,q)):continue
            cross=fsum(x/16*log(sum(s)/y) for x,y in zip(q,s) if x)
            le(T([0]+p[1:]),cross)
            m+=1
print('cross entropy checks',m)
print('identical coefficient fourth moment ratio',Fr(sum(z**4 for z in Z)*4,sum(z**2 for z in Z)**2))
