"""Rational enclosure of the two scalar roots and their minimax value. No floating point."""
from fractions import Fraction as F

def check(ok,*context):
    if not ok:raise ArithmeticError(context)

def atan_bounds(x):
    # 32 terms, ending with a negative term.
    check(0<x<=F(1,2))
    s=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(32))
    return s,s+x**65/65

def masses(z,u):
    check(0<z<1 and 2<u<3)
    a,b=atan_bounds(F(1,2))
    c,d=atan_bounds(F(1,3))
    e,f=atan_bounds(1/u)
    h=(2*(a+c)-f)/u
    j=(2*(b+d)-e)/u
    g=t=F(1)
    A=B=C=E=F(0)
    for i in range(22):
        check(0<h<=j<g)
        A+=t*g
        B+=t*h
        C+=t*j
        E+=t
        t*=z/(i+1)
        h+=(h-g)/(u*u)
        j+=(j-g)/(u*u)
        g*=F(2*i+2,2*i+3)
    return (A,A+2*t),(B,C+2*t),(E,E+2*t)

def main():
    z0,z1=F('0.9799793877378'),F('0.9799793877379')
    u0,u1=F('2.87136350144'),F('2.87136350145')
    a,b,_=masses(z0,u0)
    c,d,_=masses(z1,u1)
    check(a[1]<2<c[0])
    check(b[0]>1>d[1])
    check(0<2*z0/u1**2<=2*z1/u0**2<1)
    l=z0*(1-1/u0**2)
    h=z1*(1-1/u1**2)
    ml=masses(l,u0)[2][0]
    mh=masses(h,u1)[2][1]
    lo=F('1.2851927207')
    hi=F('1.2851927208')
    check(lo**2*mh**2<1+u0**2 and 1+u1**2<hi**2*ml**2)
    check(F('0.4875681104')**2<2*z0/u1**2 and 2*z1/u0**2<F('0.4875681105')**2)
    print('22 positive terms, arctangents by 32 terms. Rational enclosures passed.')
    print('0.9799793877378 < z < 0.9799793877379')
    print('2.87136350144 < u < 2.87136350145')
    print('0.4875681104 < shift < 0.4875681105')
    print('1.2851927207 < minimax factor < 1.2851927208')

if __name__=='__main__':main()
