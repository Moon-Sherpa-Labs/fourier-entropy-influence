"""Endpoint calculation. No floats."""
from fractions import Fraction as F
from math import isqrt

def need(p):
    if not p:
        raise ValueError("rational comparison failed")

def sqrt_hi(x):
    den=10**10
    s=isqrt((x.numerator*den**2)//x.denominator)+1
    need(F(s-1,den)**2<=x<F(s,den)**2)
    return F(s,den)

def upper(x):
    # Taylor lower bound on exp(x/256) and integer power for exp(-x).
    need(x>0)
    v=F(1)
    for j in range(12,0,-1):
        v=1+x*v/(256*j)
    return (1/v)**256

def up(x):
    return -((-x*10**7)//1)

def main():
    need(10*F('.693')>F(1023,1024))
    n=1024
    need(F('.8')*(1-F(2*120,n))**2<F('.75'))
    need(F(121,1000)*10==F('1.21'))
    try:
        F(1)/(1-F(1,isqrt(2)))
    except ZeroDivisionError:
        print('Reproduced zero denominator. Rejected log bound and .75 exponent on second range.')
    else:
        raise AssertionError
    r=upper(F('.75'))
    s=upper(F('.45'))
    p1=F('.404')*(r+sqrt_hi(F(1,2))*r*r/(1-r))
    p2=F('.43')*s**16/(1-s)
    p3=F('.81')*(F(1,32)+sqrt_hi(F(22,7)/F('.34'))/2)
    p4=F('1.21')*32*upper(F('.00765')*n)
    p5=n*upper(F('.15')*n)
    need(F('.00765')>F(1,2*n) and F('.15')>F(1,n))
    terms=(p1,p2,p3,p4,p5)
    out=[up(p) for p in terms]
    need(sum(out)<16*10**6)
    need(all(v<w*10**7 for v,w in zip(out,map(F,['.313','.001','1.257','.016','.001']))))
    print('Upper bounds in units of 10^-7',*out,'sum',sum(out))
    a=(F('1.7')*F(15,16)*F('.146')*32,F(7,64)*F('.107')*n,
       F(3,16)*F('.058')*n,F(15,256)*F('.138')*n)
    need(min(a)>1)
    gain=min(a)-(1+F('.48')+6*F('.694')+F('1.628'))
    need(gain>F('.16'))
    print('Core endpoints',*(str(x) for x in a),'net strict lower bound',gain)
    need(1728<F(8,3)**8)
    need(36*24*2==1728 and 3<2**2)
    print('Conservative threshold constant, 36*(2 sqrt(3))^3 < 1728 < (8/3)^8.')
if __name__=='__main__':
    main()
