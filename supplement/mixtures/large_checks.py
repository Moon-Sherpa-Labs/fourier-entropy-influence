"""Rational sufficient inequalities used for all n>=1024. No float arithmetic."""
from fractions import Fraction as F
from math import factorial
def check(test):
    if not test:
        raise AssertionError
def exp_lo(x):
    check(x>=0)
    return sum(x**j/factorial(j) for j in range(41))
def log_int(y):
    # [0,1) parameter. Tail by geometric domination.
    z=(y-1)/(y+1)
    check(0<=z<1)
    a=sum(2*z**(2*i+1)/(2*i+1) for i in range(40))
    return a,a+2*z**81/(81*(1-z*z))
def run():
    lo,hi=F('.693'),F('.694')
    check(lo<log_int(F(2))[0] and log_int(F(2))[1]<hi)
    check(log_int(F(31,16))[0]>F('.66'))
    check(exp_lo(F('.48'))>F('1.60') and exp_lo(F(11,12))>F(5,2))
    check(F('.4')**2<=F('.404')**2*F(63,64))
    check(F('.8')*F(31,32)**2>=F('.75'))
    w=F('.473')
    check(w*exp_lo(F('.75'))>1 and 2*F('.708')**2>1)
    check(F('.404')*(w+F('.708')*w*w/(1-w))<F('.313'))
    check(F('.4')**2<=F('.43')**2*F(7,8))
    check(F('.43')/exp_lo(F('7.2'))/(1-1/exp_lo(F('.45')))<F('.001'))
    check(F('.8')**2 <= F('.81')**2*(1-F('.15')**2))
    check(F(22,7)/F('.34') < (2*(F('1.257')/F('.81')-F(1,32)))**2)
    check(F('.8')**2<=F('1.21')**2*(1-F('.75')**2))
    check(F('.4')*F('.85')*F('.15')**2==F('.00765'))
    check(F('1.21')*32/exp_lo(1024*F('.00765'))<F('.016'))
    check(1024/exp_lo(F('.15')*1024)<F('.001'))
    check(sum(map(F,['.313','.001','1.257','.016','.001']))==F('1.588'))
    print('Normalizer: all five rational bounds, sum 1.588 < 1.60.')
    check(F('.1')-1-F('.48')+2*lo-F('.001')>=F('.005'))
    check(F(1,2**1024-1)<F('.001'))
    check(4-2*lo+F('.8')<=F('3.414'))
    check(4*(1-lo)+F('.4')+1+F('.48')-lo<=F('2.415'))
    check(10*lo-F('3.414')-F('2.415')>1)
    check(32*(5*lo-F('3.414'))+F('.33')*31-F('2.415')>1)
    check(F('1.7')**2/(2*(1-F('1.7')**2/1024))<F('1.46'))
    delta=4*lo-2-F('.4')-F('.8')/1024-F('1.64')/32*(1+F('.48')+F('1.46')+6*hi)
    check(delta>F('.007'))
    check(lo-F(7,12)>=F('.109'))
    check(F('.186')-F('.314')**2/(4*F('.193'))>F('.058'))
    check(F('.186')-F('.314')/8>=F('.146'))
    check(F('.186')-F('.314')/4>=F('.107'))
    check(F('.058')+F('.109')*F(3,4)**3*F(7,4)>F('.138'))
    check(1-F('1.7')/32>F(15,16))
    mins=[F('1.7')*F(15,16)*F('.146')*32,F(7,64)*F('.107')*1024,
          F(3,16)*F('.058')*1024,F(15,256)*F('.138')*1024]
    check(min(mins)>F('7.44'))
    check(1+F('.48')+6*hi+F('1.628')<F('7.28'))
    print('Central margin lower bound at n=1024',delta)
    print('Four lower bounds at n=1024',*(str(x) for x in mins))
    print('PASS. Rational endpoint checks for the written analytic argument.')
if __name__=='__main__':
    run()
