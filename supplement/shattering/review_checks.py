"""Regression checks on the symmetric-profile calculation."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'curvature'))
from independent_cert import F,Q,logpair,Llo,Lhi,need,comb,expupper

def run():
    need((Q<<14)==2**78 and len(range(1,7))==6)
    need(logpair(1,2)==(-Lhi,-Llo))
    need(logpair(1,1)==(0,0))
    need(expupper(0)==Q)
    need(0<expupper(Q)<Q)
    need(F('0.367')<F(expupper(Q),Q)<F('0.368'))
    print('expupper(0)/Q = 1, expupper(Q)/Q in (.367,.368)')
    need(2*F(1,2)**2==F(1,2)) # B_1 at n=2
    need(2*F(1,2)**2+1>1)     # B_2 uses success probability 1
    need(sum((n+1)//2 for n in range(1,161))==6480)
    need(sum(n for n in range(1,161))==12880)
    need(sum((n+1)//2 for n in range(161,1024))==255664)
    need(F('0.693')<F(Llo,Q)<=F(Lhi,Q)<F('0.694'))
    n,r=3,0
    N=1<<n
    v=4*(N-1)
    i=2*n*N
    need(v==28 and i==48 and F(v,N*N)==F(7,16))
    need(F(i,N*N)==F(3,4)!=F(n,2))
    # True variance penalty exceeds incorrect penalty by v ln(N^4/v).
    need(logpair(N**4,v)[0]>0)
    print('n=3 r=0, v=28, i=48. Replacing ln(7/16) by ln(64) is unsafe.')
    # Independent direct integer shell sums for the example and small cases.
    count=0
    for n in range(1,14):
        N=1<<n
        rs=range((n+1)//2)
        p=[comb(n-1,r) for r in rs]
        for d in range(1,n+1):
            t=[]
            for r in rs:
                k=sum((-1)**j*comb(d,j)*comb(n-d,l-j)
                      for l in range(r+1) for j in range(l+1))
                need(k==p[r])
                t.append(k-(p[r-1]+t[-1] if r else 0))
                count+=1
            p=t
    print('degree recurrence checked against direct cut sums',count)
    # Lower geometric terms certify failure of two loosenings of the bound.
    # exp(-x)>=1-x. A constant exponential leaves even the first 16 terms
    # too large, since for 1<=d<=16 we have 1/sqrt(d)>=1/4.
    need(F('.404')*16*F(1,4)*F(1,4)>F('.313'))
    need(F('.43')*(1-F('.45'))>F('.001'))
    need(17>1024//64 and 16==1024//64)
    need(4**2*17*(1024-17)>1024*4**2) # d(1-d/n)>1
    need(F('.4')**2/(17*(1-F(17,1024)))<F('.404')**2)
    need(3**2<F(1100,119)<F('3.041')**2)
    need(F('.81')**2*(1-F('.15')**2)>F('.8')**2)
    need(F('.81')/32*(1+512*3)>F('1.257'))
    need(((F('1.257')-F('.81')/32)/F('.405'))**2>F(1100,119))
    # The singleton saving is large enough and cannot be left out of this estimate.
    need(-1-F('.48')+2*F('.694')<0)
    need(F('.1')-1-F('.48')+2*F('.693')-F('.001')>=F('.005'))
    # The first outer endpoint at 1024 lies below 1.4, above 1.
    for h in (F('.693'),F('.694')):
        need(1<10*h-F('3.414')-F('2.415')<F('1.4'))
        need(5*h-F('3.414')<F('.186'))
        need(h-F(7,12)>F('.109'))
    x=F(1,2)
    need(x**5/30 + x**7/56>x**5/30)
    need(314**2<4*193*(186-58))
    need(F('.186')-F('.314')/8>F('.146'))
    need(F('.186')-F('.314')/4>F('.107'))
    need(F('.058')+F('.109')*F(3,4)**3*F(7,4)>F('.138'))
    subtotal=1+F('.48')+F('1.628')+6*F('.694')
    terms=[F('1.7')*F(15,16)*F('.146')*32,F(7,64)*F('.107')*1024,
           F(3,16)*F('.058')*1024,F(15,256)*F('.138')*1024]
    need(min(terms)==terms[0]==F('7.446'))
    need(subtotal==F('7.272') and min(terms)-subtotal==F('.174'))
    need(F('.185')*32<subtotal)
    print('medium range gain at 1024',*terms,'upper subtraction',subtotal,
          'difference',min(terms)-subtotal)
    need(80*81!=3280 and 80*81==6480)
    need(Llo<Lhi and -Llo>-Lhi and logpair(1,2)[1]==-Llo)
    need(F(9,4*45*3**45)<F(1,Q))
    need(terms!=[F(s) for s in ['7.482','11.904','11.136','8.298']])
    print('PASS. Incorrect formulas rejected. Rational diagnostics only.')

if __name__=='__main__':
    run()
