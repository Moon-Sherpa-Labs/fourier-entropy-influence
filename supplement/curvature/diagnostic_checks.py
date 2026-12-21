"""Local arithmetic audit. Do not execute model output."""
from fractions import Fraction as F
from independent_cert import need,Q,Llo,Lhi,logpair,expupper,comb

def test():
    # Both grid placements have the same interval bound.
    need(F(11)/F('4.76')==F(275,119)!=F(1100,119))
    need(F('3.0405')**2>F(1100,119))
    root=(F('1.257')-F('.81')/32)/F('.405')
    need(root>0 and root*root>F(1100,119))
    gain=min(F('1.7')*F(15,16)*F('.146')*32,F(7,64)*F('.107')*1024,
             F(3,16)*F('.058')*1024,F(15,256)*F('.138')*1024)
    sub=1+F('.48')+F('1.628')+6*F('.694')
    need(gain-sub>F('.16'))
    need(314**2-4*193*(186-58)<0)
    need(sum((n+1)//2 for n in range(1,1024))==262144)
    need(sum(n//2 for n in range(1,1024))==261632)
    need(1023*1024//4+F(1023,2)!=262656)
    print('grid square slack',root*root-F(1100,119),'gain minus subtrahend >',gain-sub)
    print('actual count 262144, floor-only 261632. Rejected reported 262656.')
    # A lower bound, independent of the upper certificate.
    n,r=27,1024
    d0=5*n*n*r
    need(d0>4*n**3)
    num=sum(comb(n,d)*d**d*(n-d)**(n-d)*(d0-4*d*(n-2*d)**2)**r for d in range(1,n+1))
    den=n**n*d0**r
    need(5*num>8*den)
    print('n=27 lower normalizer, floor in millionths',10**6*num//den)
    # Isolated failures in suggested logic and code.
    need(10000*1023<1<<42)
    need((1<<42)*Q>((1<<42)+1)*Lhi)
    need(expupper(0)==Q and F(1,Q)<1)
    try:
        _=2>>((1).bit_length()-(2).bit_length())
    except ValueError:
        print('reproduced negative shift for 1/2')
    else:
        raise ArithmeticError
    need((2*2)//Q==0) # proposed denominator at (1,1)
    # False sign and missing scale give a direct false positive.
    # n=1, Q=100, i=v=1, V=Z=1, P=2. Then a=69,b=70,A=200,B=C=0.
    need(4*Lhi<3*Q)
    need(4*69*100-200-1>1 and 4*69-200-100<0)
    print('false margin test rejected at n=1, Q=100, P=2, V=Z=i=v=1.')
    # Cross-check independent nats logs against the previous log2 enclosures.
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'capped'))
    from radial_cert import log_bound,S
    cnt=0
    for k in range(1,1025):
        for u,v in [((1<<k)-1,1<<k),(1<<k,3),(5,7<<k),(k,k),((1<<k)+1,7)]:
            a,b=logpair(u,v)
            A=log_bound(u,v)
            B=log_bound(u,v,True)
            need(a*S<=max(B*Lhi,B*Llo) and b*S>=min(A*Llo,A*Lhi))
            cnt+=1
    print('overlapping independent log enclosures',cnt)
    print('PASS. Exact endpoint and counterexample arithmetic. No model output executed.')

if __name__=='__main__':
    test()
