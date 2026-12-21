"""Search for failure of stronger subadditivity at two transitions."""
from math import comb,log,fsum,log1p

def h(x):
    return -x*log(x) if x else 0.

def check(n):
    N=1<<n
    B=[comb(n,j) for j in range(n+1)]
    X=[-2]*n
    Y=[0]*n
    u=0
    best=(-1e30,None)
    for r in range((n+1)//2):
        u+=B[r]
        if r:
            # f_r has mean 1-2u/N. After flipping weight zero add 2 to
            # every unscaled amplitude. Multiply entropy differences by N.
            def inc(k):
                if abs(k)<=4:
                    return N*(h(((k+2)/N)**2)-h((k/N)**2))
                return (-4*(k+1)/N)*(2*log(abs(k)/N)) -2*((k+2)**2/N)*log1p(2/k)
            gain=fsum(c*inc(k) for c,k in zip(B,[N-2*u]+X))
            charge=inc(-N)+N*(N-1)*h((2/N)**2)
            if gain>charge:
                return n,r,gain,charge
            best=max(best,(gain-charge,r))
        X,Y=[((n+1-2*d)*x-(n-r)*y)//(r+1) for d,(x,y) in enumerate(zip(X,Y),1)],X
    return (best[0],n,best[1])

if __name__=='__main__':
    maximum=(-1e30,)
    for n in range(3,81):
        w=check(n)
        if len(w)==4:
            print('candidate n r scaled_gain scaled_charge',*w)
            break
        maximum=max(maximum,w)
    else:
        print('no positive diagnostic; largest scaled gap n r',maximum)
