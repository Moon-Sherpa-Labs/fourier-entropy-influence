from common30 import *

def ground(m,k,h):
    assert 4*k<m and m%2==0
    T=m//2+ceil(sqrt(k*m))
    C=[comb(m,i) for i in range(m+1)]
    p=sum(C[T:])/2**m
    def diag(i):return m+2*h*int(i>=T)
    # Exact leading minors of the symmetrized radial operator minus x.
    # Strict positive definiteness iff all of them are positive.
    def below(u,den):
        pre=1
        last=m*den-u
        if last<=0:return False
        for i in range(1,m+1):
            pre,last=last,(diag(i)*den-u)*last-i*(m-i+1)*den*den*pre
            if last<=0:return False
        return True
    precision=85
    den=1<<precision
    lo,hi=0,2*h*den
    while hi>lo+1:
        mid=(lo+hi)//2
        if below(mid,den):lo=mid
        else:hi=mid
    need(below(lo,den) and not below(hi,den))
    b=lo/den
    # Sum flux from the two ends; match at T.
    w=[0.]*(m+1)
    w[0]=1.
    total=0.
    for i in range(T):
        total+=b*w[i]*C[i]
        w[i+1]=w[i]-total/((m-i)*C[i])
    u=[0.]*(m+1)
    u[-1]=1.
    total=0.
    for i in range(m,T,-1):
        total+=(2*h-b)*u[i]*C[i]
        u[i-1]=u[i]+total/(i*C[i])
    for i in range(T+1,m+1):w[i]=w[T]*(u[i]/u[T])
    def avg(g):return fsum(C[i]*g(i) for i in range(m+1))/2**m
    scale=sqrt(avg(lambda i:w[i]*w[i]))
    w=[x/scale for x in w]
    need(min(w)>0 and all(x>=y for x,y in zip(w,w[1:])))
    flux=0.
    for i in range(m+1):
        flux+=(b-2*h*int(i>=T))*C[i]*w[i]
        target=C[i]*(m-i)*(w[i]-w[i+1]) if i<m else 0.
        le(abs(flux-target)/2**m,2e-11)
    var=avg(lambda i:(w[i]-1)**2)
    le(var,b)
    E=avg(lambda i:(m-i)*(w[i]-w[i+1])**2 if i<m else 0.)
    cost=2*h*avg(lambda i:w[i]**2*int(i>=T))
    eq(E+cost,b)
    eq(2*h*avg(lambda i:w[i]*int(i>=T)),b*avg(lambda i:w[i]))
    second=avg(lambda i:((b-2*h*int(i>=T))*w[i])**2)/4
    le(4*second,b*b+2*h*b)
    if m<=16:
        f=[w[size(x)] for x in cube(m)]
        S=spec(f)
        le(E/2*log(m*E/(2*second)),S)
        eq(E,energy(f,edges(m)))
    return b,p,w[T],E/b

if __name__=='__main__':
    for m,k in ((8,1),(10,1),(12,2),(16,2),(32,2),(64,3),(100,4),(150,5),(216,6),(320,8)):
        vals=[]
        for h in sorted(set([k,2*k,k*k])):
            b,p,wT,share=ground(m,k,h)
            le(b,2*h*p)
            if vals:
                old,r=vals[-1]
                le(b*(1-share)*(h-r)/h,b-old)
            vals.append((b,h))
        print('m k h beta/(kp), w at cap, kinetic fraction',m,k,h,round(b/(k*p),7),round(wT,6),round(share,6))
    print('PASS. Exact eigenvalue bracket width 2^-85. Flux and entropy numerical; full transforms only through 16 sites.')
