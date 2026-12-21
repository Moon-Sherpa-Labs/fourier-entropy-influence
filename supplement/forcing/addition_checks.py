from logarithm_checks import *

# Test both sides of the cap comparison and the nonmonotone dimension search.
rows=down=up=0
for k in (1,2,3,4):
    h=k*k
    b=None
    steps=[]
    for m in range(4*k+4,4*k+38,2):
        val,p,amp,share=ground(m,k,h)
        if b is not None:
            c=m-2
            old=c//2+ceil(sqrt(k*c))
            prob=Fr(sum(comb(c,j) for j in (old-2,old-1)),2**c)
            le(val,b+4*h*prob)
            up+=int(val>b)
            down+=int(val<b)
            rows+=1
        b=val
        steps.append(b*log(m+10))
    print('k first last min max numerical scaled beta',k,*[round(x,8) for x in (steps[0],steps[-1],min(steps),max(steps))])
print('adjacent even sizes, increasing, decreasing',rows,up,down)
# At small sizes individual Fourier labels and marginal laws are available.
cases=0
for n in range(1,4):
    m=8
    b,p,_,_=ground(m,1,1)
    # A general permutation-invariant marker factor, independent of payload only in base.
    for f in signs(n):
        v=[f[a]*(1-.06*size(y))+.025*par(a&1)*(size(y)-3)**2
           for y in cube(m) for a in cube(n)]
        V=norm(v)
        v=[x/V for x in v]
        raw=wht(v)
        Z=sum(x*x for x in raw)
        classes={}
        P=Counter()
        HH=Counter()
        for s,x in enumerate(raw):
            a=s%(1<<n)
            j=size(s>>n)
            t=x*x/Z
            if (a,j) in classes:eq(t,classes[(a,j)])
            else:classes[a,j]=t
            P[a]+=t
            HH[j]+=t
        mean=fsum(j*z for j,z in HH.items())
        sec=fsum(j*j*z for j,z in HH.items())
        a=fsum(z*log(comb(m,j)) for j,z in HH.items())
        le(mean*log(m*mean/sec),a)
        le(H(P.values())+a,H([x*x for x in raw]))
        cases+=1
print('general conditional marker symmetry tables',cases)
print('PASS. Small-size inequalities only. The very large intervals for the existence proof were not searched.')
