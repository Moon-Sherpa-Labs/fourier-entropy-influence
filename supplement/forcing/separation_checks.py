from common30 import *
from decimal import Decimal, getcontext, ROUND_CEILING
getcontext().prec=240

# Exact small example of projecting onto every graph kernel by testing
# the entire component sign class for a three-bit target.
n=3
E=edges(n)
N=1<<n
targets=[tuple(par(x>>2)*(-1 if not x&3 else 1) for x in cube(n)),tuple(par(x) for x in cube(n))]
caps=[0,1,2,3]
mx=[[Fr(0) for _ in caps] for _ in targets]
for g in signs(n):
    s=max(counts(g,E))
    for i,f in enumerate(targets):
        for c in caps[s:]:
            mx[i][c]=max(mx[i][c],abs(Fr(sum(x*y for x,y in zip(f,g)),N)))
rows=0
out=[[Fr(0) for _ in caps] for _ in targets]
for mask in range(1<<len(E)):
    A=[a for j,a in enumerate(E) if mask>>j&1]
    B=[a for j,a in enumerate(E) if not mask>>j&1]
    deg=Counter(z for e in A for z in e)
    cap=max(deg.values(),default=0)
    ids=list(range(N))
    for x,y in B:ids=[ids[x] if j==ids[y] else j for j in ids]
    for i,f in enumerate(targets):
        D=[Fr(sum(z for j,z in zip(ids,f) if j==a),ids.count(a)) for a in ids]
        g=[1 if z>=0 else -1 for z in D]
        need(max(counts(g,E))<=cap)
        q=sum(y*y for y in D)/N
        need(q<=sum(map(abs,D))/N==Fr(sum(u*v for u,v in zip(g,f)),N)<=mx[i][cap])
        for c in caps[cap:]:out[i][c]=max(out[i][c],q)
        rows+=1
print('exact kernel cases',rows)
for i in range(len(targets)):print('max projection squared and sign correlation by cap',out[i],mx[i])

# Log-scale asymptotic diagnostics only. Ignore ceil(exp(sqrt(d))) at these scales.
print('exponent, log upper for Delta divided by sqrt(d), log correlation bound / log d, sufficient Delta and correlation tests')
for i in (6,8,10,12,14,16,18,20,22,24,26,28,32,40,48,56,64,128,256,370,384,400,448,512,640,768,896):
    d=2**i
    l=log(d)
    v=sqrt(d)
    L=ceil(l)
    w=d/l**.25
    vd=Decimal(d).sqrt()
    ld=Decimal(2).ln()
    r=int((vd-(16*vd*L).ln())/ld)
    j=floor((d-4*w)/1.5)
    if j<=0 or r<2 or w<r*L:
        print(i,'rejected preliminary parameters')
        continue
    # q from k, Z and Y binomial tails plus a three-bit majority seed.
    k=int((5*vd/ld).to_integral_value(rounding=ROUND_CEILING))
    bad=log(6)+v+max((w/r)*(1-log(w/(r*L))),w*(1-log(w/(r*L))),(-2*w/(9*j))*w)
    # arcosh(1/(1-2p)) = 2 atanh(sqrt(p/(1-p))). Divide by sqrt(p)
    # and use elementary bound atanh(x)<=x/(1-x^2).
    p=2.**(-r)
    term=exp(.5*float(vd-r*ld-vd.ln()))
    ub=-2*L+term*2*sqrt(1-p)/(1-2*p)
    print(i,round(bad/v,6),round(ub/l,6),bad<=-2*k*log(2),ub<=-1.5*l-log(2))
print('PASS. Formula tests do not construct the large ambient graphs.')
