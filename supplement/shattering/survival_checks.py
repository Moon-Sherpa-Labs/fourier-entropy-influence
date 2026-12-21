"""All positive labels, ordered outside deletions and outcomes on n<=3."""
from itertools import permutations
from history_checks import transform
from geometry import *
from math import factorial

def test(f,t):
    # t is survival probability, so clock time is -ln(t).
    n=len(f).bit_length()-1
    N=len(f)-1
    p={i:Fr(w,len(f)**2) for i,w in enumerate(weights(f)) if w}
    I=sum(s.bit_count()*w for s,w in p.items())
    y=Counter()
    c=b=final=0.
    reach=Counter()
    cnt=0
    allc=0.
    for s,ps in p.items():
        d=s.bit_count()
        for perm in permutations(i for i in range(n) if not s>>i&1):
            R=N
            paths={0:(Fr(1),Fr(1))}
            info=0.
            for k in range(n-d+1):
                md=comb(n-d,k)*(1-t)**k*t**(n-d-k)/factorial(n-d)
                y[R]+=md*ps
                gain=cost=rem=0.
                need(sum(h for h,z in paths.values())==1)
                for X,(h,z) in paths.items():
                    a=transform(f,R,X)
                    cur=Fr(a[s]**2,4**(n-k))
                    need(ps*h==cur*z/(1<<k) and 0<z<=1)
                    ref=t**(n-k)*(1-t)**k/factorial(k)*cur/(1<<k)
                    # The prefix occurs (n-d-k)! times over full permutations.
                    need(ps*h*md*factorial(n-d-k)==ref*z/(t**d))
                    reach[d]+=ps*h*md*t**d/z
                    gain+=h*log(cur/ps)
                    rem-=h*log(cur)
                    cost-=h*log(z)
                    cnt+=1
                eq(gain,cost+info)
                le(info,2*cost)
                c+=ps*md*cost
                b+=ps*md*info
                final+=ps*md*rem
                if k==n-d:
                    le(rem,2*L*max(d-1,0))
                    allc+=ps*cost/factorial(n-d)
                    break
                bit=1<<perm[k]
                nxt={}
                for X,(h,z) in paths.items():
                    a=transform(f,R,X)
                    w=a[s]**2+a[s|bit]**2
                    for sign in (1,-1):
                        q=Fr((a[s]+sign*a[s|bit])**2,2*w)
                        if q:
                            nxt[X|(bit if sign<0 else 0)]=(h*q,z*Fr(a[s]**2,w))
                            info+=h*q*log(2*q)
                R^=bit
                paths=nxt
    refdegree=Counter()
    for s,ps in p.items():
        d=s.bit_count()
        for k in range(d+1):
            refdegree[k]+=ps*comb(d,k)*t**k*(1-t)**(d-k)
    for k in range(n+1):
        need(reach[k]<=refdegree[k])
    need(sum(y.values())==1)
    W=H(y.values())-(n-I)*(eta(t)+eta(1-t))
    le(c,W)
    le(W,-log(t)*I)
    eq(H(p.values()),final+b+c)
    le(allc,H(p.values()))
    le(H(p.values()),3*allc+2*L*(I-1+p.get(0,0)))
    return cnt,allc,sum(k*(refdegree[k]-reach[k]) for k in range(n+1))

def revivals(f):
    p=wht(f)
    out=[]
    for i,j,k in permutations(range(3)):
        s=1<<k
        for x,y in product(range(2),repeat=2):
            T=s|(1<<j)
            if p[s] and not transform(f,T,x<<i)[s] and transform(f,s,(x<<i)|(y<<j))[s]:
                out.append((i,x,j,y,k))
    return out

if __name__=='__main__':
    cnt=strict=0
    for n in range(4):
        for f in signs(n):
            for t in (Fr(1,3),Fr(1,2),Fr(3,4)):
                j,z,miss=test(f,t)
                cnt+=j
                strict+=int(miss>0)
    print('positive path prefixes with multiplicity',cnt,'strict degree inequalities',strict)
    eq(test([-1,1,1,1],Fr(1,2))[1],3*L/4)
    old=[1,1,-1,-1,1,-1,1,-1]
    need(revivals(old)==[])
    print('discarded table Walsh numerators',wht(old),'positive singleton revivals',len(revivals(old)))
    f=[(-1)**(((x>>2)&1)^(((x>>1)&1)*(1-(x&1)))) for x in cube(3)]
    need((0,0,1,0,2) in revivals(f))
    gap=test(f,Fr(1,2))[2]
    need(gap>0)
    print('corrected table',f,'reference degree mass loss at half survival',gap)
    print('PASS. Exact probabilities and density. Log identities numerical.')
