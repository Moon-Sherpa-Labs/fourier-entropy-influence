"""Follow every deletion path at n<=3, keeping order and input values."""
from geometry import *
from itertools import permutations
from math import factorial

def KL(a,b):
    return fsum(x*log(x/y) for x,y in zip(a,b) if x)

def transform(f,R,X):
    sites=sorted(subsets(R))
    return dict(zip(sites,wht([f[X|s] for s in sites])))

def dependence(r,R):
    m=sum(r.values())
    if not m:
        return 0.
    val=H(r.values())
    for j in range(R.bit_length()):
        if R>>j&1:
            val-=fsum(r[s]/m*log((r[s]+r[s^(1<<j)])/r[s]) for s in r if r[s])
    le(0,val)
    return val

def run(f,chosen):
    n=len(f).bit_length()-1
    N=(1<<n)-1
    p={s:Fr(w,(N+1)**2) for s,w in enumerate(weights(f)) if w}
    B={s for s in p if chosen(s)}
    if not B:
        B={min(p)}
    q=sum(p[s] for s in B)
    G=Counter()
    dep=0.
    zeros=paths=rows=0
    for perm in permutations(range(n)):
        joint={(0,s):v for s,v in p.items()}
        R=N
        charge=Counter()
        channel=0.
        klstep=0.
        for j in perm:
            i=1<<j
            l=R.bit_count()
            scale=1<<l
            nxt=Counter()
            for X in subsets(N^R):
                a=transform(f,R,X)
                law=Counter({s:Fr(z*z,scale**2) for s,z in a.items()})
                r=Counter()
                sample=Counter()
                for s in p:
                    v=joint.get((X,s),0)
                    sample[s&R]+=v
                    if s in B:
                        r[s&R]+=v
                need(all(law[t]==sample[t]*(1<<(n-l)) for t in law))
                # Charge the smaller endpoint mass on the graph of the
                # whole law by orienting that edge to that endpoint.
                prices=Counter()
                for t,w in law.items():
                    if w and t.bit_count()>=3:
                        for h in range(n):
                            V=t^(1<<h)
                            if t>>h&1 and law[V]:
                                prices[t if w<=law[V] else V]+=2
                if l>=2:
                    dep+=n*sum(r.values())*dependence(r,R)/(l*(l-1)*factorial(n))
                for t in subsets(R^i):
                    m=t|i
                    w=law[t]+law[m]
                    d=r[t]+r[m]
                    if d:
                        klstep+=d/q*KL((r[t]/d,r[m]/d),(law[t]/w,law[m]/w))
                child={y:transform(f,R^i,X|(i if y<0 else 0)) for y in (-1,1)}
                for s in p:
                    v=joint.get((X,s),0)
                    if not v:
                        continue
                    U=s&R
                    t=U&~i
                    w=law[t]+law[t|i]
                    need(law[U]>0)
                    if l>=2:
                        G[s]+=n*prices[U]*v/(l*(l-1)*factorial(n)*p[s])
                    prob=0
                    for y in (-1,1):
                        z=a[t]+y*a[t|i]
                        need(z==2*child[y][t])
                        k=Fr(z*z,2*scale**2*w)
                        prob+=k
                        if k:
                            nxt[X|(i if y<0 else 0),s]+=v*k
                            charge[s]+=v*k*(log(w/law[U])+log(2*k))
                            channel+=v*k*log(2*k)
                        else:
                            zeros+=1
                    need(prob==1)
                rows+=1
            joint=nxt
            need(sum(joint.values())==1)
            R^=i
        end=Counter()
        selected=Counter()
        for (x,s),a in joint.items():
            end[x]+=a
            if s in B:
                selected[x]+=a/q
            paths+=1
        need(len(end)==len(f) and set(end.values())=={Fr(1,len(f))})
        for s,b in p.items():
            eq(charge[s],-b*log(b))
        eq(channel,fsum(a*log(a*len(f)/p[s]) for (x,s),a in joint.items()))
        le(channel,2*influence(f)/len(f))
        eq(klstep+KL([selected[x] for x in end],list(end.values())),log(1/q))
    lhs=fsum(p[s]*(-log(p[s])-G[s]) for s in B)+dep
    le(lhs,21*influence(f)/len(f))
    return factorial(n),paths,zeros,rows

if __name__=="__main__":
    runs=Counter()
    for n in range(4):
        for j,f in enumerate(signs(n)):
            v=run(f,lambda s:(s+j)%3!=0)
            runs.update(dict(zip(('orders','terminal_paths','zero_branches','histories'),v)))
    print('all signs n=0..3, one selected event per sign',dict(runs))
    rng=Random(1701)
    for j in range(6):
        f=[rng.choice((-1,1)) for _ in range(16)]
        run(f,lambda s: s.bit_count()==j%5)
    print('four-bit signs with all orders',6)
    print('PASS. Joint probabilities, transforms and prices exact. Entropies and KL numerical.')
