"""Small exact checks of partial address transforms and policy accounting."""
from process import *

def parity(x):
    return 1-2*(x.bit_count()%2)

def mask(rng,m,k):
    return sum(1<<i for i in rng.sample(range(m),k))

def visit(rng):
    counts=Counter()
    for r,c in [(1,0),(2,0),(1,3),(2,3)]:
        data=2**r
        m=r+c+data
        sel=2
        for _ in range(6):
            model=[]
            for t in range(1<<sel):
                D=mask(rng,m,r)
                pos=[j for j in range(m) if not D&(1<<j)]
                rng.shuffle(pos)
                C=sum(1<<j for j in pos[data:])
                model.append((D,C,dict(zip(subsets(D),[(1<<j,rng.choice([-1,1])) for j in pos[:data]]))))
            def value(x):
                D,C,rule=model[x>>m]
                z,e=rule[x&D]
                return e*parity(x&(C|z))
            f=[value(x) for x in cube(m+sel)]
            flips=sum(f[x]!=f[x^(1<<i)] for x in cube(m+sel) for i in range(m))
            need(2*flips==len(f)*(2+2*c+r))
            for _ in range(64):
                P=mask(rng,m,rng.randint(0,m-1))
                j=1<<rng.choice([i for i in range(m) if not P&(1<<i)])
                Q=mask(rng,sel,rng.randint(0,sel))
                D0=model[rng.randrange(1<<sel)][0]
                A=P&D0&rng.randrange(1<<m)
                B=Q&rng.randrange(1<<sel)
                U=P|j|(Q<<m)
                y=rng.randrange(1<<(m+sel))&~U
                a=b=Fr(0)
                for x in subsets(U):
                    t=f[y|x]*parity(x&(A|(B<<m)))
                    a+=t
                    b+=t*parity(x&j)
                den=2**U.bit_count()
                a,b=a/den,b/den
                aa=bb=Fr(0)
                for q in subsets(Q):
                    D,C,rule=model[(y>>m)|q]
                    good=not (A&~D or D&j or C&(P|j))
                    counts['usable' if good else 'offset']+=1
                    seen_a=set()
                    seen_b=set()
                    for d,(z,e) in rule.items():
                        if (d^y)&D&~(P|j):continue
                        F=C|z
                        J=F&(P|j)
                        if J&P!=A&~D:continue
                        V=e*parity(q&B)*parity(y&F)
                        denom=2**(Q.bit_count()+((P|j)&D).bit_count())
                        if J==A&~D:
                            aa+=Fr(V*parity(d&A),denom)
                            seen_a.add(d)
                        if J==(A|j)&~D:
                            bb+=Fr(V*parity(d&(A|j)),denom)
                            seen_b.add(d)
                    if good:
                        need(not seen_a&seen_b)
                        need(seen_b=={d for d,(z,e) in rule.items() if not (d^y)&D&~P and z==j})
                        need(seen_a=={d for d,(z,e) in rule.items() if not (d^y)&D&~P and not z&(P|j)})
                        counts['both usable']+=int(bool(seen_a and seen_b))
                need((aa,bb)==(a,b))
                counts['cuts']+=1
    print('Exact conditional coefficients',dict(counts))

def virtual():
    counts=Counter()
    for m,r,t in [(4,1,2),(5,2,2),(6,3,1),(7,3,2)]:
        labels=[sum(1<<x for x in a) for a in combinations(range(m),r)]
        cuts=Counter()
        hist=Counter()
        for D in labels:
            for T in subsets(D):
                for v in cube(t):
                    S=T|(v<<m)
                    used=0
                    for step in range(m+t):
                        # A full decision policy. It cannot read the unobserved labels.
                        options=[i for i in range(m+t) if not (1<<i)&used]
                        obs=S&used
                        site=options[(obs+5*obs.bit_count()+used+step)%len(options)]
                        if site<m:
                            k=(used&D).bit_count()
                            s=(used&((1<<m)-1)).bit_count()
                            hist[s,k,int(bool(D&(1<<site)))]+=1
                            if 4*k>=r and not D&(1<<site):
                                cuts[used,obs,site]+=1
                        used|=1<<site
        denom=len(labels)*2**(r+t)
        for s in range(m):
            need(sum(freq for (j,k,b),freq in hist.items() if j==s)==denom)
            need(sum(k*freq for (j,k,b),freq in hist.items() if j==s)*m==denom*s*r)
            need(sum(b*freq for (j,k,b),freq in hist.items() if j==s)*m==denom*r)
            counts['positions']+=1
        for (used,obs,site),num in cuts.items():
            p=0
            for D in labels:
                k=(used&D).bit_count()
                if not (obs&((1<<m)-1)&~D or D&(1<<site)) and 4*k>=r:
                    p+=Fr(1,2**(k+(used>>m).bit_count()))
            need(p/len(labels)==Fr(num,denom))
            counts['positive events']+=1
        counts['marked inputs']+=denom
    print('Hypothetical adaptive experiment',dict(counts))

def bias():
    cases=0
    for n in range(1,7):
        for c in range(-6,7):
            for w in [list(range(1,n+1)),[2]*n,[1 if j%2 else -3 for j in range(n)]]:
                a=[c+dot(v,w) for v in product((-1,1),repeat=n)]
                m=sum(v*v for v in a)
                h=len(a)
                need(sum(v**4 for v in a)*h<=3*m*m)
                need(12*sum(2*h*v*v>=m for v in a)>=h)
                cases+=1
    print('Shifted sign sums',cases)

def geometry():
    sizes=terms=0
    for n in range(4,9):
        for d in (3,4):
            freq=Counter()
            for triple in combinations(range(n),3):
                T=sum(1<<i for i in triple)
                if d==3:freq[T]+=1
                else:
                    for j in range(n):
                        if not T&(1<<j):freq[T|(1<<j)]+=1
            need(len(freq)==comb(n,d) and len(set(freq.values()))==1)
            for i,j in combinations(freq,2):
                need(sum(parity(x&(i^j)) for x in cube(n))==0)
                terms+=1
            sizes+=1
    print('Character lists, orthogonal pairs',sizes,terms)

if __name__=='__main__':
    visit(Random(714))
    virtual()
    bias()
    geometry()
