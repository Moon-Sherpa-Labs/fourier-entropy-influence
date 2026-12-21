"""Partial Walsh runs, weighted width, majority and reverse program bounds."""
from process import *

def check(f,prog=False):
    n=len(f).bit_length()-1
    N=1<<n
    W=weights(f)
    need(sum(W)==N*N)
    t=total(W)
    energy=t/(N*N)
    entropy=H(W)
    partial=[list(f)]
    for i in range(n):
        bit=1<<i
        prev=partial[-1]
        a=prev[:]
        for x in cube(n):
            if not x&bit:
                a[x]=prev[x]+prev[x^bit]
                a[x^bit]=prev[x]-prev[x^bit]
        partial.append(a)
    need(partial[-1]==wht(f))
    cost=first=width=nonempty=minimum=program=combined=0.
    masses=terms=charged=marks=0
    accum=defaultdict(float)
    own=defaultdict(int)
    maximum=0
    for i in range(n):
        site=1<<i
        n0=2*site
        level=partial[i+1]
        columns=range(0,N,n0)
        dist=len({tuple(f[x:x+n0]) for x in columns})
        if prog:need(dist<=prog)
        maximum=max(maximum,dist)
        e1=0
        sitecost=0.
        pivot=[]
        for x in columns:
            mi=sum(f[x+z]!=f[x+z+site] for z in range(site))
            need(sum(level[x+z+site]**2 for z in range(site))==4*mi*site)
            pivot.append(mi/site)
        for A in range(site):
            values={level[x+A] for x in columns}
            M=len(values)
            need(1<=M<=dist)
            amount=sum(W[x+A+site] for x in columns)
            need(sum(level[x+A+site]**2 for x in columns)*len(columns)==amount)
            own[A]+=amount
            marks+=amount
            e1+=amount
            terms+=1
            charged+=int(amount>0)
            V=amount/(N*N)
            width+=V*M
            if A:
                nonempty+=V*M
                program+=V*dist
            for x,delta in zip(columns,pivot):
                a,b=level[x+A]/n0,level[x+A+site]/n0
                need(abs(b)<=delta)
                if not b:continue
                y=b*b*log(1+(a/b)**2)/len(columns)
                cost+=y
                sitecost+=y
                if not A:first+=y
                else:minimum+=min(delta*abs(a),164*log(2)*M*b*b)/len(columns)
                accum[A]+=2.**(-41*M)*sqrt(abs(a))*abs(b)**1.5/len(columns)
        pi=e1/(N*N)
        eq(pi,sum(pivot)/len(columns))
        le(sitecost,eta(pi))
        if pi:combined+=pi*min(164*log(2)*dist,-log(pi))
    for A in range(N):
        z=1<<A.bit_length()
        m=sum(W[A::z])
        need(m-W[A]==own[A])
        if A:masses+=m
        le(accum[A],32*m/(N*N))
    need(masses==marks==t)
    le(first,energy)
    le(cost,entropy)
    le(entropy,cost+3*energy)
    le(entropy,164*log(2)*width+(3+4*log(33)+8*log(2)+4/e)*energy)
    le(entropy,(4+4*log(33)+4/e)*energy+minimum)
    le(minimum,164*log(2)*nonempty)
    le(nonempty,program)
    le(entropy,20*energy+combined)
    return terms,charged,maximum

def programs(n,w,rng):
    # Program input from the most significant bit to the least significant.
    init=0
    sign=[rng.choice([-1,1]) for _ in range(w)]
    rule=[[[rng.randrange(w) for j in range(w)] for b in range(2)] for i in range(n)]
    f=[]
    for x in cube(n):
        state=init
        for i in reversed(range(n)):
            state=rule[i][(x>>i)&1][state]
        f.append(sign[state])
    return f

def examples():
    rng=Random(61026)
    for n in range(4):
        for f in signs(n):yield 'sign',list(f),None
    for n in range(4,10):
        for j in range(6):
            yield 'sample',[rng.choice([-1,1]) for _ in cube(n)],None
        for w in (2,3,4,6):
            for j in range(5):
                yield 'program',programs(n,w,rng),w
        yield 'tribes',[1-2*any((x&b)==b for b in
            [sum(1<<k for k in range(i,min(i+3,n))) for i in range(0,n,3)]) for x in cube(n)],3
        yield 'point',[1-2*(x==0) for x in cube(n)],2

def majority():
    # No large truth tables. Use only exact layer masses and counts.
    pairs=sites=0
    for n in (9,11,17,25,65,129,257,513,1025):
        k=n//2
        mass=Fr(comb(2*k,k),4**k)
        need(Fr(1,4*k)<=mass**2<=Fr(1,k+1))
        S=0
        for i in range(k+1,3*n//4+1):
            first=sum(comb(i,j) for j in range(k+1,i+1))
            vals=[first]
            for r in range(1,n-i+1):vals.append(vals[-1]+comb(i,k+1-r))
            need(len(set(vals))==n-i+1)
            S+=len(vals)
            sites+=1
        need(S*mass**2>=n*n*mass**2/32)
        R=0
        for i in range((2*n+2)//3,3*n//4+1):
            m=i-2
            v=[comb(m,k-r-1)-comb(m,k-r) for r in range(n-i+1)]
            if n>=65:
                a=v[:1+n//32]
                need(all(y>x for x,y in zip(a,a[1:])),n,i,a)
            if n<=11:
                # Walsh character +1 corresponds to an unset bit.
                f=[1 if n-x.bit_count()>k else -1 for x in cube(n)]
                need(wht(f)[7]*Fr(1,1<<n)==-mass/(2*k-1))
                for r in range(n-i+1):
                    need(sum(f[x+(((1<<(n-i-r))-1)<<i)]*(-1)**((x&3).bit_count()) for x in cube(i))==2*v[r])
            R+=comb(i-1,2)*len(set(v))
            pairs+=1
        if n>=65:
            print('Majority n, nonempty width/I lower bound from pairs',n,round(float(R*mass/(n*(2*k-1)**2)),6))
    print('Majority empty and pair count sites',sites,pairs)

if __name__=='__main__':
    counts=Counter()
    terms=positive=0
    mx=defaultdict(int)
    for kind,f,w in examples():
        a,b,c=check(f,w)
        terms+=a
        positive+=b
        counts[kind]+=1
        mx[kind]=max(mx[kind],c)
    print('Cases',dict(counts),'max residual counts',dict(mx))
    print('History/site pairs',terms,'positive',positive)
    majority()
