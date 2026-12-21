"""Signed closed walks on the graph of changing edges. Standard library only.

A face is given by a list of 2^k signs. Bit 0 means the input sign +1.
A basis edge i has sign (-1)^(number of lower set bits).
"""
from collections import Counter
from math import factorial
from random import Random


def need(ok, message):
    if not ok:
        raise ArithmeticError(message)


def neighbors(f, k):
    return [[(x^(1<<i), i, -1 if (x% (1<<i)).bit_count()%2 else 1)
             for i in range(k) if f[x]!=f[x^(1<<i)]] for x in range(len(f))]


def walk(adj, k, start):
    # First mask marks directions seen once, second those seen twice.
    state={(start,0,0): 1}
    for step in range(2*k):
        new=Counter()
        for (x,once,twice),v in state.items():
            for y,i,sign in adj[x]:
                mask=1<<i
                if twice&mask:
                    continue
                end=(y,once^mask,twice|(once&mask))
                new[end]+=sign*v
        state={entry:v for entry,v in new.items() if v}
    return state.get((start,0,(1<<k)-1),0)


def brute_walk(adj,k,start):
    # Independent enumeration of words with one sign per crossing chord pair.
    def visit(x,word):
        if len(word)==2*k:
            need(x==start, "open word")
            crosses=0
            for i in range(k):
                a,b=word.index(i),len(word)-1-word[::-1].index(i)
                for j in range(i):
                    if word[a+1:b].count(j)==1:
                        crosses+=1
            return (-1)**crosses
        return sum(visit(y,word+[i]) for y,i,_ in adj[x] if word.count(i)<2)
    return visit(start,[])


def pulse(adj,k):
    # Vertex list of the nonzero diagonal of the 2k-th power with
    # coefficient z_1^2 ... z_k^2, without numerical differentiation.
    return [walk(adj,k,x) for x in range(len(adj))]


def check(f,k,brute=False):
    adj=neighbors(f,k)
    g=[a*(-1)**x.bit_count() for x,a in enumerate(f)]
    w=pulse(adj,k)
    if brute:
        need(all(v==brute_walk(adj,k,x) for x,v in enumerate(w)), 'crossing signs')
    need(sum(q*v for q,v in zip(g,w))==factorial(k)*sum(g),'trace')
    need(all(abs(x)<=(2*k)**k for x in w),'inclusion-exclusion bound')
    rem=set(range(len(f)))
    components=[]
    while rem:
        seed=rem.pop()
        comp=[seed]
        dirs=set()
        for x in comp:
            for y,i,_ in adj[x]:
                dirs.add(i)
                if y in rem:
                    comp.append(y)
                    rem.remove(y)
        need(all(g[x]==g[seed] for x in comp),'colors')
        if len(dirs)<k:
            need(all(w[x]==0 for x in comp),'missing dimension')
        components.append(comp)
    if sum(g):
        need(any(v!=0 for v in w),'spanning witness')
    return min(w),max(w),any(sum(w[x] for x in c)<0 for c in components),sum(g)


def main():
    rng=Random(387406)
    for k, samples in [(1,2),(2,8),(3,128),(4,1000),(5,100)]:
        report=Counter()
        lo=0
        hi=0
        for j in range(samples):
            if k<=3:
                f=[1 if not j>>x&1 else -1 for x in range(1<<k)]
            else:
                f=[rng.choice([-1,1]) for _ in range(1<<k)]
            l,h,neg,imb=check(f,k,k<=3 or (k==4 and j<10))
            lo=min(lo,l)
            hi=max(hi,h)
            if l<0 and not report['neg']:
                print('first negative diagonal',k,j,f,l)
            if neg and not report['component']:
                print('first negative component',k,j,f)
            report['neg']+=l<0
            report['component']+=neg
            report['full-degree']+=imb!=0
        print(k,samples,'tables, range',lo,hi,'k!',factorial(k),dict(report))
    for k in range(1,7):
        f=[(-1)**x.bit_count() for x in range(1<<k)]
        need(all(t==factorial(k) for t in pulse(neighbors(f,k),k)),'parity cube')
        f=[-1]+[1]*((1<<k)-1)
        w=pulse(neighbors(f,k),k)
        need(w[0]==factorial(k),'star center')
        need(all(w[1<<i]==factorial(k-1) for i in range(k)),'star leaves')
    print('PASS. Parity and single-point exceptions through six bits.')


if __name__=='__main__':
    main()
