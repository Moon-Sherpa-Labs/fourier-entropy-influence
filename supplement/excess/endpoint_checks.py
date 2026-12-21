"""Finite identities in ENDPOINT. Omit all large-size inferences."""
from common import *
from template_checks import sign,opposite

def ring(seed,layouts):
    n=1+max(map(max,layouts))
    N=1<<n
    M=len(layouts)
    k=sum(map(abs,seed))
    r=len(layouts[0])
    active=k*(N//len(seed))
    t=[opposite(seed,x) for x in range(len(seed))]
    slices=[[sum(((x>>i)&1)<<b for b,i in enumerate(a)) for x in range(N)] for a in layouts]
    Z=[[seed[x] for x in S] for S in slices]
    T=[[t[x] for x in S] for S in slices]
    B=list(map(sum,zip(*Z)))
    G=list(map(sign,B))
    Y=[sum(Z[j][x]*T[j][x] for j in range(M)) for x in range(N)]
    correction=0
    approx=0
    for j in range(M):
        near={i for i in range(M) if set(layouts[i])&set(layouts[j])}
        far=[sum(Z[i][x] for i in range(M) if i not in near) for x in range(N)]
        need(sum(abs(q) for q in Z[j])==active)
        need(all(T[j][x]==opposite(Z[j],x) for x in range(N)))
        need(sum(B[x]!=far[x] for x in range(N))<=active*len(near))
        for i in near-{j}:
            count=sum(bool(Z[i][x] and Z[j][x]) for x in range(N))
            need(count*N<=(1<<len(set(layouts[i])&set(layouts[j])))*active**2)
        bad=sum(bool(Z[j][x]) and B[x]!=Z[j][x]+far[x] for x in range(N))
        correction+=2*r*bad
        sigma=sum(sign(1+a) for a in far)
        loc=sum(T[j][x]*Z[j][x]*sign(Z[j][x]+far[x]) for x in range(N))
        need(N*loc==sigma*sum(T[j]))
        approx+=loc
    gy=sum(a*b for a,b in zip(G,Y))
    need(abs(gy-approx)<=correction)
    if n==M*r:
        need(correction==0)
        need(gy*k==sum(map(abs,B))*sum(t))
    for x in range(N):
        total=0
        for i in range(n):
            y=x^(1<<i)
            total+=sum(sign(z[x]-z[y]) for z in Z)-(B[x]-B[y])
        need(total==-Y[x])
    return int(gy!=approx)

def trials(M):
    # One trial is +1 or -1 each with probability 1/(2M), otherwise zero.
    p=Counter({0:1})
    for i in range(M):
        h=Counter()
        for x,count in p.items():
            h[x+1]+=count
            h[x-1]+=count
            h[x]+=(2*M-2)*count
        if i==M-1:
            need(sum(h.values())==(2*M)**M)
            value=sum(abs(x)*w for x,w in h.items())
            need(value==2*M*sum(sign(1+x)*w for x,w in p.items()))
            return value/(2*M)**M
        p=h

if __name__=='__main__':
    count=discrepant=0
    for vals in product([-1,0,1],repeat=4):
        if not any(vals):continue
        z=vals+tuple(-x for x in reversed(vals))
        need(ring(z,[(0,1,2),(3,4,5),(6,7,8)])==0)
        discrepant+=ring(z,[(0,1,2),(2,3,4),(4,5,6)])
        count+=1
    print('Odd ternary seeds',count,'three disjoint and three overlapping terms per test.')
    print('Overlapping examples where deleting neighbors changes the marked expectation:',discrepant)
    need(discrepant>0)
    for m in [1,2,4,8,16,32,64,128]:
        print(m,'mean absolute value %.9f'%trials(m))
    print('PASS. Integer identities and collision inequalities. Means printed as decimals. No limit tested.')
