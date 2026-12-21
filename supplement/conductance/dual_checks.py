"""Verify exact unscaled Gram/edge identities, and numerical matrix certificates."""
from core import *

def laptest(v,rng):
    m=len(v)
    n=m.bit_length()-1
    scale=dot(v[0],v[0])
    need(all(dot(x,x)==scale for x in v))
    K=gram(v)
    raw=vec_weight(v)
    need(sum(raw)==m*m*scale)
    d={(x,y):vec_dist(v[x],v[y]) for x,y,i in edges(n)}
    need(2*total(raw)==m*sum(d.values()))
    c={e:rng.randrange(1,57) for e in d}
    A=lap(n,c)
    cost=sum(c[e]*l for e,l in d.items())
    need(cost==sum(dot(row,k) for row,k in zip(A,K)))
    R=sum((Fr(1,w) for w in c.values()),Fr(0))/m
    V=sum(sqrt(l/scale) for l in d.values())/m
    le(V*V,R*cost/(m*scale))
    ent=H(raw)
    if not ent or not V:return
    q={e:ent/(2*V*sqrt(l/scale)) for e,l in d.items() if l}
    RR=sum(1/w for w in q.values())/m
    E=sum(w*d[e] for e,w in q.items())/(m*scale)
    eq(E,ent/2)
    eq((ent/V)**2,4*(ent-E)/RR)

def two():
    # Formal vectors in basis v0, v3, e, scaled by four. Bilinear form scaled by four.
    U=[[4,-1,0],[-1,4,0],[0,0,4]]
    v=[[4,0,0],[4,1,1],[4,1,-1],[0,4,0]]
    K=matmul(matmul(v,U),list(zip(*v)))
    need(all(K[i][i]==64 for i in range(4)))
    u=[-4,2,2,-1]
    need(all(dot(row,u)==0 for row in K))
    P=[wht(row) for row in zip(*(wht(row) for row in K))]
    need([P[i][i] for i in range(4)]==[16*z for z in [36,11,11,6]])
    p=[Fr(P[i][i],1024) for i in range(4)]
    t=log(6)/4
    l=log(216/121)/4
    a,b=t+2*l,t+l/2
    c={(x,y):a if x==0 else b for x,y,i in edges(2)}
    A=lap(2,c)
    ent=H(p)
    E=sum(dot(x,y) for x,y in zip(A,K))/256
    D=sum(log(1/x) for x in p)/4+25*l/16-a-b
    eq(ent-E,D)
    m=[z*l/16 for z in [15,-9,-9,3]]
    B=wht([log(1/x)-D for x in p])
    eq(sum(m),0)
    eq(log(sum(exp(D-log(1/x)) for x in p)),D)
    for x,y in product(cube(2),repeat=2):
        eq(A[x][y]+(m[x] if x==y else 0)-B[x^y]/4,l*u[x]*u[y]/4)
    print('Two bits. Exact Gram and kernel, numerical equality and rank-one slack')
    print('p=36,11,11,6 /64. a=%.10f b=%.10f H=%.10f E=%.10f D=%.10f'%(a,b,ent,E,D))

def uniform():
    # All edges of a direction have a fixed weight. Stationary field via independent q.
    for n in range(1,6):
        m=1<<n
        t=[.13+.31*i for i in range(n)]
        q=[1/(1+exp(2*b)) for b in t]
        p=[prod(u if s&(1<<i) else 1-u for i,u in enumerate(q)) for s in cube(n)]
        eq(sum(p),1)
        c={(x,y):t[i] for x,y,i in edges(n)}
        A=lap(n,c)
        K=wht(p)
        E=sum(A[x][y]*K[x^y] for x,y in product(cube(n),repeat=2))/m
        D=sum(log1p(exp(-2*b)) for b in t)
        eq(H(p)-E,D)
        B=wht([log(1/u)-D for u in p])
        for x,y in product(cube(n),repeat=2):eq(A[x][y],B[x^y]/m)

def main():
    rng=Random(231)
    ns=nv=0
    for n in range(4):
        for f in signs(n):
            v=[(x,) for x in f]
            laptest(v,rng)
            need(2*sum(vec_dist(v[x],v[y]) for x,y,i in edges(n))==4*influence(f))
            ns+=1
    for n in range(1,6):
        for v in vec_cases(n,rng,30):
            laptest(v,rng)
            nv+=1
    print('Gram, flip, weighted energy and reciprocal scaling:',ns,'signs and',nv,'other unit fields')
    two()
    uniform()
    print('Stationary unequal direction weights, dimensions 1 to 5. Numerical Gibbs equality.')

if __name__=='__main__':main()
