"""Check the boundary expansion, including overlaps and different approach rates."""
from common31 import *

def boundary(values,d,j,scales):
    n=d+j
    small=[]
    J=biases(j)
    f=[1-2*values[z%2**d][z//2**d] for z in cube(n)]
    minimal=[a for a,r in enumerate(values) if any(r) and
             not any(any(values[b]) for b in range(a) if b&a==b)]
    need(minimal and 0 not in minimal)
    for step in (100,10**6,10**11):
        ds=[Q(1,step**z) for z in scales]
        x=tuple(1-2*p for p in ds)+J
        G,I=raw31(f,x)
        ga,ia=0.,0
        for a in minimal:
            r=a.bit_count()
            tiny=prod(w for i,w in enumerate(ds) if a>>i&1)
            g=values[a]
            m=sum(p_at(z,J)*g[z] for z in cube(j))
            A,B=raw31(g,J)
            ga+=4*float(tiny)*(A+float(m)*(1+(r-1)*log(4)))
            ia+=4*tiny*(B+r*m)
            F=[1-2*l for l in g]
            other,Y=raw31(F,J)
            need(Y==4*B)
            eq(4*A,other-phi31(1-2*m)+4*phi31(m)+float(4*m*(1-m))*log(4))
            le(A,other/4+float(m)*(log(4)+1/e))
        small.append((abs(G-ga)/float(ia),float(abs(I-ia)/ia)))
    need(max(small[-1])<2e-7,small,values,scales)
    return small,len(minimal)

if __name__=='__main__':
    counts=Counter()
    errors=[0.,0.,0.]
    gen=Random(61)
    for d,j,scales in [(1,0,[1]),(2,0,[1,3]),(2,1,[2,2]),(3,2,[2,1,1]),(4,1,[1,2,1,3])]:
        if (1<<j)*((1<<d)-1)<=6:
            rows=list(product((0,1), repeat=1<<j))
            cases=[[(0,)*(1<<j)]+list(v) for v in product(rows,repeat=(1<<d)-1) if any(map(any,v))]
        else:
            cases=[]
            for _ in range(22):
                item=[tuple(gen.getrandbits(1) for z in cube(j)) if a and gen.random()<.46 else (0,)*(1<<j) for a in cube(d)]
                if any(map(any,item)):cases.append(item)
        for item in cases:
            res,t=boundary(item,d,j,scales)
            counts[t]+=1
            for i,row in enumerate(res):errors[i]=max(errors[i],*row)
    print('Boundary paths by number of inclusion-minimal active sets',sorted(counts.items()))
    print('Largest |G-leading| and |I-leading| relative to leading I combined at 1/100, 1e-6 and 1e-11')
    print(*('%.5g'%a for a in errors))
    count=0
    for f,x in examples31():
        n=len(x)
        for y in (x,(Q(0),)*n,tuple(Q(1 if j%2 else -1) if j!=1 else t for j,t in enumerate(x))):
            b,u,p,piv=direct31(f,y)
            need((b,u,p)==tab(f,y) and sum(p)==1)
            G,I=raw31(f,y)
            need(I==sum((1-w*w)*z for w,z in zip(y,piv)))
            eq(G,ent31(p)+fsum(float((1-w*w)*z)*lq(1-w*w) for w,z in zip(y,piv) if abs(w)!=1))
            if not any(y):
                need(I*len(f)==influence(f))
                eq(G,H([a*a for a in wht(f)]))
            count+=1
    print('Independent rational bias and adjacency comparisons including endpoints',count)
    print('PASS. Exact masses, energies and mixed derivatives. Numerical logarithms and finite paths only.')
