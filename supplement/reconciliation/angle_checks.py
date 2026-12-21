"""Exact common-angle tests and a counterexample with unequal angles."""
from trace_checks import need,chars,transform,Q,entropy_power
from math import prod

def partitions(N):
    def visit(p,used):
        if len(p)==N:
            yield p
            return
        for j in range(used+1):
            yield from visit(p+(j,),max(used,j+1))
    yield from visit((0,),1)

def kernel(rows,values,power):
    N=len(rows)
    return transform(rows,[sum(values(x,x^z)**power for x in range(N)) for z in range(N)])

def numbers(lab,rows=None,negative=False):
    N=len(lab)
    n=N.bit_length()-1
    rows=rows or chars(n)
    m=max(lab)+1
    a=[transform(rows,tuple(int(j==x) for x in lab)) for j in range(m)]
    Q0=tuple(sum(c*c for c in r) for r in zip(*a))
    flips=sum(lab[x]!=lab[x^(1<<j)] for x in range(N) for j in range(n))
    need(sum(Q0)==N*N and max(Q0)==Q0[0])
    need(2*sum(s.bit_count()*w for s,w in enumerate(Q0))==N*flips)
    pq=entropy_power(tuple(sorted(Q0)))
    for a,b in ((1,2),(0,1),(-1,max(1,m-1)),(-1,2),(-1,1)):
        if a*(m-1)<-b:continue
        if negative and (a,b)!=(-1,2):continue
        value=lambda x,y:b if lab[x]==lab[y] else a
        x1=kernel(rows,value,1)
        x3=kernel(rows,value,3)
        for t,w in [(1,x1),(3,x3)]:
            expected=[(b**t-a**t)*v+(s==0)*a**t*N*N for s,v in enumerate(Q0)]
            need(w==expected and min(w)>=0 and sum(w)==b**t*N*N)
            need(2*sum(s.bit_count()*v for s,v in enumerate(w))==N*flips*(b**t-a**t))
        pw=entropy_power(tuple(sorted(x1)))
        if a<=0:need(pw<=pq**(b-a))
        if a>=0:need(entropy_power(tuple(sorted(x3)))>=pw**(b*b))
        yield a,b

def unequal():
    rows=chars(4)
    def v(x,y):
        if x==y or {x,y} in ({0,1},{4,6}):return 8
        if {x,y}=={8,11}:return 1
        return 0
    need(sum(v(x,x^(1<<j))==0 for x in range(16) for j in range(4))==60)
    laws=[]
    for l in (1,3):
        w=kernel(rows,v,l)
        expect=[16*8**l+2*(r[1]+r[2])*8**l+2*r[3] for r in rows]
        need(w==expect and sum(w)==256*8**l and min(w)>0)
        need(Q(sum(i.bit_count()*t for i,t in enumerate(w)),sum(w))==Q(15,8))
        # Divide all weights by two, keeping the same probability law.
        laws.append([y//2 for y in w])
    x,y=laws
    need(sum(y)==64*sum(x))
    # Equal denominators after scaling the first weights by 64.
    # Cancel the common factors and compare the integer products.
    need(prod((64*t)**(64*t) for t in x)<prod(t**t for t in y))
    print('Unequal angles, n=4. J=15/8. H(q1)>H(q3) by integer powers.')
    print('q1 units 1/1024',sorted(x))
    print('q3 units 1/65536',sorted(y))

def four():
    def h(t):
        x,y,u,v=(1-2*(t>>j&1) for j in range(4))
        return x if x==y else (u if x==1 else v)
    a=transform(chars(4),[h(t) for t in range(16)])
    need(a[0]==0 and sorted(map(abs,a))==[0]*6+[4]*8+[8]*2)
    p=[v*v for v in a]
    need(entropy_power(tuple(sorted(p)))==2**(256*3))
    q1=[(3*w+256*(s==0))//16 for s,w in enumerate(p)]
    q3=[(9*w+7*256*(s==0))//16 for s,w in enumerate(p)]
    need(sum(q1)==64 and sum(q3)==256)
    need(entropy_power(tuple(sorted(q1)))**4>entropy_power(tuple(sorted(q3))))
    print('Gap audit four-bit sign H=3. Negative inner product -1/2. H(q1)>H(q3).')

if __name__=='__main__':
    for n,target in enumerate((1,2,15,4140)):
        rows=chars(n)
        count=total=0
        for lab in partitions(1<<n):
            count+=1
            total+=len(set(numbers(lab,rows)))
        need(count==target)
        print('n',n,'partitions',count,'distinct inner products per partition summed',total)
    for b in range(1,5):
        lab=[int(i%4==0) for i in range(4<<b)]
        lab[-1]=2
        need(set(numbers(lab,negative=True))=={(-1,2)})
    print('Four padded examples with three values at angle 2pi/3.')
    four()
    unequal()
    print('PASS. Exact finite tests only. No large-dimension limit inferred.')
