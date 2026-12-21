"""Independent small examples for the determinant lower bound with a rare control."""
from common31 import *

def block_A(f,x,keep=lambda s: True):
    b,u,p=tab(f,x)
    n=len(x)
    return sum(u[s]**2*u[1]*u[2]*(b[s]*b[s+3]-b[s+1]*b[s+2])**2/(p[s]+p[s+1])
               for s in range(0,len(b),4) if keep(s) and p[s]+p[s+1])

def trials(x):
    n=len(x)
    M=1<<(1<<n)
    r=Q(0)
    total=0
    d2=Counter()
    d4=Counter()
    for f in signs(n):
        b,u,p=tab(f,x)
        F=[tab(f[i::4],x[2:])[0] for i in range(4)]
        a=block_A(f,x)
        r+=a/M
        for t in cube(n-2):
            s=4*t
            D=(F[0][t]*F[3][t]-F[1][t]*F[2][t])/4
            need(b[s]*b[s+3]-b[s+1]*b[s+2]==D)
            d2[t]+=D*D/M
            d4[t]+=D**4/M
            total+=1
    for t in cube(n-2):
        var=prod(Q(1,2) if t>>j&1 else (1+y*y)/2 for j,y in enumerate(x[2:]))
        need(d2[t]==var**2/8 and d4[t]<=3*var**4/32)
    need(r>=u[1]*u[2]/48)
    return total

if __name__=='__main__':
    c=0
    for n in (2,3):
        for x in (biases(n),(Q(0),)*n,(Q(-2,3),Q(1,2),Q(1))[:n]):c+=trials(x)
    print('Exact determinant and moment comparisons on all signs, selected biases',c)
    c=bad=0
    for g in signs(2):
        for k in (1,2,3,4):
            f=g+(1,)*(4*((1<<k)-1))
            for C in (biases(k),(Q(0),)*k,(Q(-1,2),)*k):
                X=biases(2)
                m=prod((1+v)/2 for v in C)
                bad+=int(block_A(f,X+C)<m*(1-m)*block_A(g,X))
                c+=1
    need(bad==80)
    print('Original false comparison, failures vs total',bad,c)
    total=0
    npos=0
    for g in signs(3):
        for k in (1,2):
            f=g+(1,)*(8*((1<<k)-1))
            for C in (biases(k),(Q(0),)*k,(Q(-1,2),)*k):
                X=biases(3)
                m=prod((1+v)/2 for v in C)
                val=block_A(f,X+C,lambda s: s>=8 and s&4)
                need(val==m*(1-m)*block_A(g,X,lambda s: s&4))
                npos+=int(val>0)
                total+=1
    print('Mixed nonempty comparison by exact transforms, positive vs total',npos,total)
    for n in (4,5,6):
        X=biases(n)
        vals=[prod((1-z*z)/2 if t>>j&1 else (1+z*z)/2 for j,z in enumerate(X[2:])) for t in cube(n-2)]
        need(sum(vals[1:])==1-vals[0])
    def prim(x,t):
        return x**(t+1)/(t+1)-3*x**(t+2)/(2*t+4)
    c0=sum(Q(comb(4,i)*comb(2,j),24)*Q(-1,2)**(i+j)*
           (prim(Q(1,2),i+j)-prim(Q(1,6),i+j)) for i in range(1,5) for j in range(1,3))
    need(c0==Q(14813807,15049359360) and c0>Q(1,1152))
    print('Corrected integrated lower coefficient on [1/6,1/2]',c0)
    count=0
    for q in (Q(1,10**6),Q(1,3),Q(1,2),Q(2,3)):
        for k in range(1,7):
            v=0
            for t in product((-1,0,1),repeat=k):
                mass=prod(q if z==0 else (1-q)/2 for z in t)
                m=prod(Q(1+z,2) for z in t)
                v+=mass*m*(1-m)
            need(v==Q(1,2**k)*(1-(1-q/2)**k))
            count+=1
    print('Control multiplier by exact matched-moment laws',count)
    for n in (4,16,128,2048,10**6):
        k=ceil(2*log2(n))
        delta=2**-k
        top=delta*(n+2*k)
        lo=delta*n*(n-1)/1152
        need(lo<=(n+k-1)*top)
        print('n',n,'I upper %.6g'%top,'A/I lower %.6g'%(lo/top))
    print('PASS. Full two and three bit signs only. No selection of a large random table.')
