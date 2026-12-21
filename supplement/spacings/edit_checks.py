"""Test the correlation bound over every ordered pair through three inputs."""
from common27 import *

def test(n):
    N=1<<n
    seq=[]
    covers={s:tuple(b for b in cube(n) if s&b==s) for s in cube(n)}
    cnt=Counter()
    for f in signs(n):
        v=wht(f)
        p=[x*x for x in v]
        u=[sum(p[b] for b in covers[s]) for s in cube(n)]
        for s in range(1,N):
            need(2*N*abs(v[s])<=(1<<s.bit_count())*u[s])
        seq.append((f,v,p,u))
    for f,v,p,_ in seq:
        # A nonempty label family with a common amplitude threshold.
        fam=[]
        for amp in sorted(set(abs(x) for x in v[1:])-{0,N}):
            T=[s for s in range(1,N) if 0<abs(v[s])<=amp]
            D=max(s.bit_count() for s in T)
            eps=1-sum(p[s] for s in T)/(N*N)
            M=[sum(1<<s.bit_count() for s in T if b&s==s) for b in cube(n)]
            for a in range(n+1):
                need(all(m<=(e*max(1,2*a/D))**D for b,m in enumerate(M)
                         if b.bit_count()<=a))
            fam.append((amp,T,D,eps,M))
        for g,z,q,u in seq:
            corr=abs(sum(x*y for x,y in zip(f,g)))
            need(corr*N==abs(sum(x*y for x,y in zip(v,z))))
            cnt['pairs']+=1
            for amp,T,D,eps,M in fam:
                bound=sum(q[b]*M[b] for b in cube(n))
                need(bound==sum(u[s]*(1<<s.bit_count()) for s in T))
                need(2*N*abs(sum(v[s]*z[s] for s in T))<=amp*bound)
                rhs=2*N/amp*(corr/N-sqrt(eps))
                le(rhs,bound/(N*N))
                cnt['families']+=1
                cnt['positive raw lower']+=int(rhs>1e-12)
                for a in range(n+1):
                    high=sum(q[b]*M[b] for b in cube(n) if b.bit_count()>a)/(N*N)
                    le(rhs-(e*max(1,2*a/D))**D,high)
                    cnt['truncated']+=1
    print('bits',n,dict(cnt))

if __name__=='__main__':
    for n in range(1,4):test(n)
    # Relaxing the sign condition on g would invalidate the derivative bound.
    # g(x)=chi_1(x)/4, one coefficient 1/4 and energy 1/16.
    need(Fr(1,4)>Fr(1,16))
    print('Real derivative negative control',Fr(1,4),Fr(1,16))
    # Unit real table g=sqrt(15)/4+chi_1/4 against three-bit majority.
    v=wht([1 if x.bit_count()<=1 else -1 for x in cube(3)])
    need(v[0]==0 and v[1]==4 and set(weights([1 if x.bit_count()<=1 else -1 for x in cube(3)]))=={0,16})
    rho=Fr(v[1],32)
    need(2*Fr(1,16)<2*2*rho)
    print('Unit real counterexample, upper and required lower',2*Fr(1,16),2*2*rho)
