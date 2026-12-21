"""Direct comparison of H/I with the valid cap and the deliberately corrupted cap."""
from trace_checks import chars,transform,entropy_power,need,Counter
from shadow_checks import save_or_check
from functools import lru_cache
from itertools import combinations
from math import gcd

@lru_cache(None)
def exceeds(N,n,k,b,e,values):
    mass=4*k*(N-k)
    H=entropy_power(values)
    U0=entropy_power((mass,N*N-mass))
    answers=[]
    for count in (2*b,2*b+e):
        t=count*N
        U=U0*entropy_power((t,n*mass-t))
        z=gcd(count,2*b)
        answers.append(H**(count//z)>U**(2*b//z))
    need(not answers[0])
    return answers[1]

if __name__=='__main__':
    cases=['n,mask,k,e,boundary,correct_NI,incorrect_NI']
    need(15**15>2**56)
    for n in range(5):
        N=1<<n
        rows=chars(n)
        edges=[(x,y) for x,y in combinations(range(N),2) if (x^y).bit_count()==1]
        violations=[]
        for mask in range(1,(1<<N)-1):
            a=mask if mask.bit_count()<=N//2 else mask^((1<<N)-1)
            k=a.bit_count()
            e=sum((a>>x)&(a>>y)&1 for x,y in edges)
            b=sum(((a>>x)^(a>>y))&1 for x,y in edges)
            f=[1-2*(mask>>x&1) for x in range(N)]
            w=tuple(v*v for v in transform(rows,f))
            need(sum(w)==N*N and sum(t.bit_count()*v for t,v in enumerate(w))==N*2*b)
            if exceeds(N,n,k,b,e,tuple(sorted(w))):
                violations.append(mask)
                cases.append(','.join(map(str,(n,hex(mask),k,e,b,2*b,2*b+e))))
                if n==4 and mask==854:need(w==(16,)*16 and (k,e,b)==(6,4,16))
        print('n',n,'nonconstant signs',(1<<N)-2,'invalid cap violations',len(violations))
        if n<=3:need(not violations)
        else:
            need(violations[0]==854)
            need(sum(1<<x for x in range(N) if (x&3==3)^(x>>2==3)) in violations)
    save_or_check('violations.csv','\n'.join(cases)+'\n')
    print('PASS. Exact integer comparisons. Valid cap respected. Every false-cap violation retained.')
