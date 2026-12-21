"""Square changes from actual conditional assignments, nats."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'shattering'))
from geometry import *
from history_checks import transform

def square(a,b,c,d):
    W=a*a+b*b+c*c+d*d
    V=a*a+c*c
    P=[Fr((a+y*c)**2,2*V) for y in (1,-1)]
    Q=[Fr((a+y*c)**2+(b+y*d)**2,2*W) for y in (1,-1)]
    need(sum(P)==sum(Q)==1)
    raw=Fr(a*a*W,(a*a+b*b)*V)
    need((raw>1)==(abs(a*d)>abs(b*c)))
    diff=log(raw)-fsum(p*log(p/q) for p,q in zip(P,Q) if p)
    direct=fsum(p*log(Fr((a+y*c)**2+(b+y*d)**2,(a+y*c)**2))
                for p,y in zip(P,(1,-1)) if p)-log(Fr(a*a+b*b,a*a))
    eq(diff,direct)
    return diff,raw

def examples():
    for (a,b,c,d),N in [((1,1,1,-3),4),((2,2,2,-3),16),((3,1,1,-1),8)]:
        m=wht([a,b,c,d])
        need(all(abs(x)<=N and (16*x)%N==0 for x in m))
        f=[1 if s>>2<16+16*m[s&3]//N else -1 for s in cube(7)]
        need(wht(f)[:4]==[128*x//N for x in (a,b,c,d)])
        delta,F=square(a,b,c,d)
        need(F>1)
        if a==1:
            need(F==3)
            eq(delta,0)
        if a==2:
            need(F==Fr(21,16))
            eq(delta,log(Fr(17,32)))
        if a==3:
            need(2*9**5>10**5)
            eq(delta,L/5-log(Fr(10,9)))
    print('three realized arrays with positive raw log and actual changes zero, negative, positive')

def audit(f,complete=False):
    n=len(f).bit_length()-1
    N=len(f)-1
    counts=Counter()
    @lru_cache(None)
    def state(R,X,s):
        a=transform(f,R,X)
        need(a[s]!=0)
        sites=[1<<i for i in range(n) if R>>i&1 and not s>>i&1]
        prices={i:log(Fr(a[s]**2+a[s|i]**2,a[s]**2)) for i in sites}
        current=fsum(prices.values())
        k=len(sites)
        if complete:
            eq(current,k*L*(R.bit_count()%2==0))
        if not k:
            le(-log(Fr(a[s]**2,4**R.bit_count())),2*L*max(s.bit_count()-1,0))
            return 0.,0.,True
        best=None
        good_state=False
        for j in sites:
            counts['deletions']+=1
            shift=0.
            power=Fr(1)
            for i in sites:
                if i!=j:
                    change,_=square(a[s],a[s|i],a[s|j],a[s|i|j])
                    shift+=change
                    # Clear the common logarithm denominator for this j.
                    for v in (-1,1):
                        t=(a[s]+v*a[s|j])**2
                        if t:
                            h=(a[s|i]+v*a[s|i|j])**2
                            power*=Fr((t+h)*a[s]**2,t*(a[s]**2+a[s|i]**2))**t
                    counts['ordered_squares']+=1
            if complete:
                eq(shift,(k-1)*L*(1 if R.bit_count()%2 else -1))
            expected=cost=0.
            eq(log(power.numerator)-log(power.denominator),
               shift*2*(a[s]**2+a[s|j]**2))
            ok=power<=1
            ksum=0
            for y in (-1,1):
                p=Fr((a[s]+y*a[s|j])**2,2*(a[s]**2+a[s|j]**2))
                ksum+=p
                if not p:
                    counts['cancellations']+=1
                    continue
                childX=X|(j if y<0 else 0)
                child=transform(f,R^j,childX)
                need(2*child[s]==a[s]+y*a[s|j])
                A2,C,ok2=state(R^j,childX,s)
                ok=ok and ok2
                expected+=p*A2
                cost+=p*C
            need(ksum==1)
            eq(expected,current-prices[j]+shift)
            if ok:
                good_state=True
            if best is None or prices[j]+cost<best:
                best=prices[j]+cost
        if good_state:
            le(best,current)
        return current,best,good_state
    expected=outlay=0.
    good=True
    for s,w in enumerate(weights(f)):
        if not w:
            continue
        A,C,ok=state(N,0,s)
        expected+=w*A/len(f)**2
        outlay+=w*C/len(f)**2
        good=good and ok
        le(-log(w/len(f)**2),2*L*max(0,s.bit_count()-1)+3*C)
    inf=influence(f)/len(f)
    le(expected,inf)
    if good:
        counts['favorable_signs']+=1
        le(outlay,inf)
    if complete:
        eq(inf,n/2)
    return counts

if __name__=='__main__':
    examples()
    counts=Counter()
    for n in range(4):
        for f in signs(n):
            counts.update(audit(f))
    print('all signs through n=3',sorted(counts.items()))
    large=Counter()
    for n in range(2,6):
        f=[(-1)**comb(x.bit_count(),2) for x in cube(n)]
        large.update(audit(f,True))
    print('complete graph signs n=2..5',sorted(large.items()))
    for n in range(2,100):
        for d in range(n+1):
            k=n-d
            terms=[(k-i-1)*(1 if (n-i)%2 else -1) for i in range(k)]
            need(sum(map(abs,terms))==comb(k,2))
            need(abs(sum(terms))<=k)
            need(sum(x for x in terms if x>0)*2>=comb(k,2)-k)
    trials=0
    for n in range(3,23):
        lam=0 if n%2==0 else (-1)**(n*(n+1)//2)
        pk=[Fr(comb(n,k)*(1+lam*(-1)**k),1<<n) for k in range(n+1)]
        need(sum(pk)==1)
        expected=sum(v*sum((n-j)%2==0 for j in range(k)) for k,v in enumerate(pk))
        need(4*expected==n+(-1)**n*(1-lam))
        for q in (Fr(0),Fr(1,5),Fr(1,2),Fr(4,5),Fr(1)):
            exact=sum(p*sum(m*comb(k,m)*q**m*(1-q)**(k-m)
                         for m in range(k+1) if (n-k+m)%2==0) for k,p in enumerate(pk))
            need(4*exact==n*q*(1+(-1)**n*(q**(n-1)-lam*(1-q)**(n-1))))
            trials+=1
    print('clock rate comparisons after dividing by ln 2',trials)
    print('PASS. Exact probabilities, favorable decisions and graph counts. Log tests numerical.')
