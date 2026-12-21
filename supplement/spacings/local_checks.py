"""Compare prefix, block, and input-conditioned formulas by direct character sums."""
from common27 import *

def examine(f,w,perm,growing,cnt):
    n=len(perm)
    whole=(1<<n)-1
    norm=sum(w)
    pf=polar(w)
    # Identify positive-probability paths directly from the original labels.
    nodes=defaultdict(int)
    for s,weight in pf.items():
        prefix=A=0
        start=0
        while start<n:
            want=max(1,A.bit_count()) if growing else 1
            J=T=0
            for j in range(start,n):
                bit=1<<perm[j]
                J|=bit
                T|=bit&s
                if T.bit_count()==want:break
            nodes[prefix,A,J,T]+=weight
            start=j+1
            A|=T
            prefix|=J
    L=G=K=cost=tail=absz=first=old=old_abs=0.
    I=total(w)/norm
    for (prefix,A,J,T),q in nodes.items():
        cnt['block outcomes']+=1
        if not T:cnt['stops']+=1
        if T and T.bit_count()<A.bit_count() and growing:cnt['short']+=1
        m=sum(t for s,t in pf.items() if (s&prefix)==A)
        v=sum(t for s,t in pf.items() if (s&prefix)==A and (s&T)==T)
        need(q==sum(t for s,t in pf.items() if (s&prefix)==A and (s&J)==T))
        extra=whole^(J|prefix)
        scale=2**((prefix|J).bit_count()*2+extra.bit_count())
        prices=(0.,0.)
        Vtot=Utot=Qtot=0
        Y=log(m/q)
        for y in subsets(extra):
            # Signed sums on all frequencies for this block and history.
            g={x:sum(f[y|x|z]*par(A&z) for z in subsets(prefix)) for x in subsets(J)}
            c={b:sum(z*par(x&b) for x,z in g.items()) for b in subsets(J)}
            U=sum(t*t for t in c.values())
            V=sum(t*t for b,t in c.items() if b&T==T)
            Q=c[T]**2
            need(U==2**J.bit_count()*sum(t*t for t in g.values()))
            vspace=sum(sum(par(z)*g[x|z] for z in subsets(T))**2 for x in subsets(J^T))
            need(V==2**(J^T).bit_count()*vspace)
            Vtot+=V
            Utot+=U
            Qtot+=Q
            if not Q:
                cnt['zero suffix']+=1
                continue
            Z=log(U/V)
            s=Q/scale
            L+=s*Z
            G+=s*log(V/Q)
            K+=s*log(Q*m/(q*U))
            tail+=s*max(Z-Y,0.)
            absz+=s*abs(Z-Y)
            if not A:
                first+=s*Z
                if T:need(Q*U<=V*V)
            if not growing and T:
                z0=log((Q+c[0]**2)/Q)
                old+=s*z0
                old_abs+=s*abs(z0-Z)
        need((Utot*norm,Vtot*norm,Qtot*norm)==(m*scale,v*scale,q*scale))
        cost+=(q/norm)*log(v/q)
    h=H(w)
    eq(L+G+K,h)
    le(0,K)
    le(K,2*I)
    le(G,cost)
    le(tail,I)
    le(first,I/e)
    if not growing:
        le(old,h)
        le(h,old+3*I)
    return L,G,absz,old_abs

def main():
    cnt=Counter()
    for _,w,f in laws():
        if f is None:continue
        cnt['sign cases']+=1
        n=len(f).bit_length()-1
        I=total(w)/sum(w)
        h=H(w)
        for mode in (0,1):
            runs=[]
            for perm in permutations(range(n)):
                cnt['trees']+=1
                runs.append(examine(f,w,perm,mode,cnt))
            L,G,ab,ao=[fsum(z)/len(runs) for z in zip(*runs)]
            le(h,L+(5+mode+1/e)*I)
            le(G,(3+mode+1/e)*I)
            le(ab,(7+mode+1/e)*I)
            if not mode:le(ao,(7+2/e)*I)
    print('Both schedules and every permutation for each sign',dict(cnt))

if __name__=='__main__':main()
