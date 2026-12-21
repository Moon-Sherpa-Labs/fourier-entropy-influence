"""Compare all four logarithms using the joint distribution including the mark."""
from process import *

def test(v,h,a,b):
    e=j=k=l=y=loss=norm=first=last=0.
    marksum=Fr(0)
    entries=0
    for R,c in flow(v,a,b):
        if not c or not c.I:continue
        for i in range(h.n):
            bit=1<<i
            if R&bit:continue  # The observed set never contains the mark.
            mass=sum((z for s,z in c.post.items() if s&bit),Fr(0))
            if mass==0:continue
            mi=mass/(c.r*c.I)
            marksum+=mi
            pi=mass/c.prob
            vi=pi/(c.r+c.q*pi)
            # Conditional occupation on R with the mark's report entirely hidden.
            den=sum(p*c.q**R.bit_count()*c.r**((s^R).bit_count()-int(bool(s&bit)))
                    for s,p in enumerate(c.p) if s&R==R)
            need(vi==mass/(c.r*den))
            yr=-log(pi)
            yq=-log(vi)
            pos=[]
            for s,z in c.post.items():
                if s&bit:
                    z0=-log(c.p[s]/(c.p[s]+c.p[s^bit]))
                    pos.append((z/mass,z0))
            coords=[]
            for x in range(c.N):
                if x&bit:continue
                f,g=c.x[x],c.x[x^bit]
                Q=wd(diff(f,g))
                if Q:
                    z=log(2*(wd(f)+wd(g))/Q)
                    coords.append((Fr(Q,2*c.N*c.m)/pi,z))
            need(sum(u for u,t in pos)==sum(u for u,t in coords)==1)
            v0=sum(u*exp(t-yq) for u,t in pos)
            v1=sum(u*exp(t-yr) for u,t in coords)
            le(v0,1.)
            le(v1,1.)
            first+=float(mi)*v0
            last+=float(mi)*v1
            le(yq,yr)
            le(yr,yq-log(c.r))
            for u,t in pos:
                for w,z in coords:
                    m=float(mi*u*w)
                    norm+=m
                    e+=m*t
                    y+=m*yq
                    j+=m*yr
                    l+=m*z
                    loss+=m*abs(t-z)
                    entries+=1
        k+=float(c.prob/(c.r*c.I))*(c.j-c.e.L)
    need(marksum==1)
    eq(norm,1)
    E=D=0.
    for i in range(h.n):
        u,d=local(h.p,1<<i)
        E+=u
        D+=d
    eq(e*h.I,E)
    le(D,h.H)
    le(D-h.I,E)
    le(e,y)
    le(y,j)
    le(first,1)
    le(last,1)
    eq(j-l,k)
    le(loss,j-e+k+4)
    return y,entries

def main():
    count=cases=zeros=0
    extrema={}
    for kind,v in families():
        h=stats(v)
        if not h.I:
            zeros+=1
            continue
        if kind=='sign':
            D=h.H-sum(local(h.p,1<<i)[1] for i in range(h.n))
            extrema.setdefault(h.n,[]).append((h.H/h.I,D/h.I))
        prev=float('inf')
        for a,b in [(1,1),(3,4),(1,2),(1,5)]:
            rate,n=test(v,h,a,b)
            if prev<float('inf'):le(rate,prev)
            prev=rate
            cases+=1
            count+=n
    print('Positive-energy field/rate pairs',cases,'joint mark entries',count,'zero-energy fields',zeros)
    for n,pairs in extrema.items():
        m=max(x for x,y in pairs)
        worst=max(y for x,y in pairs if m-x<1e-10)
        le(worst,2.)
        print('n, largest observed sign ratio, max D/I on ties',n,round(m,7),round(worst,7))

if __name__=='__main__':main()
