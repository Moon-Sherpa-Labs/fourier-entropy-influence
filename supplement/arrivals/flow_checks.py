"""Check the two entropy drifts and individual activation probabilities."""
from process import *

def check(v,a,b,is_sign):
    h=stats(v)
    N=h.N
    j=l=B=joint=carry=dt=dh=0.
    tot=energy=Fr(0)
    found=null=0
    r=Fr(a*a,b*b)
    q=1-r
    for R,c in flow(v,a,b):
        if not c:
            null+=1
            continue
        found+=1
        tot+=c.prob
        energy+=c.energy
        eq(c.e.T>=-1e-9,True)
        hh,tt=ent_grad(c.x)
        eq(hh,c.j)
        eq(hh+tt,c.e.L+c.B)
        j+=c.j*c.prob/r
        l+=c.e.L*c.prob/r
        B+=c.B*c.prob/r
        carry+=c.e.T*c.prob
        joint+=eta(c.prob)+c.e.H*c.prob
        # Differentiate the explicit polynomial for each squared mass with q>0.
        if q:
            d=R.bit_count()
            for s,z in c.post.items():
                dz=z*(d/q-(s.bit_count()-d)/r)
                dh+=float(dz)*log(c.prob/z)
            f=vec_wht(c.x)
            dv=vec_wht([tuple(k*(float(d/q)-float(s.bit_count()/r)) for k in t)
                         for s,t in enumerate(f)])
            dt+=sum(dot(x,z)*logs(wd(x)/c.m) for x,z in zip(c.x,dv))*float(c.prob)/(N*N*c.m)
    need(tot==1 and energy==c0(v)*r)
    eq(joint,h.H+h.I*binary(r))
    le(l,j)
    le(B,2*h.I)
    le(carry,2*r*h.I)
    if q:
        eq(-dh,j)
        eq(dt,j-l-B)
    if not q and is_sign:
        eq(l+B+carry,0)
    return found,null

def c0(v):
    return Fr(total(vec_weight(v)),len(v)*sum(map(wd,v)))

def main():
    cases=Counter()
    samples=Counter()
    for kind,v in families():
        cases[kind]+=1
        for a,b in [(1,1),(3,4),(1,2),(1,5)]:
            f,z=check(v,a,b,kind=='sign')
            samples['positive outcomes']+=f
            samples['zero outcomes']+=z
    print('Families',dict(cases),'rates 0,7/16,3/4,24/25')
    print('Outcomes counted at these rates including only empty R at zero',dict(samples))
    print('Exact forward and reverse masses, transform and energy checks. Entropies and derivatives numerical.')

if __name__=='__main__':main()
