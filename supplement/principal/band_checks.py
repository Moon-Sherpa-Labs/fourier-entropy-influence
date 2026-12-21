"""Finite diagnostics only. Quadrature over weights with decimal amplitudes."""
from core import *
from decimal import Decimal as D,localcontext,ROUND_CEILING,ROUND_HALF_UP

def form(n,prec):
    with localcontext() as ctx:
        ctx.prec=prec
        N=D(n).ln()
        c=D(2).ln()*2
        d=N*N/c
        w=N.sqrt()*N.sqrt().sqrt()
        m=1+int(((N+8*w)/c).to_integral_value(rounding=ROUND_CEILING))
        base=1<<(m-1)
        p=d/n
        need(0<p<D(1)/4)
        u=(1-p).sqrt()
        v=p.sqrt()
        phi=lambda x:max(D(0),1-x*x)**3
        a=(-d-w).exp()
        t=(u+v)**n
        val=[]
        raw=[]
        row=[]
        probs=[]
        for j in range(n+1):
            z=2*t.ln()
            c0=phi((z-2*d)/w)
            b=a*t*c0
            r=int((b*base).to_integral_value(rounding=ROUND_HALF_UP))
            need(D(0)<=b<=(-w/2).exp() and 0<=r<=base)
            if c0:
                need(a*t>=(-D('1.5')*w).exp())
            val.append(b)
            raw.append(t)
            row.append(r)
            probs.append(D(comb(n,j))/(1<<n))
            t*=(u-v)/(u+v)
        def avg(z):
            return sum(i*k for i,k in zip(probs,z))
        def Nop(y):
            return [((n*b-j*y[max(0,j-1)]-(n-j)*y[min(n,j+1)])/2)
                    for j,b in enumerate(y)]
        def quad(y):
            return avg(a*b for a,b in zip(y,Nop(y)))
        def norm(y):
            return avg(b*b for b in y)
        eq(float(norm(raw)),1)
        eq(float(quad(raw)),float(d))
        b0=norm(val)
        need(b0>0 and max(row)>0)
        z=[D(v)/base for v in row]
        e=[x-y for x,y in zip(z,val)]
        err=norm(e)
        P=avg(int(x>0) for x in val)
        need(err*4*base**2<=P and P<=1)
        le(float(quad(e)/b0),float(n*err/b0))
        q=norm(z)
        r0=(sum(probs[j]*(x-d*y)**2 for j,(x,y) in enumerate(zip(Nop(val),val)))
                /b0/d**2)
        return (row,m,d,w,q,quad(z),quad(e),b0,quad(val),r0,err,P)

def run(n):
    row,m,d,w,q,E,Ee,q0,EB,r0,err,P=form(n,90)
    need((row,m)==form(n,140)[:2])
    den=1<<(m-1)
    mass,W,J,Hb,T,Tp,X,vals=radial(row,den)
    eq(float(q)/mass,1)
    eq(float(E)/W,1)
    need(J<=sqrt(2*n*float(P)*W)*(1+1.e-10))
    need(all(0<=x<=den for x in row))
    a=[comb(n,j)*v*v for j,v in enumerate(vals)]
    hdeg=H(a)
    eq(hdeg+fsum((v/sum(a))*log(comb(n,j)) for j,v in enumerate(a) if v),Hb)
    rate=T/(W+m*mass)
    N=log(n)
    le(rate,((W/mass)*(N+3-log(W/mass))+2*m*L)/(m+W/mass))
    gap=abs(sqrt(float(EB/q0))-sqrt(float(E/q0)))
    le(gap,sqrt(float(Ee/q0)))
    need(sum(a)==(1<<n)*sum(comb(n,j)*x*x for j,x in enumerate(row)))
    return (m,float(d),W/mass,float(r0),float(err/q0),rate,
            N-2*log(N)+log(2*L)+2,J/(W+m*mass))

if __name__=='__main__':
    print('n m target_degree mean_degree relative_second_moment relative_rounding_square partial_ratio asymptote J_over_partial_energy')
    for n in (64,80,96,128,160,192,256,384,512,768,1024):
        m,*res=run(n)
        print(n,m,*['%.8g'%x for x in res])
    print('PASS. Two decimal precisions agree on grids. Shell numerators exact, logs numerical.')
    print('Finite diagnostics do not certify the asymptotic, or construction of all control words.')
