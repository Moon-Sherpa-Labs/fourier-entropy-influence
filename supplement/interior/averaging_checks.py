"""Check integrated identities numerically on the sign negative at (-1,-1)."""
from quad import *

def eta31(t):return -t*log(t) if t>0 else 0.

def evaluate(x,y):
    u=1-x*x
    v=1-y*y
    a,b,c,d=(1+x+y-x*y)/2,(1-y)/2,(1-x)/2,-.5
    p=[a*a,u*b*b,v*c*c,u*v*d*d]
    A=K=P=B=D=0.
    G=eta31(a*a)+u*eta31(b*b)+v*eta31(c*c)+u*v*eta31(d*d)
    for X,U,V,r,s in [(x,u,v,b,c),(y,v,u,c,b)]:
        m=a*a+U*r*r
        l=V*(s*s+U*d*d)
        A+=U*V*(a*d-r*s)**2/m
        K+=V*s*s*log(V*s*s*m/(l*a*a))+V*U*d*d*log(V*d*d*m/(l*r*r))
        D+=eta31(m)+eta31(l)
        for Y,F,W in [(a,r,1.),(s,d,V)]:
            z=Y*Y+U*F*F
            P+=W*U*F*F*(Y-X*F)**2/z
            B+=W*z*log(z/(Y*Y))
    D-=sum(eta31(w) for w in p)
    return G,D,A,K,P,B

def verify(k):
    nodes=rule(k)
    xgrid=list(intervals(nodes,-1.,0.,1.))
    Y=J=0.
    for x,w in xgrid:
        r=(1+x)/(1-x)
        Y+=1.5*w*((1-x)**2*smooth(r)+(1-x*x)*smooth(1))/4
        J+=1.5*w*((1-x)**2*GM(r)+(1-x*x)*GM(1))/4
    data=[[] for i in range(6)]
    for x,w in xgrid:
        split=[-1.,1.] if x>=0 else [-1.,(1+x)/(x-1),1.]
        for y,v in intervals(nodes,*split):
            for f,t in zip(data,evaluate(x,y)):f.append(w*v*t/4)
    G,D,A,K,P,B=map(fsum,data)
    q=2/3
    # E over the all-live square. D,A,K,P vanish on proper faces, so scale as q^2.
    errors=[abs(a-b) for a,b in [(G-D,q/3+q*q*Y),(2*A-K,q*q*Y),
                    (B+2*P,3*q),(2*P,q*q*J),(2*D,2*P+K-2*A),
                    (G/q,1/3+q*Y/2+q*J/2)]]
    print('nodes',k,'max mismatch %.4g'%max(errors),'Y(2/3) %.8g'%(Y*q),
          '2A %.8g'%(2*A),'KL %.8g'%K)
    return max(errors)

if __name__=='__main__':
    for num in (16,32,64,96):err=verify(num)
    need(err<2e-6,err)
    eq(smooth(1),2*log(2)-.5)
    tested=0
    for r in [0.,.001,.05,.1,.5,.9,.99,1.,1.001,1.1,1.99,2.,2.001,3.,8.,15.,100.,10**6]:
        val=smooth(r)
        le(log1p(r*r),val)
        le(val,min(r*r,log(.6+r*r)+2/3))
        integr=fsum(w*1.5*r*r*(1-t*t)/(1+r*r+2*r*t) for t,w in intervals(rule(128),-1.,1.))
        need(abs(integr-GM(r))<1e-6,r,integr,GM(r))
        if r>0:
            d=1e-5
            need(abs((smooth(r*exp(d))-smooth(r*exp(-d)))/(2*d)-GM(r))<2e-7,r)
        tested+=1
    print('Kernel checks including shifted singularity, zero, and large inputs',tested)
    print('PASS. Numerical quadrature and differences, not certified integration.')
