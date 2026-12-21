"""Exact rational values and first two directional derivatives, with numeric log evaluation."""
from common31 import *

def jet(f,x,d):
    # With at most two coordinates moving, the degree of each p, u, b is at most four.
    need(sum(a!=0 for a in d)<=2)
    data=[tab(f,[w+t*v for w,v in zip(x,d)]) for t in (-2,-1,0,1,2)]
    def extract(row):
        a,b,c,h,k=row
        return c,(a-8*b+8*h-k)/12,(-a+16*b-30*c+16*h-k)/12
    B,U,P=[[extract(row) for row in zip(*group)] for group in zip(*data)]
    return B,U,P

def Ha(P):
    gp,gpp=0.,0.
    for v,w,h in P:
        if not v:
            need(w==h==0,v,w,h)
            continue
        gp-=float(w)*(1+lq(v))
        gpp-=float(h)*(1+lq(v))+float(w*w/v)
    return gp,gpp

def GH(B,U,P,K):
    # G=H+sum p ln u. I=sum |S|p_S.
    gp,gpp=Ha(P)
    for s,((u,y,z),(p,r,t)) in enumerate(zip(U,P)):
        gp+=float(r)*(lq(u)-K*s.bit_count())+float(p*y/u)
        gpp+=float(t)*(lq(u)-K*s.bit_count())+float(2*r*y/u+p*z/u-p*y*y/(u*u))
    return gp,gpp

def marg(P,i):
    return [tuple(v+w for v,w in zip(P[s],P[s+i])) for s in range(len(P)) if not s&i]

def dd_f(entries):
    # second derivative sum m*theta*(1-theta) = sum ab/(a+b)
    total=0
    for (a,v,w),(b,y,z) in entries:
        if a+b:
            total+=(b*b*w+a*a*z)/(a+b)**2-2*(a*y-b*v)**2/(a+b)**3
    return total

def dd_r(B,U,P,i):
    # phi(r)=1/(1+r^2), so M_i = sum p_{T+i} b_{T+i}^2/(b_T^2+b_{T+i}^2)
    ans=0
    for s in range(len(B)):
        if s&i or not P[s+i][0]:continue
        a,v,w=B[s]
        b,y,z=B[s+i]
        p,l,h=P[s+i]
        num=p*b*b
        num1=l*b*b+2*p*b*y
        num2=h*b*b+4*l*b*y+2*p*(b*z+y*y)
        den=a*a+b*b
        den1=2*(a*v+b*y)
        den2=2*(a*w+v*v+b*z+y*y)
        ans+=num2/den-2*num1*den1/den**2-num*den2/den**2+2*num*den1**2/den**3
    return ans
