"""Cross-check the differential identities, including degenerate blocks."""
from jets import *

def phi0(r):return 1/(1+r*r)
def phi1(r):return -2*r/(1+r*r)**2
def phi2(r):return 2*(3*r*r-1)/(1+r*r)**3

def check(f,x):
    b,u,p=tab(f,x)
    n=len(x)
    N=len(p)
    V=[1<<k for k in range(n)]
    D=ent31(p)
    L=0.
    B=0.
    sumA=sumJ=sumP=0
    total=Counter()
    for h,j in enumerate(V):
        bj,uj,pj=jet(f,x,[int(k==h) for k in range(n)])
        scaled=u[j]/2
        lH=scaled*Ha(pj)[1]
        ld=lH
        margin=marg(pj,j)
        D+=ent31([row[0] for row in margin])-ent31(p)
        J=P=v=E=0
        for s in cube(n):
            if s&j or not p[s+j]:continue
            v+=p[s+j]
            m=p[s]+p[s+j]
            J+=float(p[s+j])*lq(p[s]/p[s+j])
            E+=float(m)*lq(m/p[s])
            P+=p[s+j]*(b[s]-x[h]*b[s+j])**2/(b[s]**2+u[j]*b[s+j]**2)
        B+=E
        eq(lH,-J-2*v/u[j])
        eq(scaled*Ha(margin)[1],-2*P)
        ld-=lH-scaled*Ha(margin)[1]
        sumP+=P
        for i in V:
            if i==j:continue
            A=K=W=M=0
            for s in cube(n):
                if s&(i+j):continue
                a,r,c,d=b[s],b[s+i],b[s+j],b[s+i+j]
                m,l=p[s]+p[s+i],p[s+j]+p[s+i+j]
                if not l:
                    total['empty j side']+=1
                    continue
                t,z=p[s+i]/m,p[s+i+j]/l
                det2=u[s]**2*u[i]*u[j]*(a*d-r*c)**2
                A+=det2/m
                W+=l*(z-t)**2-4*t*(1-t)*det2/m
                K+=float(l*(1-z))*lq((1-z)/(1-t))
                if z:
                    K+=float(l*z)*lq(z/t)
                    R,Z=a/r,c/d
                    M+=p[s+i+j]*(phi0(R)+phi1(R)*(Z-R)+phi2(R)*(Z-R)**2/2-phi0(Z))
                    total['four nonzero']+=1
                elif r:
                    M+=u[i]*p[s+j]*phi2(a/r)/2
                    total['nonzero second summand']+=int(phi2(a/r)!=0)
                else:
                    total['zero i side']+=1
            de=lH-scaled*Ha(marg(pj,i))[1]
            ld-=de
            eq(de,K-2*A)
            need(W==scaled*dd_f([(pj[s],pj[s+i]) for s in cube(n) if not s&i]))
            need(M==scaled*dd_r(bj,uj,pj,i))
            sumA+=A
            sumJ+=K
            total['ordered pairs']+=1
        L+=ld
    eq(L,2*sumA-sumJ-2*sumP)
    total['tables']+=1
    return total

if __name__=='__main__':
    sums=Counter()
    for f,x in regular31():sums.update(check(f,x))
    print('Counts',sorted(sums.items()))
    # The initial W substitution gives a spurious decay of D even on a biased dictator.
    x=Q(1,2)
    b,u,p=tab((1,-1),(x,))
    P=p[1]*(b[0]-x*b[1])**2
    W=p[0]*p[1]
    need(P==0 and W==Q(3,16))
    print('Dictator at 1/2. Actual L D',0,'incorrect W formula',-2*W,'corrected P formula',-2*P)
    for x in (Q(0),Q(2,3)):
        b,u,p=tab((1,1,1,-1),(x,x))
        z=b[1]*b[2]/(b[0]*b[3])
        defect=2*(z-1)-(z-1)**2-2*lq(abs(z))
        need((defect<0)==(x==0))
        print('Two-bit example at',x,'lambda',z,'logarithmic remainder per d^2','%.8g'%defect)
    print('PASS. Rational second jets and ratio tests, numerical entropy and divergence.')
