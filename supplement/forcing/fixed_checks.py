from common30 import *

def constants(k,l):
    Q=1<<k
    q=Fr(1,Q)
    R2=4*q*(1-q)
    M=Q*l
    b=2*q
    # Basis 1 and y0-q. Matrix columns (b,2), (R^2/2,M+2(1-q)).
    for y in range(Q):
        h=int(y==0)-q
        for a,c in ((1,0),(0,1),(3,-2)):
            w=a+c*h
            L=l*sum(w-(a+c*(int((y^s)==0)-q)) for s in range(1,Q))+2*int(not y)*w
            need(L==a*b+c*R2/2+(2*a+c*(M+2*(1-q)))*h)
    need(b*(M+2*(1-q))-R2==b*M)
    # Exact rational interval for the smaller eigenvalue.
    lo=0
    hi=b
    for i in range(120):
        x=(lo+hi)/2
        if (b-x)*(M+2*(1-q)-x)>R2:lo=x
        else:hi=x
    need(0<lo<hi<b)
    return lo,hi

def syndromes(k,l):
    # Only small marker cubes. y via xor, evaluated on every input.
    labels=list(range(1,1<<k))*l
    Y=[0]
    for s in labels:Y+=[z^s for z in Y]
    Q=1<<k
    need(Counter(Y)==Counter({i:len(Y)//Q for i in range(Q)}))
    for x,y in enumerate(Y):
        need(Counter(Y[x^(1<<i)] for i in range(len(labels)))==
             Counter({i:l for i in range(Q) if i!=y}))
    return len(Y)

def graph(d,k,base):
    # Generate B directly including common marker syndrome, no calls to build().
    a=len(base).bit_length()
    t=a+d
    Q=1<<k
    n=1+2*t+Q-1
    N=1<<n
    def pos(x):return 1+(x&1)*t
    def f(x):
        r=x>>pos(x)
        return par(r&1)*base[(r>>1)%(1<<(a-1))]
    F=[f(x) for x in range(N)]
    E=edges(n)
    s=counts(F,E)
    Y=[0]*N
    for x in range(N):
        for i in range(1,Q):
            if x>>(2*t+i)&1:Y[x]^=i
    P=[int(y==0) for y in Y]
    B=[]
    L=[0]*N
    extra=[]
    mat=[]
    for x,y in E:
        if F[x]==F[y]:continue
        if (x^y)==1<<pos(x) and P[x]:
            need(P[y])
            mat.append((x,y))
        elif max(s[x],s[y])>d:extra.append((x,y))
        else:
            L[x]+=1
            L[y]+=1
    for x,y in E:
        if F[x]!=F[y]:continue
        i=(x^y).bit_length()-1
        if pos(x)+a<=i<pos(x)+a+d-L[x]:
            need(L[x]==L[y])
        else:B.append((x,y))
    need(connected(N,B)==2)
    B+=mat
    need(connected(N,B)==1 and 2*len(mat)*Q==N)
    need(counts(F,B)==P)
    need(len(B+extra)*2==(n-d)*N)
    need(min(Counter(z for e in B+extra for z in e).values())==n-d)
    for x,y in extra:need(Y[x]==Y[y])
    # Full operator action on every column of the syndrome space.
    for y in range(Q):
        V=[z*int(i==y) for i,z in zip(Y,F)]
        need(lap(V,B)==[Q*u-z+2*p*u for u,z,p in zip(V,F,P)])
    lo,hi=constants(k,1)
    beta=float(lo)
    q=1/Q
    R=2*sqrt(q*(1-q))
    u=-R/(Q+2*(1-q)-beta)
    w=[z*(1+u*(p-q)*2/R)/hypot(1,u) for z,p in zip(F,P)]
    eq(norm(w),1)
    eq(norm(diff(lap(w,B),[beta*w0 for w0 in w])),0)
    le(norm(diff(lap(w,B+extra),[beta*w0 for w0 in w]))**2,16*n*2*len(extra)/N)
    print('full graph n d k matching excess',n,d,k,len(mat),len(extra))

print('small syndrome vertices',sum(syndromes(k,l) for k,l in [(1,2),(2,2),(2,3),(3,1),(3,2),(4,1)]))
for k in range(1,7):
    for l in (1,2,5,80):constants(k,l)
graph(1,2,[1])
graph(2,2,[1])
graph(2,3,[1])
graph(2,2,[1,1,1,-1])
graph(3,2,[1,-1])
print('d ideal n(b-beta*) and n*distance, absolute errors, windows passed')
q=Fr(1,32)
a=1/(1-q)
R2=4*q*(1-q)
for j in (3,4,5,6,7,8,9,10,12,14,16,18,20,24):
    d=1<<j
    n=d*d
    l=(n-d*ceil(log(d)))//31
    low,high=constants(5,l)
    t=n*(2*q-low)
    u=(t/n)/sqrt(R2)
    # Stable difference for squared distance.
    dist=n*u*sqrt(2/(hypot(1,u)*(1+hypot(1,u))))
    de=abs(t-R2/a)
    dv=abs(dist-sqrt(R2)/float(a))
    print(d,round(float(t),9),round(dist,9),round(float(de),10),round(dv,10),
          max(de,dv)<=1/sqrt(d))
print('PASS. Exact syndrome and graph identities, rational root bracketing.')
print('Window comparisons are numerical for the ideal operator, ignoring seed fit and excess.')
