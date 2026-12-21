"""Direct lists in small dimensions, running exact sums on the full finite range."""
from math import comb
from itertools import product

def require(x):
    if not x:
        raise AssertionError

def full(a,c):
    return sum(x*((c-x)+2*sum(c-y for y in a[:i])) for i,x in enumerate(a))

require(full((0,1),1)==2 and full((1,0),1)==0)
print('Rejected initial equality check: at cap 1, list (0,1) has slack 2.')
count=0
for c in range(1,5):
    for m in range(1,6):
        for a in product(range(c+1),repeat=m):
            slack=full(a,c)
            require(slack>=0 and slack+sum(a)**2==c*sum((2*i+1)*x for i,x in enumerate(a)))
            require((slack==0)==(all(x==c for x in a if x) and tuple(sorted(a,reverse=True))==a))
            count+=1
print('Ordered nonnegative integer lists, specified cap 1 through 4',count)
require(2*0+1!=2*1+1)
require(1!=3-2*3 and 6!=1+3*3 and 3>1 and 49>6 and 3*3**2*25>16*4**2)
print('First local review: incorrect minimum count, (4), (5), cap, (11), (14) retained.')
count=small=0
for n in list(range(1,1025))+[1025,2048,4096]:
    N=1<<n
    B=comb(n,n//2)
    require(B*B*(3*n+2)<=2*N*N and 8*25**2<3*41**2)
    require((n+2)**2*(3*n+2)-(n+1)**2*(3*n+8)==n)
    if n%2:
        require(2*B==comb(n+1,(n+1)//2))
    u=lo=0
    c=1
    for r in range((n+1)//2):
        k=n-2*r-1
        u+=c
        lo+=2*r*c
        v=N-u
        W=(n-r)*c
        A=(2*r+1)*u-lo
        D=n*N-lo-(2*r+1)*v
        require(A==W-k*u and D==W+k*v)
        a=c*A-u*u
        b=B*D-v*v
        require(a>=0 and b>=0)
        lhs=N*W*B*c-u*v*(u*B+v*c)
        require(lhs==v*a*B+u*b*c and (lhs==0)==(n==1))
        require(W>=(n-2*r)*u and u*B+v*c>=N*c)
        if n<=32:
            require(a==full([comb(n,r-i) for i in range(r+1)],c))
            require(b==full([comb(n,r+1+i) for i in range(n-r)],B))
            small+=1
        if (n,r) in ((1,0),(3,1)):
            print('n r',n,r,'A D W',A,D,W,'slack times B*c_r',lhs)
        c,s=divmod(c*(n-r),r+1)
        require(s==0)
        count+=1
print('Integer thresholds checked',count,'including direct list expansions',small)
print('PASS. All comparisons used integer arithmetic.')
require(2*63*64==21*64*6 and 21*33>5*64 and 40*6>2*64)
print("At n=6 and r=0, 21/64 exceeds the proposed 5/33. Also 5/8 exceeds 1/3.")
