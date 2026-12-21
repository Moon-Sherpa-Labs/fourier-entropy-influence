from common30 import *

def build(d,base,k,mode):
    # Selector bit 0, two disjoint copies, optional common marker bits.
    a=len(base).bit_length()
    local=k if mode=='active' else 0
    block=a+d+local
    n=1+2*block+(k if mode=='common' else 0)
    N=1<<n
    E=edges(n)
    def offset(x):
        return 1+(x&1)*block
    def ff(x):
        y=x>>offset(x)
        return par(y&1)*base[(y>>1)%(1<<(a-1))]
    F=[ff(x) for x in range(N)]
    need(sum(F)==0)
    s=counts(F,E)
    m=counts(base,edges(a-1))
    eq(sum(s)/N,1.5+sum(m)/len(m))
    eq(spec(F),spec(base)+log(4))
    def match(x):
        if mode=='off':return False
        pos=offset(x)+a if local else 1+2*block
        return ((x>>pos)&((1<<k)-1))==0
    M=set()
    A=set()
    ext=set()
    L=[0]*N
    for x,y in E:
        if F[x]==F[y]:continue
        if match(x) and x^y==1<<offset(x):
            M.add((x,y))
            need(match(y))
        elif max(s[x],s[y])<=d:
            A.add((x,y))
            L[x]+=1
            L[y]+=1
        else:ext.add((x,y))
    q=Fr(1,1<<k) if mode!='off' else 0
    need(2*len(M)==N*q)
    for x in range(N):
        need(L[x]<=d)
        for i in range(d-L[x]):
            y=x^(1<<(offset(x)+a+local+i))
            need(F[x]==F[y] and L[x]==L[y])
            A.add((min(x,y),max(x,y)))
    need(len(A)*2==N*d)
    deg=Counter(x for e in A for x in e)
    need(set(deg.values())=={d} and len(deg)==N)
    B=[e for e in E if e not in A]
    same=[(x,y) for x,y in B if F[x]==F[y]]
    need(len(same)+len(ext)+len(M)==len(B))
    need(connected(N,same)==2 and connected(N,B)==(1 if M or ext else 2))
    need(len(ext)<=sum(i for i in s if i>d))
    eq(energy(F,B),4*(len(M)+len(ext))/N)
    for x,y in A:
        bit=(x^y).bit_length()-1
        need((bit==0 and F[x]!=F[y]) or offset(x)<=bit<offset(x)+block)
    # Exact PSD via the integer symmetric Bareiss elimination on class
    # Laplacians, after removing the forced constant direction by a cofactor.
    cert=False
    if n<=7:
        for sign in (-1,1):
            items=[i for i,z in enumerate(F) if z==sign]
            ix={x:i for i,x in enumerate(items)}
            R=len(items)
            D=[[1-int(i==j)*R for i in range(R-1)] for j in range(R-1)]
            for x,y in same:
                if x not in ix:continue
                i,j=ix[x],ix[y]
                if i<R-1:D[i][i]+=6*R
                if j<R-1:D[j][j]+=6*R
                if max(i,j)<R-1:
                    D[i][j]-=6*R
                    D[j][i]-=6*R
            den=1
            for i in range(R-1):
                p=D[i][i]
                need(p>0)
                for j in range(i+1,R-1):
                    for l in range(i+1,R-1):
                        num=p*D[j][l]-D[j][i]*D[i][l]
                        need(num%den==0)
                        D[j][l]=num//den
                den=p
        cert=True
    print(n,d,k,mode,len(A),len(M),len(ext),max(s),cert)
    return n,F,B,ext

if __name__=='__main__':
    print('n d k mode missing matching extra max_s exact_Poincare')
    for d,base,k,mode in [(1,[1],0,'off'),(1,[1],1,'common'),(1,[1],1,'active'),
             (2,[1],0,'off'),(2,[1],0,'active'),(2,[1],2,'active'),
             (2,[1],5,'common'),(2,[1,1,1,-1],1,'common'),
             (3,[1,1,1,-1],1,'active'),(4,[1,1,1,-1],1,'common')]:
        build(d,base,k,mode)
    print('PASS. Full small graphs. Only True rows received an exact spectral certificate.')
