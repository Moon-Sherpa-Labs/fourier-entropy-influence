from common30 import *

# Exact norm of evaluation on the nonconstant marker terms in the energy metric.
for k in range(1,101):
    v=sum(Fr(comb(k,i),2*i) for i in range(1,k+1))
    need(v<=Fr(2**(k+1)-1,k+1))
rng=Random(309)
rows=0
for k in range(1,10):
    N=1<<k
    for _ in range(18):
        f=[rng.randrange(-10,11) for z in range(N)]
        E=sum((f[x]-f[y])**2 for x,y in edges(k))
        p=Fr(1,N)
        for z in range(N):
            need(f[z]**2<=2*p*sum(t*t for t in f)+Fr(4*E,k+1))
            rows+=1
print('exact marker norms and evaluations',100,rows)

# Upper estimate for log Delta, rejecting rows before the eventual region.
def scale(d,lb,h,I0):
    # lb=log(1/b_d); no forming very small b_d.
    L=1+log(d)+lb
    k=floor(1+lb/log(2))
    l=ceil(2*log2(k+1))
    w=d**.75*L**.25
    j=floor((d-2-w)/I0)
    b_2p=exp((k-1)*log(2)-lb)
    v=floor(2**l*b_2p)
    need(v>0 and v<=2**l)
    ratio=v/(2**l*b_2p)
    le(1-2/(k+1)**2,ratio)
    le(ratio,1)
    if j<=0:return 'copies'
    if 1+2*(1+h*j+k+l+d)>d*d:return 'fit'
    ub=log(2*(2+h*j))-2*w*w/(j*h*h)
    if ub>-2*lb+2*log(ratio/2):return 'Delta>q^2 bound'
    return 'passes Delta estimate'

print('profile d=2^j, exponents j=3,5,...,43. Labels concern only displayed preconditions.')
for h,I0 in ((1,1),(3,1.5),(8,1/16)):
    for label in ('slow','root','power'):
        states=defaultdict(list)
        for j in range(3,44,2):
            d=1<<j
            lb={'slow':log(log(d)),'root':sqrt(d),'power':d**.8}[label]
            states[scale(d,lb,h,I0)].append(j)
        print(h,I0,label,dict(states))
# A numerical illustration of why the ambient TV estimate need not vanish per d.
for j in (8,16,32,64):
    d=2**j
    err=1/sqrt(log(d))
    print('d, ambient and 5d marginal upper factors',d,round(err*d,6),round(5*err,6))
print('PASS. No large graphs built. No eigenvalue-window assertion from the tail check.')
