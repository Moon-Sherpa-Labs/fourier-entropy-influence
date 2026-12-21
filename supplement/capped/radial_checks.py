"""Check switches and the integer conditional-gap argument without floating logs."""
from helper import *
import re,csv
import radial_cert as cert
here=Path(__file__).resolve().parent
data=(here/'radial-switches.txt').read_text().splitlines()
t=list(map(int,data[-1].split(',')))
with (here.parent/'radial/switches.csv').open() as fp:
    old={int(row['n']):int(row['switch_at']) for row in csv.DictReader(fp)}
raw=(here.parent/'radial/decimal-decisions.txt').read_text()
dec={int(a):int(b) for a,b in re.findall(r'n=\s*(\d+) : t=\s*(\d+)',raw)}
need({j:a for j,a in enumerate(t,1)}==old==dec and len(old)==1023)
print('Integer switches match original ledger and saved decimal decisions for all 1023 n.')
# Independently compare the log enclosures at low precision by powering.
oldB,oldS,oldC,oldR=cert.B,cert.S,cert.C,cert.R
cnt=0
for bits in (2,4,8):
    cert.B,cert.S,cert.C,cert.R=bits,1<<bits,2*bits+10,1<<(2*bits+10)
    for u in range(1,41):
        for v in range(1,41):
            a=cert.log_bound(u,v)
            b=cert.log_bound(u,v,True)
            x=u**cert.S
            y=v**cert.S
            need((y<<max(a,0))<=(x<<max(-a,0)))
            need((x<<max(-b,0))<=(y<<max(b,0)))
            cnt+=1
cert.B,cert.S,cert.C,cert.R=oldB,oldS,oldC,oldR
print('Repeated-squaring enclosure checks by direct integer powers',cnt)
# Counterexamples from the local reconstruction.
need(24!=3*4*4 and 24>3*6)
need(Fr(5,6)**2>Fr(9,16) and 10>Fr(3,2)*6 and 4*6>16)
print('Rejected bounds: n=3 r=1 gives S=24, erroneous candidate 48, WB=18.')
cnt=direct=0
for n in list(range(1,1026))+[2048,4096]:
    N=1<<n
    B=comb(n,n//2)
    need(B*B*(3*n+2)<=2*N*N)
    need((n+2)**2*(3*n+2)-(n+1)**2*(3*n+8)==n)
    u=jlow=0
    shell=1
    for r in range((n+1)//2):
        u+=shell
        jlow+=r*shell
        v=N-u
        W=(n-r)*shell
        jhigh=n*(N//2)-jlow
        S=u*jhigh-v*jlow
        dl=(2*r+1)*u-2*jlow
        dh=2*jhigh-(2*r+1)*v
        need(2*S==W*N==dl*v+dh*u)
        need(dl*B>=u*u and dh*B>=v*v)
        need(W*B>=u*v and W>=(n-2*r)*u)
        if n<=16:
            need(S==sum((k-j)*comb(n,j)*comb(n,k) for j in range(r+1) for k in range(r+1,n+1)))
            direct+=1
        if (n,r) in [(1,0),(3,1)]:
            print('n r',n,r,'u v W B S',u,v,W,B,S,'V/I',Fr(2*u*v,N*W))
        shell,rem=divmod(shell*(n-r),r+1)
        need(rem==0)
        cnt+=1
print('Integer cross-cut totals and both inequalities',cnt,'including direct pair sums',direct)
print('PASS. Comparison against the saved decimal output.')
