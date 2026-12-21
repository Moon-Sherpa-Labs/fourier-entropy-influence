"""Integer comparison of the one-point ratio with the new transition costs."""
from tilt_cert import S, log_bound, need, margins

def deficit(n):
    # Upper bound a/b on n(4-H_bits(f0)/I0).
    if n>=16:
        return 6,5
    N=1<<n
    q=(N-2)**2
    cost=4*(N-1)*(2*n-2)*S-q*log_bound(q,N*N,True)
    return 8*n*N*S-cost,2*N*S

def compare():
    count=0
    for lo,hi in ((4,15),(16,160),(161,1023)):
        worst=[None,None]
        cnt=[0,0]
        for n in range(lo,hi+1):
            a,b=deficit(n)
            N=1<<n
            for r,y,w,_ in margins(n):
                # n times margin, in bits. V0*ln 2 per singleton,
                # or an improvement of 1/n nats on the coarse estimate.
                y*=n
                if r==0:
                    y+=2*(N-1)*(w//N)
                    need(w%N==0)
                elif n>160:
                    # 1 / ln 2 > 1.4
                    y+=7*w//5
                gap=b*y-a*w
                need(gap>0,n,r,a,b,y,w)
                j=int(r!=0)
                if not worst[j] or gap*worst[j][1]<worst[j][0]*b*w:
                    worst[j]=(gap,b*w,n,r)
                cnt[j]+=1
        print('n',lo,'through',hi,'singleton and other thresholds',*cnt)
        for a,b,n,r in worst:
            print('least extra n-scaled margin in 10^-6 bits, rounded down',
                  10**6*a//b,'at n r',n,r)
        count+=sum(cnt)
    need(count==262140)
    print('PASS. Threshold comparisons to the one-point lower ratio in 4..1023.')
if __name__=='__main__':
    compare()
