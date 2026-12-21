"""Time schedules, not enumeration of the family of huge terminal tables."""
from process import *

def slots(j,K,z,h):
    if not j:
        yield z,h
        return
    for _ in range(K):
        yield from slots(j-1,K,z,h//2)
        yield from slots(j-1,K,z+h//2,h//2)
        yield from slots(j-1,K,z-h//2,h//2)
    yield z,h

def walk(j,K):
    # In these slots only paths at the indicated center move. Other paths wait.
    unit=2**j
    p={0:Fr(1)}
    width=1
    cost=0.
    small=energy=Fr(0)
    steps=0
    for z,h in slots(j,K,0,unit):
        steps+=1
        mass=p.pop(z,0)
        need(mass>0)
        for t in (z+h,z-h):
            p[t]=p.get(t,0)+mass/2
        width=max(width,len(p))
        q=mass*Fr(h*h,unit*unit)
        if h==1:small+=q
        energy+=q
        cost+=q*log(1+(z/h)**2)
    need(p=={unit:Fr(1,2),-unit:Fr(1,2)} and energy==1)
    need(width<=2+3*j)
    need(small==(1-Fr(1,2**K))**j)
    if j>=2 and 2**K>=2*j:le(log(1+4**(j-2))/32,cost)
    if steps<=8:
        path=list(slots(j,K,0,unit))
        f=[]
        for x in cube(steps):
            pos=0
            for i,(z,h) in enumerate(path):
                if pos==z:
                    pos+=h*(-1 if x&(1<<(steps-1-i)) else 1)
            need(abs(pos)==unit)
            f.append(pos//unit)
        v=f
        direct=0.
        while len(v)>1:
            for a,b in zip(v[::2],v[1::2]):
                if a!=b:
                    direct+=((a-b)/2)**2*log(1+((a+b)/(a-b))**2)*2/len(v)
            v=[(a+b)/2 for a,b in zip(v[::2],v[1::2])]
        eq(cost,direct)
        le(cost,influence(f)/len(f))
    print('depth, K, slots, max width, fine variance, log cost',
          j,K,steps,width,small,round(cost,7))

def address():
    trials=0
    for r in range(1,9):
        N=2**r
        z=0.
        for m in range(N//2,N):
            counts=[comb(m,i) for i in range(m+1)]
            weights=[(m-2*i)**2 for i in range(m+1)]
            need(sum(t*s for t,s in zip(counts,weights))==m*2**m)
            need(sum(t*s*s for t,s in zip(counts,weights))==(3*m*m-2*m)*2**m)
            need(12*sum(t for t,s in zip(counts,weights) if 2*s>=m)>=2**m)
            z+=sum(t/2**m*s**.25 for t,s in zip(counts,weights))/N
            trials+=1
        le((N/4)**.25/24,z)
    print('Address exact second and fourth moments and small-ball tests',trials)

if __name__=='__main__':
    for j,K in [(0,1),(1,2),(2,2),(3,3),(4,3),(5,4)]:walk(j,K)
    address()
