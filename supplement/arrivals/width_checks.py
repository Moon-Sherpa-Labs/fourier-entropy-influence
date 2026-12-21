"""Exact rational checks of the unequal-jump stopping rule and small trees."""
from process import *

def huber(x,radius):
    return x*x/(2*radius) if abs(x)<=radius else abs(x)-radius/2

def slope(x,radius):
    return max(-1,min(1,x/radius))

def check():
    cases=0
    # Scale by delta. Center c=0. h=1/2, t_0=1, Huber radius 6.
    for a in (Fr(1,120),Fr(1,4),Fr(2,3),Fr(1)):
        for b in (Fr(101,100),Fr(3,2),Fr(2),Fr(10),Fr(1000)):
            pa,pb=b/(a+b),a/(a+b)
            p,q=1/(a+1),a/(a+1)
            v=pa-p
            need(pa+pb==p+q==1 and a*pa==b*pb and p*a==q)
            need(v==q-pb==pb*(b-1)/(a+1) and 0<=v<=b*pb<=b*b*pb)
            # Square of the lost small jump charge in the 3/2 variation estimate.
            need(v*v*a**3<=(pb*b*b)**2)
            for i in range(-20,21):
                z=Fr(i,4)
                for j in range(-3,4):
                    x=z+Fr(j,8)
                    need(abs(x-z)<Fr(1,2))
                    for sign in (-1,1):
                        w=x+sign*b
                        need(abs(w-z)>=b/2)
                        rem=huber(w,6)-huber(z,6)-slope(z,6)*(w-z)
                        need(rem>=b/48 and rem>=Fr(1,48))
                        need(v<=48*pb*rem)
                        need(abs(x+sign-z)<=Fr(3,2) and abs(x-sign*a-z)<=Fr(3,2))
                        cases+=1
    print('Unequal pair and central remainder cases',cases)
    for bits,mul,jump,count in ((20,145,1,4),(22,289,2,5)):
        d=Fr(1,1<<bits)
        h=d/2
        need(4*mul**2*(3*h)**3<d**2)
        # Each of the two absorbed coefficients is at most 2^39.
        need(4*(2+count/h**2/4)**2*(3*h)**3<=2**78*d*d)
        need(2*(jump*(1<<(bits//2))+6)<2**39*d)
    print('Both rational absorption checks passed.')
    # Actual asymmetric jump which cannot be skipped wholesale.
    a,b=Fr(1,10000),Fr(2)
    need(b/(a+b)>Fr(9999,10000) and a<Fr(1,2))
    print('Stopping before either outcome would interrupt a continuing path with probability',b/(a+b))

def irregular():
    # Nonbinary grid walks, with endpoints made terminal immediately.
    cases=cuts=0
    for m in range(2,12):
        for start in range(1,m):
            paths={start:Fr(1)}
            sq=Fr(0)
            var=weighted=0.
            for t in range(18):
                nxt=defaultdict(Fr)
                width=sum(j not in (0,m) for j in paths)
                for x,z in paths.items():
                    if x in (0,m):
                        nxt[x]+=z
                        continue
                    a,b=1+((x+t)%(m-x)),1+((2*t+x)%x)
                    for d,q in ((a,Fr(b,a+b)),(-b,Fr(a,a+b))):
                        step=Fr(d,m)
                        nxt[x+d]+=z*q
                        sq+=z*q*step**2
                        var+=float(z*q)*abs(step)**1.5
                        weighted+=float(z*q)*sqrt(x/m)*abs(step)**1.5*2.**(-41*width)
                    cuts+=int(a!=b)
                paths=nxt
                need(sum(paths.values())==1 and sum(k*z for k,z in paths.items())==start)
            mass=sum(z*Fr(k,m)**2 for k,z in paths.items())
            need(sq==mass-Fr(start,m)**2)
            le(var,2**(40*(m-1)))
            le(weighted,32*mass)
            cases+=1
    print('Killed finite grid martingales',cases,'unequal transitions',cuts)

if __name__=='__main__':
    check()
    irregular()
