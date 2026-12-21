"""Diagnostic checks for SHARP-CUTOFF.md. Only Python integers and fractions."""
from fractions import Fraction
from check import spectrum


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def parameters():
    for L in [Fraction(1000001,1000000),Fraction(3,2),2,3,10,1000,10**250]:
        r=512
        while True:
            N=2**r
            eta=Fraction(1,r*r)
            if 4*eta<L-1 and 4*r*L<N*eta/4:
                break
            r*=2
        I=Fraction(3,4)+Fraction(N+2*r,N*N)
        need(I<Fraction(49,64) and (L-1)*I>eta,'positive remaining width')
        need(N+2*r+3<=2*N,'one-copy dimension')
        need(2*r.bit_length()+2<=r,'log estimate')
        need(Fraction(7,8)-Fraction(4,r)>I+Fraction(L,N),'lattice separation')
        need(18*eta*8<1,'extension gain')
        print('PASS L', str(L) if L<10**20 else '10^250', 'r',r)


def residue(x, period):
    y=x%period
    return y if y<=period//2 else y-period


def small():
    # N=4, r=2. Each group of four data signs occurs only as its parity.
    # Exact quotient by each parity fiber reduces the 22-bit input to 16 bits.
    # Its character costs four degrees in the original cube.
    N=4
    size=2**16
    def f(x):
        h=-1 if (x&7)==0 else 1
        v=-1 if (x&120)==0 and (x&128) else 1
        return h*v
    table = [f(x&255)*f(x>>8) for x in range(size)]
    a=spectrum(table)
    need(sum(x*x for x in a)==size**2,'Parseval')
    k=1
    T=1<<8  # First h coordinate in copy two.
    R=128   # A data coordinate in copy one, represented by its parity bit.
    d=k+N+1
    def degree(s):
        return s.bit_count()+(N-1)*(s&0x8080).bit_count()
    proj=[v if degree(i)<=d else 0 for i,v in enumerate(a)]
    values=spectrum(proj)  # projected function times size
    err=after=spec=0
    max_after=0
    for x in range(size):
        if x&(T|R):
            continue
        # Exact signed differences. Using the parity bit instead of a single
        # data bit can reverse the second difference's sign, without changing
        # its square, lattice distance or average over uniform inputs.
        u=values[x]-values[x|T]
        v=values[x|R]-values[x|R|T]
        need(u%2==0 and v%2==0 and (u-v)%4==0,'dyadic scaling')
        c=(u-v)//4
        err+=residue(u//2,size)**2+residue(v//2,size)**2
        after+=residue(c,size//2)**2
        spec+=c*c
        max_after=max(max_after,abs(c))
    err=Fraction(2*err,size**3)
    after=Fraction(4*after,size**3)
    spec=Fraction(4*spec,size**3)
    direct=Fraction(sum(x*x for s,x in enumerate(proj) if s&(T|R)==T|R),size**2)
    need(err>=after,'lattice contraction')
    need(4*max_after<size and after==spec==direct,'zero rounding and Parseval')
    extension=T|R|1
    need(15*abs(a[T|R])==abs(a[T]) and 3*abs(a[extension])==abs(a[T|R]),'amplitude ratios')
    need(direct>=Fraction(a[extension]**2,size**2)>0,'extension lower bound')
    print('PASS two copies on 22 bits, 65536 parity classes')
    print('initial error',err,'after further difference',after,
          'one extension',Fraction(a[extension]**2,size**2))


if __name__=='__main__':
    parameters()
    small()
