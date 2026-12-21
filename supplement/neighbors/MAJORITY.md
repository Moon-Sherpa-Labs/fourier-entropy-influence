# A shared-input obstruction using majority

This gives another mechanism for divergence of the first moment in [TAIL](TAIL.md). It does not need an iterated disjoint tree. For a sign $f$ put
$$
           \mathcal A(f)=\sum_{S,i\in S}
                     |\widehat f(S)\widehat f(S-i)|=I(f)\mathbb E Z.
$$
We show there exist signs on $n+1$ inputs with $\mathcal A/I\gtrsim\ln n$ and bounded $H/I$, along odd $n$ tending to infinity. The constants implicit here are absolute. A possible shifted-majority example suggested in the exploratory work remains unproved. This proof uses a different family.

## Two branches on the same variables

Take $n=2k+1$, $M$ the odd majority sign, $x$ a vector of fair signs, $s$ a further fair selector. Use a fixed sign vector $\varepsilon$ and coordinatewise multiplication. Put
$$
 g_\varepsilon(x)=M(x)M(\varepsilon x),\qquad
 f_\varepsilon(s,x)=\tfrac12(1+s)M(x)+\tfrac12(1-s)g_\varepsilon(x).
$$
The two functions on the branches have disjoint spectra by global odd and even parity. Every Fourier label of either branch produces two coefficients, each of half the magnitude. Thus
$$
 H(f_\varepsilon)=2+\tfrac12[H(M)+H(g_\varepsilon)],\qquad
 I(f_\varepsilon)=\tfrac12+\tfrac12[I(M)+I(g_\varepsilon)] .
$$
The two bits in the entropy account for both the branch mass and the selector. The flip rule gives $0\le I(g_\varepsilon)\le2I(M)$. By [the majority calculation](../excess/ORDER.md), $I(M)=n u_k\asymp\sqrt n$, where $u_j=\binom{2j}j/4^j$. All estimates in this section hold uniformly in $\varepsilon$.

We include the entropy estimate for the even branch. Write $W_d$ for the squared mass of $M$ at degree $d$. For $d=2j+1$ the formula $W_d=(n/d)u_k u_j u_{k-j}$ in ORDER implies $W_d\asymp d^{-3/2}$ at $1\le d\le n/2$ odd. For $d>n/2$ the total mass is $O(n^{-1/2})$ by the first moment. For integer $1\le r\le n$, let $\rho=1-1/r$. Couple two fair input vectors with independent coordinate pairs of correlation $\rho$. By expansion in characters, $1-\mathbb E\rho^{|S|}$ for any sign spectrum equals twice its probability of changing under this coupling. A change of the product needs a change of at least one majority. Consequently
$$
 (1-e^{-1})\Pr_{g_\varepsilon}(|S|\ge r)
       \le 2\sum_d W_d (1-\rho^d)
       \le 2\sum_d W_d\min(1,d/r)=O(r^{-1/2}).
$$
The last estimate splits the sum at $r$ and $n/2$. Entropy is at most $\log_2(n+1)+\mathbb E\log_2\binom n{|S|}$. The bound $\ln\binom n d\le d\ln(en/d)=\int_0^d\ln(n/t)\,dt$ and the tail estimate give $O(\sqrt n)$ by integration against $t^{-1/2}$ on $(0,n]$. This proves $H(f_\varepsilon)/I(f_\varepsilon)=O(1)$.

## A coefficient lower bound

Now choose $\varepsilon$ uniformly and independently of the inputs. Let $\alpha_d$ denote the Fourier coefficient of $M$ at any particular label of size $d$. For odd $d=2j+1$,
$$
     \alpha_{2j+1}=(-1)^j u_k\prod_{i=1}^j\frac{2i-1}{n-2i},
$$
by the tie formula in ORDER. Take a fixed even label $T$ of size $m=2l+2\le n$. Expanding the product and averaging over the signs $\varepsilon$ outside $T$ leaves
$$
 P_T(\varepsilon)=\mathbb E[\widehat g_\varepsilon(T)\mid\varepsilon_T]
     =\sum_{B\subseteq T,\ |B|\ {\rm odd}}\alpha_{|B|}
                          \alpha_{m-|B|}\chi_B(\varepsilon).
$$
Here $\chi_B$ denotes the product of signs in $B$. The linear part has norm $D=\sqrt m|\alpha_1\alpha_{m-1}|$ in $L^2$. Each part of degree $2j+1$, $0\le j\le l$, has norm at most $D$. In fact
$$
 \left|\frac{\alpha_{2j+1}\alpha_{2l-2j+1}}
                {\alpha_1\alpha_{2l+1}}\right|
 \le\frac{\prod_{i=1}^j(2i-1)}{\prod_{i=l-j+1}^l(2i-1)}
 =\frac{\binom lj}{\binom{2l}{2j}} .
$$
The omitted factor is a product of ratios $(n-2(l-j+i))/(n-2i)\le1$. The squared norm ratio is bounded by
$$
 \frac{\binom{2l+2}{2j+1}}{2l+2}
   \frac{\binom lj^2}{\binom{2l}{2j}^2}
 \le\frac{2l+1}{(2j+1)(2l-2j+1)}\le1
$$
using $\binom lj^2\le\binom{2l}{2j}$.

The linear part has mean absolute value at least $D/\sqrt3$ by its fourth moment at most $3D^4$ (expand independent signs) and interpolation. Apply to $P_T$ the noise operator multiplying each coefficient of degree $d$ by $2^{-d}$. It contracts $L^1$ by conditional expectation and the contribution of degrees at least three after the operation has norm in $L^2$ at most $D\sqrt{\sum_{j\ge1}4^{-2j-1}}=D/\sqrt{60}$. Hence
$$
  \mathbb E_\varepsilon|\widehat g_\varepsilon(T)|
   \ \ge\ \|P_T\|_1\ \ge\
         D\left(\frac1{2\sqrt3}-\frac1{\sqrt{60}}\right)> D/8 .
$$
## Summing

Use only deletions of data bits from nonempty even $T$, with both states of the selector. At the upper label the coefficient magnitude is $|\widehat g_\varepsilon(T)|/2$ and at the lower it is $|\alpha_{m-1}|/2$. With $d=m-1$ this yields
$$
 \mathbb E_\varepsilon \mathcal A(f_\varepsilon)
 \ge\frac{u_k}{16}\sum_{d<n,\ d\ {\rm odd}}
                   \sqrt{d+1}(n-d) W_d
 \gtrsim I(M)\ln n .
$$
Indeed $m\binom nm=(n-d)\binom nd$ and the terms up to $n/2$ bound a harmonic sum from below. Some deterministic $\varepsilon$ attains at least the average. This is an existence argument. It does not require the finite examples to identify the maximizing vectors or a uniform large contribution for every $\varepsilon$.
