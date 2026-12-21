# Continued check of the symmetric proof

The [multiple-transition argument](../radial/TRANSITIONS.md) is unchanged. For a symmetric sign $f$ let $v$ denote the probability of a nonempty Fourier label and $v_r$ the corresponding probability for each threshold at an actual transition. With $h$ binary entropy in nats, $M(f)=\mathbb E[n h(|S|/n)]$ and $Z_\lambda=\sum_{s\ne\emptyset}e^{-\lambda n h(|s|/n)}$, the identity there is
$$
 H_{\rm nat}(f)=h(v)+\sum_r(v_r\ln Z_\lambda+\lambda M(f_r))
          - C_V\ln Z_\lambda-\lambda C_M-\mathcal D_\lambda(f).
$$
Here $C_V=\sum v_r-v$ and $C_M=\sum M(f_r)-M(f)$ are the nonnegative expected cancellation terms proved there by counting pairs of separating transitions on independent endpoints and even-step walk endpoints. The divergence $\mathcal D_\lambda$ is the mass $v$ times the conditional relative entropy to the law proportional to those exponential weights. Zero variance uses zero terms. For $\lambda\ge0$ the resulting inequality, with $R_\lambda(t)=t(1+\ln Z_\lambda-\ln t)$ and $R_\lambda(0)=0$, is
$$
 H_{\rm nat}(f)\le\sum_r [R_\lambda(v_r)+\lambda M(f_r)]
                    -\lambda C_M-\mathcal D_\lambda(f).
$$
Indeed $Z_\lambda\ge1$, $h(v)\le v(1-\ln v)$, and $R_\lambda$ is increasing with decreasing ratio to its argument on $(0,1]$. Scaling the $v_r$ proportionally to sum to $v$ proves the inequality even if their original sum exceeds one. The bound uses the **same** $\lambda$ for the entire profile. The two prices below are the whole-profile upper bounds of [SYMMETRIC §§1–2](../radial/SYMMETRIC.md). No pointwise inequality between Fourier spectra is used.

## 1. A second integer computation of all finite comparisons

The [integer computation](radial_cert.py) produces the [decisions](radial-switches.txt) with a separate logarithm algorithm and shell computation.

Divide the two margins by $\ln2$ and work in bits. Let $N=2^n$, $u=\sum_{j\le r}\binom nj$, $v=4u(N-u)$, $i=2(n-r)\binom nr N$. Thus $v,i$ in this paragraph are scaled by $N^2$. For $S=2^{42}$, use the integer upper bound
$$
     c=\left\lceil S/\left(\sum_{j=1}^{51}\frac1{j2^j}\right)\right\rceil
               \ge S/\ln2 .
$$
Let $\ell$ be a lower bound on $S\log_2(v/N^2)$, $Z$ an upper bound on $S\log_2 Z_1$, and $P$ an upper bound on $SN^2 M(f_r)/\ln2$. Then integer lower margins, scaled by $SN^2$, are
$$
         X_r=4iS-v(c+nS-\ell),\qquad
         Y_r=4iS-P-v(c+Z-\ell).
$$
For $n>80$ use $Z_1\le n$ and the threshold estimate of [WALK](../radial/WALK.md), giving the upper price $2iS+\lceil8i(c-S)(r+1)(n-r-1)/n^2\rceil$. Otherwise compute $Z_1$ as a rational and use the exact integer shell weights. In place of the alternating sum use the coefficient recurrence for $G=(1-z)^{d-1}(1+z)^{n-d}$,
$$
 (r+1)G_{r+1}=(n+1-2d)G_r-(n-r)G_{r-1}.
$$
It follows by multiplying $G'$ by $1-z^2$. For $G_{-1}=0$, $G_0=1$, the weight at degree $d$ is $4\binom nd G_r^2$ in units $1/N^2$. The sums of weights and degree times weights must equal $v$ and $i$. The price per such weight is bounded by rounding up
$S\log_2(n^n/(d^d(n-d)^{n-d}))$, using $0^0=1$.

The repeated-squaring log enclosure first writes the positive input as $2^a x$ with $1\le x<2$, rounding $x$ in the requested direction to a multiple of $2^{-94}$. At each step set $d=\mathbf1_{\{x^2\ge2\}}$ and replace $(a,x)$ by $(2a+d,x^2/2^d)$, again rounding $x$ in that direction. Before rounding, $a+\log_2 x$ has doubled. Rounding preserves the direction and $1\le x\le2$. Thus after 42 steps $a$ is a lower bound when rounding down, and $a+\mathbf1_{\{x>1\}}$ is an upper bound when rounding up. The binary choices need not agree between the runs.

At each $n$ the first successful $t$ satisfies **both**
$$
    X_j\ge0\quad(j<t),\qquad
    Y_r\ge2\sum_{j<t}(-Y_j)_+\quad(r\ge t).
$$
The factor two allows both occurrences of a reflected threshold. A negative prefix $X_j$ excludes every larger prefix. A switch passing these integer tests is sufficient. No necessity is claimed. [All 1,023 decisions](radial.txt) agree with both the original integer ledger and the earlier decimal decisions. The finite computation covers 262,144 reflected threshold representatives. The comparison test separately checks the enclosure routine by direct powering on 4,800 small rational inputs and precisions.

## 2. The large-dimension ratio



Here $v=N-u$, $W=(n-r)\binom nr$, $B=\max_j\binom nj$. The unscaled threshold quantities are $V=4uv/N^2$ and $I=2W/N$. With $b_j=\binom nj$, the sum over pairs across the cut is
$$
 T=\sum_{j\le r<k}(k-j)b_j b_k=NW/2.
$$
Indeed $\sum_{j\le r}(n-2j)b_j=W$ by telescoping, so the low first moment is $(nu-W)/2$ and the high one is $(nv+W)/2$. Multiply the second by $u$ and subtract the first times $v$. An intermediate expression giving $n2^{n-1}u$ is false.

The separating midpoint is $r+1/2$. On either side the distances start at $1/2$ and increase by one. Packing a mass $a=Bq+t$ with $0\le t<B$ at the nearest positions **minimizes** its distance sum, since any mass farther out can be moved into a vacancy closer in. The minimum is at least
$$
           B q^2/2+t(q+1/2)=a^2/(2B)+t(B-t)/(2B).
$$
Thus $NW/2=T\ge vu^2/(2B)+uv^2/(2B)=Nuv/(2B)$, proving $uv\le WB$. The response used the wrong midpoint and direction and claimed $T\le WB$. At $n=3,r=1$, $u=v=4,W=6,B=3,T=24$, whereas the intermediate candidate is 48 and $WB=18$. Also $\sum_{t=1}^m(t-1/2)=m^2/2$.

For even $n$, the normalized peak $B/N$ has successive ratio $(n+1)/(n+2)$ on increasing $n$ by two. Starting at zero, $B^2(3n+2)\le2N^2$ by $(n+2)^2(3n+2)-(n+1)^2(3n+8)=n$. The normalized peak for odd $n$ equals that at $n+1$. The response's uniform bound $9/16$ on the squared ratio fails from four to six and its odd ratio bound fails at five. Finally
$$
        V/I=2uv/(NW)\le2B/N\le\sqrt{8/(3n+2)}<1.64/\sqrt n .
$$
For the other estimate, $W\ge(n-2r)u$ directly from the telescoping identity and $v\le N$, giving $V/I\le2/(n-2r)$. The response's alternative $B\le N/(n-2r)$ fails at $n=4,r=0$. At $n=1,r=0$ the ratio $V/I$ is one, and at $n=3,r=1$ it is $2/3$. The [integer tests](radial_checks.py) cover 266,241 positions including checks of 72 sums by direct pair enumeration.

This supplies a corrected proof of the ratio lemma in [SYMMETRIC §4](../radial/SYMMETRIC.md). The other ranges and the large-dimension conclusion continue to rely on the written arguments there and the previous rational checks. The bound $H_{\rm bits}\le4I$ is for permutation-invariant truth tables only.
