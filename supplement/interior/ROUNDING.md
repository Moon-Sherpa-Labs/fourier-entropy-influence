# Rounding near a sign with a dimension-uniform retention estimate

Use the positive formula of [BALL](BALL.md). For any real table $f$ with $|f|\le1$ define $Y_f(q)$ by the right side of BALL (2), **including at $q=0$**, and write
$$
       \mathcal Z(f)=Q^{-1}\int_0^Q Y_f(q)\,dq,\qquad Q=2/3.
$$
On signs this is exactly $Z_f^0$. For general real tables it is a nonnegative extension by definition. In particular $Y_f(0)$ need not be zero. No sign identity involving $I$ or $\mathcal D$ is presumed for arbitrary tables. Use fair squared derivative energy $I(f)=\sum_S |S|\widehat f(S)^2$.

**Stability.** For any two such tables $f,g$ on $n\ge1$ inputs put $h=f-g$, $D=n\|h\|_2^2$, $T=n\mathbb E|h|$ and $M=\min(I(f),I(g))$. Uniformly for $0\le q\le Q$,
$$
 \boxed{\displaystyle
 |\sqrt{Y_f(q)}-\sqrt{Y_g(q)}|
 \le \sqrt D+\sqrt{\,2T+D(2/3+\ln3)+D\ln(1+M/D)\,}.}             \tag{1}
$$
The same bound holds with $\mathcal Z$ in place of $Y$. The right side is defined as zero at $D=0$. Importantly there is no $\ln n$ multiplying $D$ when $M/D$ is bounded. The degree of the exterior label enters the proof.

## 1. The scalar estimate

Set $K(a,b)=|b|\sqrt{\Omega(a/b)}$ for $b\ne0$, with $K(a,0)=0$. The extension is continuous by the logarithmic bound of BALL. For fixed $b$ it is 1-Lipschitz in $a$. In fact write $\omega(t)=\Omega(\sqrt t)$. It is increasing and concave, $\omega(0)=0$ and $\omega(t)\le t$. At positive $t$, $0\le\omega'(t)\le\omega(t)/t$, so
$$
    |\partial_a K|=\frac{\sqrt t\,\omega'(t)}{\sqrt{\omega(t)}}
              \le\sqrt{\omega(t)/t}\le1,\qquad t=a^2/b^2 .
$$
For fixed $a$, $K$ is increasing as a function of $|b|$ since $\omega(t)/t$ is decreasing in $t$. Also $K(a,b)/|b|$ decreases in $|b|$, giving subadditivity on nonnegative $b$ by multiplying that inequality by each summand and adding. The triangle inequality and evenness therefore imply
$$
   |K(a,b)-K(a',b')|\le |a-a'|+K(a',b-b') .                      \tag{2}
$$
Take $a'$ from the table with smaller energy, relabeling if necessary.

## 2. Estimating all the marked terms together

Use the sum of measures over all $i,T$ and exterior biases with weights $u_T$. The square root of $Y$ is the $L^2$ norm of $K(a,b)$ on this space. For the first term of (2) the squared norm is at most $D$ by Parseval applied on each exterior to $h$ averaged over bit $i$, then averaging the other biases. For the second term put $z=b-b'=\partial_{T+i} h$ and $a'=a_g$ assuming $I(g)=M$. By BALL (1),
$$
    K(a',z)^2\le z^2[2/3+\ln(1+(a')^2/z^2)] .
$$
Use zero at $z=0$. The integral of $z^2$ is $I(h)\le D$. On the empty label $|a'|\le1$, so the logarithmic part is at most $2|z|$ since $\ln(1+t^2)\le 2t$ for $t\ge0$. The integral of this bound on empty labels is at most $2T$ by the triangle inequality applied to the mean half-difference.

For $T\ne\emptyset$, $q>0$, put $w=|T|/(nq)$. Use
$$
   \ln(1+(a')^2/z^2)\le
                \ln(1+w(a')^2/z^2)+\ln(1+1/w).
$$
The two integrals needed for log concavity are
$$
     \int_{T\ne\emptyset} w(a')^2\le M,\qquad
     \int_{T\ne\emptyset} z^2/w\le 2D .                           \tag{3}
$$
Here and below the measure already includes the $u_T$ factors. To check (3), for any exterior table with fair coefficients $c_S$ the expected biased mass at $T$ is
$\sum_{S\supseteq T} c_S^2 q^{|T|}(1-q)^{|S|-|T|}$. This follows by expanding a derivative and using independence and symmetry. Thus each fair exterior label is thinned independently. For $a'$ this gives exactly
$\sum_S(n-|S|)|S|\widehat g(S)^2/n$ for the first integral. For $z$ a label of $h$ of degree $s\ge1$ occurs for $s$ marks with exterior count $L\sim{\rm Bin}(s-1,q)$. Its weight multiplier is at most
$$
    nqs\ \mathbb E[\mathbf1_{\{L>0\}}/L]
      \le 2nqs\ \mathbb E[1/(1+L)]
      =2n[1-(1-q)^s]\le 2n ,
$$
where the indicator quotient is zero at zero. The binomial identity follows by integrating $(1-q+qt)^{s-1}$ for $0\le t\le1$. This proves (3).

For mass $m=\int_{T\ne\emptyset}z^2\le D$, Jensen bounds the integral of the logarithmic part there by $m\ln(1+M/m)+m\ln(1+2D/m)$, at most $D\ln(1+M/D)+D\ln3$ by monotonicity. The estimate is trivial at $m=0$, including $q=0$. The norm triangle inequality now proves (1), and averaging over $q$ as part of the measure gives the same estimate for the root of $\mathcal Z$.

## 3. Consequence for arbitrary rounding

For $n=d^2$, let $g$ be bounded by one and $b$ any sign agreeing on the saturated inputs. Suppose the unsaturated fraction is at most $p_d$ and $I(b)\le d+2(n-d)p_d$, as in the [amplitude test](../leveled/LIMITS.md) with heavy edge tolerance below two. Then $D\le4np_d$ and $T\le2np_d$. If $d p_d\to0$, (1) gives
$$
     \sup_{0\le q\le Q}\big|\sqrt{Y_b(q)/d}-\sqrt{Y_g(q)/d}\big|
          +\big|\sqrt{\mathcal Z(b)/d}-\sqrt{\mathcal Z(g)/d}\big|
            \longrightarrow 0 .                                 \tag{4}
$$
Indeed $(D/d)\ln(1+M/D)\to0$ uniformly under these bounds. There is no need to preserve maximum sensitivity or balance. The statement concerns square roots. An absolute error on the normalized quantities themselves also tends to zero whenever one side is bounded. This holds for the signs conditionally on $C<\infty$ by BALL (3).

## 4. The order of the exceptional fraction is necessary for arbitrary completions

Use sufficiently large $d$, $n=d^2$, $k=\lceil\log_2 d\rceil$, $\delta=2^{-k}$, and $m=\lceil\sqrt d\rceil$. Let $\chi$ be parity on $d$ light directions. On $k$ other bits let $B$ indicate all positive signs. Take
$$
             g=\chi(1-B/m),\qquad b_0=\chi,\qquad
             b_1=\chi[1+B(\ell-1)]
$$
where $\ell$ is the product of $h=\lfloor(n-d-k)/2\rfloor$ disjoint copies of the two-input sign negative at $(-1,-1)$. All three have mean zero. The table $g$ has grid spacing $1/m$, exceptional fraction $\delta$, zero light-edge cost, heavy differences and amplitude changes at most $1/m$, and vertex cost at most $k/m\le d/m$. These meet the other amplitude conditions at tolerance $1/m$, with the original mass tolerance relaxed to $\delta\asymp1/d$. Both signs agree on the saturated inputs. The alternative completion can disagree with the sign of a nonzero unsaturated value. This is a test of **arbitrary** completion.

For a product of signs on disjoint inputs $Y$ adds, because the label law at each bias is a product, $G$ and $\mathcal D$ add and the fair influences add. Parity has $Y=0$ by the projection calculation. Thus $Y_{b_0}=0$. For $b_1$ use the product identity to remove $\chi$. For each marked data site $i$, keep the exterior labels that include its paired site $j$ and a nonempty set of controls. Since the data label contains $j$, the subtraction in $\ell-1$ contributes zero, as required by [the corrected comparison](OBSTRUCTION.md). In the two-bit pair, $|a|=|b|=1/2$ for this exterior derivative. The labels on all remaining pairs contribute the sum of squared amplitudes one by Parseval. The mean $u_j$ is $q$. The sum of control squared amplitudes on nonempty labels averages to $\delta[1-(1-q/2)^k]$ as in OBSTRUCTION §2. Independence and homogeneity give directly
$$
    Y_{b_1}(q)\ge\delta[1-(1-q/2)^k]\, 2h q\,\Omega(1)/4 .
$$
This avoids the unsupported stronger intermediate comparison with the whole $Y_\ell(q)$ in a preliminary argument. The interval $1/3\le q\le2/3$ thus gives $\mathcal Z(b_1)\ge c d$ for a numerical $c>0$ independent of sufficiently large $d$. By contrast $D=n\delta/m^2=O(1)$ and $T=n\delta/m=O(\sqrt d)$ for $g-b_0$, so (1) gives $\mathcal Z(g)=o(d)$. Therefore (4) can fail at order $1/d$ even with the other stated grid, edge and balance requirements. This example does not dispute a rule requiring nearest-sign rounding.
