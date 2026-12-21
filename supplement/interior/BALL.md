# A positive formula for the integrated signed terms

Use [AVERAGING](AVERAGING.md), $Q=2/3$, and write
$$
    Y(q)=\bar F(q)/q-I_0/3,\qquad
    \Omega(r)=\mathbb E_{V\ {\rm uniform\ on}\ B^3}
                \ln\left(\frac{|V+r e_1|^2}{|V|^2}\right)
$$
where $B^3$ is the solid Euclidean unit ball. Use Lebesgue probability on the ball. For $r\ge0$,
$$
  \boxed{\begin{aligned}
     r\Omega'(r)&=\Gamma_{\rm unif}(r,1),\\
     \ln(1+r^2)&\le\Omega(r)\le
             \min\{r^2,\ \ln(3/5+r^2)+2/3\}.
  \end{aligned}}                                                  \tag{1}
$$
The extension to all real $r$ is even. The function of $r^2$ is increasing and concave. With $a=b_T|_{x_i=0}$ and $b=b_{T+i}$ as functions of the exterior biases, we have
$$
 \boxed{\displaystyle
 Y(q)=\sum_i\mathbb E_{-i}
          \sum_{T\not\ni i:\ b\ne0}u_T b^2\Omega(a/b)\ge0,\qquad
 Z_f(q)=\frac1q\int_0^q Y(s)\,ds .}                              \tag{2}
$$
The representation applies to **all** signs, without a maximality hypothesis. It is an average after integrating out a single live bias at a time. There is no corresponding pointwise assertion about $2A-\Delta$.

## 1. Derivation

The component of $F$ belonging to coordinate $i$ is $E_i+v_i\ln u_i$ at a live coordinate and zero otherwise. For one pair with $b\ne0$ divide this contribution by $u_T b^2$ and write $x=x_i$, $r=a/b$. It equals
$$
     m\ln m-(r+x)^2\ln(r+x)^2,\qquad m=(r+x)^2+1-x^2 .
$$
For $b=0$ the contribution is zero. The live averaging weight after division by $q$ is $(3/4)\,dx$. At $r=0$ the integral is $1/3$. Subtract this baseline and use the primitive of $1+\ln y$ to get
$$
  \frac34\int_{-1}^1\int_0^{1-x^2}
       \ln\left(\frac{(x+r)^2+t}{x^2+t}\right)dt\,dx .
$$
The slice of the unit ball at first coordinate $x$ has area element $\pi\,dt$ in the squared transverse radius $t$. This proves the formula for $\Omega$. Logarithmic singularities are integrable by polar integration. Since $\sum_T u_T b^2=\pi_i$ and $\mathbb E_{-i}\pi_i=I_i(f)$, the summed baseline is exactly $I_0/3$. The last assertion of (2) follows from $Y'=(2\bar A-\bar\Delta)/q^2$, $Y(0)=0$ and integration by parts.

## 2. The kernel

Differentiating a translated ball integral by the divergence theorem gives
$$
  \Omega'(r)=\frac32\int_{-1}^1 t\ln(1+r^2+2rt)\,dt
       =\frac{3r}{2}\int_{-1}^1\frac{1-t^2}{1+r^2+2rt}\,dt .
$$
One justification is to replace $\ln z$ by $\ln(z+\epsilon)$ in both logs. The boundary derivative then has the displayed second form with $+\epsilon$ in the denominator by integration by parts. On each compact interval the integrals converge uniformly as $\epsilon\downarrow0$ by splitting at $t=-1+\delta$ and using $1+r^2+2rt=(1-r)^2+2r(1+t)$ near $r=1$. The functions converge by local integrability, proving the formula also at $r=1$. The second expression times $r$ equals $\Gamma_{\rm unif}(r,1)$ by the one-coordinate integration by parts in [AVERAGING (1)](AVERAGING.md), applied to $\eta(1+r^2+2rx)$.

The measure $(3/4)(1-t^2)\,dt$ is symmetric and has mass one. Jensen on the reciprocal gives $\Omega'(r)\ge2r/(1+r^2)$, while [BIASES (3)](../curvature/BIASES.md) gives $\Omega'(r)\le2r$. Integrate from zero. Jensen applied to the ball gives the other upper bound since $\mathbb E|V|^2=3/5$ and $\mathbb E\ln|V|^2=-2/3$. For concavity, the derivative with respect to $r^2$ is $\Gamma_{\rm unif}(r,1)/(2r^2)$. It is decreasing on $(0,1)$ by the power series of BIASES. On $(1,\infty)$ it equals $\Gamma_{\rm unif}(1/r,1)/2$, decreasing since that function of $1/r$ is increasing for $0<1/r<1$. To see the latter fact, use the integral for $r\Omega'(r)$ at $0<r<1$ and differentiate $r^2/(1+r^2+2rt)$, which has positive derivative there. Continuity joins the two ranges.

## 3. Bounds relevant to a cutoff

Let $V_2=\sum_S \widehat f(S)^2 |S|(|S|-1)$ for the original fair sign. Then
$$
      0\le Y(q)\le \bar G(q)/q-I_0/3
           \le \min\{C_n I_0,\ 4q V_2\} .                         \tag{3}
$$
The middle step drops the nonnegative dual total correlation. The first upper bound on the right uses [PARITY (1)](../curvature/PARITY.md) and expected influence for a hard restriction.

For the other bound let $g=\partial_i f$ and $h=f|_{x_i=0}$ on the exterior cube with the indicated product biases. They have disjoint support with $|g|+|h|=1$. For nonempty $T$ the sum of $u_T\min(a^2,b^2)$ is at most $\operatorname{Var}(g)$. For the empty term $|a|\le1-\pi_i$ and $|b|\le\pi_i$, so the minimum is at most $\pi_i(1-\pi_i)\le\operatorname{Var}(g)$. By [AVERAGING (1)](AVERAGING.md) and $\Gamma\le2\min(a^2,b^2)$,
$$
   2\bar P(q)\le 4q\sum_i\mathbb E_{-i}\operatorname{Var}(g)
    =4q\sum_{S\ne\emptyset}\widehat f(S)^2 |S|
                            [1-(1-q)^{|S|-1}]\le4q^2 V_2 .
$$
The identity follows by expanding the product-bias mean of $g$ in its original fair coefficients, squaring, then using independence, mean zero and variance $1-q$ for every random bias. Apply the first line of [AVERAGING (3)](AVERAGING.md) and integrate $(\bar G/q)'$ from zero. In particular the error estimate uses a **factorial moment**, which can depend strongly on the dimension.
