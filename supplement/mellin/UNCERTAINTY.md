# A one-nat loss independent of the number of layers

With [the definitions of LAYERS](LAYERS.md), write $Y=\tfrac12\ln U$ and $P=\mathbb E_T p_T$. The following inequality holds for every finite dimension:
$$
 \boxed{\quad
        F(g)+2\mathsf I(S;T)=H(P)+B+\mathsf I(S;T)
                             \le L(g)+1.\quad}                   \tag{1}
$$
One can keep a nonnegative deficit given explicitly in §2. No finite FEI constant is used. In particular the same absolute error holds for $g^{\otimes m}$, with the common phase for that product. Separate phases on the individual copies need a different argument.

## 1. Fourier conjugacy in the log level

For real $y$ put
$$
   \Gamma_S(y)=\sqrt2\,e^y\ \widehat{\mathbf1_{\{g>e^y\}}}(S).
$$
Its squared modulus is the joint density of $(S,Y)$ with counting measure on $S$. For the unitary real-line Fourier transform with kernel $e^{ity}/\sqrt{2\pi}$,
$$
       \mathcal F\Gamma_S(t)
       =\frac{\widehat{\psi_t}(S)}{\sqrt\pi(1+it)}.
$$
Indeed the integral of $e^{(1+it)y}$ up to $\ln g(x)$ gives $g(x)^{1+it}/(1+it)$ at a positive entry and zero at a zero entry. Thus $|\mathcal F\Gamma_S(t)|^2$ is the other joint density $(S,T)$. Each of the two squared norms at a label is $P(S)$ by [LAYERS (2)](LAYERS.md). No joint observation of $Y,T$ is assumed.

For a positive-mass label let $\gamma=\Gamma_S/\sqrt{P(S)}$ and $b=\mathcal F\gamma$. Their squared moduli are the two conditional densities. The differential entropies $h_{\rm diff}$ are finite. The first amplitude is a piecewise constant times $e^y$ and vanishes above a finite cutoff, while $b=O((1+|t|)^{-1})$. We use the inequality
$$
                h_{\rm diff}(|\gamma|^2)+h_{\rm diff}(|b|^2)
                                    \ge \ln(2\pi).                 \tag{2}
$$
Here is a proof with the needed normalization. Set zero powers multiplied by a zero amplitude to zero. With a bilinear pairing, take
$$
   G(z)=\int_{\mathbb R}\overline b(t)|b(t)|^z
                 \mathcal F(\gamma|\gamma|^z)(t)\,dt
                          \qquad(0\le\Re z\le1).
$$
Both analytic vector families are uniformly bounded in $L^2$ on the strip, and extend in $L^2$ slightly to either side by the preceding decay bounds. This follows by dominated convergence, bounding powers of absolute logs near zero by arbitrarily small negative powers. The real-line transform preserves the $L^2$ norm. To recall the needed identity for integrable square-integrable functions, weight the transform norm by $e^{-\epsilon t^2/2}$ and integrate first in $t$. The result is the inner product of the function with its convolution by the density of a centered normal of variance $\epsilon$. The Gaussian transform follows by differentiation and integration by parts. Translation continuity in $L^2$ gives the norm squared in the limit, and monotone convergence on the transform side gives the identity. Polarization gives cross inner products.

On $\Re z=0$, Cauchy–Schwarz gives $|G|\le1$. On $\Re z=1$ both inputs have $L^1$ norm one, so $|G|\le(2\pi)^{-1/2}$. The strip maximum principle yields $|G(x)|\le(2\pi)^{-x/2}$ for $0<x<1$ by multiplying by $(2\pi)^{z/2}\exp(\epsilon(z^2-1))$ on growing rectangles and taking $\epsilon\downarrow0$. Now $G(0)=1$ and
$$
 \Re G'(0)=\int |b|^2\ln |b|+\int |\gamma|^2\ln|\gamma|
                       \le-\tfrac12\ln(2\pi).
$$
This proves (2) without a sharp real-line uncertainty constant.

## 2. Information balance

Let $D$ be the average of the left side of (2) minus $\ln(2\pi)$ over labels. Given each possible $X=x$, $Y$ is distributed as $\ln g(x)$ minus an exponential random variable of rate two. Hence
$$
 h_{\rm diff}(Y\mid X)=1-\ln2,\quad
 h_{\rm diff}(Y)=1-\ln2+\mathsf I(X;Y),\quad
 h_{\rm diff}(T)=\ln(4\pi).
$$
The last calculation follows by $t=\tan\theta$ with $\theta$ uniform on $(-\pi/2,\pi/2)$. The mean of $\ln\cos\theta$ is $-\ln2$ by the double-angle formula and integrability at both endpoints.

Substituting the two conditional entropies given the label into the definition of $D$ gives
$$
     \mathsf I(S;Y)+\mathsf I(S;T)=1+\mathsf I(X;Y)-D.
$$
The change $Y=\tfrac12\ln U$ preserves the relevant mutual informations. Thus (3) of LAYERS gives the exact identity
$$
           L(g)+1-F(g)=2\mathsf I(S;T)+D .                        \tag{3}
$$
This proves (1). In particular
$$
  \mathbb E_T {\rm KL}(p_T\Vert P)=\mathsf I(S;T)
                    \le1+\mathsf I(X;Y).
$$
A finite alphabet for the distinct levels suffices for $\mathsf I(X;Y)$ but is unnecessary for the error in (1).

## 3. Consequence for the problem

Over all nonnegative $g$ of unit squared norm, the least nonnegative $K$ such that
$$
              H(P)+B+\mathsf I(S;T)\le KJ+1                      \tag{4}
$$
is exactly the optimal Boolean ratio, permitting infinity. For the upper implication apply the indicator inequality to $L(g)$ and use (1). For the reverse implication take $g$ to be the normalized indicator of a set raised to an independent product power. The phase is global, its information is zero, and after division by the number of copies the additive constant vanishes. Apply the indicator identity again. The same is true with the mutual information term deleted from (4). The open step is to obtain a dimension-independent coefficient directly, without assuming the indicator inequality.
