# The limiting law of the spectral degree

Use the signs $B_N$ of [TRIPLES](TRIPLES.md) with the longer word length and template choices of [APPROXIMATION](APPROXIMATION.md). Write $L=\ln N$, $a=3/\ln2$, $m=\lfloor zL/I\rfloor$ for fixed $z>0$ and fixed nonconstant seed $f$ of influence $I$. The Fourier degree $d_N=|S|$ under $P_S=\widehat B_N(S)^2$ satisfies
$$
       d_N/L\ \xrightarrow{\rm law}\ z+(a/2)J,\qquad
              \Pr(J=j)=2^{-j}\quad(j=1,2,\ldots).                  \tag{1}
$$
Its mean converges to $z+a$ by [the direct count](TRIPLES.md). Since $\mathbb E J=2$, no mean escapes to a tail of the degree distribution. We will use both conclusions in [SPECTRUM](SPECTRUM.md).

## 1. A noise test

At $\rho=e^{-s/L}$, $s\ge0$, couple two inputs by independent flips of probability $(1-\rho)/2$. By orthogonality, the output correlation is $\sum P_S \rho^{|S|}=\mathbb E e^{-s d_N/L}$. Section 4 of APPROXIMATION permits computation in the experiment with $M=2N(N-1)(N-2)$ independent signed indices, with $o(1)$ error. In that experiment every word and its noisy version are independent of all the data. The probability of a tied largest word at either time is $o(1)$ by union bound. If different indices win, the conditional output correlation has magnitude at most $|\mathbb E f|^{2m}\to0$. At the same index, the correlation is
$$
                   \left(\sum_T \widehat f(T)^2 \rho^{|T|}\right)^m
                    \ \longrightarrow\ e^{-sz}.
$$
Indeed the finite seed's inner sum is $1-sI/L+O_f(L^{-2})$ at fixed $s$. The orientation cancels at the same index.

## 2. The same index at the two times

Represent the ranks of each word by a uniform number $U$ in $[0,1]$ with zero digit for a positive bit and one digit for a negative one. Extend with further independent fair bits, coupled with the same noise level between the two times. This changes the winner only on tied finite words and we now seek the minimum. Let $V$ be the rank at the other time for the same signed index. For fixed bounded $x,y\ge0$ we have
$$
  L_N(x,y)=M\Pr(U\le x/M,\ V\le y/M)
                   \longrightarrow b_s\min(x,y),\qquad b_s=e^{-as/2}. \tag{2}
$$
For a fixed rectangle $[0,A]^2$ choose $h=\lfloor\log_2 M\rfloor-c$ where $c$ is a fixed integer large enough that $M/2^h>A$. Both ranks must begin with $h$ zero digits, of probability $2^{-h}[(1+\rho)/2]^h$. On these prefixes, the rescaled remaining ranks are again uniform and their mean absolute difference is at most $(1-\rho)/2$ by summing the digit weights. Their joint distribution function differs uniformly from that of equal uniforms by $o(1)$, by removing a strip of width $\sqrt{1-\rho}$ around a threshold and applying Markov, with the identical case immediate. Multiplying by the bounded factor $M/2^h$ cancels the rescaling of the two thresholds. Finally $h/L\to a$ and $[(1+\rho)/2]^h\to b_s$. This proves (2) uniformly on the rectangle.

Restrict both minimum ranks to $[0,A/M]$. The probability that the same index wins at these ranks is
$$
       \int_{[0,A]^2}
           [1-(x+y-L_N(x,y))/M]^{M-1}\,dL_N(x,y).
$$
Here $dL_N$ is $M$ times the distribution of the scaled pair. The expression follows by choosing the common winner in $M$ ways and requiring all other rank pairs to exceed it in both coordinates. On the rectangle the integrand converges uniformly to $\exp[-x-y+b_s\min(x,y)]$. The finite measures converge on rectangular increments by (2), with bounded total mass. Approximating the continuous limiting integrand uniformly by constants on a finite grid therefore gives the limit $b_s\int_0^A e^{-(2-b_s)x}\,dx$. The probability either minimum exceeds $A/M$ is at most $2e^{-A}$ for $M>A$. Letting $A\to\infty$ gives probability $b_s/(2-b_s)$.

## 3. Concluding the distributional limit

Combining the last two sections, the limiting transform is
$$
       e^{-sz}\frac{e^{-as/2}}{2-e^{-as/2}}
                    =\sum_{j\ge1}2^{-j}e^{-s(z+aj/2)} .
$$
For completeness it suffices to use nonnegative integer $s$. This proves convergence of polynomial expectations for the variables $e^{-d_N/L}\in[0,1]$. Every continuous function there can be uniformly approximated by polynomials, for example its degree-$m'$ Bernstein averages since the averaging binomial fraction has variance at most $1/(4m')$ and the function is uniformly continuous. Thus the exponentiated variables converge in distribution. The proposed limit has no mass at zero. Approximating fixed-threshold indicators at continuity points with continuous upper and lower functions proves (1).

For nonnegative variables, distributional convergence with convergence of the first moment implies uniform control of the first-moment tails here. Indeed expectations of $\min(d_N/L,A)$ converge by bounded continuous approximation. Subtract from the first moment and send $A\to\infty$, then use $x\mathbf1_{\{x>2A\}}\le2(x-A)_+$. This implication uses the separate proof of the mean limit.
