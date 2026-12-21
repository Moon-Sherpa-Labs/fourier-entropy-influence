# A uniform bound at one information scale

Use natural logs, $p_S=\widehat f(S)^2$, $S\sim p$, $Y=-\ln p_S$, $d=|S|$, $I=\mathbb E d$. This note gives unconditional estimates on the [parity cap](PARITY.md) and all three [mean counts](DIMENSION.md). They leave a slowly growing factor.

## 1. An estimate for any scale

For $s\ge0$ and $t>\max(1,s)$ let $x=x_s(t)>1$ be the unique solution
$$
            x(2\ln x+s)=t,\qquad b_s(t)=2\ln x+s=t/x .
$$
The [restriction estimate](../lattice/RANGE.md) for signs gives
$$
    \mathbb E\mathbf1_{d>0}[Y-2d\ln d]_+\le K I ,
     \qquad K=1/2+8+4+5/e < 15 .                                \tag{1}
$$
Specifically the final real-valued version with height one has zero edge correction because every half-difference is $0,\pm1$. Equivalently delete the height term $m\ln4$ from the induction there, whose one-bit sign case has nonempty coefficient square either zero or one. The weaker integer constant $16$ also suffices.

For nonempty labels,
$$
 \min(t,Y+s d)\le [Y-2d\ln d]_+ + b_s(t)d.
$$
Indeed for $d\le x$ use $2\ln d+s\le b_s(t)$ and for $d>x$ use $t<b_s(t)d$. Thus
$$
 \boxed{\begin{aligned}
  \mathbb E\mathbf1_{d>0}\min(t,Y+s d)&\le [K+b_s(t)]I,\\
  \Pr(Y+s d\ge t)&\le
       \left[\frac{K+b_s(t)}{t}+\frac1{e^t-1}\right]I .
 \end{aligned}}                                                   \tag{2}
$$
For the empty label in the second line, if $0<p_\varnothing\le e^{-t}$ then $p_\varnothing\le(1-p_\varnothing)/(e^t-1)\le I/(e^t-1)$. Zero probabilities are never sampled.

For fixed $s$,
$$
             b_s(t)=2\ln t-2\ln\ln t+s-2\ln2+o(1)                 \tag{3}
$$
as $t\to\infty$. To see this, $b=2\ln t-2\ln b+s$ and $b\to\infty$, so first $b/(2\ln t)\to1$ and then (3). The function $b_s(t)/t=1/x_s(t)$ decreases with $t$.

## 2. Consequence for the cap and for a narrow window

For every $t>1$,
$$
 \sum_S\min(p_S,e^{-t})
       \le\frac{K+b_0(t)}t I+e^{-t}.                           \tag{4}
$$
For nonempty labels with $p_S\le1/e$, the left summand times $t$ is at most $p_S\min(t,Y)$ by monotonicity of $p\ln(1/p)$ there. For a nonempty atom above $1/e$ and $t\ge2$, use its degree charge $b_0(t)d p_S$ directly. It is at least $b_0(t)/e$ and covers $t e^{-t}$ since $b_0(2)>1$ and $t e^{1-t}\le1$. For $1<t<2$ any such atom already gives $KI/t>1$. This leaves at most $e^{-t}$ for the empty label.

For $B(f)$ of PARITY take $t=2\ln(n/I)$ when $0<I<2\ln n$, so $a_f^2\le e^{-t}$ and $e^{-t}/I\le1/n$. If $I\ge2\ln n$ use $B\le1$. By (3), (4), and monotonicity of $(K+b_0(t))/t$ at the lower endpoint $t=2\ln(n/(2\ln n))$,
$$
      \max_f \frac{2\ln n}{I} B(f)
       \le 2\ln\ln n-2\ln\ln\ln n+K+o(1).                        \tag{5}
$$
This is a uniform estimate in dimension $n$ for the capped quantity. It does not assert the same upper bound on $H/I$ for signs of that dimension.

In the balanced window of PARITY §2 the empty label has zero mass. Hence (2) gives
$$
                 I\ge\frac{(1-\epsilon)L}{K+b_0(L)}
                    =(1+o(1))\frac{L}{2\ln L}.                   \tag{6}
$$
The missing strengthening is to replace the denominator in the first expression by a constant for one admissible sequence.

## 3. Consequence for conditional mean counts

In each row of DIMENSION let $v$ be the total weighted mass. Use $s=0$ in rows 1 and 3 and the specified $s$ in row 2. In every row $v\ge p_S e^{-sd}$ by using the actual label. If $Y+sd<t$ then the conditional mean $z$ is at most $e^t\mathbb E_B|B\cap P|$ since all multipliers are bounded by one. Drop the event for this upper bound and average to get $\alpha e^t I$. On the complementary event use $z\le |P|$. Importantly this event depends only on $S$, so averaging the latter cost gives $\alpha n\Pr(Y+sd\ge t)$. Consequently
$$
 \boxed{\displaystyle
     \frac{J_n(f)}{\alpha n I(f)}
          \le\frac{K+b_s(t)}t+\frac1{e^t-1}+\frac{e^t}n .}       \tag{7}
$$
For fixed $s$ and $t=\ln n-2\ln\ln n$ this yields
$$
 \limsup_{n\to\infty}\left[
       \frac{\ln n}{\alpha n}\max_{f:I>0}\frac{J_n(f)}{I(f)}
                       -2\ln\ln n+2\ln\ln\ln n\right]
                                  \le K+s-2\ln2 .                 \tag{8}
$$
In particular for the unmodified completion in row 1, a budget proportional to $n\ln\ln n/\ln n$ suffices to make the cost zero uniformly over signs. The order $n/\ln n$ is necessary by DIMENSION §3. A matching upper estimate of that order even in row 1 is not established. In row 3 such an upper estimate would prove universal FEI.
