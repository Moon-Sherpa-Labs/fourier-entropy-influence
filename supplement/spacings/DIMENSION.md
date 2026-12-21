# Sharp dimension scales for the mean hidden count

Take $0<\alpha<1$, $q=1-\alpha$ as in [MASK](MASK.md). Write $d_B=|B|$, $z=|B\cap P|$, $I=\mathbb E|S|$ and $T=S\setminus P$. Recall $B$ is a fresh independent label before conditioning. All logarithms are natural.

For a positive-mass observation $(P,T)$ consider these three ways to reweight $p_B$, with normalization made separately at each observation.
$$
\begin{array}{c|c|c}
 &\text{multiplier on }p_B &\text{seed cost }L(f)\\ \hline
 1 &\mathbf1_{B\supseteq T}&\ell_f(0)\\
 2 &\mathbf1_{B\supseteq T}\exp[-s z(1-d_B/n)^2],\quad s>0 &\ell_f(s)\\
 3 &\mathbf1_{B\supseteq T}
             \mathbf1_{\{B\setminus P=T\ \text{or}\ d_B\ge n/2\}}
             & H(T\mid P)
\end{array}
$$
Here $\ell$ is the function in [TILT](TILT.md), so the seed cost in row 2 uses the **ordinary** exponential weight $e^{-s z}$. Row 3 imposes exact observed absences on small fresh labels only. In every row the actual label qualifies with positive weight. Let $J_n(f)$ be the expected value of $z$ under the normalized fresh law, averaged over the actual observations. This definition is row-specific. In row 1 it is $\ell'_f(0)$.

For each row separately, using signs on $n$ bits on the left and arbitrary finite signs on the right,
$$
 \boxed{\displaystyle
 \lim_{n\to\infty}\frac{\ln n}{n}
              \max_{f:I>0}\frac{J_n(f)}{I(f)}
              =\alpha\sup_{f:I>0}\frac{L(f)}{I(f)}.}              \tag{1}
$$
This includes infinite right sides and is a limit over all sufficiently large dimensions. The upper comparison works for any law. The lower comparison uses sign closure under products and the parity switch.

## 1. Uniform upper estimate

At an observation let $\nu$ be the normalized fresh law and $v$ the total mass before normalization. The multiplier lies in $[0,1]$. Therefore $\mathrm{KL}(\nu\Vert p)\le\ln(1/v)$. In each row, $v$ is at least the corresponding mass in the seed cost, respectively $W$, $W_s$, or $p_P(T)$. For any $t>0$ the log-sum inequality against the tilted law proportional to $p_B e^{tz}$ gives
$$
 tJ_n(f)\le L(f)+\mathbb E_P\ln\mathbb E_B e^{t|B\cap P|}
      \le L(f)+\ln\mathbb E_B(1-\alpha+\alpha e^t)^{d_B}.
$$
Choose for $n\ge3$
$$
  u_n=\frac{\ln n-\ln\ln n}{n},\qquad
  t_n=\ln\left(1+\frac{e^{u_n}-1}{\alpha}\right).
$$
The chord of the convex function $e^{u_n x}$ on $[0,n]$ bounds the last expectation by $1+I(1/\ln n-1/n)$. Consequently
$$
 \frac{\ln n}{n}\frac{J_n(f)}{I(f)}
 \le \frac{\ln n}{nt_n}
             \left(\frac{L(f)}{I(f)}+\frac1{\ln n}\right),
 \qquad \frac{\ln n}{nt_n}\longrightarrow \alpha .                \tag{2}
$$
In particular the additive error is uniform even for $I\to0$. A fixed additive error before dividing by $I$ would be insufficient.

## 2. Matching lower estimate

Fix a nonconstant seed $f$ on $k$ bits with $L=L(f)>0$. Pick $b>1$ and for each sufficiently large target dimension $n$ put
$$
 r=\lceil\log_2 n\rceil,\quad \delta=2^{-r},\qquad
 m=\lceil b\ln n/L\rceil,\qquad N=n-r .
$$
On $N$ nonselector sites take the product of $m$ copies of $f$ on disjoint blocks, leaving $N-mk$ unused sites, eventually at least one. As in [TILT §2](TILT.md) switch to parity of all $N$ sites on a single word of the $r$ selector bits. Denote the resulting sign by $g$. Because a parity site is unused by the product, the two branches have disjoint spectral supports. In particular
$$
 I(g)=(1-\delta)mI(f)+\delta n,\quad
   1/(2n)<\delta\le1/n,\quad I(g)\sim m I(f).
$$
With probability $(1-\delta)^2=1-o(1)$ the actual label comes from the product component with no selector sites. Restrict the lower calculation to it. All reports then lie on the $m$ seed blocks.

The entire parity branch in the fresh law has probability $\delta$. Its labels have degree at least $N$ and contain every report. Hence their combined weighted mass is $\delta$ in rows 1 and 3, and at least $\delta e^{-s r^2/n}$ in row 2. They have at least the number of hidden nonselector sites in hidden hits. That number divided by $n$ tends to $\alpha$ in probability by the binomial variance.

For the other branch let $U$ be the product of the $m$ seed reference masses whose negative logarithms have mean $L$. Its entire fresh weighted mass is at most $U$ in rows 1 and 3. This uses $mk+r<n/2$ eventually, so in row 3 reports on the seed blocks must match exactly. In row 2 the mass is at most $U\exp(2s(mk+r)^2/n)$ since $z\le d_B\le mk+r$ and $1-(1-d_B/n)^2\le2d_B/n$. The selector factors in each upper bound have total weight at most one. For each fixed seed the law of large numbers gives
$$
             (-\ln U)/\ln n\ \longrightarrow b
                         \quad\text{in probability}.
$$
Thus the nonparity mass divided by the parity mass tends to zero in probability at these observations. The normalized fresh law chooses the parity branch with probability tending to one. Since the difference between $z$ there and the number of hidden nonselectors is at most $r$, and $0\le z/n\le1$, $J_n(g)/n\to\alpha$. This gives the lower limit in (1) at least $\alpha L/(b I(f))$. Send $b\downarrow1$, then take the supremum over finite seeds. Seeds with $L=0$ require no argument.


## 3. Implications and limitations

Row 1 gives the exact coefficient $\alpha\mathcal A(0)$ in the growth of the worst ratio of the unmodified mean count to influence. For a sign exceptional at one input on $k$ bits, the nonempty labels have probability $4/4^k$ each. For nonempty $T$ this gives $W=4\cdot2^{-k-|T|}$, while $W=1$ at the empty set. With $I=2k/2^k$, $\Pr(T\ne\varnothing)=4\cdot2^{-k}(1-(1-q/2)^k)$ and $\mathbb E |T|=qI$, we get
$$
       \ell_f(0)/I=\ln2\left[q+
                2(1-2/k)(1-(1-q/2)^k)\right]\to(2+q)\ln2.
$$
This also strengthens the explicit positive separation in TILT (7). The large-dimension coefficient in row 1 is at least $\alpha(2+q)\ln2$. Finiteness of $C$ implies finiteness of this coefficient, but the proof does not give the converse for row 1.

In row 2 the coefficient is $\alpha\mathcal A(s)$ and in row 3 it is $\alpha D_\alpha$. Both have finiteness equivalent to finite FEI. For row 3 (1) and [BUDGET (3)](BUDGET.md) put the coefficient between $\alpha q C$ and $\alpha q C+2\alpha^2$. In particular a proof of $J_n(f)\le K n I(f)/\ln n$ eventually in row 3 with $\alpha=1/2$ would imply $C\le4K$. In row 2 use [TILT (1)](TILT.md). The assertion in row 2 concerns the explicitly modified weight. Simply using $e^{-s z}$ would penalize the large completions too strongly for this lower construction.

## 4. The threshold for a growing budget in row 1

Let $\beta_n\ge\alpha$, $\beta_n\ln n/n\to c\in[0,\infty)$. The worst optimized cost of [BUDGET](BUDGET.md) satisfies
$$
 \liminf_n\max_{f:I>0}\frac{R_{\beta_n}(f)}{I(f)}
 \ \ge\ \left(\sqrt{\mathcal A(0)}-\sqrt{c/\alpha}\right)_+^2.     \tag{3}
$$
If $c>\alpha\mathcal A(0)$, (1) shows the cost is exactly zero for all signs eventually. If $c<\alpha\mathcal A(0)$, (3) gives a strictly positive lower limit. An upper bound at the threshold itself does not follow from the strict comparison.

To prove (3) reuse §2 in row 1 with $L=\ell_f(0)>0$. Evaluate TILT (2) at $s_n=(b-1)(\ln n)/(\alpha n)$. On the product component $W_0^*\ge\delta$ and $W_{s_n}^*\le U+\delta e^{-s_n D}$ where $D$ counts hidden nonselector sites. The upper bound follows by dropping the weight on the entire product branch and keeping the common nonselector penalty on parity. Since $D/n\to\alpha$ in probability, $-\ln(W_{s_n}^*)/\ln n$ exceeds $b-\eta$ with probability tending to one for every $\eta>0$. The cost $\ln(W_0^*/W_{s_n}^*)$ is nonnegative everywhere. Therefore (2) of TILT gives the lower limit at least
$$
                  \frac{L}{I(f)}\frac{b-1}{b}
                                 -(b-1)c/\alpha.
$$
Optimize over $b>1$ (when $c=0$ take $b\to\infty$), then take the seed supremum. All probability limits in this lower calculation fix the seed and $b$ first.

One upper comparison uses $\mathcal A(0+)$ instead of $\mathcal A(0)$. When $0<c<\infty$,
$$
  \limsup_n\max_f R_{\beta_n}(f)/I(f)
  \ \le\ \left(\sqrt{\mathcal A(0+)}-\sqrt{c/\alpha}\right)_+^2.   \tag{4}
$$
We can assume $\mathcal A(0+)<\infty$ and hence $C<\infty$ by TILT. At each observation apply Hölder to $W_0$ using the weights $e^{-sz}$ and $e^{t_nz}$ with exponents in proportions $t_n/(s+t_n)$ and $s/(s+t_n)$. In the positive exponential sum one can discard the containment restriction. Taking logs and using §1 gives
$$
 \ell_f(s)-\ell_f(0)\le
      \frac{s}{s+t_n}\big(\ell_f(s)+I/\ln n\big).
$$
In the budget optimization it suffices to consider $0\le s\le C/(\beta_n-\alpha)$ eventually by TILT (1). This upper endpoint tends to zero. Bound $\ell_f(s)/I$ there by $\mathcal A(C/(\beta_n-\alpha))$ and put $y=s/t_n$. Maximizing $ay/(1+y)-dy$ for $y\ge0$, $a,d\ge0$ gives $(\sqrt a-\sqrt d)_+^2$ as supremum. Use $\beta_n t_n\to c/\alpha$ to obtain (4). This upper calculation does not show equality of the two zero-tilt suprema.
