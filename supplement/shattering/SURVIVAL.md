# Revealing only coordinates outside a Fourier label

This uses the [joint kernel](HISTORIES.md) with a change of schedule. Initially sample the original label $S=s$ with probability $p_s$. Attach independent exponential clocks of rate one to the sites **outside** $s$ and never delete sites of $s$. In clock order assign each deleted input by (1) of HISTORIES. Write $Y_t$ for the sites remaining at time $t$, $\xi_t$ for the deletions with times and assigned values, $g_t$ for the remaining sign. At a deletion of $i$ put
$$
 r_i=\frac{\widehat g(s+i)^2}{\widehat g(s)^2},\qquad
 C_t=\sum_{\text{deletions by }t}\ln(1+r_i),\qquad
 B_t=\sum_{\text{deletions by }t}\psi(r_i/(1+r_i)).
$$
Use the sign immediately before the deletion. These costs are random and nonnegative, finite in every fixed dimension. Every changed coefficient at $s$ is nonzero on the sampled path. Ties in magnitude of the two coefficients force one of the input values with probability one. All costs at infinity mean the terminal value after the last deletion.

## 1. Information and a path density

Let $W(t)=\mathsf I(S;Y_t)$ in the [erasure experiment](../channels/NOISE.md). The additional input assignments here do not change the joint law of $S,Y_t$. With $d=|s|$,
$$
\begin{split}
  0\le\mathbb E C_t &\le W(t)\le\min(t I,H),\\
  \mathbb E\,[|S|\exp(C_t-t(|S|-1))]&\le I ,\\
  \mathbb E\,[\ln(1/p_S)-\ln(1/\widehat g_t(S)^2)]
                            &=\mathbb E(C_t+B_t)\le3\mathbb E C_t .
\end{split}                                                       \tag{1}
$$
The second line is for finite $t$. The last identity, with the same inequality, holds conditional on an individual $s$ and any fixed outside deletion schedule independent of the input draws.

To verify the first two, use a reference law in which **all** sites have clocks and assigned input values are independent fair bits. After the history sample a label from the resulting restricted sign. For any observed path with $s\subseteq Y_t$ each avoided clock contributes $e^t$ to the likelihood ratio for a designated member of $s$. At a deletion the ratio of the conditional input probability to $1/2$ is the new squared coefficient divided by the old squared coefficient times $1/(1+r_i)$. The coefficient factors telescope, canceling the initial $p_s$ and the reference final squared coefficient. Thus the joint law of $(\xi_t,s)$ in our experiment has density
$$
                    \exp(t d-C_t)                                  \tag{2}
$$
against the reference on reachable histories, and zero on unreachable histories. Histories with canceled intermediate coefficients must be excluded even if the final coefficient would have been nonzero. Relative entropy of the full laws is therefore $tI-\mathbb E C_t$. For the surviving sets alone the relative entropy is $tI-W(t)$ since conditional on $s$ the density against the reference is $e^{td}\mathbf1_{s\subseteq Y_t}$. Subtracting gives the precise nonnegative gap
$$
 W(t)-\mathbb E C_t
  =\mathbb E_{Y_t}{\rm KL}\big(\mathcal L(\xi_t,S\mid Y_t)
                  \Vert\mathcal L_{\rm ref}(\xi_t,S\mid Y_t)\big).
$$
Integrating the reciprocal of (2) against the actual law with an extra factor $d$ gives at most the reference mean degree $e^{-t}I$ by Parseval on the fixed inputs. This proves the second line of (1). More generally for any nonnegative degree function $F$ the same calculation gives
$$
 \mathbb E F(|S|) e^{C_t-t|S|}
       \le \mathbb E F(\operatorname{Bin}(|S|,e^{-t})) .
$$
Here the right side first samples $|S|$ and then an independent thinning. For example with $I>0$ under initial degree weighting $|s|p_s/I$ one has
$\Pr(C_t\ge t(|S|-1)+x)\le e^{-x}$.

The last identity in (1) is just (2) of HISTORIES stopped at the given deletion count. Indeed, the bit is always absent, so the log probability term there is $\ln(1+r_i)$. The estimate uses $\psi(u)\le2u\le-2\ln(1-u)$.

## 2. The terminal comparison

At the end $g_\infty$ is a sign on $s$ with nonzero full coefficient. Its magnitude is at least $2^{-(d-1)_+}$ by parity of the sum of signs and the constant case. We obtain
$$
 \boxed{\qquad
 \mathbb E C_\infty\le H\le
   3\mathbb E C_\infty+2(\ln2)\,\mathbb E(|S|-1)_+ .
 \qquad}                                                        \tag{3}
$$
Thus a bound $\mathbb E C_\infty\le K I$ is sufficient and equivalent up to explicit constants. The challenge is to sum outside-site charges over the whole path. For any sign these have exact expected rate
$$
     \frac{d}{dt}\mathbb E C_t=
        \mathbb E\sum_{i\in Y_t\setminus S}
             \ln\left(1+\frac{\widehat g_t(S+i)^2}
                              {\widehat g_t(S)^2}\right) .
$$
This follows by memorylessness or expanding the finitely many transition probabilities for a short time interval. At time zero this rate is at most $I$, by $\ln(1+r)\le r$ and charging a superset once per occupied coordinate. A uniform bound on the time integral by a fixed multiple of the initial influence is unproved. Neither (1) nor monotonicity of the cumulative charge implies it.

## 3. Failures of stronger comparisons

A square with one exceptional input gives $p$ uniform. At $s=\emptyset$ whichever deletion occurs first contributes $\ln2$, even though the initial degree is zero. The remaining sign must be constant because its empty coefficient survives. At either singleton the only deletion contributes $\ln2$. At the full label no site is deleted. Hence $\mathbb E C_\infty=3(\ln2)/4$ while $H=2\ln2$. This also rules out equality between $\mathbb E C_t$ and $W(t)$ for all finite $t$, by passage to the limit.

The second inequality of (1) can be strict at every positive finite time. On three bits, take $s=\{2\}$ indexing from zero. For $x_0=0$ use the character on $\{1,2\}$, for $x_0=1$ use the character on $\{2\}$. The initial coefficient at $s$ is $1/2$. Fixing $x_0=0$ first annihilates it, and then $x_1=0$ restores it to one. This history with surviving site 2 and final label $s$ has positive reference mass for $0<t<\infty$, yet its probability under (2) is zero. Thus dropping the reachability qualifier from the reciprocal-density calculation can introduce a strict error. The [checks](survival_checks.py) reproduce this example as well as an earlier discarded candidate.
