# Exact cancellation for a selected law

Take any law $\mu$ on the positive labels of a Boolean sign $f$. It can be supported on a single degree or even one label. Start the [joint process](HISTORIES.md) from $\mu$, still using the **original sign's** kernel (1) and a uniform deletion order. All expectations below are for this modified start. At a given history $\xi$ let $\gamma$ be the conditional law of the surviving label $U$ and, for any remaining site $i$, form the hypothetical input response $Y_i$ by the original kernel given $T_i=U\setminus\{i\}$. Define
$$
    J_\xi=\sum_{i\in R}\mathsf I_\gamma(T_i;Y_i),\qquad
    D_\xi=H(\gamma)-\sum_{i\in R}H_\gamma(U_i\mid T_i).
$$
Only the individual channels are needed. They need no joint coupling across $i$.

**Exact identity.** With $l$ the remaining size,
$$
      H(\mu)=n\sum_{l=2}^n
                 \frac{\mathbb E[J_{\xi_l}-D_{\xi_l}]}{l(l-1)} .
                                                                  \tag{1}
$$
Indeed the expected entropy of the child given a chosen site is $H_\gamma(T_i\mid Y_i)$. The current entropy minus this child average is $H_\gamma(U_i\mid T_i)+\mathsf I_\gamma(T_i;Y_i)$. Thus $(l-1)H(\gamma)$ minus the sum of the child expected entropies is $J_\xi-D_\xi$. Divide by $l(l-1)$ and telescope. A sign on one or zero bits has deterministic spectrum and absolute continuity persists, so the terminal entropy is zero.

Unlike in the unselected formula, the child inputs need not be fair. Expanding the information via the uniform reference gives exactly
$$
 \mathsf I_\gamma(T_i;Y_i)=\mathbb E_\gamma\psi(u_i)
                       -{\rm KL}(\mathcal L_\gamma(Y_i)\Vert{\rm fair}),
 \qquad u_i=\Pr_{p^\xi}(U_i=1\mid T_i).
$$
This identifies a second saving that can be lost by replacing each input marginal with a fair bit. For a point selection $J_\xi=D_\xi=0$ throughout, even though the original channels can be fully informative. In a two-bit sign exceptional on one input every squared coefficient is $1/4$. Both $\psi$ terms at the initial step are $\ln 2$ even under a point selection. Omitting the two relative entropies would give $2\ln 2$ in (1) instead of zero.

## 1. A bound without the singular factor

For the same law, summing the ordinary one-step drops gives
$$
 H(\mu)=\sum_{l=1}^n\frac1l\mathbb E\left[
     J_{\xi_l}+\sum_{i\in R}h(\tau_i)\right],\qquad
 \sum_{l=1}^n\frac1l\mathbb E J_{\xi_l}
 \le\frac{2}{1-e^{-1}}\left(\mathbb E_\mu|S|+{\rm KL}(\mu\Vert p)\right).
                                                                  \tag{2}
$$
Inside the first expectation $\tau_i=\Pr_\gamma(U_i=1\mid T_i)$ is evaluated at the sampled other bits. For the bound, $J_\xi\le 2\sum_i\mathbb E_\gamma u_i$. The Bernoulli entropy variational inequality gives
$$
        \tau_i+{\rm KL}(\tau_i\Vert u_i)
             \ge-\ln(1-u_i+u_i/e)\ge (1-e^{-1})u_i .
$$
For the first inequality take relative entropy against the Bernoulli law obtained by multiplying the one weight by $1/e$ and renormalizing. Sum, using that one uniform next bit is removed at each step, giving total expected occupied count $\mathbb E_\mu|S|$. The chain rule proof of [HISTORIES (5)](HISTORIES.md) works unchanged with initial divergence $\operatorname{KL}(\mu\Vert p)$ in place of $\ln(1/q)$. The unspecified cost in (2) is the accumulated entropy of the deleted membership bits given all other currently visible membership bits.

## 2. The order of the expectation matters

When $\mu=p$ the channel with a fair input marginal recovers the earlier [restriction identity](../splitting/FLOW.md). For a selected family of mass $q$ one can recover its contribution to the original entropy by taking $\mu=p(\cdot\mid B)$ and adding $\eta(q)$ to $qH(\mu)$. The two formulas are exact, with no selection overhead from singleton or pair estimates. They give no universal control of the signed sum in (1) or of the membership term in (2). In particular, even (2) for $\mu=p$ does not bound the $J$ sum in (1), where very small remaining sets carry much greater weight.
