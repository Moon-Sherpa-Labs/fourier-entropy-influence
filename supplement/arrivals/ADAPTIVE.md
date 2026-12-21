# Histories with partially revealed sites and adaptive orders

The bound here applies to a schedule chosen from the reports seen so far. It also transfers estimates on events that depend on the hidden label, **after** the experiment has been fixed. No such information is given to the scheduler.

Use the real scalar or real vector tables of [FLOW](FLOW.md). Start with a unit table $u$ and $I>0$. At each node with table $v$ choose a site $i$ not yet resolved, and a fraction $0<c\le1$. Write $v=a+x_i b$. The two unnormalized child tables are
$$
             v^-=a+\sqrt{1-c}\,x_i b,\qquad v^+=\sqrt c\, b .     \tag{1}
$$
The plus outcome resolves the site as occupied. A minus with $c=1$ resolves it as absent. Otherwise a minus leaves the site available. The squared norms of the child tables are their unconditional path probabilities. Skip zero branches. Require a finite tree resolving all sites by its leaves. Arbitrary deterministic choices or mixtures of such trees using independent coins are allowed.

Indeed with the original $S$ fixed this just tests an occupied unresolved bit with success probability $c$ and no false positives. If occupied, use an independent exponential clock of rate one at the site, spending time $-\ln(1-c)$ during the test, stopping at success. All previously spent time at a site with no success is known to the rule. A success has no additional dependence on the remaining label given its occurrence, so its exact time may be discarded. The normalized squared Walsh law at a node describes the **remaining** part of the hidden label. This follows inductively by scaling amplitudes for $i\in S$ by $\sqrt{1-c}$ on a minus, and by $\sqrt c$ and then dropping the label bit on a plus.

## 1. Accounting for one node and for the whole tree

At the node integrate over $0\le s<c$ on the branch with no success yet. Put $v_s=a+\sqrt{1-s}\,x_i b$. The drops in $\mathcal H$ and $\mathcal H+T$, subtracting both terminal children in (1), are respectively
$$
           \int_0^c \frac{J_i(v_s)}{1-s}\,ds,\qquad
           \int_0^c \frac{L_i(v_s)+B_i(v_s)}{1-s}\,ds .           \tag{2}
$$
Here $B_i$ is the single-site term in FLOW (3). For either functional $P$, differentiate $P(v_s)+sP(b)$ and apply the single-site version of FLOW (3). This gives the integrands with a minus sign. Take a limit if $c=1$, by continuity and positivity. The energy drop is $c I_i(v)$, since the other sites' energies add exactly. Thus
$$
 \sum_{\rm nodes} c I_i(v)=I,\qquad
 H-\sum_{\rm nodes}\int_0^c\frac{L_i(v_s)}{1-s}\,ds
       =\sum_{\rm nodes}\int_0^c\frac{J_i(v_s)-L_i(v_s)}{1-s}\,ds
       \in [0,2I-T(u)] .                                         \tag{3}
$$
The leaf tables are constant. Homogeneity already includes the path weight.

For a full test $c=1$ the local integral in (3) equals $\mathbb E w h(Q/w)=A_i(v)$, since
$$
         \int_0^1 Q\ln\frac{\|a\|^2+(1-s)Q}{(1-s)Q}\,ds=w h(Q/w).
$$
The corresponding $J$ integral is $m h(I_i/m)$ for mass $m$ at the node. For arbitrary $c$, replacing $L_i(v_s)/(1-s)$ by the starting $L_i(v)$ underestimates the integrand by between zero and $I_i(v)\ln(1/(1-s))$. The integral of that logarithm up to $c$ is $c+(1-c)\ln(1-c)\le c$. In particular
$$
         0\le H-\sum_{\rm nodes}c L_i(v)\le3I-T(u).               \tag{4}
$$
These estimates apply to the actual signed amplitudes. In the scalar case with full tests they are compatible with the earlier [input and label reveal identity](../shattering/HISTORIES.md).

## 2. Following one marked occurrence

Give $(S,i)$ mass $p_S/I$ per member as in [INTERVAL](INTERVAL.md). Run the tree, and inspect the unique update at which that member is reported. In its node use the fraction $s$ of the report, uniform on $[0,c]$ conditional on success there. The joint probability of a particular node and $ds$ on its tested site is $I_i(v)ds/I$. Given it, sample a complementary input with density $Q/I_i(v)$ independently of the hidden remaining label. Write
$$
 Z=\ln\frac{\|a\|^2+(1-s)Q}{(1-s)Q},\quad
 Z_0=\ln\frac{\|a\|^2+Q}{Q},\qquad
 Y=\ln\frac{\|v_s\|_2^2}{I_i(v_s)},\qquad
 Y_*=-\ln\Pr(S_i=1\mid S_{-i}).
$$
The last probability uses the original unmarked law. These variables are finite almost surely. Then with $D$ the dual total correlation of the initial Walsh law,
$$
           \boxed{\quad
    \mathbb E |Z-Y_*|\le7+D/I,\qquad
    \mathbb E |Z_0-Y_*|\le8+D/I .\quad}                           \tag{5}
$$
In fact $\mathbb E Y=H/I$, $\mathbb E Y_*=E/I$ by (2) and INTERVAL, and $0\le\mathbb E(Y-Z)\le2-T(u)/I$ by (3). The positive part of $Z-Y$ has mean at most one by the density cancellation of INTERVAL at $v_s$. The same is true of $Y_*-Y$ by the following conditioning argument, needed when the choice of site depends on the path.

Freeze the path to the node and the no-report part up to $s$ and condition also on the original bits of $S$ other than $i$. All tests of other sites then have the same likelihood whether $i$ is present or absent. The choices on the fixed path are identical for the two candidate labels. No positive report at $i$ has yet occurred. If the conditional probability given just the other bits was $\pi$, it now becomes
$$
              \pi'=\frac{\alpha\pi}{1-\pi+\alpha\pi}\le\pi ,
$$
where $\alpha>0$ is the product of all no-report factors at this site up to $s$. A zero factor cannot occur at a node charged to this mark. Before the current report the posterior mean of $\pi'$ is $\exp(-Y)$. Conditional on the mark being reported now, the other bits have this last posterior law tilted by $\pi'/\exp(-Y)$, as the infinitesimal rate given occupancy is independent of them. Thus $\mathbb E[\exp(Y_*-Y)\mid\text{node},s]\le1$. Use the two exponential tails and the mean increments to bound
$$
 \mathbb E |Y-Y_*|+\mathbb E|Y-Z|
    \le (H-E)/I+2+2-T(u)/I+2
    \le7+D/I .
$$
Finally $0\le\mathbb E(Z-Z_0)\le1$ by §1. This proves (5). A policy reading any auxiliary information about $S$ or the selected input pair would require a new argument.

## 3. Consequences for the search

At a maximizing sign through its dimension $D\le2I$. Thus **every** such schedule must reproduce the terminal conditional log price with at most ten nats of mean absolute error when using $Z_0$. The estimate also applies to the mean absolute error multiplied by an arbitrary indicator in the joint experiment, before any division by its probability. In particular a scheduling rule proving $\sum c L_i(v)\le M I$ for all signs, or only for one maximizer through each dimension, would imply $C\le M+3$. The whole sum remains to be bounded. A single cheap first update is automatic for a sign and does not supply the bound.
