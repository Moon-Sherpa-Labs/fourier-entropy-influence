# Equalizing the coordinates with a selector on the input itself

Let $\mathcal R$ be the closed set of achievable mean influences and entropy densities of [SIGN §3](SIGN.md). Write $D_g(X)$ for the set of sensitive coordinates of $g$ at a uniform input $X$. Write $S_g$ for a squared Walsh sample. These are different experiments.

**Theorem.** For any $(u,v)\in\mathcal R$ and integer sequence $1\le K_N=o(\sqrt{N/\ln N})$, one can choose exactly balanced signs $g_N$ for all sufficiently large dimensions $N$ such that
$$
 \begin{gathered}
 \max_i |I_i(g_N)-u|\to0,\qquad H(g_N)/N\to v,\\
 \max_{A\subseteq[N],\,|A|\le K_N}
   d_{\rm TV}(\mathcal L(S_{g_N}\cap A),\mathrm{Bern}(u)^A)\to0,\qquad
 \max_{A\subseteq[N],\,|A|\le K_N}
   d_{\rm TV}(\mathcal L(D_{g_N}(X)\cap A),\mathrm{Bern}(u)^A)\to0 .
 \end{gathered}                                                  \tag{1}
$$
The approximations are in total variation, with no guarantee of relative precision on rare events. The proof for general $(u,v)$ requires matching the density of a template more accurately than would follow by just taking an arbitrary diagonal sequence of seeds. We arrange this explicitly below.

## 1. A low-influence selector

On $s$ fair inputs there is a balanced sign with every flip probability at most $\tau_s=O(\ln s/s)$. Here is an elementary construction for large $s$. Take the largest $l$ with $2l\,2^l\le s$. Set $v_0=2^{-l}$ and use the closest integer $a$ to $\ln(1/2)/\ln(1-v_0)$ independent groups of $l$ bits. This fits since $a\le 2\cdot 2^l$. Declare success if any group is all positive. The failure probability $(1-v_0)^a$ differs from $1/2$ by at most $v_0$ by comparing consecutive powers. Change the value on exactly the needed number of points to balance, possible on the finite cube. Each original influence is at most $2v_0$ and changes by at most twice the fraction edited. Thus one can take $\tau_s=4v_0$, with $v_0<4(l+1)/s$ by maximality.

For $K=K_N$, put
$$
  r=\lceil 4K+6\log_2 N\rceil,\qquad s=\lceil\sqrt{N\ln N}\rceil .
$$
Use $r$ disjoint selector blocks of size $s$ on the $N$ inputs. Their union $U$ satisfies $|U|=rs=o(N)$, and $K\tau_s\to0$. The selector word $Z$ of $r$ signs is uniform. For **each** word $z$ and each set $V$ of sites, even one specified as a function of $z$,
$$
  d_{\rm TV}(\mathcal L(X_V\mid Z=z),\mathcal L(X_V))
                                    \le |V|\,\tau_s/2.           \tag{2}
$$
In one block with selector $c$ and selected coordinates $W$, the density conditional on $c=\zeta$ is $1+\zeta\mathbb E[c\mid X_W]$. The expected absolute value of the conditional mean is at most $\mathbb E|c(X)-c(X^{\rm res})|$ by resampling $W$ independently, using balance. This is at most $|W|\tau_s$ by telescoping the resamplings, each incurring a flip with probability $I_i/2$. Take half for total variation, then sum the bounds for independent blocks by coupling. The comparison at a given word uses an unconditional uniform draw on its prescribed $V$.

## 2. Product templates and a random permutation

Use a template on $N$ sites made of signs on disjoint blocks of at most $b$ sites, multiplied together. Allow unused singleton sites. Include one distinguished input appearing as a singleton parity factor. Write $u_N,v_N$ for the influence and entropy densities of this template. For now assume fixed $b$ and $|u_N-u|=O_b(1/N)$. The choice extending this to the general case is in §5.

Permute the template uniformly, conditioning the distinguished input to lie outside $U$. For a fixed $A$ of size at most $K$, call a permutation bad for $A$ if two sites there fall in the same block. Without conditioning its probability is at most $\binom K2(b-1)/(N-1)$. Conditioning adds at most $|U|/N$ to the event probability and to the total variation of any marginal of this experiment.

With independent uniform input, average the law of the template's sensitivity pattern on $A$ over permutations. It differs from $\mathrm{Bern}(u)^A$ by at most
$$
      |U|/N+\binom K2(b-1)/(N-1)+\binom K2/N+K|u_N-u|.            \tag{3}
$$
Indeed before conditioning, the assigned indices are a sample without replacement. When the blocks are distinct, sensitivity indicators given the indices are independent with their respective site probabilities. Replace them by independent indicators given the indices even on collisions at cost at most the stated collision probability. Replace the indices by samples with replacement at cost at most $\binom K2/N$. This gives independent bits of parameter $u_N$. Finally change the parameter by coupling. This proof uses positional randomization. An identical argument using Walsh labels is possible for the template, but we also need to handle the input-dependent choice of permutation.

Choose $2^r$ permutations independently from this conditional law, one for each possible selector word, and denote the corresponding signs by $F_z$. There exists a list such that simultaneously for all $A$ in (1), the uniform empirical bad probability and the probabilities of each pattern on $A$ in the uniform mixture of the sensitivity laws differ from their expectations by at most $\eta=1/(N2^K)$. For each average of numbers in $[0,1]$ the failure probability is at most $2\exp(-2\cdot2^r\eta^2)$ by the bounded-sum estimate of [the preceding work](../leveled/REGULAR.md). Use the union bound over at most $2\cdot3^N$ tests and $2^r\eta^2\ge N^4$. Thus the empirical law adds at most $1/N$ in total variation. Only existence is needed.

## 3. Reusing the selector sites

Define $g_N(x)=F_{Z(x)}(x)$. It is balanced even conditional on all inputs in $U$, by the distinguished free parity bit of that selected template. We include **all** selector sites in the permutation pool for the ordinary template sites. Otherwise their influences could be anomalously small.

Consider the frozen choice $F_{Z(X)}$ and its sensitivity set at $X$. For a given word $z$, its pattern on $A$ depends on at most $bK$ inputs, namely the union of its blocks meeting $A$. By (2) its distribution differs from using a fresh input by at most $bK\tau_s/2$. Averaging over the uniform word and applying (3) proves approximation of the frozen pattern. At the actual $g_N$, a flip in $A$ can violate that description only by changing the selector word, with union probability at most $K\tau_s$. This proves the sensitivity claim.

For a **specified** $A$, draw uniform $X$ and sample a Walsh label on $A$ of the restriction of $g_N$ obtained by fixing $X_{A^c}$. Its marginal is exactly the law of $S_{g_N}\cap A$ by Parseval over the fixed input. For each whole $X$ compare this restricted sign on $A$ with that of the frozen template $F_{Z(X)}$. When the permutation is good for $A$, the latter sign is a character up to sign, with label the frozen sensitivity pattern. Its disagreement probability $p_X$ with the true restriction on a new uniform input on $A$ is at most the probability the new selector differs from $Z(X)$. Consequently
$$
 \mathbb E p_X\le K\tau_s/2,\qquad
        1-(1-2p_X)^2\le4p_X .
$$
The second expression is the spectral probability of **missing** the frozen pattern on a good permutation. On bad permutations pay one, with probability at most $\binom K2(b-1)/(N-1)+|U|/N+\eta$. This proves the Fourier claim using (2)–(3). It gives a coupling for each prescribed $A$. It does not construct a single coupling for all $A$ simultaneously.

## 4. Preserving entropy density

Given every input in $U$, all blocks disjoint from $U$ are unchanged. The blocks meeting $U$ together use at most $b|U|$ sites, so their lost or changed entropy in absolute value is at most $b|U|\ln2$, by independence of the original blocks and independence on the remaining sites. The original template entropy is independent of the permutation. For the full sign, the entropy of the projection to $U^c$ is at least the mean of the restricted entropies by concavity and at most that mean plus $|U|\ln2$ by revealing the frozen inputs. Restoring the label on $U$ adds at most $|U|\ln2$. Thus
$$
             |H(g_N)-N v_N|\le (b+2)|U|\ln2 .                   \tag{4}
$$
Both errors divided by $N$ vanish for fixed $b$. The maximum influence estimate follows from either one-site marginal in §3.

## 5. Arbitrary density and the order of choices

For fixed $0<u<1$ choose signs on finite blocks with densities $(u_j,v_j)\to(u,v)$. Change the template proportions by adding unused singleton sites if $u_j>u$ or singleton parity sites if $u_j<u$. With weight $a_j=\min(u/u_j,(1-u)/(1-u_j))$ on the original type, the resulting ideal density is exactly $u$, and $a_j\to1$. We may take $0<u_j<1$ eventually. For a fixed $j$ and each sufficiently large $N$, reserve the distinguished singleton and pack $\lfloor a_j(N-1)/b_j\rfloor$ copies of the seed of dimension $b_j$. Use the supplementary singleton type on all remaining sites. Rounding changes the two densities by at most $O(b_j/N)$ from $(u,a_j v_j)$. The endpoints $u=0,1$ require $v=0$, and constant or full parity templates with one distinguished parity suffice there.

For fixed $j$ all errors in §§2–4 tend to zero. Choose increasing dimension cutoffs such that those errors and the rounding loss are at most $1/j$ each beyond the $j$th cutoff using that fixed template. Use this template up to the next cutoff. This proves (1), including for arbitrary sequences $K_N$ as stated. It avoids an invalid inference that $K_N|u_j-u|$ would vanish on any slowly varying diagonal sequence.

## 6. Implications

For fixed $0<u\le1/2$, we can attain entropy density $E(u)$ in the limit in (1). We can also attain **zero** entropy density with identical limiting small-set laws, by taking convex combinations of constant and parity templates. In particular no lower bound of the form $H/N\ge c h_2(u)$ for fixed $c>0$ follows from the two approximate product conditions alone. This does not apply to exact product marginals or to joint tests with relative errors on exponentially rare patterns.

A uniform bound on the limiting entropy divided by influence for the high-entropy sequences of (1), with a constant independent of $u$, would suffice for FEI by [SIGN](SIGN.md). This equivalence still requires such a bound. It differs from [the earlier regularity reduction](../vector/REGULAR.md) in the limiting regime, in the growing number of sites in the tests, and in the use of product templates with randomized permutations.
