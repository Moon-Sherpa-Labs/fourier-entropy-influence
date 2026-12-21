# Following one changing edge

## 1. A bound using pivotal indicators

Use the signs and conventions of [FLOW](FLOW.md). For coordinate $i$ let
$$
 v_i(x_{-i})=\mathbf1_{\{f(x)\ne f(x+e_i)\}},\qquad
 \mu_i=\mathbb E v_i=I_i(f),\qquad
 K(B)=\sum_{i\in B}\sum_{T\subseteq[n]\setminus\{i\}}
             \widehat v_i(T)^2 \mathcal H_{|T\cap B|}.
$$
Here $\mathcal H_k$ is the harmonic number with $\mathcal H_0=0$. The coefficients belong to the zero-one indicator of a changing edge. A signed derivative has different coefficients. The quantity $K$ is an auxiliary bound and is not the influence itself.

For every $B\subseteq[n]$, with $A=[n]\setminus B$ and $c=2/\ln2$, one has
$$
 \boxed{\quad H(S_B)\le c I_A+4 K(B),\qquad
                 H(f)\le H(S_A\mid S_B)+c I_A+4 K(B).\quad}         \tag{1}
$$
In particular $H(f)\le 4K([n])$. At the one-exception sign on two bits $K([2])=1/2$, giving equality. The bound is additive on disjoint products since $v_i$ depends only on the factor containing $i$.

To prove the full-set case, condition on $i$ being free at retention $t$. Let $W$ be the random set of other free bits and $z$ the fixed values. Write $m_i=\mathbb E[v_i\mid X_{[n]\setminus(W\cup\{i\})}=z]$ for the corresponding average on the remaining face, where the fixed index set is $[n]\setminus(W\cup\{i\})$. It is exactly the influence of $i$ in that restriction. For fixed $W$ the mean square over $z$ is the squared Fourier mass on sets avoiding $W$. Consequently
$$
 \mathbb E[m_i(1-m_i)\mid i\text{ free}]
     =\sum_T \widehat v_i(T)^2[1-(1-t)^{|T|}].
$$
This uses $\sum_T\widehat v_i(T)^2=\mu_i$ by the indicator property. In (1) of FLOW, $U_i\le4m_i(1-m_i)$ and $\Pr(i\text{ free})=t$. Integrating $[1-(1-t)^k]/t$ gives $\mathcal H_k$. This proves the bound and, more precisely,
$$
 4 K([n])-H(f)=
 \int_0^1\frac{\mathbb E\left[D(g_t)+
   \sum_{i\in R_t}(4 I_i(g_t)(1-I_i(g_t))-U_i(g_t))\right]}{t^2}\,dt .
                                                                    \tag{2}
$$
Both contributions are nonnegative. There is also a direct one-step check. Write $K=K([n])$. Fixing bit $j$ removes the summand $K_j$ for that bit and projects the Fourier law of every other $v_i$ by deleting $j$ on average. Thus
$$
    (n-1)K(f)-\sum_j\mathbb E_j K(f|j)
      =\sum_{i,T\ne\emptyset}\widehat v_i(T)^2
                 |T|(\mathcal H_{|T|}-\mathcal H_{|T|-1})
      =\sum_i \mu_i(1-\mu_i).
$$
The harmonic estimate can also be sharpened by using $c I$ as a cap in the integrand before integrating.

For a restriction to $B$, fixing $A$ uniformly, its pivotal indicators in $B$ are precisely the restrictions of $v_i$. Averaging their squared spectra projects $T$ onto $B$ by Parseval. Hence the expected harmonic estimate for those signs is $4K(B)$. By [the restriction information bound](../extremal/BLOCKS.md), $H(S_B)$ exceeds their mean entropy by at most $c I_A$. The chain rule finishes (1). In that formula $H(S_A\mid S_B)$ can be bounded by $\sum_{i\in A}h_2(\mu_i)$, or evaluated from the actual law. With a single removed coordinate, the pair loss in FLOW is exact and can improve the cost $c I_i$.

## 2. Counting square faces and a restriction on extremizers

For different $i,j$ put
$$
 b_{ij}=\Pr_x[f(x) f(x+e_i) f(x+e_j) f(x+e_i+e_j)=-1].
$$
This is symmetric and is exactly the probability that flipping $j$ changes $v_i$. In the indicator normalization,
$\sum_{T\ni j}\widehat v_i(T)^2=b_{ij}/4$.
The factor is four since the squared half-difference is $1/4$ at a change. With $I_B>0$ put
$$
         m_B=\frac{1}{4I_B}\sum_{i\in B}\sum_{j\in B\setminus\{i\}} b_{ij}.
$$
The pairs are ordered. By concavity of the piecewise linear interpolation of the harmonic numbers,
$$
      K(B)/I_B\le \mathcal H(m_B)\le 1+\ln(1+m_B).
$$
Indeed the weights $\widehat v_i(T)^2/I_B$ sum to one and the mean of $|T\cap B|$ is $m_B$. The second estimate holds at integers by the integral test and between integers by concavity of the logarithmic upper bound. If $I_B=0$ then $K(B)=0$.

At an exact maximizer with $H=C I$, one has $(C-c)I_B\le H(S_B\mid S_A)$ by the [coordinate erasure argument](../upper/RELAXATION.md). Therefore
$$
            (C-c)I_B\le c I_A+4K(B).                              \tag{3}
$$
For $B=[n]$ the left side can be replaced by $CI$ directly. In particular if $I_B\ge\eta I>0$ then
$$
       C\le c/\eta+4\mathcal H(m_B),\qquad
       m_B\ge \exp((C-c/\eta)/4-1)-1 .
$$
Thus a bound on mean internal square changes per unit of influence in some such $B$ would suffice. A point flip has $m_{[n]}=(n-1)/2$ because $b_{ij}=4/2^n$ and $I_i=2/2^n$. Even for a fixed positive fraction of its influence one must take a number of coordinates proportional to $n$. This test alone cannot bound every sign.

There is also a sharper explicit estimate from the cap noted after (2). For $B=[n]$ the bound on $B'(t)$ of FLOW, using the pivotal calculation instead of the spectral size, becomes $I\min(c/t,4m_{[n]})$. Thus (4) of FLOW holds with $m_{[n]}$ in place of the spectral factorial moment ratio. These two parameters need not coincide.

## 3. An adaptive accounting identity

The next argument gives a different use of a changing edge. It does not require a guess at a good set $B$ in advance. For a nonconstant sign $g$ with $k$ remaining bits let $r(g)=H(g)/I(g)$. In its cube choose an oriented changing edge uniformly, or equivalently choose $i$ with probability $I_i(g)/I(g)$ and an input uniformly conditional on a change at $i$. Any other bit can be fixed at its value at this input, retaining the edge.

Fix $L\ge0$. Two allowed operations, chosen using the current sign and history before inspecting the hidden edge, are as follows.

* **Remove an inexpensive set.** Choose a nonempty coordinate set $A$ with
$$
      H(g)-\mathbb E_z H(g|_{A=z})\le L I_A(g).                    \tag{4}
$$
  The expectation in the test uses uniform $z$. If the edge direction is in $A$, terminate. Otherwise fix $A$ at its values on the edge and continue. For a singleton the test is the exact pair formula. The bound $H(S_A\mid S_{A^c})+c I_A\le L I_A$ is another sufficient test by the block estimate. Zero-influence bits can always be removed for free.
* **Random restriction.** When $k\ge2$, choose a uniform bit other than the hidden direction, fix it at its value on the edge and continue. Count $1/(k-1)$ units of cost. At $k=1$ remove the last bit by the first operation, since it has zero entropy.

In either case, conditional on the observed transition and survival, the edge is again uniform among oriented changing edges of the resulting sign. For a chosen set $A$ the probability of continuing with value $z$ is $2^{-|A|} I(g|_{A=z})/I(g)$. Summed over $z$ this is $1-I_A(g)/I(g)$. For a random step the corresponding probability of fixing bit $j$ to value $a$ is $I(g|_{j=a})/[2(k-1)I(g)]$, summing to one. Both formulas follow by counting oriented changing edges in subcubes. This explains why uniform fixing in (4) coexists with a nonuniform distribution of visited signs.

Write $r_{\rm next}=0$ at termination. At a removal the conditional difference $r(g)-\mathbb E r_{\rm next}$ is at most $L$ times the termination probability. At a random step it is exactly
$$
    \frac{(k-1)H(g)-\sum_j\mathbb E_j H(g|j)}{(k-1)I(g)}
        =\frac{U(g)-D(g)}{(k-1)I(g)}\le\frac c{k-1}.                \tag{5}
$$
Constant signs carry zero transition weight, so these equalities never divide by their influence. There are at most $n$ steps and exactly one termination. Summing gives
$$
       \boxed{\displaystyle \frac{H(f)}{I(f)}
          \le L+c\,\mathbb E\sum_{\rm random\ steps}\frac1{k-1}.}   \tag{6}
$$
An analogous bound holds with the signed cost in (5), with no factor $c$. When using random steps until one bit remains, the terminal removal costs zero, giving equality with the signed sum. In a direct estimate on a large population of cheap removals it is the **fraction of changing edges** they remove that matters.

## 4. A sufficient test and a failure of its simpler version

Suppose absolute $L,T<\infty$ and $\eta>0$ exist such that, for every nonconstant sign, a policy using the above operations terminates with probability at least $\eta$ before accruing more than $T$ random cost, and stops the trial at cost at most $T$ on surviving paths. Restart on the current sign after each unsuccessful trial. Policies can use fresh independent randomness. By conditional uniformity the probability of another trial is at most $1-\eta$ given the preceding history. One can require at least one operation on every trial by taking a deterministic first decision that does not stop immediately, as an immediate unsuccessful stop supplies no success probability. The expected cost is at most $T/\eta$. Equation (6) gives $C\le L+cT/\eta$. This test is unproved. Conversely if FEI holds for a finite constant, (4) with the entire set gives a vacuous choice. A useful proof would need to certify removals without assuming the desired conclusion.

Testing (4) only via a lower bound $\mu_i\ge\delta>0$ on a single coordinate is insufficient for a uniformly bounded random cost. On a sign with one exceptional vertex in dimension $n$, every surviving restriction to $k$ bits is again a one-exception sign, because it contains a changing edge. Every influence there is $2^{1-k}$. Thus random steps alone must first reach $k\le1+\log_2(1/\delta)$, costing an unbounded harmonic sum as $n$ increases. The actual singleton test behaves better. For $k\ge2$ all frequency pairs except the one touching the empty set have equal magnitudes. Their total contribution to the entropy loss is $2(2^{k-1}-1)4/2^{2k}\le2I_i$. In the remaining pair put $b^2=4/2^{2k}$ and $w=a^2+b^2\le1$. Its cost is at most $b^2(\log_2(1/b^2)+3/\ln2)$ by the binary entropy estimate and $\psi\le c u$. Dividing by $I_i=2^{1-k}$ bounds its ratio by $2^{1-k}(2k-2+3/\ln2)$, decreasing for $k\ge2$ and less than four. Thus $L=6$ works at every stage of this example, with no random steps.

The harmonic and edge-process arguments are mathematical estimates. They do not provide a dimension-independent cost bound for the stated adaptive policy.

## 5. A quantitative constraint even with adaptive removal

Let $C$ be the largest ratio in bits up to the original dimension, let $L<C$, and start from any nonconstant $f$ with ratio $R$. Stop an arbitrary policy as soon as desired, allowing it to stop with the hidden edge still present. If $P_{\rm end}$ is its probability of having removed the edge and $T_{\rm spent}$ is the random cost through stopping, then
$$
      \boxed{(C-L) P_{\rm end}\le C-R+c\,\mathbb E T_{\rm spent}.}   \tag{7}
$$
Indeed the same telescoping as in §3 leaves a final expected ratio at most $C(1-P_{\rm end})$. The different stopping decisions can depend on all previously observed signs. The observation rule must still hide the chosen edge except for the prescribed transitions. For example, before a random cost of $T$ has been incurred, at an exact maximizer no such procedure can have removed more than $cT/(C-L)$ of the edge probability. This holds simultaneously as a statement about every policy, without asserting one event common to counterfactual runs.

There is a related bound at a fixed retention. Choose a set $A(g)$ by any rule on a sign $g$, allowing the empty set, subject to (4). Maximality gives $C I(g)-H(g)\ge(C-L) I_{A(g)}(g)$, since the expected influence left after the removal is $I(g)-I_{A(g)}(g)$. Apply this at every $g_t$ in FLOW and use the lower bound for $B(t)$ to get
$$
     \frac{\mathbb E I_{A(g_t)}(g_t)}{tI(f)}
        \le \frac{C-R+c\ln(1/t)}{C-L}.                            \tag{8}
$$
For example all coordinates of $g$ with $I_i(g)\ge\delta>0$ form an admissible set with $L=c+\log_2(1/\delta)+1/\ln2$ since $h_2(u)\le u\log_2(1/u)+u/\ln2$. In (8) the numerator then measures the fraction of changing edges that become frequent after random restriction, conditional on retaining the direction. More explicitly, take a uniform oriented changing edge in the original cube, retain its direction, keep every other direction independently with probability $t$ and fix the rest at their values on the edge. The resulting probability that the direction passes the threshold is exactly the left side of (8), by the same oriented edge count as in §3.

For $R=C$ and $C$ large enough one may take $\delta=2^{-C/4}$, $L\le C/2$ when $C\ge12/\ln2$, and $t=\exp(-C/(8c))$. Then the probability is at most $1/4$. Thus a hypothetical large-ratio exact maximizer must keep at least three quarters of its changing edges in directions of influence below $2^{-C/4}$ after this restriction. This conclusion concerns an influence-weighted random restriction. Constant restrictions do not enter. Neither (7) nor (8) excludes the possibility of this behavior.
