# Passing from grouped labels to actual Boolean signs

Use [the grouping experiment](COLLISIONS.md). Take a finite nonconstant sign $f$ on a uniform cube, with $p_s=\widehat f(s)^2$ in the expectation-normalized Walsh basis, $I=\mathbb E|S|$. All logarithms are natural.

## 1. A sign on the group bits

For an assignment $J$ to $M$ groups, a shift $x$ of the original inputs and fresh inputs $y\in\mathbb F_2^M$, use
$$
                    g_{J,x}(y)=f\big((x_i+y_{J(i)})_{i=1}^n\big).
$$
This is a sign even when several inputs use the same $y_j$ or some groups are empty. By direct expansion,
$$
        \widehat g_{J,x}(T)=
                   \sum_{s:\pi_J s=T}\chi_s(x)\widehat f(s).
$$
Averaging squared coefficients over uniform $x$ gives the law of $\pi_J S$. The expected influence is its expected size. At each fixed $J$,
$$
  0\le H(\pi_J S)-\mathbb E_x H(g_{J,x})\le 2 I.                 \tag{1}
$$
To verify the upper bound, for a real scalar function $a(x)$ put $\mathrm{Ent}(a^2)=\mathbb E a^2\ln(a^2/\mathbb E a^2)$. For each $T$ apply $\mathrm{Ent}(a^2)\le2\sum_i\mathbb E(D_i a)^2$ to $a(x)=\widehat g_{J,x}(T)$ and sum. The left sides add to the gap in (1). On the right Parseval in $x$ and the disjoint grouping of labels give $2I$. The two-point proof and tensorization of the entropy estimate are in [the smoothing calculation](../smoothing/THINNING.md) with unit conversion. This is also a special case of [the subspace estimate](../extremal/BLOCKS.md). In particular (1) uses the signed sums, including exact cancellations.

## 2. Concentration at a prescribed density

Apply §1 to $m$ independent copies multiplied together. Keep a fixed $t\ge0$ throughout and put
$$
  M_m=\lceil e^t m I\rceil,\qquad
  \theta(t)=\tfrac12(1-e^{-2e^{-t}}),\qquad b(t)=e^t\theta(t)\le1.
$$
These parameters use $I$ of the original single copy. In the joint law where $J,x$ are uniform and a label $T$ of the new sign is drawn, one has
$$
            |T|/M_m\to\theta(t),\qquad
            I(g_{J,x})/M_m\to\theta(t)
                        \quad\text{in mean square}.              \tag{2}
$$
Indeed the law of $(J,T)$ is obtained by grouping the product label. Conditional on its size $d_m$, each group has odd parity with probability $(1-(1-2/M_m)^{d_m})/2$ by independence of the occupied sites' assignments. This tends to $\theta(t)$ in probability since $d_m/m\to I$, and is bounded. The conditional variance of $|T|$ is at most $4d_m$. For example expose the $d_m$ independent assignments in turn. Changing one changes the final count by at most two, hence the martingale increments of its conditional mean have absolute value at most two and are orthogonal. This proves the first assertion, and taking conditional expectation given $(J,x)$ proves the second.

Now $0\le H(g_{J,x})\le M_m\ln2$, while (1) and COLLISIONS (5) lower bound the mean. There exist particular groupings and shifts with
$$
 \boxed{\displaystyle
 \frac{I(g_m)}{M_m}\to\theta(t),\qquad
 \liminf_m\frac{H(g_m)}{m I}
          \ge \frac{F_t(p)}{I}-2-\ln(1+2/e).}                    \tag{3}
$$
One can also require $\mathbb E_{p_{g_m}}[(|T|/M_m-\theta(t))^2]\to0$ by excluding a set of probability tending to zero via (2) before taking the maximum entropy on what remains. The loss in expected entropy divided by $mI$ is $o(1)$ for this fixed $t$. The statement concerns the total influence and the Fourier degree of these particular signs. It does not yet bound every individual influence.

## 3. The entropy as a function of mean influence

For $0\le u\le1$ define the upper envelope
$$
          E(u)=\sup_{(v,h)\in\mathcal R,\ v=u}h,\qquad
 \mathcal R=\overline{\{(I(f)/n,H(f)/n): n\ge1,\ f\text{ a sign}\}} .
$$
Here $h$ in a pair denotes a real coordinate. Write $h_2(u)$ for binary entropy **in nats** in this section. The set is compact and convex. Taking products with repeated copies approximates any prescribed dimension weights, using additivity of $H$ and $I$. Full parity multiplication reflects $u$ to $1-u$. Constants and full parity give the endpoints. Subadditivity and concavity give $0\le E(u)\le h_2(u)$, so $E$ is concave, continuous including at the endpoints, symmetric, and nondecreasing up to $1/2$. Consequently $E(u)/u$ is nonincreasing on $(0,1]$. The all-dimension sign ratio $C$ is the right derivative of $E$ at zero, possibly infinite.

For $t\ge0$ let
$$
            \mathcal F(t)=\sup_{f:I>0}F_t(p_f)/I(f),\qquad
            G(t)=E(e^{-t})/e^{-t}.
$$
In particular $G(t)$ is the optimal limiting entropy ratio at the given positive density, using the closure just defined. Then
$$
 \boxed{\quad G(t)-1\le\mathcal F(t)
           \le e^t E(\theta(t))+2+\ln(1+2/e).\quad}             \tag{4}
$$
The first inequality uses [SUBSETS (2)](SUBSETS.md) on sequences approaching $(e^{-t},E(e^{-t}))$ and $e^t\ln(1+e^{-t})\le1$. The second is (3) and compactness after taking a subsequence of entropy densities. For $t\ge\ln2$ we have $\theta(t)\le e^{-t}\le1/2$, so
$$
        G(t)-1\le\mathcal F(t)\le G(t)+2+\ln(1+2/e).             \tag{5}
$$
Both $G(t)$ and $\mathcal F(t)$ tend to $C$ as $t\to\infty$ by concavity of $E$ and by [SUBSETS (2)](SUBSETS.md) applied at a fixed sign before taking the supremum. The error in (5) is uniform in $t$. No bound on these two functions by an absolute number follows here.

## 4. Direct comparison for membership prices

Use $C_t^{\rm ord}$ of SUBSETS (7) for any chosen test policy that sees only past answers. For **every** input law,
$$
      H\le C_t^{\rm ord}+I+n e^{-t}/e .
$$
Indeed, the price of negative answers in the chain rule is at most $I$. At each site with positive probability $u$, the truncation loses $u[\ln(e^{-t}/u)]_+\le e^{-t}/e$ in conditional expectation. Apply this at density approaching $e^{-t}$ for a lower estimate, and SUBSETS (7) with (5) for the upper estimate. For $t\ge\ln2$,
$$
    \boxed{\displaystyle
    G(t)-1-1/e\le\sup_{f:I>0} C_t^{\rm ord}(p_f)/I(f)
                          \le G(t)+2+\ln(1+2/e).}                \tag{6}
$$
The chosen order can be optimized separately for each sign, either upward or downward, or prescribed, since both comparisons hold uniformly over the policies. This conclusion needs no assumption on the dual total correlation. For an individual sign the sharper comparison of SUBSETS (8) still has a dependence cost.
