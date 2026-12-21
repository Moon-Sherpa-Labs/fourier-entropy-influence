# The normalized rounding error can have extensive entropy

Use [FIXED](FIXED.md) with $n=d^2$, $q=1/32$, $31\ell$ common markers. For every fixed seed, the graphs satisfying FIXED (1) can be chosen so that
$$
  \frac{H(\widehat v^2)}d\longrightarrow\frac{H_0}{I_0},
       \qquad
  \frac1n H\left(\frac{\widehat{g-v}^{\,2}}{\|g-v\|_2^2}\right)
              \longrightarrow \alpha,\qquad g=\operatorname{sgn}v,
$$
with either $\alpha=0$ or the positive constant below. We use $H$ on a probability law here, always in nats. Ties may be broken arbitrarily. In both cases the degree conclusion of [RIGIDITY](RIGIDITY.md) is the same. This rules out a uniform $O(d)$ entropy bound for the normalized residual even under the two sharp windows. The obstruction concerns the residual alone.

## 1. Modifying the common markers

Make $\ell$ groups of 31 sites. In each group the 31 labels are all nonzero vectors in $\mathbb F_2^5$, once each. Denote the linear syndrome of group $i$ by $Y_i$. Use
$$
                    y=Y_1+\sum_{i=2}^\ell\pi(Y_i)
$$
where $\pi$ is a permutation of the 32 values. The syndrome is uniform. From any word, flipping a site in any particular group reaches each other syndrome exactly once as the site varies, even with a nonlinear permutation. Hence the matching, energy, two-dimensional matrix, ideal eigenvector and perturbation estimates in FIXED apply unchanged. In its notation write $\psi=(\mathbf1_{\{y=0\}}-q)/\sqrt{q(1-q)}$. For $\ell$ large, $w$ has sign $F$ and minimum absolute value at least $1/2$, and $\|v-w\|_2$ beats every inverse power of $d$ in the prescribed orientation. Thus $\|g-F\|_2\le4\|v-w\|_2$ by considering the points where signs differ. Now
$$
                 n(g-v)=(R/a) F\psi+o_{L^2}(1).
$$
This follows directly by expanding $w$ and $u_*$ in FIXED §3. It also follows from RIGIDITY with control of the changes of $g$. After normalization, the squared Walsh law differs from that of $F\psi$ by $o(1)$ in total variation, enough for error $o(n)$ in entropy. The original $H(\widehat v^2)/d$ is unchanged in the limit.

## 2. Computing the residual entropy

We have the exact expansion
$$
    \psi=\frac1{\sqrt{31}}\sum_{s\ne0}\chi_s(Y_1)
                     \prod_{i=2}^\ell \chi_s(\pi(Y_i)).
$$
The first group makes the 31 spectra disjoint. Pullback along each full-rank linear syndrome preserves the masses, since it maps distinct characters to distinct characters. All groups and the sign $F$ use disjoint inputs. Thus, writing $H_s$ for entropy of the sign $\chi_s\circ\pi$ on five bits,
$$
                H(F\psi)=H(F)+\ln31+
                          \frac{\ell-1}{31}\sum_{s\ne0} H_s .
$$
The constant coefficient in each group is zero. Every nontrivial group frequency lifts to weight 16 since precisely 16 of the 31 nonzero vectors have odd inner product with it. The marker factor is exactly homogeneous of degree $16\ell$.

With $\pi$ the identity all $H_s=0$. Instead exchange zero and the first basis vector $e_1$. The 15 nonzero $s$ orthogonal to $e_1$ are unaffected. For the remaining 16 the sign changes at the two exchanged points. The resulting Walsh coefficient at $s$ is $7/8$, at each of the 15 other labels with odd first bit it is $-1/8$, and elsewhere zero. Therefore
$$
   \alpha=\frac{16}{31^2}
       \left[\frac{49}{64}\ln(64/49)+\frac{15}{64}\ln64\right]>0 .
$$
The value $H(F)=jH_0+\ln4=O_f(d)$ is negligible after division by $n$. Mixing the two types of groups in any limiting proportion realizes every intermediate value. This comparison uses two *different* admissible graphs, without any claim that the rounding error alone determines the entropy of the eigenvector.
