# Correlation forces many disjoint changes

Use uniform binary inputs, with $m\ge1$ disjoint blocks of $r\ge2$ bits and any further independent bits. In block $i$ let $J_i$ be the indicator of a specified word, $p=2^{-r}$ and $c=1-2p$. Put $Z=\sum_i J_i$ and let
$$
                 F=U(-1)^Z,\qquad \lambda=mp .
$$
Here $U$ is an arbitrary sign on the further bits. No symmetry or dependence only on indicators is assumed of a competing sign $g$ on all the inputs. Write $R_i x$ for replacing block $i$ by its specified word. Define
$$
 b_g(x)=\#\{i:g(R_i x)\ne g(x)\}.
$$
Each counted block supplies a nonempty set of coordinates whose simultaneous flip changes the output. Such sets from distinct blocks are disjoint. Hence $b_g(x)$ is at most the block sensitivity, the largest possible number of pairwise disjoint sensitive sets at $x$. Write $s_+(g)$ for maximum ordinary sensitivity and $D=\deg g$ for maximum occupied Walsh degree.

## 1. Reset identities

For every sign $g$,
$$
 \boxed{\displaystyle
   |\mathbb E Fg-c^m\mathbb E Ug|
            \le \frac{2(1-c^m)}m\,\mathbb E b_g .}                 \tag{1}
$$
In particular absolute correlation at least $\rho>c^m$ forces $\mathbb E b_g\ge m(\rho-c^m)/(2(1-c^m))$. This is **average** block sensitivity. There is no need to preserve any individual input. A useful second bound is
$$
 \left|\frac{\mathbb E b_g}{m}\right|
       \ge (1-p)|\mathbb E Fg|-
         \frac{1-2p}{2}\sqrt{\frac{(1-p)(1-(\mathbb E Fg)^2)}{\lambda}} .
                                                                    \tag{2}
$$
The absolute value on the left is redundant. Equality holds in (2) for $g=F$.

For (1) choose a uniformly random order of the blocks. Telescope the product by replacing $1-2J_i$ one at a time by $c$. This gives
$$
 \prod_i(1-2J_i)-c^m
   =-2\sum_i(J_i-p) W_i,\qquad
 W_i=\mathbb E_{\rm order}\left[
    c^{\#\{\text{earlier blocks}\}}\prod_{j\text{ later than }i}(1-2J_j)
                         \right].
$$
The weight $W_i$ depends only on other blocks. Its magnitude is at most $(1-c^m)/(2mp)$ because the number of earlier blocks is uniform from 0 to $m-1$. For any $V$ independent of the input of block $i$ in the sense of being a function of the other inputs,
$$
              \mathbb E[(J_i-p)Vg]=p\,\mathbb E[V(g(R_i X)-g(X))].
$$
Take $V=U W_i$ and use $|g(R_i x)-g(x)|=2\mathbf1_{g(R_i x)\ne g(x)}$.

For (2) take $V=U\prod_{j\ne i}(1-2J_j)$ and sum. The left sum is $-\mathbb E[(mp+c Z)Fg]$ since $(J_i-p)(1-2J_i)=-p-c J_i$. The absolute right sum is at most $2p\mathbb E b_g$. Now $mp+c\,\mathbb E Z=2mp(1-p)$ and $|\operatorname{Cov}(Z,Fg)|\le \sqrt{mp(1-p)(1-(\mathbb E Fg)^2)}$.

## 2. From disjoint changes to one-bit sensitivity

For every Boolean sign,
$$
                        b_g(x)\le D^2\le s_+(g)^4.               \tag{3}
$$
Here are details including the degree comparison. If $b=b_g(x)>0$, independently perform each of those $b$ resets with probability $t$. The expected output multiplied by $g(x)$ is a polynomial $P(t)$ of degree at most $D$. In fact each coordinate character depends on just one reset bit or is constant, and the switches are on disjoint blocks. The polynomial is bounded by one in magnitude on $[0,1]$, with $P(0)=1$ and $P'(0)=-2b$. For any real polynomial $Q$ of degree at most $D\ge1$ bounded by one on $[-1,1]$, $|Q'(1)|\le D^2$. Interpolate at $z_j=\cos(j\pi/D)$ for $0\le j\le D$. The Lagrange cardinal polynomial at $j=0$ has positive derivative at 1. At $j>0$ the derivative there has sign $(-1)^j$ by taking out the factor $x-1$ in the numerator. Thus the sum of absolute derivatives is the derivative of the interpolant of $(-1)^j$. This is $\cos(D\arccos x)$ by the cosine recurrence and its derivative at 1 is $D^2$ by taking a limit. Apply this to $Q(x)=P((1-x)/2)$ to get $b\le D^2$. The same proof applies to any disjoint sensitive sets.

For the other inequality use the signed flips of [the earlier trace calculation](../signed/CLIFFORD.md). Fix a nonzero frequency of size $D>0$ and a face in those directions on which its full coefficient is nonzero, possible by averaging over the remaining input. The sign on that face times its full parity is constant on a strict majority set $L$ there, since it has nonzero mean. The matrix $A=\sum_{i=1}^D\Gamma_i$ of signed flips satisfies $A^2=D\,\mathrm{Id}$, is symmetric and has trace zero. Indeed different flips anticommute, each squares to the identity and there are no loops. Its $\sqrt D$ eigenspace has dimension $2^{D-1}$, so some nonzero eigenvector is supported on $L$ by the dimension inequality. At a largest-magnitude entry, the eigenvector equation forces at least $\sqrt D$ neighbors in $L$. Every such edge changes the original sign since the parity flips. This proves (3), also immediate at $D=0$.

For example along $r\to\infty$, $m=2^r\lambda$ integral and $\lambda\to\infty$, every sign with $|\mathbb E Fg|\ge\rho>0$ satisfies
$$
                   s_+(g)\ge ((\rho-o(1))m)^{1/4}.                \tag{4}
$$
For the rare factor alone $I=2r\lambda$, $H/I\to4\ln2$ as in [BLOCKS](../replacements/BLOCKS.md). Thus the correlation obstruction concerns low maximum sensitivity, even for bounded entropy ratios. Equation (4) can far exceed $I$ if $r$ is sufficiently large compared with $\ln\lambda$.

## 3. An independent stronger maximum-degree calculation

For **any** real table $|g|\le1$ of degree $D$,
$$
   \boxed{\displaystyle
     |\mathbb E Fg|\le c^m\cosh\!\left(D\,\operatorname{arcosh}(1/c)\right).}  \tag{5}
$$
Indeed sample each block from its conditional law given $J_i=1$ with probability $t$, and given $J_i=0$ otherwise. With further bits unchanged and uniform, let $P(t)$ be the expectation of $Ug$ under this law. Each Walsh character of the blocks meets at most $D$ blocks if its degree is at most $D$, so this is a polynomial of degree at most $D$. It is bounded by one on $[0,1]$. By direct multiplication of the signed block laws, $c^mP(-p/c)=\mathbb E Fg$. At the transformed parameter $x=1-2t=1/c>1$, the Lagrange basis in §2 has signs $(-1)^j$, so its sum of magnitudes is $\cosh(D\operatorname{arcosh}x)$. This proves (5), including constant polynomials by inspection.

Consequently at fixed $\rho>0$ and $p\to0,\lambda\to\infty$,
$$
        D\ge \frac{m\ln(1/c)+\ln\rho}{\operatorname{arcosh}(1/c)}
                 =(1-o(1))m\sqrt p .
$$
Here $\ln(1/c)\sim2p$ and $\operatorname{arcosh}(1/c)\sim 2\sqrt p$ by the elementary expansions at zero. For signs this implies $s_+(g)\ge(1-o(1))(m\lambda)^{1/4}$ by (3). The two arguments have different strengths. The reset estimate controls a mean count, the polynomial argument strengthens the maximum-degree conclusion, and [the earlier moment obstruction](../replacements/BLOCKS.md) bounds high but finite degree moments.
