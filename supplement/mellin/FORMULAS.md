# Disjoint formulas with arbitrary threshold arities and depth

Let a finite tree have constants and fair input signs at its leaves, with each underlying input bit used **at most once**. Allow any mixture of the following gate types at the internal nodes, with arbitrary finite fan-in.

* Linear threshold signs with arbitrary real coefficients and consistent ties.
* Arbitrary symmetric sign gates with optional individual input negations.
* Products of threshold signs on the gate inputs with the same absolute weight vector within the product and pairwise disjoint sets of changing edges.

These classes are closed under fixing inputs and changing input signs. For the products, restricting to a face keeps the common absolute weights on surviving coordinates and cannot create simultaneous changes on an edge. Switching the output sign is harmless. The gate types each satisfy $H\le12 I$ on fair bits, by [THRESHOLDS](THRESHOLDS.md), including the symmetric case via its disjoint cuts.

For the sign $f$ computed by any such tree,
$$
 \boxed{\quad
    \sum_{S\ne\emptyset}\eta(\widehat f(S)^2)\le242(I(f)-\operatorname{Var}f),
              \qquad H(f)\le242 I(f) .\quad}                      \tag{1}
$$
Here $\eta(u)=-u\ln u$ with $\eta(0)=0$. More generally $242$ may be replaced by $4C+194$ for any gate collection, $C\ge4$, with $H\le C I$ on all fair restrictions of its individual gates. The proof uses the [repaired comparison](EXCESS-REPAIR.md). No bias, depth, fan-in or balance parameter enters the constant.

## 1. From a bound on fair faces to the excess on fair bits

Let $g$ be any fair sign, $p_S=\widehat g(S)^2$, $\mu_i=\sum_{S\ni i}p_S$, $I=\sum\mu_i$, $D=I-\operatorname{Var}g$. Assume $H\le C I$ on $g$ and on each one-coordinate restriction, with $C\ge4$. We show
$$
                       H(g)\le(4C+4\ln2)D .                       \tag{2}
$$
For a signed half-difference the absolute value of its mean is at most its probability of being nonzero, so $|\widehat g(\{i\})|\le\mu_i$. Consequently
$$
 \sum_i\mu_i(1-\mu_i)
 \le\sum_i(\mu_i-p_{\{i\}})=\sum_{|S|\ge2}|S|p_S\le 2D .
$$
If $I\ge4/3$ use $D\ge I-1\ge I/4$. If every $\mu_i\le1/2$ use the last display to get $I\le4D$ as well. These cases include constants.

Otherwise $I<4/3$. Take an index $i$ with maximal $a=\mu_i>1/2$, and put $s=I-a$. Then
$$
                       s+a(1-a)\le4D.                             \tag{3}
$$
When every other influence is at most $1/2$ the display above gives even $s+2a(1-a)\le4D$. Otherwise there is exactly one further influence $b>1/2$, with $b\le a<4/3-b$ and $b<2/3$. The possible loss $b(2b-1)$ is covered by $a(1-a)$, since
$$
 a(1-a)-b(2b-1)\ge(4/3-b)(b-1/3)-b(2b-1)
                      =3(2/3-b)(b-2/9)\ge0 .
$$
This proves (3).

Let $P$ be the indicator on the remaining coordinates of a change in direction $i$. Thus $P=|\partial_i g|$ for the signed half-difference. On any other edge the squared change of $P$ is at most the squared change of $\partial_i g$. Entropy tensorization on the remaining fair bits gives
$$
 h(a)\le(\ln2)\sum_{j\ne i}\Pr(P(X)\ne P(X^{\oplus j}))
     \le4(\ln2)\sum_{S\ni i}(|S|-1)p_S\le4(\ln2)D.                 \tag{4}
$$
For the first inequality use $H(P)=\mathsf I(P;X_{-i})$, expand mutual information one bit at a time and condition also on later independent bits, which increases each term. For the second use Parseval on $\partial_i g$. This includes $a=1$.

Fixing $i$ to a uniform sign gives a restriction $g'$. The [paired coefficient calculation](../sampling/TWISTS.md) gives
$$
 H(g)\le\mathbb E H(g')+h(a)+2(1-a).
$$
Indeed a pair of amplitudes $u,w$ becomes $u\pm w$ with equal probabilities. At pair mass $m=u^2+w^2>0$, $t=w^2/m$, the entropy loss divided by $m$ is
$h(t)+\ln2-h(1/2+\sqrt{t(1-t)})$. Average the first part by concavity, and bound the rest by $2\min(t,1-t)$ by integrating $\operatorname{atanh}(x)\le x/\sqrt{1-x^2}$ from zero to $2\sqrt{t(1-t)}$. Zero pairs contribute nothing. Since $\mathbb E I(g')=s$ and $2(1-a)\le4a(1-a)$, (3) and (4) prove (2). There is no division by $D$.

## 2. Biased gate inputs

Substitute constant children first. On independent signs $X_i$ with means $x_i$ and positive variances $u_i=1-x_i^2$, expand the gate in centered products,
$$
 g=\sum_A b_A\prod_{i\in A}(X_i-x_i),\qquad
 u_A=\prod_{i\in A}u_i,\quad p_A=u_A b_A^2.
$$
Let $\pi_i$ be the probability of a change on flipping $i$, so $\sum_{A\ni i}p_A=u_i\pi_i$ by orthogonality on the other inputs. Put $D_g=\sum_i u_i\pi_i-\operatorname{Var}g$. Each two-symbol choice after duplicating biased inputs into equal-mass atoms is a fair restriction with possible input flips and dummy inputs. Hence (2) applies to every final two-symbol section. On fair signs $G_2\le H$. By [the corrected estimate (2)](EXCESS-REPAIR.md),
$$
 G_2=\sum_{|A|\ge2}\mathbb E\phi\left(b_A\prod_{i\in A}(X_i-x_i)\right)
                  \le(4C+4\ln2+184) D_g,\quad \phi(z)=\eta(z^2).
$$
To pass to the raw coefficients needed for substitution, the [bias calculation](../sampling/FORMULAS.md) adds at most $(2\ln4+4)D_g$. Indeed the difference on $|A|\ge2$ between $p_A\ln(1/b_A^2)$ and the corresponding term of $G_2$ is $p_A\sum_{i\in A}(\ln4-2h(\Pr(X_i=1)))$. This follows by expanding the logarithm and using that tilting a sign law by $(X_i-x_i)^2/u_i$ interchanges its two probabilities. Sum using $\sum_{|A|\ge2}|A|p_A\le2D_g$. On a singleton $|b_i|\le\pi_i$, and $z^2\ln(1/z^2)\le2z(1-z)$ for $0\le z\le1$. Thus the singleton sum is at most $2\sum_i u_i(\pi_i-b_i^2)\le4D_g$. Since $188+8\ln2<194$,
$$
              \sum_{A\ne\emptyset} p_A\ln(1/b_A^2)
                              \le(4C+194)D_g .                     \tag{5}
$$
Omit zero terms. Using biased orthonormal entropy without the correction already fails on a biased dictator.

## 3. Disjoint substitution

Write $E(f)$ for the nonempty sum in (1), $D(f)=I(f)-\operatorname{Var} f$. For $f=g(f_1,\dots,f_r)$, independence gives the exact recursions
$$
 E(f)=\sum_{A\ne\emptyset} p_A\ln(1/b_A^2)+\sum_i\pi_i E(f_i),
 \qquad D(f)=D_g+\sum_i\pi_i D(f_i).
$$
Indeed the label with nonempty components in exactly the children indexed by $A$ has amplitude $b_A$ times the product of their nonempty amplitudes. Their total mass at this $A$ is $p_A$. Summing the log contribution of child $i$ gives multiplier $\sum_{A\ni i} p_A/u_i=\pi_i$. A changing edge of that child changes the gate independently with the same probability. This proves both recursions. The assertion for $E$ follows by induction from zeros at leaves, using (5). The empty label costs at most $\operatorname{Var}f$ and $4C+194\ge1$, giving the full entropy bound. [Shared inputs](FAILURES.md) can break these recursions.
