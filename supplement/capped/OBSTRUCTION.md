# Disjoint subcubes can spend almost all index entropy on cut edges

We show that a uniform proportional decrease of the deficit per bit of index entropy in [DISJOINT (1)](DISJOINT.md) is impossible. This holds even for large deficits and, conditionally on divergent Boolean ratios, even along a sequence with divergent ratios. It does **not** assert the existence of such ratios. All entropies are in bits.

A prior argument gave the weaker coefficient $64/(64+r)$. The sharp part below concerns the pivotal estimate on a single restriction.

Let $g_r$ on $3^r$ bits be the complete depth $r$ tree of majority of three, with $g_0$ a single input. It is balanced. For a nonempty set $A$ on $d$ bits, write $\widetilde A$ for its inverse image under $d$ disjoint copies of $g_r$. For **every** family of pairwise disjoint coordinate subcubes covering $\widetilde A$, keep the nonempty pieces, with notation $J,c,k_J$ as in [DISJOINT](DISJOINT.md). Then for
$$
                 R_r=\frac{2}{r+2},\qquad a_r=\frac8{r+1}
$$
we have
$$
  \boxed{\quad 0\le D(\widetilde A)-\mathbb E D(\widetilde A'_J)
      = H(J)-2c/|\widetilde A|
      \le R_r\,H(J).\quad}                        \tag{1}
$$
The coefficient tends to zero. It applies uniformly over the number of blocks, outer set, disjoint patterns, sizes and coordinate choices.

## 1. Two bounds inside a restricted majority tree

Fix any $k$ leaves to prescribed values, using independent fair bits on all others. Write $s=2^r$, $p_y=\Pr(g_r=y)$ under this restriction and $T_y$ for the conditional expected number of **fixed** leaves pivotal at the input given $g_r=y$. A flip of a fixed bit for this purpose is evaluated in the original function. Whenever $p_y>0$,
$$
        T_y\le R_r k,\qquad -\log_2(2p_y)\le a_r k .               \tag{2}
$$
In addition $|2p_y-1|\le k/s$, the number of pivotal leaves at any input is at most $s$ and $-\log_2 p_y\le s$. The last two follow recursively since only two children can be pivotal, and fixing certificates for two agreeing children suffices to certify the output. At any input there is such a certificate of size $s$. At an input consistent with the restriction it costs at most $s$ more fair bits to realize it. For the bias bound, take all fixed leaves to have the same sign, using monotonicity and global sign symmetry. On nonnegative child biases the output bias is $(u+v+w-uvw)/2\le(u+v+w)/2$. Induction proves the bound.

**Pivotal count.** The root claim for $r=0$ is immediate. For $r\ge1$ let $k_i$ be the number fixed in child $i$, and $p_i$ its chance of output $y$. Let $t_i$ be the conditional probability given parent output $y$ that child $i$ is pivotal for the parent. On this event child $i$ has output $y$ and the other two children disagree. Independence of the unrevealed child inputs implies
$$
            T_y=\sum_i t_i T_{i,y}
               \le R_{r-1}\sum_i t_i k_i,\qquad \sum_i t_i\le2 ,
$$
omitting impossible child outputs. The conditional expectation identity uses the child's law given its own output, since disagreement of the siblings is independent of its inputs.

Use the following scalar inequality, proved just below. With $z_i=\min(1,2k_i/s)$ we have $|2p_i-1|\le z_i$ by the bias bound and
$$
              \sum_i(1-t_i) z_i\ge \tfrac12\sum_i t_i z_i .        \tag{3}
$$
Hence
$$
 \sum_i (1-t_i)k_i\ge \frac s4\sum_i t_i z_i
              \ge\frac12\sum_i t_i T_{i,y}=T_y/2 ,
$$
because $T_{i,y}\le \min(k_i,s/2)$. Thus $T_y\le R_{r-1}(k-T_y/2)$ and rearrangement gives $R_r=2/(r+2)$.

This is sharp for the fixed-leaf estimate at every depth. Start with a fixed leaf. At each root use the same construction recursively to force two children to $y$, and certify the third to the opposite value with $s/2$ fixed leaves. The first two children remain pivotal on every completion. This fixes $(1+r/2)2^r$ leaves and makes exactly $2^r$ of the fixed leaves pivotal. We do not claim the constant in (1) is sharp for full partitions.

**Proof of (3).** Let $M=p_1p_2+p_2p_3+p_3p_1-2p_1p_2p_3>0$. For distinct $i,j,k$, $1-t_i=p_jp_k/M$, since both siblings must have output $y$ when the parent has that output and child $i$ is not pivotal. Thus for $Z=\sum z_i$ the desired inequality is $3\sum_i z_i p_jp_k\ge MZ$. For positive $p_i$, dividing by $p_1p_2p_3$ reduces it to
$$
                  2Z+\sum_i(3z_i-Z)(1/p_i-2)\ge0 .
$$
The case of a zero $p_i$ follows by continuity in the undivided form, moving each $p_i$ slightly toward $1/2$ within its permitted interval. If all $z_i$ are equal we are done. Otherwise put $a=Z/3$. For $z_i\ge a$ the worst lower bound on $1/p_i-2$ is $-2z_i/(1+z_i)$. For $z_i<a$ its largest value is $2z_i/(1-z_i)$. It therefore suffices to prove
$$
     \sum_{z_i\ge a} \frac{z_i(3z_i-Z)}{1+z_i}
            +\sum_{z_i<a}\frac{z_i(Z-3z_i)}{1-z_i}\le Z .          \tag{4}
$$
If two entries $t,u$ are at least $a$, with remaining entry $w<a$, use $z/(1+z)\le1/2$ to bound the left side by
$$
          (t+u-2w)(1/2+w/(1-w))
               \le (t+u)(1+w)/2\le Z ,
$$
where $t+u\le2$. If only $t$ is at least $a$, replace the other two by their average $w$. This increases or preserves the expression since $z(Z-3z)/(1-z)=3z-(3-Z)z/(1-z)$ is concave. We need
$$
        2(t-w)\big(t/(1+t)+w/(1-w)\big)\le t+2w .
$$
After clearing the positive denominators the slack is $t(1-t)+w(2+t-t^2-2tw)\ge0$ since $0\le w\le t\le1$. This proves the scalar inequality without numerical optimization.

**Log probability.** Put $L=-\log_2(2p_y)$. For $k\le s/2$ the bias bound and convexity of $-\log_2(1-z)$ on $[0,1/2]$ give $L\le 2k/s\le a_r k$. If $k>s/2$ and $r\le3$, use $L\le s\le2k$. In the remaining case $r\ge4$, it suffices to handle $s/2<k<s(r+1)/8$ since otherwise $L\le s$ suffices. At least two child probabilities are positive. For any such pair $i,j$, $p_y\ge p_i p_j$ and induction gives
$$
              L\le1+(8/r)(k_i+k_j).
$$
If all three are positive, choose the two smallest counts. The gap from $(8/r)(2k/3)$ to $8k/(r+1)$ is $8k(r-2)/(3r(r+1))\ge1$, using $k>s/2$ and $2^r\ge r+1$. If just two are positive, the zero child has at least $s/2$ fixed leaves by the bias bound. The gap from $(8/r)(k-s/2)$ to $8k/(r+1)$ is $(8/r)(s/2-k/(r+1))>3s/r\ge1$. This proves (2).

## 2. Passing to arbitrary inverse images

For a pattern $C$ with $k$ fixed leaves, first condition on all block outputs. Given an output word $z$ and compatibility with $C$, the blocks are independent with their respective restricted conditional laws. Any fixed position taking a point out of $\widetilde A$ must be pivotal for its block. Therefore, conditional on $\widetilde A\cap C$, the expected number of fixed positions with missing neighbor is at most $R_r k$ by (2).

Given any compatible output word $z$, independence and balance give
$$
   \Pr(C\mid z)=2^{-k}\prod_i 2\Pr(g_r=z_i\mid C_i)
                                      \ge 2^{-(1+a_r)k}.
$$
Here $C_i$ is the pattern in block $i$. This argument requires care. Some words of $A$ may be **incompatible** with $C$. The lower bound does not apply to them. For example take one block, $A$ the full one-bit set and $C$ a minimum certificate of the positive output. Then the negative word has probability $1/2$ and is incompatible. Thus one cannot simply average the estimate over $A$ as if all words contributed it. In the full outer cube this particular bound happens to hold for the average by uniformity. The earlier draft is preserved.

Instead, since the subcubes are disjoint, $\sum_j 2^{-k_j}\le1$. By the entropy inequality against the normalized subcube volumes we get $H(J)\le\mathbb E k_J$. At each point of $\widetilde A$ every fixed position with a present neighbor crosses to another piece. Every crossing uses a fixed position at each endpoint. Thus
$$
      2c/|\widetilde A|\ge(1-R_r)\mathbb E k_J\ge(1-R_r)H(J).
$$
Use [DISJOINT (1)](DISJOINT.md) to prove (1) here. Only the pivotal part of (2) is needed. The second part still gives a pointwise estimate given a compatible word.

The bound on block outputs by itself does not guarantee an unconditional pointwise bound relative to the uniform law of $A$. For a strict failure, take $m$ outer bits, $A$ consisting of every word starting with zero and a single word starting with one. Let $C$ certify a one in the first block using $s$ fixed leaves and leave all other blocks free. Then $\Pr(C\mid \widetilde A)=2^{1-s}/(2^{m-1}+1)<2^{-(1+a_r)s}$ once $m>2+a_r s$. This can occur among disjoint subcubes by completing the pattern with singleton cells outside it.

## 3. Size of the obstruction and conditional implication for FEI

Write $m=m(A)$, $B=B(A)$ and $b=b(A)$. By balance of $g_r$, the composed indicator has the same density and
$$
 \begin{split}
 m(\widetilde A)&=(3/2)^r m,\\
 B(\widetilde A)&=B+\tfrac12 m H(g_r),\\
 D(\widetilde A)&=(3/2)^r m-b .
 \end{split}
$$
Indeed in the Walsh expansion each active outer bit produces an independent nonempty frequency of its block. These frequencies recover the full outer label because the inner constant coefficient is zero, so there are no cross terms between outer labels. Each input of majority of three has influence $1/2$ and the expected degrees multiply. The choice $A=\{1\}$ on one bit alone gives $D(\widetilde A)=(3/2)^r-1$ tending to infinity.

For a conditional reduction, suppose the Boolean optimum is infinite. By [the single-set identity](../vector/INDICATORS.md), $B(A)/m(A)$ is then unbounded since $b\le m$ and the set ratio is $2(B+2b)/m$. For each $r\ge1$ choose $A$ with $B/m\ge r(3/2)^r$. The composed set has
$$
    B(\widetilde A)/D(\widetilde A)\ge r,\qquad
    b(\widetilde A)/D(\widetilde A)\le1/((3/2)^r-1).
$$
If desired take a Cartesian power of the original $A$ before composing, making $b,D$ arbitrarily large with the same ratios. The maximum missing-neighbor probability per leaf of the composed set is at most $2^{-r}$. This follows by multiplying the individual spectral inclusion probabilities at each depth and using $2\Pr(i\in S)\le1$ at the outer indicator. All disjoint subcube covers of these sets still obey (1).

Thus a bound on $B/D$ even just along these inverse images with $r\to\infty$ would suffice for FEI. A proportional deficit decrease per bit of index entropy cannot be assumed on that class. No unbounded Boolean ratios are produced by the tree construction alone.

For arbitrary outer **signs** $f$, the same pivotal proof gives a related direct obstruction. For a disjoint subcube partition of the full input cube of $F=f\circ g_r$ with the uniform input law,
$$
       I(F)-\mathbb E I(F|_{C_J})\le R_r H(J).
$$
In fact the left side is the average number of pivotal fixed leaves and $H(J)=\mathbb E k_J$. Hence induction using a fixed positive multiple of the cost of all queried bits faces the same limitation for signs.
