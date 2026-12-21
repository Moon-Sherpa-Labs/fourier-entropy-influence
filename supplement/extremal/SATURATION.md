# How large a part of a label can the move control?

Let $f$ be a nonconstant sign with maximal ratio $C=H/I$ through its dimension. For its Fourier sample $S$ write
$$
       p_U=\widehat f(U)^2,\quad c(U)=\Pr(S\supseteq U)
           =\mathbb E(D_U f)^2,\quad v=\Pr(S\ne\emptyset).
$$
Here $D_U f$ averages against the full character on the $U$ face, leaving all other inputs as arguments. Call $U$ saturated when this derivative takes values only in $\{0,1,-1\}$. This includes singletons and the empty set. Set
$$
                 m(S)=\max_{U\subseteq S,\ U\ {\rm saturated}}|U|.
$$
Only labels of positive probability are used. Every subset of such a label has $c(U)>0$.

**Necessary estimate.** With $a=3/\ln2$ one has
$$
 \boxed{\qquad C(\mathbb E m(S)-I/2)\le I+(a-1)v .\qquad}       \tag{1}
$$
Consequently a lower bound $\mathbb E m\ge(1/2+\delta)I$ for all exact maximizers with $C>C_0$ would imply a universal bound $\max(C_0,a/\delta)$. No such lower bound is established. The unrestricted claim for every maximizer, without the exception at small $C$, is false.

**Proof.** On a face where $D_U f=\pm1$, the sign is exactly the corresponding parity up to that sign, by equality in an average of signs. Take all these faces as the event in [RELOCATION](RELOCATION.md), with the $x$ bits indexed by $U$ and $R$ the full label on them. For a nonempty saturated $U$ the remaining slices have zero $R$ coefficient. Thus the original overlap vanishes, $\mu=c(U)$, and (5) there gives $-\log_2 c(U)\ge C|U|-a$. For any nonempty $S$ take a maximizing $U$ inside it. By containment,
$$
                 -\log_2 c(S)\ge C m(S)-a.
$$
On the other hand $D_S f$ takes values in $2^{1-|S|}\mathbb Z$. Therefore
$$
 \sqrt{p_S}\le\mathbb E|D_S f|\le2^{|S|-1}c(S),\qquad
          -\log_2 c(S)\le \tfrac12\log_2(1/p_S)+|S|-1 .
$$
This uses the original unsmoothed derivative. It is also the endpoint version of the [containment comparison](../smoothing/SCALES.md). For the empty label $c(\emptyset)=1$ and $m=0$. Averaging and using $H=CI$ gives (1), even after dropping the nonnegative contribution of the empty label to $H/2$.

**Obstruction.** For any unate sign, meaning it becomes monotone after input sign changes, no restriction to two or more variables can be full parity up to sign. Such a parity changes orientation in one variable when another is flipped. Consequently every positive-probability nonempty $S$ has $m(S)=1$. For a point flip in dimension $n$ the ratio $\mathbb E m/I=v/I$ is $2(1-2^{-n})/n$, already strictly below $1/2$ at $n=4$. This is an actual maximizing example by the [unpruned finite comparison](SEARCH.md). The ratio tends to zero for the family, though these signs are not known to maximize the ratio in general. The failure is in the proposed coverage hypothesis. Equation (1) is unaffected.
