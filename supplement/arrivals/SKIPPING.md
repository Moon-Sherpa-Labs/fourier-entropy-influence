# Keeping only selected times

The real estimate [WIDTH](WIDTH.md) is useful even if the steps where we want to apply it are far apart. We need to allow **arbitrary finitely supported martingale transitions**. Two changes matter. Very unequal jumps can overshoot the interval on one outcome only, and a count of extra restarts paid by global quadratic variation would be too costly on central pieces.

## 1. The same bounded variation estimate

Claim (1) of WIDTH with the same $p=3/2$ and $A_M=2^{40M}$ for $M\ge1$, allowing arbitrary finite transitions with conditional mean equal to the current value. Retain the same width on live values. Use the same proof by induction on $M$ and bounded horizon, with $\delta=2^{-22}$ and $h=\delta/2$. Use the following changes.

At a live node of value $x$, expose its next jump as a mixture of zero jumps and two-outcome jumps of mean zero. For example, match the positive first moments of the jump law to its negative first moments in absolute value. A matched amount $r$ at lengths $a,b>0$ uses probabilities $r/a,r/b$ at $a,-b$. All matched amounts together use exactly the nonzero probabilities. Child identities can be retained on the atoms, including when their values coincide. The choice of mixture component does not add any time step.

In an excursion started at $z$, while $|x-z|<h$, put $t_0=2h$. The aim is to use an auxiliary martingale with terminal values within $3h$ of $z$. If both jumps are at most $t_0$ in length, use them unchanged. If both are longer, end the auxiliary process here, or equivalently make its next value $x$ and terminate. Both actual jumps end the piece. In the remaining case reflect signs if necessary to have jumps $a,-b$ with $0<a\le t_0<b$ and probabilities $p_a=b/(a+b)$, $p_b=a/(a+b)$. In the auxiliary tree use lengths $a,t_0$ with probabilities $p'_a=t_0/(a+t_0)$, $p'_b=a/(a+t_0)$. Couple this to the actual path as follows.

* On $p'_a$ of the total conditional probability take the actual small jump and follow the usual rule, stopping if outside or terminal.
* On the true large outcome end the actual piece. On the remaining small-outcome probability
$$
       v=p_a-p'_a=p_b\,\frac{b-t_0}{a+t_0}\le p_b b/t_0          \tag{1}
$$
also end the actual piece, even if inside. Restart next step if the path is still live and there is time. On both of these outcomes assign the auxiliary terminal value $x-t_0$.

This is a random stopping rule for the **actual** paths, using an extra coin on the observed small outcome. Future transitions of actual paths are unchanged. The auxiliary tree has only original values at live nodes, has their original time indices and is a martingale by construction. The auxiliary terminal values never need to obey a width constraint. Allowing internal randomization in the induction is harmless since the claim is for arbitrary finite transitions, including transitions to multiple nodes of the same value.

The cost of actual jumps left out of the auxiliary estimate is at most $2t_0^{p-2}$ in expectation per block. Indeed the large jumps themselves use at most $t_0^{p-2}$ times their squared cost. Also $v a^p\le p_b b t_0^{p-1}\le p_b b^2 t_0^{p-2}$. All these charges use the actual second moment budget. The ordinary exit count by squared displacement still applies to the actual stopped pieces. Extra endings in (1) contribute at most $t_0^{-2}$ to the expected count since $v\le p_b b^2/t_0^2$. Thus the expected total is at most $2+h^{-2}+t_0^{-2}$.

For central pieces the Huber function $G$ of WIDTH controls extra endings as well. At displacement $s\ge h$ from a central start its remainder is at least $s h/(12\delta)=s/24$ by convexity along a ray and the lower bound at $h$. A true jump of length $b>2h$ from within the piece ends at displacement at least $b/2$ from the start, with remainder at least $b/48$. Thus in expectation the extra count (1) from central pieces is at most $48/t_0$ times the expected sum of the actual convex remainders, at most $144$. This argument uses the large outcome paired with each extra ending at the same live node. Including ordinary exits and the last piece gives a bound of $289$.

The rest of the proof of WIDTH, including (2) there and the exclusion of a live value on all noncentral pieces, now gives
$$
 A\le\delta^{-1}\left[
  289(3h)^p A+(2+5\delta^{-2})(3h)^p A_{M-1}
                            +2\delta^{-1/2}+2^{p+1}\right].
$$
The coefficient of $A$ is less than $1/2$. Using $2+5\delta^{-2}\le7\delta^{-2}$ gives $A\le2^{39}(1+A_{M-1})\le 2^{40M}$. This proves the claim. In particular it does not require a lower bound on the size of a nonzero probability.

## 2. An estimate with no bounded range assumption

For a finite real martingale with live width at most $M\ge1$, terminal value $g$, and $m=\mathbb E g^2$, we have
$$
 \mathbb E\sum_s |X_s|^{1/2}|\Delta_s|^{3/2}
                     \le 2^{40M+5}m,\qquad \Delta_s=X_{s+1}-X_s .  \tag{2}
$$
Start new pieces successively at the current value $z$. If $z=0$, take one step with zero contribution and start afresh. Otherwise use $h=|z|/2$ and $t_0=|z|$ and the stopping and coupling rule of §1, without time blocks. On a piece $|X_s|\le3|z|/2$ before any jump. The auxiliary bound at radius $3h$ therefore costs at most $(3/2)^2 A_M z^2$ for the weighted contribution of the retained jumps, conditional on its start. The omitted jumps cost at most $2\sqrt{3/2}\,m$ in total by the same squared-jump charge as above, since $\sqrt{3|z|/2}\,t_0^{-1/2}=\sqrt{3/2}$.

The expected sum of $z^2$ over the pieces is at most $9m$. Indeed pieces ending at displacement at least $h$ cost at most four times the expected squared displacement in total, at most $4m$. The extra endings charge at most $m$ by $vz^2\le p_b b^2$. A last piece ending closer than $h$ has $z^2\le4g^2$, contributing at most $4m$. Zero starts have no cost. This proves (2) by addition.

## 3. Varying the width with time

For a finite real martingale with deterministic terminal time $N$ and no early stops let $M_s$ be the number of distinct possible values at time $s$. For any integer $M\ge1$, keep the times $s<N$ with $M_s=M$ and append the terminal time. This subsequence is a martingale with live width at most $M$, possibly with very unequal conditional probabilities. At any kept time, if the next retained time is $t$, then
$$
 \mathbb E[|X_t-X_s|^{3/2}\mid\mathcal F_{s+1}]
                       \ge |X_{s+1}-X_s|^{3/2}
$$
by conditional Jensen. Multiply by $|X_s|^{1/2}$. Applying (2) to each subsequence and using $\sum_{M\ge1}2^{-M}=1$ proves
$$
 \boxed{\displaystyle
      \mathbb E\sum_{s<N}2^{-41 M_s}|X_s|^{1/2}|\Delta_s|^{3/2}
                                         \le32\,\mathbb E g^2 .} \tag{3}
$$
Only a deterministic choice of times was used in this last argument. Selecting different times on different paths need not preserve the stated width after reindexing.
