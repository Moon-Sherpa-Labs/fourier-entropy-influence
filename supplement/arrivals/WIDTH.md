# A variation bound when a martingale has few live values

This is the real-variable estimate used in [the prefix theorem](PREFIX.md). It counts values at a time, with **no lower bound on their probabilities**. It is important to allow early terminations. Logs elsewhere are natural. Here $p=3/2$.

## Statement

Consider a finite tree with each live node having two equiprobable children with real values $x+d,x-d$, where $x$ is the node value and $d\ge0$. There may be many live nodes of the same value with different choices of $d$, including zero. A terminal node keeps its value forever but no longer counts as live. Assume that at each depth there are at most $M$ distinct **live values**. If all node values, including terminal values, lie in $[-1,1]$, then
$$
              \mathbb E\sum_{s<\tau}|X_{s+1}-X_s|^p
                    \le A_M,\qquad A_0=0,\quad A_M=2^{40M}\ (M\ge1). \tag{1}
$$
Here $X$ is the path of values and $\tau$ is termination. A mixture over starting nodes with the same joint width constraint works too. On an interval of radius $b$, multiply the right side by $b^p$ by translation and scaling. For radius zero the left side vanishes.

## 1. Blocks of times

Induct on $M$, with zero obvious. For $M\ge1$ fix an arbitrary finite horizon $N$. Let $A$ be the supremum of the left side at width at most $M$ and horizon at most $N$. This is finite by $2^p N$. We may use $A$ recursively on smaller spatial intervals before getting a bound independent of $N$.

Set $\delta=2^{-20}$ and $h=\delta/2$. Write $m_s$ for the probability of being live at depth $s$, with $m_N=0$. Starting at depth $t$ of positive live mass, take $u\ge t$ last with $m_u\ge(1-\delta)m_t$. Work on steps starting at $t,\ldots,u-1$, and charge the step starting at $u$ separately at cost at most $2^p m_t$. Start the next block at $u+1$ if possible. The sum of the starting masses is at most $1/\delta$ by geometric decrease.

Within this block use probability conditional on being live at $t$. All martingale statements below refer to this probability, retaining all paths on which termination occurs. Up to and including time $u$ at most $\delta$ of the paths have terminated. If there exists a time in $[t,u]$ when the live values have diameter at most $\delta$, use the **last** such time $j$ and choose any live value $c$ there. Then
$$
                 \mathbb E|X_j-c|\le\delta+2\delta=3\delta,
 \qquad \mathbb E|X_s-c|\le3\delta\quad(t\le s\le j).                 \tag{2}
$$
The second inequality follows by taking conditional means. At every such $s$ some live value is within $4\delta$ of $c$, since the live mass is at least $1-\delta>3/4$. The early part runs from $t$ to $j$ and includes steps starting before $j$. If $j<u$, charge the step starting at $j$ separately by $2^p$ and take the late part from $j+1$ to $u$. If there is no such $j$, use only a late part from $t$ to $u$. Every step in the late part starts at a time of live diameter larger than $\delta$.

## 2. Excursions within either part

In each part start a piece at the current live value $z$ and stop at the first time the displacement from $z$ is at least $h$, the path terminates or the part ends. Repeat while live and there are further steps in that part. Omit empty pieces. The **expected total number** of pieces in the block's two parts is at most $2+h^{-2}$. Indeed every piece except possibly the last in each part ends with displacement at least $h$. Expected squared displacements summed over the pieces are bounded by the full block's expected sum of squared jumps, at most one. To see this, expand each stopped squared displacement. Cross terms have zero conditional means since membership of the next jump is decided before that jump. The sum of expected squared jumps telescopes in the second moment. These arguments use only finite trees.

Call an early piece central if $|z-c|\le5\delta$. All the live values **within a noncentral piece**, including any late piece, have width at most $M-1$ at each step. For an early piece the interval $|x-z|<h$ omits a live value within $4\delta$ of $c$ at every such time by (2). For a late piece the interval has diameter at most $\delta$ and cannot include all live values. This argument uses the live values of the whole block at that time. A piece means the subtree conditional on a particular starting node with its absolute starting time fixed.

There is a better count for central pieces. Use the convex function
$$
 G(y)=
 \begin{cases}
     y^2/(12\delta),& |y|\le6\delta,\\
     |y|-3\delta,& |y|\ge6\delta .
 \end{cases}
$$
At an early stop value $v$ of a central piece the remainder
$G(v-c)-G(z-c)-G'(z-c)(v-z)$ is nonnegative and is at least $h^2/(12\delta)=\delta/48$ if $|v-z|\ge h$. Indeed the first distance $h$ in either direction is in the quadratic part and the remainder is nondecreasing along each ray. The linear terms have zero conditional means, by the martingale property up to each bounded stop. Sum these remainders over **all** early pieces, including the noncentral ones, using convexity for them. The expected sum is at most $\mathbb E G(X_j-c)\le3\delta$ by telescoping and (2). So the expected number of central pieces is at most $144+1=145$, allowing one without such displacement.

## 3. Local bounds, large jumps and closure

A piece is confined to $|x-z|<h$ before its last jump. To apply a bound requiring confined *terminal* values too, stop it immediately before a jump with $d>2h$. This is a legitimate stopping rule at the parent, because the two possible absolute displacements are equal and known there. Either outcome of the skipped jump would have ended the piece. The shortened tree has all its values within $3h$ of $z$. The skipped jumps taken together cost at most $(2h)^{-1/2}$ in conditional expectation in the block, since $d^p\le d^2/\sqrt{2h}$ there and the quadratic budget is one. Counting the original pieces in §2 remains valid.

A shortened central piece therefore costs at most $(3h)^p A$ in conditional expectation at its start. Every other shortened piece costs at most $(3h)^p A_{M-1}$ by induction. Multiplying by starting probabilities and summing over the blocks, including both possible separately charged steps, gives
$$
 A\le\delta^{-1}\left[
       145(3h)^p A+(2+h^{-2})(3h)^p A_{M-1}
                  +(2h)^{-1/2}+2^{p+1}\right].                   \tag{3}
$$
Here $145(3/2)^{3/2}\sqrt{\delta}<1/2$. Also $(2+h^{-2})\le6\delta^{-2}$ and $(3h)^p<2\delta^{3/2}$. After absorption (3) is bounded by $2^{36}(1+A_{M-1})\le2^{40M}$. This does not depend on $N$, proving (1).

No rule that the live diameter must grow was used. A width-two tree started at zero can split into $\pm1/2$ and then from each of these reach zero or $\pm1$, terminating only at the latter two values at that step. Its live diameter decreases from one to zero. Counting all the stopped values in the width would also give a different hypothesis from the one used for subtrees here.
