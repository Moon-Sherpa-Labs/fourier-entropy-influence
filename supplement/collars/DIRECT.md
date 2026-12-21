# The obstruction already occurs on unmodified products

The thin exceptional set in [ROUNDING](ROUNDING.md) was built deliberately. Here we use just the original [taper](../leveled/TAPER.md), on a one-point seed. All signs agreeing on the saturated set incur the loss.

Use as seed the sign negative at the origin of the $k$-cube and positive everywhere else, $k\ge6$. Its influence is $I_0=k2^{1-k}$, by the $k$ boundary edges. Use $m=\lfloor(d-4w-1)/I_0\rfloor$, $w=\lceil\sqrt d\rceil\ln d$, take the product with a fresh parity bit, and apply the fixed sensitivity taper and degree completion. Call the original product $F$. A block is active at weight zero, near at weight one, and far otherwise. If there are $a$ active and $j$ near blocks, then
$$
                          s_F=1+ka+j.
$$
The plus one comes from parity. Let $l=\lfloor mI_0+w\rfloor$. At $ka+j=l$ the input is saturated, since $|l-mI_0|\le w$ for large $d$. We have $k\le l<m$ eventually.

For every sign $b$ agreeing with the tapered values on the saturated set,
$$
             s_{\max}(b)\ge\min(m+1,(k-1)(l-k+1)).                 \tag{1}
$$
Indeed, suppose the maximum is smaller. On inputs with $a=0$ or $1$ and $j>l-ka$, there are $(k-1)j$ ways to change a near block to weight two. These preserve $F$ and reduce $j$ by one. At least one preserves $b$, because $(k-1)j\ge (k-1)(l-k+1)$. Thus any discrepancy there propagates by descent to a discrepancy at $ka+j=l$, impossible. At an all-near input $b$ must therefore agree with $F$, and likewise after changing any one near block to active or flipping parity. This forces $m+1$ changing neighbors for $b$, a contradiction. All dummy bits can be held fixed.

For each fixed $k\ge6$, $2^{k-1}/k>k-1$, so (1) gives a lower limit at least $k-1$ after division by $d$. This permits arbitrarily large losses even without adding the signed profile of ROUNDING. The seed ratios themselves tend to $4\ln2$ by [the one-point calculation](../leveled/POINT.md).

## A quantitative version allowing errors on saturated points

For clarity, this bound addresses a limited error regime. Let $r=s_{\max}(b)<m+1$ be arbitrary with $r<(k-1)(l-k+1)$. Let $E$ consist of disagreements $b\ne F$ on the layer $ka+j=l$. Its fraction of the **whole cube** satisfies
$$
 \Pr(E)\ge 2^{-km}
 \min_{a=0,1} \frac{\prod_{i=l-ka+1}^{m-a} ((k-1)i-r)}
                         {2^{m-a-l+ka}\,(m-a-l+ka)!}.             \tag{2}
$$
An empty product is one. Fix the padding bits and choose one all-near word in the original blocks. At one of the two assignments of the parity bit or at a one-block activation neighbor there must be a disagreement, since otherwise all $m+1$ changes persist. This starts a descent at $a=0,j=m$ or $a=1,j=m-1$. At $j=i$ there are at least $(k-1)i-r$ disagreement-preserving descendants with that same $a$. The number of steps is $h=m-a-l+ka$. An endpoint with $h$ weight-two blocks has at most $2^h h!$ such incoming paths by choosing their order and the one retained site per block. Moreover there are $2k^m$ choices of initial all-near word including both parity values. Counting over them gives the following stronger bound, which also justifies the normalization in (2).

For each such choice select one initial discrepancy among the input itself, its parity neighbor and its $m$ activation neighbors. One selected starting point arises from at most $\max(2,k)=k$ initial words, because a point with one active block has at most $k$ near parents. Thus for each padding assignment we have at least $2k^{m-1}$ distinct starting points. Apply the descendant count to each; $a$ is preserved, so endpoint sets for the two values of $a$ are disjoint, and the bound $2^h h!$ on incoming paths includes all starting points. Divide by $2^{km+1}$ to obtain (2) even with an additional factor $k^{m-1}$. This counting proof uses integer degrees and counts points, not entropy approximations. The bound permits errors far smaller than typical asymptotic entropy tolerances. In particular it does not rule out an $o(1)$-error approximation that changes some saturated signs.
