# Exact fractional-cover optimum for a one-point flip

This sharpens [the leading-order bound](../capped/MARGINAL.md). All costs here are in bits. Let $n\ge1$ and let the sign $f$ differ from a constant only at the origin. Consider all finite families of coordinate subcubes $C$ with positive weights $\lambda_C$ such that at every vertex the sum of incident weights is one. Merge duplicate subcubes by adding weights. For a uniform point followed by a random incident subcube drawn using these weights let $\rho_i$ be the probability that the pattern fixes $i$ and $q_i$ the probability that it both fixes $i$ and the point is pivotal in this direction. Write $q=\sum q_i$.

The exact answer for the price in [FRAME (6)](../capped/FRAME.md) is
$$
 \boxed{\quad
 \min_{q>0}\frac{2\sum_i \rho_i h_2(q_i/\rho_i)}{q}
       =\frac2n\sum_{d=0}^{n-1}2^d h_2(2^{-d})
       =n-1+\frac2{\ln2}-O(1/n).\quad}                            \tag{1}
$$
Terms with zero prefactor are zero. Every minimizer is a first-one partition in some coordinate order, possibly mixed with the single full cube. In that partition the pattern specifies all bits up to and including the first one. The origin has its own singleton cell. A mixture must give this partition positive weight. Permuting bits and translating gives the same result at any exceptional point.

This is a limitation of the price obtained by treating pivotal directions separately. Its growth does not give growing Boolean entropy divided by influence.

## 1. Projecting the cover at the exceptional point

Choose an incident pattern at zero and write $F$ for its random fixed set, $t_i=\Pr_0(i\in F)$, $T=\mathbb E_0|F|$. By equality of total fixing weights at the two endpoints of the pivotal edge in each direction,
$$
                      q_i=2^{1-n}t_i,\qquad q=2^{1-n}T .
$$
Thus $T>0$ is the nondegeneracy condition.

First take any fractional cover of any binary cube. The chance that a given bit is fixed to one is half the chance it is fixed. In fact all cells leaving this bit free put equal mass on either value and the overall point is uniform. Thus the expected number of fixed bits equals twice the expected number fixed to one. The latter count is at least the indicator that the sampled pattern excludes zero. Consequently
$$
       \mathbb E k\ \ge\ 2\left(1-\sum_{C\ni0}
                                      \lambda_C 2^{-k_C}\right),   \tag{2}
$$
where $k_C$ counts the specified positions. This inequality includes the zero-dimensional cube.

Fix a subset $U$ of positions in the original cube. On each slice with the exterior bits fixed, intersect the patterns with the slice and retain the weights of the nonempty intersections. This is a fractional cover on $U$. In (2) rewrite the right side as twice the sum over patterns at the slice origin of their weights times one minus their relative volume. These terms are nonnegative. Retain just those patterns containing the original origin. Such a pattern occurs on a proportion $2^{-|F\setminus U|}$ of the exterior assignments, and in those cases its relative volume in the slice is $2^{-|F\cap U|}$. Averaging gives
$$
  \boxed{\quad
        \sum_{i\in U}\rho_i\ge
         2\mathbb E_0\big[2^{-|F\setminus U|}-2^{-|F|}\big].
        \quad}                                                      \tag{3}
$$
The expected count on the left includes all patterns, also those missing the exceptional point. The subtraction inside the average is essential.

## 2. From all subset inequalities to the optimum

Order the coordinates with $t_i>0$ by increasing $\rho_i/q_i$, breaking ties arbitrarily. Write $U_j$ for the prefix of length $j$. In formulas involving this order index the coordinates by their ranks. Let $g_i$ be the successive increments of the right side of (3) on the prefixes, starting at zero. Explicitly, for $k=|F|$ and local rank $a_i=|F\cap U_i|$ when $i\in F$,
$$
            g_i=\mathbb E_0[\mathbf1_{\{i\in F\}} 2^{a_i-k}].
$$
We have $g_i\ge q_i$ since $a_i\ge1$ and $k\le n$, and $\sum_{i\le j}(\rho_i-g_i)\ge0$ for every prefix. Positions with $t_i=0$ have no entropy cost and are absent from $F$ almost surely.

For $x\ge q_i>0$ let $P_i(x)=x h_2(q_i/x)$. This is strictly concave and increasing, with derivative $-\log_2(1-q_i/x)$ in the interior. Thus
$$
                         \sum_i P_i(\rho_i)\ge\sum_i P_i(g_i).      \tag{4}
$$
Indeed the initial indices with $\rho_i=q_i$ have $g_i=q_i$ by the prefix inequalities. On the others use the tangent at $\rho_i$. The difference is at least $\sum_i P_i'(\rho_i)(\rho_i-g_i)$, nonnegative by summation by parts since the derivatives are nonincreasing in this order and nonnegative. Strict concavity implies equality only if $\rho_i=g_i$ for every retained position.

Now use joint concavity of the perspective $x h_2(y/x)$ for $0\le y\le x$, extended by zero at the origin. This follows immediately by weighting the binary probabilities by their first arguments in Jensen's inequality. Apply it to the contributions to $g_i,q_i$ from the same random $F$. This yields
$$
 \sum_i P_i(g_i)\ge 2^{1-n}
             \mathbb E_0\sum_{a=1}^{k} L(n-k+a-1),
              \qquad L(d)=2^d h_2(2^{-d}).
$$
For $k=0$ use the empty sum. The function $L$ is strictly increasing on nonnegative integers, by strict increase of $x h_2(1/x)$ on $x\ge1$. For each $k>0$, the mean of the last $k$ values in the list $L(0),\ldots,L(n-1)$ is at least the full mean, strictly if $k<n$. Multiplying by $2/q$ proves the lower bound of (1). The first-one partition has $q_i=2^{1-n}$ and $\rho_i=2^{1-i}$ in query order, giving equality. Adding any common fraction of the full cube below one scales both costs identically.

For the asymptotics, at $p=2^{-d}\in(0,1)$,
$$
       L(d)-d=\frac{1-p}{p\ln2}\ln\frac1{1-p}.
$$
This lies between $(1-p)/\ln2$ and $1/\ln2$, also at $d=0$ by continuity. Thus (1) lies between $n-1+2/\ln2-4/(n\ln2)$ and $n-1+2/\ln2$.

## 3. Equality cases

Equality forces every nonempty $F$ to be the entire set of coordinates. Remove the possible full-cube weight and renormalize the rest. Now at zero there is only the singleton with weight one, every $t_i=1$ and, by (4), the sorted fixing probabilities are $2^{i-n}$ for $i=1,\ldots,n$. In particular the last position in this order is fixed by **every** cell. It becomes the first queried bit.

The total expected number fixed is $2(1-2^{-n})$. After the first bit, on the slice with this bit zero there is still a singleton at zero, so (2) costs at least $2(1-2^{1-n})$ remaining positions on that slice. Its weight is one half. This uses the entire remaining budget $2(1-2^{-n})-1$. Thus the slice with first bit one has no further positions fixed and is a single cell after merging duplicates. On the zero slice the remaining fixing probabilities double, giving exactly the same list for dimension $n-1$. Induction down to dimension zero proves the characterization.

In particular fractional covers with intersections cannot beat the best ordinary decision tree in this example. The result makes no such assertion for other functions, or for the unrelaxed joint entropy in [FRAME](../capped/FRAME.md).
