# An equivalent FEI test on a single, isolated graph eigenvector

Use dimensions $n=d^2$ for integers $d\ge2$. Take a spanning $(n-d)$-regular subgraph $B$ of the cube and use its unnormalized Laplacian with eigenvalues in increasing order. Choose any positive sequence $b_d\to0$ such that $\ln(1/b_d)=o(d)$. Put
$$
     k_d=\lfloor\log_2(2/b_d)\rfloor,\qquad
     \xi_d=(k_d+1)^{-1/3}
$$
for all sufficiently large $d$. Consider only connected graphs satisfying
$$
     \lambda_3\ge1/6,\qquad
             |\lambda_2/b_d-1|\le\xi_d .                         \tag{1}
$$
Eventually the second eigenvalue is simple. Write $v$ for a mean-zero second eigenvector with probability norm one, without any maximum amplitude constraint. Among these graphs let $W_d$ be the maximum of $H(\widehat v^2)/d$ in nats, with zero for an empty class. Let $C$ be the supremum of Fourier entropy divided by total influence on all nonconstant signs.

**Theorem.** For every sequence as above,
$$
                \boxed{\displaystyle\lim_{d\to\infty}W_d=C.}      \tag{2}
$$
This includes $b_d=1/\ln d$ and $b_d=e^{-\sqrt d}$. The assertion is an equivalence for each prescribed rate. A bound for the maximum in (2) with a numerical constant would prove a universal FEI bound. There is no such bound proved here.

## 1. Controlling all graphs in the test

When $C<\infty$, [COAREA (1)](COAREA.md) applies simultaneously to all the eigenvectors in (1). Indeed $\lambda_2/\lambda_3\le6(1+\xi_d)b_d$ and $n\lambda_2/d^2\le(1+\xi_d)b_d$. Thus $\limsup_d W_d\le C$. This argument does not assume that a graph is one of the examples below. For $C=\infty$ only the lower bound is needed.

## 2. A matching with small effect on the second eigenvector

We refine [SWITCH](SWITCH.md). To prescribe an arbitrary small probability, require a fixed word in the first $k$ active marker bits and an arbitrary subset of another $l$ marker bits. Markers are separate from the active parity bit and do not enter either copy sign. Omit the designated parity matching from the list before filling to regularity. This works exactly as before, with $k+l$ markers and the actual endpoint fraction $q$ in (2)–(6) of SWITCH. In particular all marker flips are in $B$, since they do not change $F$ and the filling uses other sites. Put $p=2^{-k}$ and let $M$ denote the matching endpoints.

For every table $h$,
$$
     \mathbb E\mathbf1_M h^2
           \le 2p\|h\|_2^2+\frac{4}{k+1}\mathcal E_B(h).          \tag{3}
$$
Condition on the selector and all but the first $k$ active markers. Drop the further matching condition. On the free marker cube write $h$ as its mean plus its nonconstant Walsh terms. At the specified word the squared nonconstant sum is at most
$$
        \left(\sum_{S\ne\varnothing}\frac1{2|S|}\right)
                    \left(\sum_S2|S|\widehat h(S)^2\right).
$$
The first sum is at most $(2^{k+1}-1)/(k+1)$ since $1/(2j)\le1/(j+1)$ for $j\ge1$, and the second is the marker-edge energy. Apply the squared two-term bound and multiply by $p$, then average. This proves (3), including if the subset of further words is empty.

Suppose $q\to0$, $k\to\infty$, $q>0$ and the excess $\Delta$ from SWITCH is $O(q^2)$. Let $v=cF+u$ with $c\ge0$, $u\perp1,F$. We have
$$
 \beta\le 2(q+\Delta),\quad \|u\|_2^2\le12(q+\Delta),\quad
 \mathcal E_B(u)\le 2\mathcal E_B(v)+2c^2\mathcal E_B(F)\le8(q+\Delta).
$$
Thus the matching energy of $u$ is at most $2\mathbb E\mathbf1_M u^2=O(q/(k+1))$, using $p\le 2/(k+1)$. The square root of the matching energy is a seminorm. The lower bound from the matching alone gives
$$
        \sqrt\beta\ge c\sqrt{2q}-O(\sqrt{q/(k+1)}),\qquad
        \beta=2q\left(1+O\big((k+1)^{-1/2}+q\big)\right).         \tag{4}
$$
In particular the second eigenvalue may be placed to a vanishing relative error. No approximation to zero is substituted into an inverse spectral gap.

## 3. Preparing each fixed seed

Fix a nonconstant sign $f$ on $r$ sites, of influence $I_0>0$ and entropy $H_0$. Write
$$
    L_d=1+\ln d+\ln(1/b_d),\quad w_d=d^{3/4} L_d^{1/4},\quad
    j=\left\lfloor\frac{d-2-w_d}{I_0}\right\rfloor .
$$
Eventually $L_d=o(d)$, $w_d=o(d)$ and $w_d^2/d=\sqrt{d L_d}\gg L_d$. Use the balanced sign $P=z\prod_{i=1}^j f_i$ on $1+rj$ independent sites. The selector sign $F=P_t$ on two copies has sensitivity at most two plus the sum of $j$ independent $[0,r]$-valued sensitivity counts of mean $I_0$ in the active copy. Thus
$$
  \Delta\le 2(2+rj)\exp[-2w_d^2/(j r^2)]=o(b_d^K)
                    \quad\text{for every fixed }K>0 .            \tag{5}
$$
For the exponential inequality, the centered log moment generating function of one count has second derivative a tilted variance bounded by $r^2/4$. Integrate twice, sum and optimize the exponential Markov estimate. The onset in (5) can depend on the seed and $K$.

Put $k=k_d$, $p=2^{-k}$ so $b_d/2\le p<b_d$. Take $l=\lceil2\log_2(k+1)\rceil$ and among the $2^l$ extra marker words take $\lfloor 2^l b_d/(2p)\rfloor$ of them. Then $q=(b_d/2)(1+O((k+1)^{-2}))$. These sites together with the two sets of $d$ unused directions fit since $k=o(d)$, $1+2(1+rj+k+l+d)=O_f(d)$. Pad to $n=d^2$. By (4)–(5), (1) holds eventually, as $(k+1)^{-1/2}=o(\xi_d)$ and $q=o(\xi_d)$.

## 4. Capturing entropy even at slow rates

The unit vector $v$ in §2 is $O(\sqrt{b_d})$ from $F$ in probability norm. The squared Walsh laws have total variation at most this error by Parseval. Project the frequency label onto the selector and the two active-data collections, including both parity bits, ignoring the markers, filling and padding positions. The law of $F$ loses no entropy. The projected law of $v$ is on only $1+2(1+rj)=O_f(d)$ sites. Thus
$$
 H(\widehat v^2)\ \ge\ H(F)-o_f(d)
        =jH_0+\ln4-o_f(d)
$$
by the coupling estimate in SWITCH on that marginal. An estimate using all $d^2$ sites can fail to be small enough here. In particular this lower bound requires no sup-norm claim at slowly vanishing rates. Divide by $d$, pass to the lower limit and then take the supremum over fixed seeds. This proves (2), also for $C=\infty$.

For $b_d=e^{-\sqrt d}$ one may additionally require $\|v\|_\infty\le1+d^{-10}$ by SWITCH (6) on the constructed graphs. The same conclusion holds if the objective in this last subclass is instead $T(v/\|v\|_\infty)/d$. This special case is a strengthening of the [earlier positive graph cutoff](../leveled/SPECTRAL.md).

## 5. The exact endpoint

At $\lambda_2=0$, $\lambda_3\ge1/6$, the graphs instead have two connected components. If the test requires the **balanced** second eigenvector to be a sign, the limiting maximum of $H(v)/d$ is $C_0=\sup H(f)/s_+(f)$. For the upper bound each changing edge lies in $A$. For the lower bound use $P$ as above with $j=\lfloor(d-2)/s_+(f)\rfloor$ and no matching. Then $F$ has maximum sensitivity at most $d$. Equations (1)–(4) of SWITCH give exactly two components, the required gap and $H(F)/d\to H_0/s_+(f)$. No comparison in this paragraph identifies $C_0$ with $C$. The unit eigenvector of a graph with two **unequal** components need not be bounded by one. The unrestricted bounded real test of [KERNEL](../replacements/KERNEL.md) uses a different normalization.
