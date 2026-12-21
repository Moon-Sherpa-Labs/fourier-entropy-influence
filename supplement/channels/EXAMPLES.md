# Detection times that are late or reverse direction

Use the notation, original prior and marked probability of [STOPPING](STOPPING.md). For any time $t\ge0$,
$$
   (\ln2)\Pr(\tau>t)\le V(t)/I
           \le \Pr(\tau>t/2)+J(e^{-t/2}).
$$
The lower bound follows from $L_t>1$ before crossing. For the upper bound use $J\le1$ and (3) of STOPPING at the crossing on $\{\tau\le t/2\}$. More explicitly $e^t L_t$ is a nonnegative supermartingale. Stop at $\tau\wedge(t/2)$, then take conditional expectation at the fixed time $t$. On that event the result for $L_t$ is at most $e^{-t/2}$, so conditional Jensen applies.

## A reversal with a Boolean prior

Use the four-bit sign positive precisely at the binary words with integer labels $11,13,14$, identifying the low bit with the marked coordinate. In increasing mask order its unnormalized Walsh coefficients are
$$
       (-10,-2,-2,-2,-2,-2,-2,6,-6,2,2,2,2,2,2,-6).
$$
The mark starts with inclusion probability $96/256=3/8$. There is positive marked probability of true label $1$ and all three extras being removed between $q=e^{-t}=4/5$ and $q=3/5$. Indeed for that label the removal variables in $q$ are independent uniforms, so the conditional probability is $1/125$. At $q=4/5$, with all bits present, the sums $256 A_t,256 B_t$ are $2905/16,2529/16$. The odds of absence are $2324/2529<1$. At $q=3/5$ only the marked bit remains, and the odds are $25q=15$. They fall to one again at $q=1/25$. Thus posterior inclusion has gone from below one-half to above it, below it, and back up. A first crossing alone does not guarantee later confidence.

## Delayed detection in address functions

For $k\ge1$ and $M=2^k$, use $k$ binary address bits and $M$ independent data signs $x_j$, taking $f(y,x)=x_y$. Expanding the address indicators gives independent labels consisting of a uniform address subset and one uniform data coordinate. Thus $H=2k\ln2$, $I=k/2+1$. Under marking, an address bit has $\tau=0$. A data bit is selected with aggregate probability $1/I$. Given such a mark the observer's posterior on the data sites is uniform among the remaining candidates. Consequently
$$
 \Pr(\tau>t\mid\text{data mark})=\Pr(\mathrm{Bin}(M-1,e^{-t})\ge2),
 \qquad \mathbb E(\tau\mid\text{data mark})=
                  \sum_{j=2}^{M-1}1/j .
$$
There are initially $M-1$ extras and the next removal from $j$ extras has mean waiting time $1/j$. The empty sum for $M=2$ is correct.

At $t=k\ln2$ the conditional tail tends to $1-2/e$ by subtracting the probabilities of zero and one extras. Therefore $t\Pr(\tau>t)$ and $tV(t)/I$ are bounded away from zero along this sequence. Both are bounded above along it by the first moment and the area formula respectively. No single integrable upper bound on either **unscaled** tail over $t\ge1$ works uniformly for Boolean signs. For each $t$ use $k=\lceil t/\ln2\rceil$ and monotonicity, giving a lower bound of constant order $1/t$ for the supremum. In particular a uniformly summable bound on the contributions of geometric time intervals also fails by taking the right endpoint of each interval. Even $\mathbb E \tau^{1+\epsilon}$ is unbounded for any fixed $\epsilon>0$ in this family with bounded $H/I$. This leaves both a possible uniform first moment and the weaker pointwise condition of [NOISE §3](NOISE.md) open.

For products on disjoint blocks, the laws of the labels factor, as do their posterior laws. The marked time has the mixture law of the individual times weighted by block influence, omitting zero-influence blocks. Thus products can place these contributions at separated times without increasing the largest ratio of their factors.
