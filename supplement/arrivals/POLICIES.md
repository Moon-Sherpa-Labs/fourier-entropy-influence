# An obstruction even when the next site depends on earlier reports

This extends [ORDERS](ORDERS.md) in a different family, with a weaker exponent for the logarithmic moments. Use **full tests only** in [ADAPTIVE](ADAPTIVE.md), choosing the next unresolved site from the reports seen so far. At any node of the resulting tree use $a,b$ for the actual partial coefficients just before the test as in ORDERS. Use the sum of $b^2$ over nodes with the uniform remaining input at each, of total mass $I$, denoted by $\nu$. As always the squared coefficients already incorporate the node probability.

For all sufficiently large multiples $r$ of four there is a single sign for which every such policy satisfies
$$
 \boxed{\displaystyle
       \nu\{\ln(1+a^2/b^2)\ge r(\ln2)/8\}\ge 2^{-40},
              \qquad I\le32r^2+4+r/2 .}                          \tag{1}
$$
In particular no choice of such policies can bound the total of $b^2|a/b|^\gamma$ by a fixed multiple of $I$ for any $\gamma>0$, or the total of $b^2\ln^s(1+a^2/b^2)$ for any $s>2$. This latter exponent range is weaker than the $s>1$ of ORDERS for fixed permutations. Independent coins can be fixed first. The construction does not treat partial tests. It does not give an unbounded entropy ratio.

## 1. What has to hold at a single history

Put $N=2^r$, $m=N+r+3$. Use $m$ core bits and $\Lambda=32r^2$ selector bits. For each selector assignment $t$, make the following choices independently over assignments.

* A uniform address set $D$ of $r$ core sites, and a uniform triple $C$ of other core sites.
* A uniform bijection $\ell$ from the $N$ address words $d$ to the remaining $N$ data bits.
* Independent fair signs $\epsilon_{t,d}$.

The output is $\chi_C(x)\epsilon_{t,d}x_{\ell(d)}$ on the core assignment $x$ with address word $d$. The core influence conditional on $t$ is $3+1+r/2$, and the selector influence is at most $\Lambda$.

At a node let $P,Q$ be the tested core and selector sites, and $A\subseteq P$, $B\subseteq Q$ the two reported sets. Let $j$ be the next site. Call these data eligible if $m/2\le |P|\le2m/3$ and $j$ is an untested core site. Put $u=2^{|Q|}$, $R=N^{1/4}/16$. For a uniform address set $D$ alone write $k=|D\cap P|$ and define
$$
 \mathcal D=\{D:A\subseteq D,\ k\ge r/4,\ j\notin D\},\qquad
 p=N^{-1}\mathbb E_D[\mathbf1_{\mathcal D}2^{-k}].
$$
The needed simultaneous statement for **individual** histories is
$$
      F:=\mathbb E_y\min\{b^2,a^2/R\}\ \ge\ 2^{-34}p/u .          \tag{2}
$$
Here $y$ contains all untested inputs other than $j$, including the untested selector inputs. No sum over $A$ or $B$ is present. We ask for (2) on all eligible data, whether or not reached in a policy. If $p=0$ it is automatic. Otherwise $p\ge2^{-2r^2}$ eventually by $\binom mr\le m^r$ and $k\le r$.

## 2. From the individual statements to a policy

Use a hypothetical independent experiment with a uniform $D$, a uniformly chosen subset of $D$ as core reports, and independent fair selector reports. The same rule chooses its successive sites. Extend the policy arbitrarily at histories of zero true mass. For each node in this deterministic tree the probability of reaching it in the hypothetical experiment with $D\in\mathcal D$ equals $Np/u$. Indeed on its prescribed path the only requirements are the stated tested bits. This reasoning would not hold if extra information about the hidden label were available.

At the instant of testing the $(s+1)$st core bit, the number $k$ of address sites already tested has expectation $rs/m$. To see this, expose also their actual membership in $D$ for analysis. Given these memberships, the reports seen and the entire independent selector report vector, the remaining address set is uniform among subsets of the remaining size. The next site is fixed by this information. Thus the successive membership indicators have the sampling-without-replacement law, even though their locations are adaptive. For $m/2\le s\le2m/3$ the probability of $k\ge r/4$ is at least $1/3$ by $k\le r$. The next bit is an address with probability at most $r/(m-s)=o(1)$. Since $A\subseteq D$ automatically in the hypothetical law, the sum of $Np/u$ over nodes at that core test is at least $1/4$ eventually.

There are at least $N/8$ such core tests. Equation (2) therefore gives $\sum F\ge 2^{-39}$. Nodes impossible in the true law contribute zero by their coefficients, consistent with (2). On $|a/b|<N^{1/16}$ the integrand is at most $16N^{-1/8}b^2$, whose total is $o(1)$ by the bound on $I$. On the remaining terms the log price is at least $r(\ln2)/8$. This proves (1) given (2).

## 3. Formula for an individual contribution

For fixed untested selector inputs, averaging over the tested selectors combines $u$ assignments $t$ with factors $\pm1/u$. In each such slice call an assignment usable if $D\in\mathcal D$ and
$$
             C\subseteq O=[m]\setminus(P\cup D\cup\{j\}).
$$
Here $|O|-3\ge N/4$ for large $r$, so given such $D$ the triple requirement has probability at least $\kappa=1/64$. For every usable $t$ let $H_D=2^k$. Consider a word $d$ agreeing with the untested address inputs, of which there are $H_D$. Its random sign contributes

* to $b$ if $\ell(d)=j$, with factor $\pm\chi_C/(uH_D)$,
* to $a$ if $\ell(d)\in O\setminus C$, with factor $\pm\chi_{C\cup\{\ell(d)\}}/(uH_D)$,
* to neither if the selected data bit was tested.

The fixed orientations use the reported selector and core characters. The formulas follow by averaging each tested input. For a varying untested core input the factor also includes the indicator of agreement with $d$ on $D\setminus P$. The two useful sums use disjoint independent signs. Other assignments may give arbitrary offsets. In particular we do not estimate the entropy of a mixture by an average of its individual entropies.

## 4. Few tested selector bits

First suppose $|Q|<4r^2$. For fixed $y$, keep usable assignments having a match to $j$ and at least $H_D/16$ other matches to untested data. The former has probability $H_D/N$ given $D,C$ and the address input. Conditional on it, the latter has probability at least $1/16$ by the sampling argument of [ORDERS §3](ORDERS.md), since $|O|-3\ge N/4$. Consider just these assignments for the independent sign sums and condition on all other signs. The variance in $b$ from the retained assignments is $\sigma^2=\sum (uH_D)^{-2}$ over them. That in $a$ is at least $R\sigma^2$. The shifted fourth-moment estimate of ORDERS gives a conditional expected minimum at least $\sigma^2/288$. Hence $\mathbb E F\ge\kappa p/(16\cdot288u)>2^{-20}p/u$.

Now $F$ is an average of $2^{\Lambda-|Q|}$ independent slice quantities in $[0,1]$, one per untested selector assignment. By the bounded-differences calculation of ORDERS §4 the probability of failing (2) is at most
$$
    \exp\big[-2^{\Lambda-|Q|}(2^{-21}p/u)^2/2\big].
$$
For positive $p$ this has exponent in absolute value at least $2^{15r^2}$ for large $r$. The total number of histories and next sites under consideration is at most $(m+\Lambda)3^{m+\Lambda}$, so the union failure probability tends to zero.


## 5. Many tested selector bits

When $|Q|\ge4r^2$, first require that in each slice, for every prescribed $D,C,d,\ell(d)$ the count of assignments with these data is between half and twice its mean. This is just a one-word condition on the random bijection. The probability in one trial of any such valid specification is
$$
          [\binom mr\binom{N+3}3 N]^{-1}\ge2^{-3r^2/2}
$$
for all sufficiently large $r$. Using the bounded-differences estimate on $u\ge2^{4r^2}$ indicator variables shows failure probability at most $2\exp(-2^{r^2}/8)$ per count. The choices of $Q$, untested selector inputs and specifications number at most $\exp(O(r^2))$. Thus all counts hold with probability tending to one. Condition now on the address sets, triples and bijections satisfying this property. The signs are still independent.

Fix one history of positive $p$ and one slice. Use all usable assignments of §3. Normalize the two sums and their offsets to give
$$
                  X=a/\sqrt{Np/u},\qquad Y=b/\sqrt{p/u}.
$$
At each remaining core input the variances of the usable sign contributions to both $X,Y$ belong to $[\kappa/8,2]$. In fact in the ideal count with exact mean frequencies, a fixed qualifying $D$ contributes to the unnormalized variance in $b$ its probability times
$$
    \Pr(C\subseteq O\mid D)\ u\,H_D\,
                     \frac{1}{N}\frac{1}{(u H_D)^2}.
$$
For $a$ multiply this by $|O|-3$, between $N/4$ and $N$. Sum over $D$ and use the definition of $p$ and the count factors between $1/2$ and $2$. The bound is uniform in the remaining inputs because exactly $H_D$ words agree at each point.

Let $V$ map the usable signs linearly to their two normalized contributions on the uniform remaining core cube. The sum of squared column norms is at most four by the preceding variance bound. We also have
$$
                         \|V\|_{\rm op}^2\le K_0/N^3              \tag{3}
$$
for an absolute $K_0$. Here the independent triple is useful. To check (3) sum the squared inner products of the columns with any test pair of functions. Count bounds let us replace the counts of each $D,C,d,\ell(d)$ by at most twice their ideal means, since fixed sign orientations disappear on squaring. Each column is in a single component. For fixed $D,d$ its unscaled shape in that component is the indicator of the prescribed untested address word times a character of $O$. For $b$ the character set is uniform among triples of $O$ in the ideal average over admissible $C$. For $a$ it is uniform among four-element sets of $O$, by choosing $C$ and the additional data bit. These indicators and characters are on disjoint variables. For either component at fixed $D,d$, different character sets therefore give orthogonal vectors with the same squared norm. By the orthogonal projection inequality the average squared inner product is at most this squared norm times the test function's squared norm divided by $\binom{|O|}{3}$ or $\binom{|O|}{4}$, respectively. Multiply by the scalar weights and sum. The ideal total squared norm of the columns is at most two by the same variance calculation. The count factor of two and $|O|\ge N/4$ prove (3). This calculation needs no independence of distinct data matches within a bijection.

With $\phi$ from [CONCENTRATION](CONCENTRATION.md), define $G=\mathbb E_{\rm core}\phi(X)\phi(Y)$ on the slice. At each core input, condition on the offsets from the unused assignments. With probability at least $1/144$ both squared normalized quantities are at least $\kappa/16=1/1024$, by independence and the shifted fourth moments. Thus $\mathbb E G\ge2^{-30}$, even conditional on the offsets. Applying the concentration estimate with (3) gives
$$
                 \Pr(G<2^{-31})\le \exp(-c_0 N^3)
$$
for an absolute $c_0>0$. The number of histories, sites and slices together is at most $(m+\Lambda)3^{m+\Lambda}2^\Lambda=\exp(O(N+r^2))$. Therefore all the slice estimates hold with probability tending to one. Since $R\le N$ and $0\le\phi(t)\le\min(1,t^2)$,
$$
               \min\{b^2,a^2/R\}\ge (p/u)\phi(X)\phi(Y).
$$
Averaging proves (2) in this case. Combine the unconditional failure estimate in §4, the probability of bad counts, and the conditional estimate here by a union bound. There exists a single choice with the desired property in both ranges. This finishes the proof.

## 6. Scope

The largest lower bound in (1) is on an **unnormalized** tail. The signs may themselves be required to have bounded $H/I$. Indeed their Walsh support has size at most $2^{2\Lambda}N^2$, by expanding the address indicators as in ORDERS. For each selector bit, the mean fraction of core disagreements across its matching of selector assignments is an average over $2^{\Lambda-1}$ independent pairs with mean $1/2$ by the random signs. The bounded-differences estimate and a union bound give at least $1/4$ on every selector bit simultaneously with probability tending to one. Intersect this event with those above. Then $I\ge\Lambda/4$ and $H/I\le(8+8r/\Lambda)\ln2$. Thus the failure of the power estimate is compatible with bounded entropy ratios on this family. No numerical search over these dimensions is being asserted.
