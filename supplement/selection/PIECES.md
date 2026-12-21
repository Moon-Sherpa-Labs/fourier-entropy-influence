# Choosing coordinate groups after seeing the Fourier label

Use the conventions and constants of [BOUNDARY](BOUNDARY.md), in **nats**. The argument below allows distinct decompositions of distinct Fourier labels. It gives a sufficient condition for FEI and a bound on the proportion of labels on which the condition can fail by a specified amount at a given entropy. We have no universal bound for the resulting cost.

## 1. A coordinate refinement

Write $\mu_i=I_i(f)$ and $m_i=\sum_{S\ni i}r_S$. The proof of (1) of BOUNDARY gives the stronger inequality
$$
 \sum_{S\ne\emptyset}r_S\ln(1/r_S)
 \le 2\sum_S r_S d\ln d+B_\beta m
                 +(1+\beta)\sum_i m_i\ln(\mu_i/m_i)                \tag{1}
$$
for **any** measures $0\le r_S\le p_S$ on nonempty labels. All sums with zero multiplier use zero, also at zero degree. In the induction in §5 there replace $m\ln(I/m)$ by the sum of the separate terms. For each original $i$ the sums over the mean children of $m_i,\mu_i$ equal $(n-1)m_i,(n-1)\mu_i$ since fixing $i$ loses these quantities and every other fixing preserves each in expectation. Thus log-sum applies for each $i$. The one-bit base case stays the same. Finally $P\le K m$ since $\lambda\ln\lambda\le0$ and $\lambda^2\le\lambda$. This proves (1) including fractional selections.

For a coordinate group $B\ne\emptyset$ let $p_B$ denote the law of $S\cap B$. For an assignment $y$ outside $B$, put $v_T(y)=\widehat{f_{y,B}}(T)$ for $T\subseteq B$, with the restriction evaluated only on $B$. Then $p_B(T)=\mathbb E_y v_T(y)^2$ by orthogonality on the exterior variables. Define
$$
 J_B(T)=\frac{\mathbb E_y[v_T(y)^2\ln(v_T(y)^2/p_B(T))]}{p_B(T)}
        \quad\text{if }p_B(T)>0
$$
and zero otherwise. This is nonnegative by convexity. It is zero for a label of constant squared amplitude on the restrictions. Its mean under $p_B$ is the restriction information from [the cover calculation](../splitting/COVERS.md).

For any $0\le r_B(T)\le p_B(T)$ on **nonempty** $T$, put $m_{B,i}=\sum_{T\ni i}r_B(T)$ and $m_B=\sum_{i\in B}m_{B,i}$. Apply (1) to $f_{y,B}$ with masses $v_T(y)^2r_B(T)/p_B(T)$ and average. Moving the information term to the right, and applying log-sum to each $i$ over $y$, gives
$$
 \begin{aligned}
 \sum_{T\ne\emptyset} r_B(T)\ln(1/r_B(T))
 &\le\sum_T r_B(T)\big[2|T|\ln |T|+J_B(T)\big]+B_\beta m_B\\
 &\quad +(1+\beta)\sum_{i\in B}m_{B,i}\ln(\mu_i/m_{B,i}).           \tag{2}
 \end{aligned}
$$
The mean restricted influence of $i\in B$ is exactly $\mu_i$. One can upper bound $J_B(T)$ by twice the Fourier energy of $|v_T|$ divided by $p_B(T)$ via the [two-point log-Sobolev argument](../smoothing/THINNING.md). Taking absolute values here removes arbitrary exterior sign changes.

## 2. A description of a label by pieces

Take a finite collection of nonempty groups $B\subseteq[n]$. Choose for every nonempty label $S$ on the support a list $\mathcal B(S)$ of distinct groups for which the intersections $T=S\cap B$, $B\in\mathcal B(S)$, are nonempty, disjoint, and have union $S$. Write $B_i(S)$ for the unique chosen group containing $i\in S$. Overlaps outside $S$ are unrestricted. The groups need only cover the active coordinates. One can always include $[n]$ among the available groups.

For each $i$ give the groups containing $i$ any prior probabilities $\pi_{iB}$, positive on the choices made. For a choice of list put
$$
 \begin{aligned}
 g(S)={}&\sum_{B\in\mathcal B(S)}
       \big[2|S\cap B|\ln|S\cap B|+J_B(S\cap B)\big]\\
 &+(1+\beta)\sum_{i\in S}\ln(1/\pi_{i,B_i(S)}).
 \end{aligned}                                                       \tag{3}
$$
The lists can in particular **minimize (3) for each label separately**. For every event $E$ of nonempty labels and $m_i=\Pr(S\in E,i\in S)$, $m=\sum_i m_i$, we obtain
$$
 \boxed{\displaystyle
   \sum_E p_S[\ln(1/p_S)-g(S)]
       \le (B_\beta+1+\ln2)m
                +(1+\beta)\sum_i m_i\ln(\mu_i/m_i).}                \tag{4}
$$
This also permits priors chosen after inspecting $f$ and the list assignment. For a single tail estimate they must be fixed as the tail threshold varies.

**Proof.** For each group the output is $T=S\cap B$ if used, otherwise the empty symbol. The vector of outputs determines $S$ by taking the union. Let $q=\sum_E p_S$. Adjoin to the masses on $E$ a dummy atom of mass one giving empty outputs in all groups. The extended mapping is still injective. Apply entropy subadditivity after normalization by $1+q$. Write $r_B(T)$ for the nonempty output masses and $q_B$ for their sum. Then
$$
 \begin{aligned}
 \sum_E p_S\ln(1/p_S)+(1+q)\ln(1+q)
 \le\sum_B\Big[&\sum_{T\ne\emptyset}r_B(T)\ln(1/r_B(T))\\
          &+(1+q)\ln(1+q)-(1+q-q_B)\ln(1+q-q_B)\Big].
 \end{aligned}
$$
The last difference is at most $(1+\ln2)q_B$ by the derivative on $[1,2]$, and $\sum q_B\le\sum m_B=m$. The marginals satisfy $r_B(T)\le p_B(T)$, so (2) applies. Also $\sum_{B\ni i}m_{B,i}=m_i$ by disjointness on each label. For $m_i>0$, the sum of the logarithmic costs at $i$ is exactly
$$
 m_i\ln(\mu_i/m_i)+m_i H_b^*( (m_{B,i}/m_i)_{B\ni i}),
$$
where $H_b^*$ denotes ordinary Shannon entropy in nats on that finite list. The second term is at most $\sum_B m_{B,i}\ln(1/\pi_{iB})$ by nonnegativity of relative entropy. Substitution proves (4).

It follows by log-sum and the integration in BOUNDARY that
$$
 \sum_{S\ne\emptyset} d p_S\exp\left(
     \theta\,\frac{\ln(1/p_S)-g(S)}{d}\right)
 \le \frac{\exp(\theta(B_\beta+1+\ln2))}
           {1-(1+\beta)\theta}\ I
       \quad(0<\theta<1/(1+\beta)).                               \tag{5}
$$
Using the whole support in (4) permits choosing priors equal to the actual conditional distributions of $B_i(S)$ given $i\in S$. Their total cost, without the coefficient, is precisely $\sum_i\mu_i H(B_i(S)\mid i\in S)$. Consequently a sufficient condition for FEI is an assignment for every sign with $\sum p_S g(S)\le L I$ for a universal $L$, or such assignments on exact ratio maximizers. It would yield $(B_\beta+2+\ln2+L)/\ln2$ in bits by including the empty probability. No such $L$ is proved here.

## 3. What the choices can and cannot do

* With a fixed partition use precisely the groups meeting $S$. The prior cost vanishes. Products of independent signs on disjoint groups have $J_B(T)=0$ for their component groups. For a product of two-bit signs with one exceptional input in each, (3) then costs at most $2d\ln2$ in contrast to the growing global logarithm.
* A singleton group $\{i\}$ has $v_{\{i\}}^2$ equal to the indicator of a changing edge in direction $i$. Thus its information cost is $\ln(1/\mu_i)$ at a positive influence. Using only these groups brings back the marginal logarithmic cost.
* An attempted simplification $\sum_{B\ni i}m_{B,i}\ln(\mu_i/m_{B,i})\le m_i\ln(\mu_i/m_i)$ fails. For even $n\ge2$ take the product of two-bit signs above. The squared spectrum is uniform. For $1\in S$ use $B_1(S)=([n]\setminus S)\cup\{1\}$ and singleton groups on the other active bits. For $1\notin S$ use only singletons. On the whole nonempty support $m_1=\mu_1=1/2$, yet the extra term at 1 is $(n-1)\ln2/2$ since the chosen group is uniform over $2^{n-1}$ possibilities. This refutes the proposed aggregation step. It makes no claim that all assignments are expensive.
* The existence of an inexpensive decomposition is a separate issue. A one-point sign in high dimension obstructs the displayed sufficient condition with exactly (3), as shown below.


## 4. A counterexample to a proposed sufficient condition on all signs

Take $f$ to be $+1$ except at the origin of $Q_n$. For each nonempty $T\subseteq B$, the coefficient $v_T(y)$ is zero unless every exterior input is zero, and then its magnitude is $2^{1-|B|}$. Thus $J_B(T)=(n-|B|)\ln2$. For a label $S$ split into $r$ pieces of sizes $t_1,\ldots,t_r$, we have $n-|B|\ge d-|S\cap B|$ for each chosen group. The prior costs are nonnegative. Convexity gives
$$
    g(S)\ge 2d\ln(d/r)+(r-1)d\ln2
            \ge 2d\ln d-2d .
$$
Indeed $2\ln r-(r-1)\ln2$ attains its maximum over $r\ge1$ at $2/\ln2$ and that maximum is less than two. For example $2/3<\ln2<1$ by integration and $e^{3/2}>3$ by the series. Under $d p_S/I$, the degree is distributed as $1+\operatorname{Binomial}(n-1,1/2)$ since the nonempty masses are equal. With probability at least half it is at least $n/2$. Thus the mean of (3) per unit of influence diverges **for every choice of lists and priors**. The FEI ratio itself stays bounded, directly from the [one-point coefficients](../extremal/NORMALIZATION.md). This disproves the proposed all-sign sufficient condition based solely on (3).

## 5. Adding a second description for dense labels

In (3) one can replace $2|T|\ln|T|$ for each piece by
$$
                 \min\{2|T|\ln|T|,\ \ln\binom{|B|}{|T|}\}.          \tag{6}
$$
Call the resulting cost $g_*(S)$. Equations (4) and (5) hold with the same logarithmic coefficient $1+\beta$ and with $B_\beta$ replaced by
$$
 B_\beta^*=\max\{B_\beta,\ \ln2+(1+\beta)/e+
                                  2\beta\ln(\beta/(\beta-1))\}
                            +(1+\beta)\ln2 .
$$
This change resolves the preceding one-point obstruction. Take just the full block, so $J=0$ and the prior cost vanishes. Then $g_*(S)\le n\ln2$, and the nonempty mass is $4(2^n-1)/2^{2n}$. Since $I=2n/2^n$, the ratio of its expected cost to influence is at most $2\ln2$.

**Proof of the replacement.** First work on a single sign on $b$ bits as in (1), with any submeasure $r$ of mass $q$ on nonempty frequencies. If $q=0$ there is nothing to show. The probability weights proportional to $2^{-d}/\binom bd$ sum to one after normalization by a number at most one. Relative entropy between $r/q$ and this reference gives
$$
       H_+(r)\le\sum r_S\ln\binom bd +(\ln2)m+q\ln(1/q).           \tag{7}
$$
To handle the final term let $l_i=\sum_{S\ni i} r_S/d$. Then $\sum l_i=q$ and $l_i\le m_i\le q$. Apply the smoothing calculation of [TRANSPORT §1](TRANSPORT.md) to the smaller submeasure $r_S/d$ with $\rho=1-1/\beta\in(0,1)$. The proof there works at every such $\rho$ as is also shown in [FIRST §1](../splitting/FIRST.md). More explicitly,
$$
 \sum_{S\ni i}(r_S/d)\rho^{2(d-1)}
        \le\mu_i^{2-\rho}
 \ \Longrightarrow\
 l_i\ln(1/\mu_i)\le
 \beta l_i\ln(\mu_i/l_i)
     +2\beta\ln(1/\rho)\sum_{S\ni i}(d-1)r_S/d
$$
by taking the weighted logarithmic mean. Zero $l_i$ contributes zero. As $l_i\le q$,
$$
 \begin{aligned}
 q\ln(1/q)
 &\le\sum_i l_i\ln(1/l_i)\\
 &\le(1+\beta)\sum_i m_i\ln(\mu_i/m_i)
                +[(1+\beta)/e+2\beta\ln(1/\rho)]m .
 \end{aligned}
$$
Here $l_i\ln(\mu_i/l_i)\le m_i\ln(\mu_i/m_i)+m_i/e$ follows by splitting the logarithm at $m_i$.

Separate the labels into the two parts according to which term in (6) is cheaper. Apply (1) to the first and (7) with the last estimate to the second. Splitting the selected masses $m_i$ in two adds at most $m_i\ln2$ to their separate logarithmic terms by binary entropy. This proves (1) with (6) and $B_\beta^*$. Now apply exactly the same projection and combination argument to get (4) and (5). The decision between the two terms depends only on $B$ and $T$, so it is unchanged under every exterior assignment.

**Remaining question.** It would suffice to have the expected value of $g_*$ bounded by a universal multiple of $I$ on exact ratio maximizers. This is unproved. A positive answer for all signs would be stronger than the ordinary FEI estimate in the sense that it includes a specified choice of descriptions. No converse has been established. In particular ruling out (3) on point flips did not settle the modified question.
