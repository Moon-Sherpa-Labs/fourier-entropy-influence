# How difficult is the remaining sum of square roots?

Use the notation of [BOOLEAN](BOOLEAN.md) with logarithms in nats. For each nonempty data label write $p_{Sj}$ for the mean of $b_S(y)^2$ on $\{j\le\ln(1/b_S(y)^2)<j+1\}$ in original units. That is, multiply by the indicator and average over **all** $y$. Omit zeros. For $d=|S|$ let $E_S=(\sum_{0\le j\le 2d\ln d}\sqrt{p_{Sj}})^2$. Define
$$
 C_*=\sup_{f:I(f)>0}H(f)/I(f),\qquad
 \mathcal W=\sup_{F:I_x>0}\sum_{S\ne\emptyset} E_S/I_x
$$
over all signs and dimensions, including arbitrary choices of controls in the second supremum. These numbers are allowed to be infinite. We prove
$$
                          C_*\le\mathcal W .                      \tag{1}
$$
Thus a uniform bound for this particular remainder would already prove FEI. We do not assume such a bound, or assert the converse. The argument concerns the cost **after taking a triangle inequality across bins**. It is not a lower bound for the actual conditional loss.

## 1. A precise test for fixed intervals

For $T\ge0$ and $\Delta>0$ put
$$
 J_d=\{\lceil Td\rceil,\ldots,\lceil Td\rceil+\lfloor\Delta d\rfloor-1\},
 \qquad
 W(T,\Delta)=\sup_{F:I_x>0}
       \frac{\sum_{S\ne\emptyset}(\sum_{j\in J_d}\sqrt{p_{Sj}})^2}{I_x}.
$$
An interval with zero length is empty. Then
$$
 \begin{split}
 W(T,\Delta)&\le\Delta,\qquad T W(T,\Delta)\le\Delta C_*,\\
 T+\Delta<C_* &\ \Longrightarrow\ W(T,\Delta)=\Delta,\\
 C_* &= \sup\{T\ge0:\text{some }\Delta>0\text{ has }W(T,\Delta)=\Delta\}.
 \end{split}                                                       \tag{2}
$$
The first line follows by Cauchy–Schwarz within the interval. The square is at most $\Delta d$ times its probability. Each outcome counted in the interval costs at least $Td$ of ordinary section surprise. The average of the ordinary section entropies is at most $C_* I_x$ if the latter constant is finite. The last line follows from the first two since $C_*>0$, witnessed already by a sign differing at one vertex on two bits.

All these suprema allow arbitrary finite mixtures of section signs. Indeed one can approximate the mixture probabilities by dyadic probabilities of uniform controls. With the section choices fixed, bin membership is fixed and the quantities are continuous in the mixture weights whenever $I_x>0$. Within any fixed data dimension one can symmetrize the mixture by a uniform random permutation of its data inputs. For each degree $d$ write $P_{dj}=\sum_{|S|=d}p_{Sj}$. The contribution of that degree after symmetrization is
$$
                  \left(\sum_{j\in J_d}\sqrt{P_{dj}}\right)^2.
$$
In fact every label gets the same share of $P_{dj}$. This can only increase the objective, by the triangle inequality on vectors indexed by labels with entries $\sqrt{p_{Sj}}$ for each $j$. The data influence is unchanged.

## 2. Filling the interval

Fix a finite sign $f$ with $I=I(f)>0$, $H=H(f)>(T+\Delta)I$. Let $(D,Q)$ denote degree and surprise of its spectral sample, so $\mathbb E D=I,\mathbb E Q=H$. These variables are bounded with constants possibly depending on $f$. For independent products on disjoint blocks both variables add. Use three additional signs.

* A character of length $l$ adds $l$ to degree and zero surprise, including $l=0$.
* A two-bit sign with one exception has all four squared coefficients $1/4$. It adds exactly $h=\ln4$ to surprise, and a degree in $[0,2]$ of mean one.
* A three-bit sign with one exception has mass $9/16$ at the empty frequency and $1/16$ at each of the seven others. Its surprise is $\ln(16/9)$ or $2h$. The first value divided by $h$ is irrational by unique factorization.

For an integer $M\to\infty$, take $b=\lceil M^{3/4}\rceil$ and $c=\lceil M^{1/4}\rceil$. Draw a **section** as follows. Choose a real $U$ uniform on $[TM,(T+\Delta)M]$ and $k=\lfloor U/H\rfloor$. Independently draw $r,l$ uniform on $\{0,\ldots,b-1\}$. Use the product of $k$ copies of $f$, $r$ two-bit signs, $c$ three-bit signs, and a character of length
$$
                 M-\lfloor kI\rfloor+b-r+l .
$$
This is nonnegative since $(T+\Delta)I/H<1$. There are only finitely many choices at each $M$. Pad with unused inputs to a common dimension and symmetrize. The mean degree is $M+O_f(b)$ and the maximum is $O_f(M)$. Conditional on the section before permutation, sample its product spectrum.

We claim that the joint law of degree and integer surprise bin is within $o(1)$ in total variation of two independent uniform integers on the intervals
$$
    \{M+b,\ldots,M+2b-1\},
      \qquad \{\lceil TM\rceil,\ldots,\lceil TM\rceil+\lfloor\Delta M\rfloor-1\}.
                                                                    \tag{3}
$$
Here is the detail of the smoothing, since weak convergence of scaled variables would not be sufficient for the square roots in (2).

First remove the random degree fluctuation, keeping all the surprise variables. Conditional on everything except $l$ the degree is $M+b+l+Z$ where $\mathbb E|Z|=O_f(\sqrt M+\sqrt b+c+1)$ by the variance bound on the product summands and the rounding of $kI$. Surprise is independent of $l$. Translating a uniform interval of $b$ integers costs at most $|Z|/b$ in total variation. Thus the first interval in (3) can be made independent at cost $o(1)$.

Write $X$ for the sum of the $k$ surprises of $f$ and $Y$ for the sum from the $c$ three-bit signs. We have $\mathbb E|X-U|=O_f(\sqrt M+1)$ and $0\le Y\le 2ch$. The surprise is $X+Y+rh$. The residue of $Y$ modulo $h$ tends to uniform in interval discrepancy, meaning the supremum of probability error over circular intervals tends to zero. Indeed every nonzero integer Fourier mode of a single increment has absolute mean strictly less than one by irrationality, and taking $c$ independent copies raises that modulus to its $c$th power. Trigonometric polynomial approximation gives convergence for continuous periodic tests. For a direct approximation use convolution by the normalized kernels $m^{-1}|\sum_{j=0}^{m-1}e^{2\pi i j x/h}|^2$ under normalized circle measure. They have integral one and mass outside any fixed neighborhood of zero tending to zero by the finite geometric sum. Squeeze indicators of fixed grid arcs by continuous tests, then enclose arbitrary arcs between unions of grid arcs. Refine the grid to get uniform discrepancy. The conclusion is uniform under rotation.

Replace $X+Y$ by $h\lfloor U/h\rfloor+((X+Y)\bmod h)$ before adding $rh$. This is an integer translation in units of $h$ once $U,X,Y$ are fixed, of expected magnitude in those units $O_f(\sqrt M+c+1)$. The uniform $r$ absorbs it at $o(1)$ cost. Conditional on $U,X,r$, replacing the residue by a continuous uniform on $[0,h)$ changes the **integer bin law** by $o(1)$ because the interval of length $h$ intersects at most three unit bins, each tested by an arc. This step concerns the discrete bins only. It does not claim that a discrete residue is close in total variation to a continuous law. Now the sum of $rh$ and the uniform residue is uniform on $[0,bh)$. Moving the left endpoint from $h\lfloor U/h\rfloor$ to $U$ costs at most $1/b$. Adding an independent uniform on $[0,bh)$ to $U$ changes its law by at most $bh/(\Delta M)$. Taking integer bins and adjusting at the two endpoints changes it from the second law in (3) by $O(1/(\Delta M))$. This proves the claim.

## 3. From the interval to the objective

Replacing the second interval of (3) by $J_d$ for each realized degree in the first costs $O_{T,\Delta}(b/M)$ in total variation, since each endpoint moves by $O_{T,\Delta}(b+1)$. Call the resulting table $P^0$. Its objective divided by $M$ tends to $\Delta$. For any two probability tables $P,P^0$ the squared Euclidean distance between their square roots is at most $\|P-P^0\|_1$. The map summing these square roots within $J_d$ has Euclidean operator norm at most $\max_d\sqrt{|J_d|}$ on their common ambient space. Here that is $O_f(\sqrt M)$ after omitting degrees beyond both supports. Hence the square root of the objective changes by $o(\sqrt M)$. This proves the second line in (2) since $I_x\sim M$.

Finally take $T=0$ with any $\Delta<C_*$. On the comparison table all intervals $J_d$ lie below $2d\ln d$ for large $M$. The same lower estimate holds for the truncated objective by keeping only degrees in the first interval of (3). This proves (1), also when $C_*=\infty$.
