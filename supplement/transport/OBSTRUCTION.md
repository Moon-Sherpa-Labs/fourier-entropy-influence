# Why splitting a coefficient among its directions and clipping can fail

[The dual question](DUAL.md) asks for bounded flows with **some fixed error smaller than one** on every test at a sufficiently large scale. Here is an obstruction to producing them by a uniformly bounded linear operation followed by contraction. It applies even to signs of exactly equal, vanishing individual influences. They admit other flows of error tending to zero and capacity $o(1/t)$. Thus these are counterexamples to the construction only.

## 1. Precisely which rules are excluded

Use the real cube of dimension $n$, with $D_i$ as in DUAL. Given a scale $t>0$, allow the rule to know $n,t$, the entire vector $(I_i(b))_{i=1}^n$ of a sign input and the degree distribution of its squared Walsh coefficients. It can even know the orbit of the sign under permutations and input sign changes, provided its initial linear map is the same for every member of the orbit with those same data. Choose a linear map $L$ from scalar functions to lists of $n$ functions, satisfying
$$
           \sum_i\|(L\chi_S)_i\|_2^2\le B
                                 \quad\text{for every $S$}.          \tag{1}
$$
Here $B<\infty$ is fixed independently of dimension and scale. Orthogonality between the output columns is **not** required. After observing the entire sign, choose any antisymmetric fields $u_i$ with
$$
      |u_i(x)|\le\min\{ K/t,\ |(Lb)_i(x)|\}\quad\text{for all }x,i,    \tag{2}
$$
where $K<\infty$ is fixed. They need not agree in sign with the linear prediction.

Every rule choosing nonnegative shares $\lambda_{i,S}$ for $i\in S$ with sum one and then clipping the corresponding Fourier sums is included, as long as the shares are fixed from the allowed data. Indeed $(Lb)_i=\sum_{S\ni i}\lambda_{i,S}\widehat b(S)\chi_S$ gives $B=1$. The theorem allows linear maps that mix frequencies and arbitrary contraction decisions in (2). It does not include general nonlinear allocations that can increase the predicted magnitudes, or a linear map chosen from the full input-specific spectrum. No restriction is placed on time complexity.

**Theorem.** There is a sequence of orbits of signs, at scales $t\to\infty$, on which every such rule has, on some member at each scale,
$$
                 \mathbb E\left|b-\sum_i u_i\right|\ge1-o(1).       \tag{3}
$$
The signs have mean zero, $\|\widehat b\|_\infty\le e^{-t}$ and $I_i(b)=v$ exactly for every $i$, with $v\to0$. All but $o(1)$ of their spectral probability lies in degrees $(1+o(1))k$ where $k\to\infty$ and $k/t\to0$. Their **mean** degree can be much larger because of the exceptional mass. We do not assert simultaneous concentration of their spectral surprise. The smallest residual at capacity $K/t$ tends to zero for each fixed $K>0$. The lower bound also holds on average over the orbit for the stipulated rules.

## 2. Estimates for a majority

Write $g$ for majority of an odd number $N$ of fair sign variables, $\mu$ for the common influence and $W_j$ for its spectral mass at degree $j$. Then
$$
 \mu=2^{-(N-1)}\binom{N-1}{(N-1)/2}\le\sqrt{2/N},\qquad
                  \|\widehat g\|_\infty\le\mu .
$$
The binomial bound follows from $\prod_{j=1}^m(1-1/(2j))\le(m+1)^{-1/2}$ at $m=(N-1)/2$. A nonempty coefficient is bounded by the mean absolute signed derivative in any direction of its label. The mean is zero.

Let $T_z$ multiply degree $j$ by $z^j$ for $0\le z\le1$. Equivalently each bit is independently flipped with probability $(1-z)/2$ before averaging, by checking characters. In particular $\|T_z g\|_\infty\le1$. We use the uniform estimate
$$
       \sum_{j\ge r} W_j \le C_0(r^{-1/3}+N^{-1/2}),\quad r\ge2,  \tag{4}
$$
with a numerical $C_0$. For a proof take $z=1-1/r$. For the original and noisy input sums $X,Y$, we have $\mathbb E(X-Y)^2=2N/r$. Opposite majorities imply $|X|\le a\sqrt N$ or $|X-Y|\ge a\sqrt N$. The first probability is bounded by a constant times $a+1/\sqrt N$ by the largest binomial atom, and the second by $2/(ra^2)$. Take $a=r^{-1/3}$ and use
$\sum_j W_j(1-z^j)=2\Pr(g(X)\ne g(Y))$
where the notation $g(X)$ here means the sign of the sum. At $j\ge r$, $1-z^j\ge1-e^{-1}$. This proves (4) and the same proof gives
$$
 \langle g,T_{1-1/r}g\rangle\ge1-O(r^{-1/3}+N^{-1/2}),\qquad
 \sum_i\|D_i T_{1-1/r} g\|_2^2\le r.                              \tag{5}
$$
For the last inequality use $j z^{2j}\le(1-z^2)^{-1}\le r$.

There is an exact flow for $g$ of capacity at most $C_1/\sqrt N$. Give each coefficient equal shares in its directions. For $i$ its field is
$$
   v_i=\sum_{S\ni i}\widehat g(S)\chi_S/|S|
       = x_i\int_0^1 T_z^{(-i)}\mathbf1_{\{\sum_{\ell\ne i}x_\ell=0\}}\,dz .
                                                                    \tag{6}
$$
The superscript acts on the remaining bits. The formula follows from the pivotal indicator and integration. It is antisymmetric and the sum is $g$. Uniformly at every starting point the probability under the integral is $O(1/\sqrt{(N-1)(1-z^2)})$ for $N\ge3$. Indeed the modulus of the characteristic function of each noisy sign at angle $s$ is $\sqrt{1-(1-z^2)\sin^2 s}$. Multiply over the $N-1$ independent signs, average over $[-\pi,\pi]$ to extract the zero atom, and use $1-u\le e^{-u}$. By symmetry integrate over $[0,\pi/2]$, where $\sin s\ge2s/\pi$, and bound by a Gaussian integral. Integrability of $(1-z^2)^{-1/2}$ proves the asserted capacity.

## 3. A simpler example with a common parity

Take $b=\chi_A g_U$ on disjoint coordinate sets of sizes $k$ and $N=2^{k^2}+1$, respectively. Use $t=(\ln N)/4$ and $k\to\infty$. The bound on $\mu$ proves (3) of DUAL at large $k$. The equal-share rule on **all** directions sends at most $kK/t$ in total pointwise through $A$ after clipping. Before clipping, the sum on $U$ has Walsh multiplier $j/(k+j)$ on the terms of data degree $j$. Each of those $U$ fields is as in (6) multiplied by $\chi_A$ and with an extra factor $z^k$ in the integral. It therefore has the same capacity bound and for fixed $K>0$ there is no ordinary clipping on $U$ at large $k$. The squared norm of their sum is at most
$$
               \sum_j W_j(j/(k+j))^2=o(1)
$$
by splitting at $\sqrt k$ and applying (4). The mean absolute residual tends to one. Sending all the flow through $U$ using (6) times $\chi_A$ instead gives zero error eventually. The common parity is easily visible from the vector of directional influences. The next construction removes that distinction.

## 4. Hiding the roles of the directions

Use an integer $r\to\infty$, $s=2^r$, $v=1/s$. There are four disjoint groups.

* On $A$ take $s^2$ disjoint blocks of width $r+1$. Let $h$ be the product over these blocks of a sign negative only at the all-positive vertex. Each coordinate of $h$ has influence $v$. Put $a=|A|=(r+1)s^2$ and $k=(r+1)s$. The spectral degree $J$ of $h$ has mean $k$ and variance at most $(r+1)k$. Indeed the block degrees add independently, and the square of a block degree is at most $(r+1)$ times that degree. Thus $J/k\to1$ in probability.
* On $U$ take the majority $g$ of $N=2^{a^2}+1$ inputs.
* On $P$ take $r$ control bits with event $E$ that all are positive, of probability $v$.
* On $D$ take $N^2$ further bits, with nonempty parity $\chi_D$. Here the group name $D$ is unrelated to $D_i$.

Modify $g$ at exactly $(s-2)\binom{N-1}{(N-1)/2}$ isolated vertices of even Hamming weight that are not endpoints of any changing edge of $g$. Call the new sign $\widetilde g$. This is possible for all large $r$. There are $2^{N-1}$ even vertices, no two adjacent, and the two central weight layers together have probability $O(N^{-1/2})$. The required proportion of the whole cube is $(s-2)\mu/2=o(1)$. Each changed vertex adds exactly one changing edge per direction, since none of its old incident edges changed sign. Consequently
$$
             I_i(\widetilde g)=(s-1)\mu,\qquad
                   \|\widehat{\widetilde g}\|_\infty\le(s-1)\mu .
$$
The second bound uses the original maximum and the mean absolute change $(s-2)\mu$.

Take the actual sign
$$
        b=h\big[(1-\mathbf1_E)g+
            \mathbf1_E\chi_D\chi_U\widetilde g\big].                 \tag{7}
$$
It has zero mean by independence and the factors $g,\chi_D$ in the two branches. In group $A$ the influence remains $v$. In $D$ every direction is pivotal exactly on $E$. In $P$ the other $r-1$ bits are all positive with probability $2v$ and then the two outputs disagree with probability $1/2$ by the independent parity. Finally for $i\in U$,
$$
          I_i(b)=(1-v)\mu+v[1-(s-1)\mu]=v .
$$
The Walsh supports of the two branches are disjoint by their $D$ labels. Hence the largest coefficient is at most $\max(\mu,v(s-1)\mu)=\mu$, using $|\widehat{\mathbf1_E}|\le v$, $|\widehat{1-\mathbf1_E}|\le1$. So $t=(\ln N)/4$ works. The first branch has mass $1-v$ with independent spectral factors $h,g$ and the normalized spectrum of $1-\mathbf1_E$. Its $P$ degree is at most $r$. Together with (4) and concentration of $J$, this proves the degree assertion of §1.

Since $\mathbb E|b-hg|\le2v$, using (6) multiplied by $h$ on $U$ alone gives error at most $2v$ with capacity $O(1/\sqrt N)$. This also shows that (7) is not an example of a large **optimal** error. Its FEI ratio is bounded directly. On the first branch the entropy of the normalized law is at most $(a+r)\ln2+H(g)$, and $H(g)\le N\ln2$. On the second branch the same bound holds since the $D$ label is fixed there too. Thus $H(b)\le(1+a+r+N)\ln2$ while $I(b)=nv\ge N^2/s$.

## 5. Why the linear prediction misses the useful directions

Independently permute the roles of the $n=a+N+r+N^2$ directions uniformly and translate the input by independent random sign changes. Transport $A,U,P,D$, and all functions along this change. Use the same symbols for the transported objects. The linear map $L$ cannot change since its permitted input data do not change.

We claim
$$
 \mathbb E_{\rm orbit}\sum_{i\in U}\|(Lb)_i\|_2^2
       \le B\left[v+\Pr(J<k/2)+\frac{2}{\sqrt k}
                    +\Pr_{W}(j>\sqrt k)+\frac{2}{N}\right]        \tag{8}
$$
for sufficiently large $r$. To verify this, first average over translations. Different Walsh coefficients receive orthogonal random character signs. All terms between distinct input labels disappear. The quantity left to average is
$$
       \sum_S\widehat b(S)^2\sum_{i\in U}\|(L\chi_S)_i\|_2^2 .
$$
The second branch costs at most $Bv$ by (1). In a label sampled from the first branch before permuting, we can discard at cost at most $B$ times their probabilities the events $J<k/2$ and $j>\sqrt k$. Condition on the unpermuted label and its permuted image $S$. For any particular $i\in S$ the conditional probability that $i\in U$ is $j/|S|\le2/\sqrt k$. For $i\notin S$ it is $(N-j)/(n-|S|)\le2/N$, since this branch has no label on $D$. Applying (1) proves (8), including maps that mix frequencies. By Chebyshev and (4) its right side is $O(B(s^{-1}+k^{-1/6}))$.

To test the divergence take $\psi=h\,T_{1-1/m}g$ with $m=k^{1/12}$, retaining the same permutation and translation. Its supremum norm is at most one and $\mathbb E b\psi\ge1-o(1)$ by (5) and the discrepancy on $E$. It uses only $A,U$. In the pairing with the fields from (2), $P,D$ contribute zero by antisymmetry. On $A$ the total contribution is bounded by $aK/t=o(1)$. On $U$ Cauchy–Schwarz gives
$$
 \left|\mathbb E\psi\sum_{i\in U}u_i\right|
  =\left|\sum_{i\in U}\mathbb E (D_i\psi)u_i\right|
       \le\sqrt{m}\left(\sum_{i\in U}\|(Lb)_i\|_2^2\right)^{1/2}.
$$
Here (5) controls the first factor and (2) controls the second. The mean over the orbit tends to zero by (8) and Jensen. Thus the lower bound on the mean absolute error follows by testing against $\psi$. This proves (3). The same argument permits independent randomization of the initial map with (1) in expectation on each column.

The example uses large but finite dimensions in an analytic proof. The finite programs check only the smaller computations listed in the checkpoint index. In particular they do not construct the asymptotic sequence of truth tables.
