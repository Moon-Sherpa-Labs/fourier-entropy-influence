# Preserving the full entropy ratio while imposing symmetry on triples

Here the number $m$ of copies in [TRIPLES](TRIPLES.md) grows faster than $\ln N$ rather than proportionally to it. The proof is simpler in this regime. Let $f$ be a fixed $n$-input nonconstant sign, with influence $I$ and spectral entropy $H$ in nats. Let $N=2^d+1$ and choose integers $m=m_N$ so that $mn\le N$ and $m/\ln N\to\infty$. There is a sequence of odd signs $B_N$ invariant under the group of [SELECTOR](SELECTOR.md) satisfying
$$
 \begin{gathered}
      I(B_N)/m\longrightarrow I,\qquad H(B_N)/m\longrightarrow H,\\
   |S|/m\longrightarrow I,\qquad -\ln P_S/m\longrightarrow H
                         \quad\text{in probability under }P_S=\widehat B_N(S)^2 .
 \end{gathered}                                                       \tag{1}
$$
For the entropy convergence when $m/N\to0$ we supply a control on the tails below. All coordinate influences are exactly equal and every label has odd cardinality. In particular bounded FEI ratios in this class would prove the original inequality with the same constant. One may choose $m/\ln N$ to diverge as slowly as desired.

## 1. The switches

Take $L_0=\lceil14\log_2 N\rceil$ and choose a template for the words alone by SELECTOR §2. In this version the fixed ordered list of $mn$ distinct data positions is arbitrary, and may overlap the word. The $G$ image of the data list is used for each product $F_j$ as in TRIPLES. Choose the signed product at the unique largest word and majority on ties. The group and sign symmetries hold exactly as before. Here $\Pr(\mathcal T)=O(N^{-8})$ by SELECTOR (2).

We recall an elementary concentration fact. For a fixed bounded random variable $V$ and independent copies, the probability that their average differs from $\mathbb E V$ by more than $\eta>0$ is at most $2e^{-c_\eta m}$ for some $c_\eta>0$. Indeed $\ln\mathbb E e^{s(V-\mathbb E V)}=O(s^2)$ near zero by Taylor expansion. Apply Markov to the product at a sufficiently small positive $s$ for the upper tail and negative $s$ for the lower tail.

Each product's sensitivity is a sum of $m$ independent copies of the seed sensitivity, taking values between zero and $n$. All $M$ products therefore have sensitivity in $m[I-\eta,I+\eta]$ simultaneously with probability tending to one, since $\ln M=o(m)$. Their maximum is bounded by $mn$. On stable edges the winner determines the disagreement indicator. Unstable edges have total influence cost $O(\ln N)=o(m)$ by SELECTOR (3). Tied inputs cost at most $N\Pr(\mathcal T)$. This proves the influence limit in (1).

## 2. Concentration of the spectrum

For each product project to the labels where degree is within $\eta m$ of $mI$ and surprise within $\eta m$ of $mH$. Omit zero coefficients. The omitted squared mass is $O(e^{-c_\eta m})$ by the same concentration fact, since the single-seed variables on the positive support are bounded. Call these projections $Q_j$. In (7) of SELECTOR, replacing $F_j$ by $Q_j$ changes the sum in $L^2$ by at most
$$
      \sum_j\|\widehat a_j\|_1\|F_j-Q_j\|_2
                         \le N^{C_\epsilon} O(e^{-c_\eta m/2})=o(1).
$$
The new approximant has maximal coefficient at most $N^{C_\epsilon}e^{-m(H-\eta)/2}$ by convolution. Its support has size at most $N^{C'_\epsilon} e^{m(H+\eta)}$ by counting all the expanded terms of (7) and the labels on their at most $O_\epsilon(\ln N)$ input bits. Its degrees differ from $mI$ by at most $\eta m+O_\epsilon(\ln N)$.

It follows that the true squared mass on labels of surprise below $m(H-2\eta)$ is $o(1)$ after sending the approximation error to zero, since there are at most $e^{m(H-2\eta)}$ such labels. The mass on labels of surprise above $m(H+2\eta)$ is bounded on the approximant's support by its cardinality times $e^{-m(H+2\eta)}$ and outside it by the squared error. This proves both probability limits and the entropy lower limit.

## 3. Entropy upper limit

For $m$ comparable to $N$, any set of probability $\delta$ costs at most $\delta N\ln2+\delta\ln(1/\delta)$ in entropy. When $m$ is much smaller, the preceding fixed-accuracy argument alone cannot justify the entropy upper limit. Instead use the quantitative approximation in [APPROXIMATION](APPROXIMATION.md) when $m\le(\ln N)^4$, and the same argument with the modifications below for larger $m$. We detail the needed bounds here so that the claimed rate for slow growth is explicit.

Use the prefix cutoff $k$, suffix length $r$ and truncation $l$ of APPROXIMATION. Keep **all** competitor tuples, including intersections. The resulting polynomial is denoted $Y$. The proof of the approximation error there works with the word supports alone. It does not need separation from data for this step. In particular
$$
     \|Y-B_N\|_2^2=o((\ln N)^{-10}),\qquad
          \deg Y\le mn+(l+1)(k+r)=O_f(m+(\ln N)\ln\ln N).
$$
For the energy of $Y-B_N$ the same counting argument works using template size at most $mn+L_0$. Every charge proportional to this size is multiplied by $o((\ln N)^{-10})$, and the tie contribution is at most $o(1)$. Hence
$$
            \sum_S |S|(\widehat Y(S)-\widehat B_N(S))^2
                                         =o(m/\ln N).              \tag{2}
$$
This reasoning applies also when no truncation of the data position list is possible. No properties of $f$ besides the sign bound are used for these estimates.

For any collection of labels of probability $\delta$ and degree mass $w$ in a squared spectrum, its entropy contribution is at most
$$
                    \delta\ln(1/\delta)+\delta+w\ln N .             \tag{3}
$$
Indeed compare the conditional law to the one with weights $N^{-|S|}$ normalized by $(1+1/N)^N\le e$. This bounds the part off the Fourier support of $Y$ by $o(m)$ using (2). The support size of $Y$ is bounded by $\exp(mn\ln2+O(l\ln N))$ by counting its terms and their variables.

If $m/[(\ln N)\ln\ln N]$ is bounded away from zero, that logarithm of support size is $O_f(m)$, so a vanishing mass within it costs $o(m)$ by the entropy bound for a finite list. Apply the probability limit in §2 and then let $\eta\downarrow0$.

It remains to treat $m/(\ln N)\to\infty$ growing more slowly. For this assertion **choose the templates and the data list together** when $m\le(\ln N)^4$: use distinct positions and require overlap at most 13 on the full list, possible by the same random-set proof as the length is polylogarithmic. In that regime the quantitative disjoint-tuple argument of [SPECTRUM](SPECTRUM.md) applies with $m/\ln N$ diverging. In particular in its notation, on all its good labels the index count $j$ obeys
$$
    |S|\ \ge\ (I-\eta)m + j k(1/2-o(1)),\qquad
    \#\{\text{good labels at }j\}
                  \ \le\ \exp\big((H+\eta)m+O(j\ln N)\big).
$$
The omitted mass tends to zero faster than $(\ln N)^{-3}$, and its degree contribution is $o(m/\ln N)$ using (2) and the degree of the polynomial. Its entropy therefore costs $o(m)$ by (3). By the influence limit, the expected $j\ln N$ on good labels is at most $O(\eta m)+o(m)$. The entropy of the group number is at most $\ln(l+2)=o(m)$. Applying the list bound within each group gives an entropy upper bound of $(H+O(\eta))m+o(m)$. Send $\eta\downarrow0$. These two estimates cover every $m$ in the construction, with the additional template choice made at all $m\le(\ln N)^4$. This proves (1).
