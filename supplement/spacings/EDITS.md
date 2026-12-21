# What would have to survive changes of the sign?

Use a sign $f$ on $n$ bits and any family $\Gamma$ of nonempty labels with positive mass satisfying
$$
       \Pr_f(S\notin\Gamma)\le\epsilon,\qquad
       p_T(f)\le e^{-L},\quad |T|\le D\quad(T\in\Gamma)
$$
where $D\ge1$ is an integer and $L>0$. These hypotheses hold on [PARITY §2](PARITY.md) with $D=\lfloor I+w\rfloor$. Take **any** other sign $g$ on the same cube, with no complexity or window assumption on $g$, and write $\rho=|\mathbb E fg|$. Let $B$ have the squared Walsh law of $g$. Define
$$
      N_\Gamma(B)=\sum_{\substack{T\in\Gamma\\T\subseteq B}}2^{|T|}.
$$
For every real $a\ge0$,
$$
 \boxed{\displaystyle
  \mathbb E_g[\mathbf1_{|B|>a}N_\Gamma(B)]
       \ge 2 e^{L/2}(\rho-\sqrt\epsilon)
                    -[e\max(1,2a/D)]^D .}                        \tag{1}
$$
In particular the same untruncated expectation is at least $2e^{L/2}(\rho-\sqrt\epsilon)$.

Indeed Cauchy–Schwarz and Parseval bound the correlation from outside $\Gamma$ by $\sqrt\epsilon$. On any nonempty $T$ the derivative of $g$ is a multiple of $2^{1-|T|}$, so
$$
   |\widehat g(T)|\le\mathbb E|D_Tg|
               \le 2^{|T|-1}\mathbb E(D_Tg)^2
               = 2^{|T|-1}\Pr_g(B\supseteq T).
$$
Use $|\widehat f(T)|\le e^{-L/2}$ in the remaining correlation sum, then interchange finite sums. This proves the untruncated bound. For $|B|\le a$ and any $0<y\le1$,
$$
       N_\Gamma(B)\le y^{-D}(1+2y)^{|B|}\le y^{-D}e^{2ay}.
$$
Take $y=\min(1,D/(2a))$ or $1$ at $a=0$. This gives (1). The sign hypothesis on $g$ enters specifically in the lattice step.

## A necessary condition for failure

If $C=\infty$, (4) of PARITY gives a sequence in its window with $I/L\to0$. In fact for any one admissible sequence of selector lengths we may use its maximizers for all sufficiently large $n$. Then $D=o(L)$ and by [UPPER (6)](UPPER.md), $D/I\to1$. Fix any $\rho_0>0$ and $0<\gamma<1/2$. With
$$
                        a=\frac D{2e}\exp(\gamma L/D)
$$
the low-degree term in (1) equals $e^{\gamma L}$ eventually. Every sign with $\rho\ge\rho_0$ must then have
$$
 \mathbb E_g[\mathbf1_{|B|>a}N_\Gamma(B)]\ge\rho_0 e^{L/2},
 \qquad
 \Pr_g(|B|>a)\ge\rho_0 \exp(-L/2-w-D\ln2).                       \tag{2}
$$
For the second estimate the lower window on $p_T(f)$ gives $|\Gamma|\le e^{L+w}$ and hence $N_\Gamma\le 2^D e^{L+w}$. This forces $\deg(g)>a$, even after changing $f$ on up to any fixed fraction $\xi<1/2$ of the input cube, since then $\rho\ge1-2\xi$. The bound is simultaneous over the changes. The forced mass can still be exponentially small. No contradiction with a first-moment bound on the degree follows.

Two distinctions matter. The linear projection of $f$ on degrees up to $D$ has squared error at most $\epsilon$ by Parseval and may have nonintegral derivatives. Also the added parity branch in the construction of PARITY can be deleted at a cost of only $\delta/2$ in disagreement probability. For a hypothetical sequence with unbounded ratios (2) would still require high degrees in any such repaired sign. The argument does not assume that an example of failure exists.

## A narrower target for correlation methods

A sufficient estimate on this class would give a sign $g$ with $\rho\ge\rho_0>0$ and $\mathbb E_g N_\Gamma\le e^{K I(f)}$ for absolute finite $K$. The untruncated inequality would imply $C\le 2K$ by (4) of PARITY and (6) of UPPER. Conversely with finite $C$ take $g=f$ and use $N_\Gamma\le e^{L+w+D\ln2}$, $L\le C I/(1-\epsilon)$ and $D\le I+w$. Thus a finite $K$ would exist. This is a reformulation. It does not prove a uniform bound or a low-degree Boolean approximation theorem.


## A real-valued counterexample

The untruncated inequality itself fails for a real unit vector in place of the sign $g$. Take $f=\operatorname{Maj}_3$, all four nonzero labels for $\Gamma$, $L=\ln4$ and $\epsilon=0$. Put $g=(\sqrt{15}+\chi_{\{1\}})/4$. Its norm is one, $\rho=1/8$, and $\mathbb E_g N_\Gamma=2/16=1/8$, strictly below $2e^{L/2}\rho=1/2$. Here $g$ exceeds one on some inputs. The simpler bounded real table $\chi_{\{1\}}/4$ already violates the derivative inequality since $1/4>1/16$, although it is not normalized. The [finite tests](edit_checks.py) retain both negative controls.
