# Concave functions of the excess surprise

This note extends the comparison at [set maximizers](../excess/MAXIMA.md) to nonlinear functions of the surprise, and allows signed supports. Logarithms in the surprise, penalties and proof are **natural**. The boundary deficit $D$ and the spatial codimension $b$ use **bits**, so that a fixed input bit has cost one in both $m$ and $b$. Write $l=\ln 2$.

## 1. Statement

Let $z$ be a nonzero table with values $0,1,-1$ on a fair binary cube. The same results apply if throughout one restricts to nonzero indicators. With expectation-normalized Walsh coefficients put
$$
 \mu=\mathbb E z^2,\quad b=\log_2(1/\mu),\quad
 p_s=\widehat z(s)^2/\mu,\qquad
 m=2\mathbb E_p|s|,\quad D=m-b,\qquad
 L_s=\ln(1/p_s)-b l .
$$
Thus $p$ is a probability law and $L_s=-2\ln(|\widehat z(s)|/\mu)\ge0$ for every label of positive mass. Omit zero terms. The variable $L$ is the surprise in excess of the coefficient bound from the support. For a sign $b=0$, $D=m=2I$. For an indicator $m$ is the number of undirected boundary edges divided by support size and $D$ is the dual total correlation of the uniform point of the support. Inside edges of a single sign class contribute zero to influence. For a ternary table the auxiliary $m$ counts an edge between opposite nonzero entries with weight four per undirected edge before division by support size, by the squared half-difference formula.

Let $\phi(0)=0$, $0\le\phi'\le1$, with $\phi'$ nonincreasing and 1-Lipschitz on $[0,\infty)$, using a right derivative at zero. Set $V=\mathbb E_p\phi(L)$. In any fixed maximal dimension $n$, let $K$ be the maximum of $V/D$ on $D>0$, and $U$ the maximum of $V/m$ on $m>0$, both over the chosen class in dimensions up to $n$. Empty maxima are zero. Then
$$
 \boxed{\quad U\le K\le\max\{15,U+7\}.\quad}                        \tag{1}
$$
In fact $K\ge15$ implies $K\le U+7$. The comparison is uniform in the choice of penalty and in dimension. Its use on the identity penalty still involves an unknown optimum.

## 2. One coordinate

Use a point $X$ uniform on the support. Fix input $i$ and let $\alpha_+,\alpha_-$ be the two bit probabilities. Write
$$
 e_i=2\Pr_p(i\in s),\quad
 \Delta_i=1-H_{\rm bits}(X_i),\quad g_i=e_i-\Delta_i .
$$
Under fixing $i$ with probabilities $\alpha$ the expected losses of $b,m,D$ are $\Delta_i,e_i,g_i$ respectively. Indeed the nonempty child support fractions are $2\mu\alpha_a$, and the remaining directional energies in the normalized spectrum average to the parent ones by Parseval. A free pair in the support uses both bit values, so $|2\alpha_+-1|$ is at most the fraction of support points with missing neighbor, itself at most $e_i$. For $e_i\le1$,
$$
                \Delta_i\le e_i^2,\qquad g_i\ge e_i(1-e_i).
$$
For example $1-h_2((1-x)/2)$ has a power series with nonnegative even coefficients summing to one and zero constant, by integrating $\operatorname{atanh}(x)/l$. For $e_i>1$ use $\Delta_i\le1$. Thus $g_i\ge0$ always, and $D\ge0$ follows by induction. At $g_i=0$ the bit is either independent of the table ($e_i=0$), or fixed on its support ($e_i=\Delta_i=1$). In either case the excess surprise has exactly the same law in the nonempty children. In the fixed case the two spectral choices are fair and $b$ decreases by one. This proves also $V=0$ when $D=0$, by restriction down to a point.

Group the spectrum into pairs $s=T,T+i$. In one pair write $w=p_T+p_{T+i}$, $t=(1-u,u)$ its conditional probabilities, and let $r=(r_+,r_-)$ be the conditional law of $X_i$ given $T$ in the basis that is Fourier off $i$ and spatial on $i$. The amplitudes of this pair are $a=\widehat z(T)/\sqrt\mu$, $c=\widehat z(T+i)/\sqrt\mu$, so
$$
        r_\pm=\frac{(a\pm c)^2}{2w},\qquad
        (2r_+-1)^2=4u(1-u),\qquad \mathbb E_w r=\alpha .
$$
Conditional on the bit value $a'$ the child spectral law gives $T$ mass $wr_{a'}/\alpha_{a'}$. These identities use squared amplitudes after adding or subtracting the two signed coefficients. There is no assumption on their relative sign.

Put $x=-\ln w-bl$. In this pair the two parent excesses and the possible child excesses are
$$
       L_j=x-\ln t_j,\qquad
       L'_{a'}=x-\ln(2r_{a'})+2\ln(2\alpha_{a'}).                  \tag{2}
$$
Only positive-probability branches are used. Both expressions are nonnegative. The appearance of $\alpha$ twice in (2) is important, once from normalization and once from the new codimension. Write $\delta_i V$ for parent minus expected child.

## 3. Large and small directional energies

For every $i$, $x+l\ge0$ in each pair since at least one $t_j\ge1/2$. Concavity gives $\mathbb E_t\phi(L_j)\le\phi(x+l)$ by binary entropy. Since $L'_{a'}=x+l-\ln r_{a'}+2\ln\alpha_{a'}$, monotonicity and the slope bound give
$$
        \delta_i V\le2 H_{\rm nat}(X_i)\le 6l g_i
                           \quad\text{if }e_i\ge1/2 .               \tag{3}
$$
Indeed $1-\Delta_i=g_i+1-e_i\le3g_i$ on $[1/2,1]$ and is at most $g_i$ above one. This step includes a bit fixed on a very large fraction of the support.

For $0\le e_i\le1/2$ use the weight
$$
        \lambda_s=\phi(L_s)/L_s,\qquad
                    \lambda_s=\phi'(0)\text{ at }L_s=0 .
$$
In a pair with $x\ge0$ concavity gives
$\phi(L_j)-\phi(x)\le\lambda_j(-\ln t_j)$, using the chord from zero to $L_j$. If $x<0$, already $\phi(L_j)\le\lambda_j(-\ln t_j)$ and the child charge is nonnegative. For $x\ge0$ let
$Y=\ln(2r_{a'})-2\ln(2\alpha_{a'})$ so $L'=x-Y$. The slope regularity gives
$$
       \phi(x)-\phi(x-Y)\le\phi'(x)Y+Y^2/2.
$$
Put $\beta=2\alpha_+-1$. In the first-order term the averaging weight $\psi=\phi'(x)\mathbf1_{x\ge0}$ varies across pairs. Dropping the $\alpha$ term by averaging under the unconditional bit law would be unjustified. Instead, centering at $r=\alpha$ gives
$$
 \mathbb E_{w,r}\psi[-\ln(2\alpha_{a'})]
    \le \tfrac12\left|\ln\frac{1+\beta}{1-\beta}\right|
                       \mathbb E_w[\psi(\beta-(2r_+-1))\operatorname{sgn}(\beta)]
                 \quad\text{with the right side allowed either sign}.
$$
This uses $-\sum\alpha_{a'}\ln(2\alpha_{a'})\le0$. The last expectation is at most $\tfrac12\mathbb E_w|\beta-(2r_+-1)|\le\sqrt{2e_i}/2$ since the difference has mean zero. For $|\beta|\le e_i\le1/2$, $\operatorname{atanh}|\beta|\le(4/3)|\beta|$. Also $\mathbb E_r\ln(2r_{a'})\le2u$ by the two-point inequality in [TWISTS](../sampling/TWISTS.md). Therefore the first-order term is at most $e_i+(4/3)e_i\sqrt{2e_i}\le(7/3)e_i$.

For the second moment, $\sqrt v|\ln v|\le |v-1|$ follows from $|\sinh x|\ge|x|$. Hence $\mathbb E_r\ln^2(2r_{a'})\le (2r_+-1)^2$ and the analogous bound holds for $\alpha$. We retain the cross term. For a ratio $t\in[0,2]$ write $R(t)=t\ln t-t+1\ge0$, with $R(0)=1$. Its mean under the fair law for the two $2r_{a'}$ is at most $2u$. Thus
$$
 \mathbb E_{w,r}\ln(2r_{a'})\ln(2\alpha_{a'})
 \ge \beta\,\operatorname{atanh}\beta+\ln(1-|\beta|)\,e_i .
$$
Indeed the fair mean of $(2r_{a'}-1)\ln(2\alpha_{a'})$ is $(2r_+-1)\operatorname{atanh}\beta$, while the remaining $R$ contributes at least $\ln(1-|\beta|)\mathbb E_{\rm fair}R$ in each pair. Consequently
$$
        \mathbb E_{w,r}Y^2
         \le 2e_i+4\beta^2-4\beta\operatorname{atanh}\beta
                              -4\ln(1-|\beta|)e_i
         \le (2+4l)e_i .
$$
Together with the first-order bound, this costs at most $(7/3+1+2l)e_i<5e_i$. In particular
$$
             \delta_i V\le
             \mathbb E_p\lambda_s\ln(1/p(s_i\mid s_{-i}))+5e_i .
                                                                    \tag{4}
$$
## 4. Weighted erasures

Here is the step that permits summing (4). For any probability law $p$ on subsets and weights $\lambda_s\in[0,1]$ nondecreasing with $p_s$ along each pair differing in one bit,
$$
 \sum_i\mathbb E_p\lambda_s\ln(1/p(s_i\mid s_{-i}))
 \le \mathbb E_p\lambda_s\ln(1/p_s)+\sum_i\Pr_p(i\in s).             \tag{5}
$$
Use the submeasure $r_s=p_s\lambda_s$. If its mass $q$ is zero there is nothing to show. Replacing the conditional probabilities on the left by those of $r/q$ gives a quantity at most $q H_{\rm nat}(r/q)$ by the chain rule and conditioning. This in turn is at most $\mathbb E_p\lambda_s\ln(1/p_s)$ by nonnegativity of relative entropy. The difference between the original and replaced sums on one pair of weight $w$ equals
$$
   w\sum_j t_j\lambda_j\ln(\lambda_j/\bar\lambda),
              \qquad \bar\lambda=\sum_j t_j\lambda_j .
$$
Use the positive term only. Its conditional probability $v$ is at least $1/2$ by monotonicity, and it costs at most $wv\ln(1/v)\le w(1-v)$. This is at most the mass of the member containing $i$. Zero weights and zero denominators use the zero convention. Summing proves (5). Our chord weights satisfy the required monotonicity by concavity of $\phi$. In particular
$$
     \mathbb E_p\lambda_s\ln(1/p_s)
          =V+bl\,\mathbb E_p\lambda_s\le V+bl .
$$
## 5. Finite maximization

Suppose $K\ge15$ and choose a maximizing table of smallest dimension. At every coordinate $\delta_i V\ge K g_i$ because the children satisfy $V'\le K D'$ including at $D'=0$. We have $g_i>0$, since otherwise some child with positive deficit would achieve the same ratio. By (3) every $e_i<1/2$. Using (4), concavity of binary entropy and $g_i\ge e_i/2$ gives
$$
  K e_i/2\le h_{\rm nat}(e_i/2)+5e_i,\qquad
               e_i\le 2\exp(11-K).
$$
In particular $K\max_i e_i\le30 e^{-4}<1$ using $e$ for Euler's number in this numerical expression. Adding (4), using (5) and $V=K(m-b)$, yields
$$
         (K-l)b\le K\sum_i\Delta_i+\tfrac{11}2 m
                   \le (K\max_i e_i+\tfrac{11}2)m < \tfrac{13}2 m .
$$
Hence $K b/m<7$ since $K\ge15$ and $l<1$. Finally $K=V/m+Kb/m\le U+7$. The reverse comparison follows from $V\ge0$ and $0\le D\le m$. This proves (1).

All induction and optimization here take place on finite sets. The argument does not assume existence of a maximizer across dimensions. See [the resulting estimates](SURPRISE.md) for two choices of the penalty.
