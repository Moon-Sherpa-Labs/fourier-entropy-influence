# Why a sum of smooth one-coordinate corrections cannot close this flow

Use [FLOW](FLOW.md) on real scalar inputs. For one site write
$$
      \mathscr D_i P(v)=\tfrac12 dP_v[\mathcal N_i v]-P(D_i v),
            \qquad \mathscr D=\sum_i\mathscr D_i .
$$
The bit left behind by $D_i$ is an unused bit. Take an even-in-each-argument continuously differentiable function $F(a,b)$ homogeneous of degree two with $F(1,0)=0$. Define
$$
 P_F(v)=\sum_i\mathbb E F(a_i,b_i),\qquad
              V(v)=\mathcal H(v)+T(v)-P_F(v).
$$
The assumptions include $F=b^2\ln((a^2+b^2)/b^2)$ with continuous zero conventions and also its smooth bounded-ratio corrections. If $\mathscr D V\le K I$ held for all real inputs, (2) of FLOW would give $V(u)\le K I(u)$ by integration, because every constant has $V=0$ and $\sum_R I(u_R)=e^{-t}I(u)$. On signs $P_F=F(0,1)I$, giving a sign bound.

**This sufficient inequality fails for every such $F$ and finite $K$.** Even the following weaker selection rule is impossible on all real inputs. For every nonconstant table one may choose any site with $I_i>0$, aiming for
$$
                           \mathscr D_i V\le K I_i .              \tag{1}
$$
An affirmative bound on the sum would imply this rule by taking a weighted average. Zero-energy sites contribute zero since they are unused. For both tests below the site ratios are equal, so arbitrary mixtures of the choices have the same problem. We make no assumption that a rule just on special intermediate states has to cover every real input.

## 1. Parity repetitions force monotonicity

Subtract $F(0,1)b^2$ from $F$ and adjust $K$ by $F(0,1)$ using $\mathscr D_i I=I_i$. Thus $F$ now vanishes on both axes, and its gradient vanishes there by evenness and differentiability. Consider
$$
                  v=1+b\prod_{j=1}^n x_j,\qquad b>0 .
$$
The input need not be normalized by homogeneity. In each direction $I_i=b^2$ and $\mathscr D_i(\mathcal H+T)=R_*(1,b)$ by FLOW (3). Moreover $P_F(v)=n F(1,b)$, $\mathcal N_i v$ is the parity term and $D_i v$ is a multiple of a character, of zero potential. Thus (1) would imply
$$
             R_*(1,b)-\tfrac{n b}{2}\,\partial_b F(1,b)
                       \le K b^2 .                               \tag{2}
$$
First fix $b>0$ and take arbitrarily large $n$. We must have $\partial_b F(1,b)\ge0$. Next take $n=1$. Since $R_*(1,b)/b^2\ge\ln(1+b^{-2})$, the derivative must be strictly positive for all sufficiently small positive $b$. By continuity and $F(1,0)=0$, this implies $F(1,1)>0$.

## 2. Odd square faces force the opposite sign

Use bits $z_j=(1-x_j)/2$ and the sign
$$
                    f=(-1)^{\sum_{j<k}z_j z_k},\qquad n\ge2 .
$$
In each direction exactly half the edges change, so $I_i=1/2$. Every two-bit face has sign product $-1$. The vector of derivatives of $P_F$ vanishes on the original table since all pairs lie on the axes in $(a,b)$ coordinates. Also $R_*=0$ on those axes. In $D_i f$ each pair in another direction $j$ consists of one zero and one sign. This follows because the two $i$ edges of the face have opposite changing status. Consequently
$$
   \mathscr D_i V(f)=P_F(D_i f)=\frac{n-1}{4}F(1,1),
        \qquad \mathscr D_i V(f)/I_i=\frac{n-1}{2}F(1,1).
$$
For every $n$ this would have to be at most $K$, forcing $F(1,1)\le0$, a contradiction. For the local cost $L$ itself the ratio is $(n-1)\ln2/2$. These are failures of a differential estimate, not large sign entropy ratios. Indeed this family has $I=n/2$, so its entropy ratio is at most $2\ln2$.

## 3. Endpoint behavior of the rate

The same examples explain why a single extreme value of $q$ in [the interval test](INTERVAL.md) needs care. For a fixed sign $l(0)=0$ by the local costs. The other endpoint can diverge even with fixed dimension. For any fixed scalar or vector table of norm one put
$$
        W=\sum_{R:p_R>0}\sum_{i\notin R}p_{R+i}.
$$
As $q\uparrow1$ and $r=1-q$,
$$
                l(q)=W\ln(1/r)+O_u(1),\qquad
                j(q)=W\ln(1/r)+O_u(1).                           \tag{3}
$$
For $p_R>0$ the table from FLOW (1) is $\widehat u(R)+O_u(\sqrt r)$ uniformly. In a remaining direction $i$ the half-difference is $\sqrt r\,\widehat u(R+i)+O_u(r)$. When $p_{R+i}>0$ this gives exactly the indicated leading term for both costs after division by $r$, since $\sqrt r\ln(1/r)\to0$. When $p_{R+i}=0$ the squared half-difference is $O_u(r^2)$ and the contribution goes to zero by $x\ln(c/x)=O_c(x\ln(1/x))$ near zero with bounded masses. When $p_R=0$ the total table mass is $O_u(r)$, so each cost divided by $r$ is bounded using $\eta(x)\le1/e$. These estimates are for a fixed finite number of tables and sites. The constants have no asserted uniformity over dimensions.

The two-bit sign negative only at the origin has $p_s=1/4$ for all four labels and $W=1=I$. Thus an upper bound uniform in $q$ through the entire open interval already fails for this sign. At the other endpoint $k(0)=\sum I_i\ln(1/I_i)$ on any sign. For one exceptional vertex on $n$ bits this gives $k(0)/I=(n-1)\ln2$. Continuity rules out a uniform pointwise estimate on $k/I$ as $q\downarrow0$. Both failures are consistent with the integral bound of FLOW.
