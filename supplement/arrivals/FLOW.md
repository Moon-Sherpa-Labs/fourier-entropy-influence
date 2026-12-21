# Revealing occupied sites one at a time

We use nats. This connects the local edge cost in [the previous matrix problem](../collars/MATRIX.md) to the [thinned Walsh sample](../smoothing/THINNING.md). There are two related measurements. The difference of their logarithmic rates has a dimension-free integral. All the formulas in this note hold for finite-dimensional **real vector-valued** functions, with no flatness assumption.

## 1. Quantities for a table

Use uniform probability on sign inputs, $\chi_s(x)=\prod_{i\in s}x_i$ and coefficients given by expectations. For a table $u$ of mass $m=\mathbb E\|u\|^2$ put $p_s=\|\widehat u(s)\|^2$. Define
$$
 \mathcal H(u)=\sum_s p_s\ln(m/p_s),\quad
 T(u)=\mathbb E\|u\|^2\ln(\|u\|^2/m),\qquad
 I(u)=\sum_s|s|p_s .
$$
All three are zero at the zero table. Zero summands in entropy are always interpreted continuously. For a pair in direction $i$, write $u=a+x_i b$. Both $a,b$ are functions of the other inputs. Write $D_i u=b$, regarded as independent of $i$, and $\mathcal N_i u=x_i b$. Then $\mathcal N=\sum_i\mathcal N_i$ has eigenvalues $|s|$. With $Q=\|b\|^2$, $w=\|a\|^2+Q$ put
$$
 I_i=\mathbb E Q,\qquad L_i(u)=\mathbb E Q\ln(w/Q),\qquad
 J_i(u)= I_i\ln(m/I_i),\qquad L=\sum_i L_i,\quad J=\sum_i J_i .
$$
Set the costs to zero when the corresponding numerator is zero. All are homogeneous of degree two. Parseval gives $\sum_i I_i=I$. In the sign case $m=1$, $L=T=0$ and $I_i$ is the flip probability. A changing undirected edge contributes at both endpoints, and an internal edge contributes zero.

## 2. The process and its derivative

Normalize the initial $u$ to $m=1$. Give each member of the random Walsh label $S$ an independent exponential clock of rate one. At time $t$ let $q=1-e^{-t}$, $r=e^{-t}$. The observed set $R$ consists of the members whose clocks have rung. The following **unnormalized** table represents that outcome,
$$
           u_R(t,x)=q^{|R|/2}\sum_{s\supseteq R}
                      r^{(|s|-|R|)/2}\widehat u(s)\chi_{s\setminus R}(x).     \tag{1}
$$
Its mass $m_R=\sum_{s\supseteq R}p_s q^{|R|}r^{|s|-|R|}$ is the probability of observing $R$. Its normalized squared Walsh law is the posterior of $S\setminus R$, when $m_R>0$. In particular $\sum_R I(u_R)=rI(u)$. Bits already reported contribute zero. At $t=0$ only $R=\varnothing$ has mass. At infinity the limiting tables are constants.

For a continuously differentiable functional $P$ homogeneous of degree two define
$$
 \mathscr D P(v)=\tfrac12\,dP_v[\mathcal N v]-\sum_i P(D_i v).
$$
Use the same domain with unused coordinates retained. For $t>0$,
$$
                 -\frac{d}{dt}\sum_R P(u_R)=\sum_R\mathscr D P(u_R).        \tag{2}
$$
Indeed $2u_R'=(|R|r/q)u_R-\mathcal N u_R$ and $D_i u_R=\sqrt{r/q}\,u_{R+i}$ when $i\notin R$. Use $dP_v[v]=2P(v)$ and sum over predecessor sets. All sums are finite. Both sides extend to time zero by continuity, with a right derivative there. Entropies of squared norms are continuously differentiable in the vectors even at a zero vector because $z\ln\|z\|^2\to0$. This includes $\mathcal H,T$ after expanding the mass term. For example $\mathscr D I=I$ by checking each Walsh label.

## 3. Two entropy derivatives

Define
$$
 R_*(a,b)=
 \left\langle b,
 \frac{(a+b)\ln\|a+b\|^2-(a-b)\ln\|a-b\|^2}{2}\right\rangle
                 -Q\ln Q .
$$
This notation is local to this note. It is homogeneous of degree two with continuous zero conventions. Let $B(u)=\sum_i\mathbb E[R_*(a,b)-Q\ln(w/Q)]$. Then
$$
          \mathscr D\mathcal H=J,\qquad
          \mathscr D(\mathcal H+T)= L+B,\qquad
                     0\le B\le 2I.                                \tag{3}
$$
For $\mathcal H$ the first derivative term is $\sum_s |s|p_s\ln(m/p_s)$. The child terms from site $i$ sum over $s\ni i$ with $\ln(I_i/p_s)$, giving $J_i$. For $T$ the derivative term at $i$ is $\mathbb E\langle x_i b,u\rangle\ln(\|u\|^2/m)$. Subtract $\mathbb E Q\ln(Q/I_i)$ and add $J_i$. The mass logarithms cancel, yielding exactly $\mathbb E R_*$. If $I_i=0$, all terms for this site vanish.

Here is a proof of the two-sided bound on $B$. At $Q>0$ put $z=|\langle a,b\rangle|/Q$ and $x=2|\langle a,b\rangle|/w$. Initially suppose $x<1$. The difference divided by $Q$ equals
$$
             \tfrac12\ln(1-x^2)+z\operatorname{atanh} x .
$$
Cauchy–Schwarz gives $x\le2z/(1+z^2)$. At fixed $z$ the derivative in $x$ is $(z-x)/(1-x^2)$. For $0\le z<1$ the maximum is at $x=z$ and is bounded by $\ln2$, by increasing $z$ to one. The minimum is at zero or the right endpoint. For $z>1$ the function is increasing in $x$. At the right endpoint the value is
$$
 D(z)=z\ln\frac{1+z}{|1-z|}+\ln\frac{|1-z^2|}{1+z^2}.
$$
This increases from zero to two, continuously through $D(1)=\ln2$. Indeed its derivative off one is $\ln((1+z)/|1-z|)-2z/(1+z^2)\ge0$ by the positive series for $\operatorname{atanh}(\min(z,1/z))$. The limit at infinity follows by the same series. For $z=1$ the expression is $\ln(1+x)$ up to $x=1$. At $x=1$ the original inputs have $a=\pm b$ and the continuous value applies. At $Q=0$ the difference is zero. This proves the bound including when the two vectors are not parallel.

## 4. The integrated comparison

For $0\le q<1$ use (1) and write
$$
   j(q)=r^{-1}\sum_R J(u_R),\quad
   l(q)=r^{-1}\sum_R L(u_R),\quad
   b(q)=r^{-1}\sum_R B(u_R),\quad k(q)=j(q)-l(q).
$$
In particular $0\le b(q)\le2I(u)$. Then
$$
 \boxed{\begin{split}
     \mathcal H(u)&=\int_0^1 j(q)\,dq ,\\
     \mathcal H(u)+T(u)&=\int_0^1 [l(q)+b(q)]\,dq ,\\
         k(q)&\ge0,\qquad
         \int_0^1 k(q)\,dq=\int_0^1 b(q)\,dq-T(u)\le2I(u)-T(u).
 \end{split}}                                                     \tag{4}
$$
The sign of $k$ follows for each site and table by applying Jensen to the concave function $\eta(p)=-p\ln p$ under density $w/m$. Equivalently
$$
 J_i-L_i= I_i\,{\rm KL}\!\left(Q/I_i\ \Vert\ w/m\right)
$$
using densities relative to the uniform complementary cube. The first two integrals follow from (2) and (3) with $dq/dt=r$. The final values of both residual entropies vanish, and the initial values are those at $u$. Nonnegativity supplies convergence at the endpoint. In fact on any interval $[a,c]\subseteq[0,1]$,
$$
 \int_a^c k(q)\,dq\le2(c-a)I+2(1-c)I=2(1-a)I ,
$$
since $d\sum_R T(u_R)/dq=k(q)-b(q)$ and $0\le\sum_R T(u_R)\le2(1-q)I$ by [the one-bit estimate](../collars/LOCAL.md). This argument does not give a pointwise upper bound for $k$ by an absolute multiple of influence.

For signs, the local quantity $l$ begins at zero and its integral differs from the desired entropy by at most $2I$. [The interval test](INTERVAL.md) gives a stronger necessary and sufficient condition on a fixed positive portion of the parameter range. No such dimension-free bound is established here.
