# Removing exceptional vertices by averaging

Use [DUAL](DUAL.md). Call a vertex exceptional if it belongs to a prescribed set $A$. The weights on edges touching $A$ can be arbitrary positive numbers. No independence or symmetry is imposed there.

## 1. A dense complement

Suppose each vertex, whether exceptional or ordinary, has at most $d\le n/4$ neighbors in $A$. Suppose every edge between ordinary vertices has the same weight $h>0$. Then
$$
                           D(c)\le 85 R(c).                        \tag{1}
$$
This also holds for a single exceptional vertex in any dimension. The low dimensions for that last assertion are dealt with below. The proof for $d\le n/4$ allows adjacent exceptional vertices. It uses a capped price depending on the degree, together with the unit-length constraint at each input.

For a unit field $v$ let $w=v$ off $A$. At $x\in A$ take $w_x$ equal to the average of the ordinary neighbors' vectors. Let $z=v-w$. Write $W(u)=N^{-1}\sum_e\|u_x-u_y\|^2$ for unweighted squared differences, $W_0$ for the part of $W(v)$ on ordinary-ordinary edges and $W_1$ for the mixed part (one endpoint in each class). We claim
$$
       W(w)\le13 W_0,\qquad
       N^{-1}\sum_x\|z_x\|^2\le W_1/(n-d).                         \tag{2}
$$
The second inequality is Jensen at each exceptional vertex. For the first put $Q$ equal to the mixed part of $W(w)$.

At an exceptional $x$ write $x+i$ for flipping coordinate $i$. Consider the list $u_i=v_{x+i}$ over ordinary neighbors only, of length $m\ge n-d$, of mean $w_x$. The sum of squared differences over unordered pairs in the list is $m\sum_i\|u_i-w_x\|^2$. Omit pairs with $x+i+j\in A$. Each $i$ loses at most $d$ partners, so by the squared triangle bound at the mean the omitted sum is at most $2d\sum_i\|u_i-w_x\|^2$. Every retained pair has a two-edge path through the ordinary $x+i+j$, with square cost bounded by twice the sum of the edge squares. In summing over all $x$ each ordinary edge is used at most $2d$ times, since for either chosen starting endpoint there are at most $d$ exceptional neighbors $x$ and the edge then fixes the second index. Thus
$$
                  (n-3d)Q\le4dW_0,\qquad Q\le4W_0.
$$
For an edge $xy$ inside $A$ at least $n-2d$ flips $i$ have both $x+i,y+i$ ordinary. Route the difference through them, with factor three on the three squared edge differences. A fixed mixed edge is used at most $d$ times, one for each exceptional neighbor of its exceptional endpoint. A given ordinary edge is used in the middle at most $d$ times, since a fixed endpoint must flip to an exceptional vertex. The part of $W(w)$ inside $A$ is therefore at most $3d(Q+W_0)/(n-2d)\le(15/2)W_0$. Adding the three contributions proves (2). There is no need to normalize $w$.

## 2. Prices and small reciprocal budgets

First take $R(c)\ge N e^{-3n}$. On frequency labels put
$$
           b_s=\min\{(h/13)|s|,3n\}.
$$
The Gibbs comparison, $p_s\le2\|\widehat w_s\|^2+2\|\widehat z_s\|^2$ and $\sum |s|\|\widehat w_s\|^2=W(w)/2$ give
$$
 \begin{split}
 H(p)&\le n e^{-h/13}+N e^{-3n}+(h/13) W(w)+6n\,\mathbb E_x\|z_x\|^2\\
     &\le n e^{-h/13}+R(c)+h W_0+8W_1 .
 \end{split}
$$
Indeed $\sum e^{-b_s}\le (1+e^{-h/13})^n+N e^{-3n}$ and $\ln(u+v)\le\ln u+v$ for $u\ge1,v\ge0$. Subtract the energy. On any mixed edge of length $l\le2$, $(8-c_e)l^2\le4(8-c_e)_+\le64/c_e$. Edges inside $A$ can be discarded in this subtraction. Counting neighbors gives $|A|\le N/4$, so there are at least $nN/4$ ordinary edges and $R(c)\ge n/(4h)$. Thus $n e^{-h/13}\le(52/e)R(c)$, proving (1) since $65+52/e<85$.

If $R(c)<N e^{-3n}$, every weight is at least $t=1/(N R(c))>(e^3/4)^n>5^n$. Then the uncapped price $2t|s|$ gives $D(c)\le n e^{-2t}\le R(c)$ since $nN\le 4^n<t$ and $t^2 e^{-2t}<1$. This part requires no exceptional-set assumptions.

For one exceptional vertex with $1\le n\le3$, the general bound from [PRICES (4)](PRICES.md) suffices. In fact $h_{\rm bin}(q)\le 2\sqrt q/\sqrt e$ and $V_i\ge\sqrt{\mu_i/2^{n-1}}$ give $A_n\le2\sqrt{2^{n-1}/e}$ and $D/R\le2^{n-1}/e$. Here $h_{\rm bin}$ denotes binary entropy, distinct from the background conductance $h$. Together with (1) this includes the example defeating every order in [CHAIN](CHAIN.md).

If ordinary weights are merely at least $h$, the proof in the first case still gives $D(c)\le65R(c)+n e^{-h/13}$. It applies, for instance, if $h\ge13\ln(n/R(c))$. One cannot use the lower bound $R(c)\ge n/(4h)$ merely from a lower bound on the weights.

## 3. A light subcube and the necessity of the input diagonal

Take $k$ data bits and $r\ge1$ control bits, $n=k+r$. Fix $\mu=2^{-r}$. On the edges meeting the subcube where the control word is zero, take weight $a>0$, and take the common weight $h>0$ on all others. For all choices,
$$
                D(c)\le172 R(c),\qquad
 R(c)=\frac{\mu(k/2+r)}a+\frac{n/2-\mu(k/2+r)}h .                 \tag{3}
$$
There are $\mu N k/2$ internal edges in the subcube and $\mu N r$ leaving it. These count the weights once, independently of whether a chosen sign changes there.

To see the upper bound use the block split in [CHAIN (4)](CHAIN.md), leaving the control transform last. At each fixed control word all data weights agree. Thus the data section contribution minus its energy is at most $(L^2/4)R_{\rm data}$ after averaging by CHAIN (3). On the control cube use the concatenated field from CHAIN, with energy $E$ and reciprocal sum $R_{\rm ctrl}$. The extra entropy cost $2\mathbb E|A_{\rm label}|$ for control degree is at most $2\sqrt{E R_{\rm ctrl}}\le E/2+2R_{\rm ctrl}$. The marginal control entropy minus the remaining $E/2$ is bounded by (1) on the control cube with **halved** weights and one exceptional point, at most $170 R_{\rm ctrl}$. The reciprocal sums add, giving (3). The argument includes $k=0$.

Now prohibit every diagonal adjustment, requiring $\sum_s b_sP_s\preceq L_c$. Write $D_0(c)$ for the infimum log sum with this constraint. For any unit vector $u$ in the ordinary counting norm on vertices, testing the matrix inequality against $uu^{\mathsf T}$ yields
$$
          D_0(c)\ge H((|\langle u,w_s\rangle|^2)_s)
                                      -u^{\mathsf T}L_c u .        \tag{4}
$$
This test need not have uniform input density. Choose $u$ supported on the light subcube with values
$$
        u(x,0)=2^{-k/2}\prod_{i=1}^k
                 \big(\sqrt{1-t}+(-1)^{x_i}\sqrt t\big),
                      \qquad t=(1+e^{2a})^{-1}.
$$
The squared Walsh law is a product of $k$ Bernoulli-$t$ labels and $r$ independent fair labels. All nonzero edge differences have weight $a$. The energy is $a(2kt+r)$, so
$$
             D_0(c)\ge k\ln(1+e^{-2a})+r(\ln2-a).                \tag{5}
$$
For **any fixed** $a>0$ take $r\to\infty$, $k=r^2$, $h=2^{2r}+a$. Then (5) grows quadratically and $R(c)\to0$. Even the choice $k=0$ works at $a=1/4$. Thus dropping the diagonal correction fails, despite (3) with it. For any dual pair in DUAL the right side of (4) must be reduced by $\sum_x m_x u_x^2$. Consequently a successful diagonal on this family has to supply a comparable positive correction on that concentrated input. The test vector in (4) is **not** an admissible unit field in the uniform-diagonal primal.

This example also permits reciprocal edge lengths proportional to a unit-field distance when $h>a$. Use orthogonal unit vectors at the exceptional vertices and one common unit vector elsewhere, orthogonal to them. Add an orthogonal private component at every vertex by the perturbation in [DUAL §3](DUAL.md) with $\epsilon=(a/h)^2$. Then lengths are $\sqrt2$ on light edges and $\sqrt{2\epsilon}$ elsewhere. The necessity of a diagonal here does not depend on allowing arbitrary nongeometric weight patterns.
