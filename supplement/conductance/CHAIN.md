# A sufficient class of conductances, with adaptive orders

Use [DUAL](DUAL.md), natural logarithms and $h$ for binary entropy. For $q\in[0,1]$ set
$$
 \psi(q)=\ln2-h(1/2+\sqrt{q(1-q)}),\qquad
 \Phi(q)=h(q)+\psi(q),\qquad
 L=\max_{0<q\le1}\Phi(q)/\sqrt q .
$$
These two summands are concave. For $\psi$ see the derivative proof in [PRICE §1](../lattice/PRICE.md), which also gives $\psi(q)\le2q$. Since $\psi\le\ln2$ we get $\psi(q)\le \sqrt{2\ln2}\sqrt q$. Also $h(q)\le q\ln(e/q)\le (2/\sqrt e)\sqrt q$ by maximization, with $h(q)/\sqrt q\to0$ at zero. Hence $L\le2/\sqrt e+\sqrt{2\ln2}$.

## 1. The exact transform on a split

In a subcube of a unit field choose a bit $i$ to transform **last** and split it into the two sections. For remaining Walsh labels $s$ let $b_s^+,b_s^-$ be their section coefficients. Put
$$
 a_s=(b_s^++b_s^-)/2,\qquad d_s=(b_s^+-b_s^-)/2,\qquad
 w_s=\|a_s\|^2+\|d_s\|^2,\quad q_s=\|d_s\|^2/w_s,\quad
 z_s=\langle a_s,d_s\rangle/w_s .
$$
Omit $w_s=0$. The $w_s$ sum to one. The full probabilities are $w_s(1-q_s),w_s q_s$. The joint law of a fair section choice and its label has probabilities $w_s(1/2\pm z_s)$. Thus the exact entropy increase relative to the mean of the section entropies is
$$
 \begin{split}
 H(p)-\tfrac12(H(p^+)+H(p^-))
    &=\sum_s w_s\{h(q_s)+\ln2-h(1/2+z_s)\}\\
    &\le\sum_s w_s\Phi(q_s)\le\Phi(q),\\
 q&=\sum_s w_s q_s=\mathbb E_{e\parallel i}\|v_x-v_y\|^2/4 .
 \end{split}                                                       \tag{1}
$$
The average is over all $i$-edges of this subcube. Use $|z_s|\le\sqrt{q_s(1-q_s)}$, monotonicity away from $1/2$, then Jensen and Parseval. The formula still holds when one or both section laws are point masses. A constant field gives zero.

An order can depend on the section. Take a tree splitting one **unfixed** site at each node, with two children, down to individual vertices. A node $u$ has input probability $\pi_u=2^{-\mathrm{depth}(u)}$ and associated edges for its split, uniform in averages $\mathbb E_u$. Every edge of the original cube occurs at exactly one node, the first split separating its endpoints. At node $u$ write $q_u$ for the last line of (1). Then for any tree
$$
 H(p)\le\sum_u\pi_u\Phi(q_u),\qquad
 \operatorname{Tr}(L_cK)=2\sum_u\pi_u\mathbb E_u[c_e u_e^2],
 \quad R(c)=\tfrac12\sum_u\pi_u\mathbb E_u[1/c_e],                 \tag{2}
$$
where $u_e=\|v_x-v_y\|/2$ and $q_u=\mathbb E_u u_e^2$. Sums here are over internal nodes. There is no cost for a choice of tree depending on the whole field. For a weighted certificate fix the tree for all fields.

## 2. Consequences for the upper bound

Suppose each node has constant weight $c_u$ on its split edges. This includes a fixed ordering of transforms with each direction's conductance determined by the later input bits, called triangular here. It allows the two subtrees to use unrelated orders. Then
$$
 \begin{split}
 D(c)&\le\sum_u\pi_u F(c_u)\le (L^2/4)R(c),\\
 F(t)&=\max_{0\le q\le1}(\Phi(q)-2t q)\le L^2/(8t)\quad(t>0).
 \end{split}                                                       \tag{3}
$$
Use (2) then maximize $L\sqrt q-2tq$. For instance if all weights on a split agree up to a factor $K_0$, replacing them by their minimum costs at most $K_0$ on $R$ and increases $D$. A more local version valid without comparability is
$$
 D(c)\le\sum_u\pi_u\inf_{b>0}
        \{F(b)+2\mathbb E_u(b-c_e)_+\}.
$$
This uses only $0\le u_e^2\le1$. Alternatively, sort each node's weights increasingly and let $C_u(q)$ be the integral of their empirical quantile function from 0 to $q$. Then one can replace the infimum bound by $\max_q\{\Phi(q)-2C_u(q)\}$. Indeed the least weighted cost for a given $q$ fills the smallest weights first, allowing a fraction on the last entry. This is an upper bound even if no field realizes those separate minima.

The unrestricted step missing from (3) is substantial. For example let $f$ have exactly one exceptional sign. At each depth all remaining crossing edges are on the unique branch containing that vertex. On a subcube of dimension $j$ along it, $q_u=2^{1-j}$ regardless of the splitting site. Hence for **every** tree,
$$
 \frac{\sum_u\pi_u\Phi(q_u)}{I(f)}
 \ \ge\ \frac{\sum_{j=1}^n 2^{j-n}2^{1-j}(j-1)\ln2}{n2^{1-n}}
 \ =\ \frac{n-1}{2}\ln2 .
$$
In contrast $H(f)/I(f)\le4\ln2+2/n$, from $p_s=4/4^n$ at nonempty labels and $\eta(p_0)\le1-p_0\le4/2^n$. Thus keeping only the node averages in (1) cannot suffice even with adaptive choice of order. The large contributions discarded by Jensen are visible already in this example.

## 3. Splitting whole blocks with feedback inside them

A node may instead fix a block $Y$ of $j\ge1$ sites at once, with one child for each assignment $y$, leaving sites $X$ unfixed. Use $(S,A)$ for the Walsh labels in $X,Y$. Use the joint law $\Pr(Y=y,S=s)=2^{-j}\|\widehat{v(\cdot,y)}(s)\|^2$ for the mixed pair. Its marginals are uniform on $Y$ and the spectral marginal on $S$. The following exact identity and estimate hold,
$$
 H(p)-\mathbb E_y H(v(\cdot,y))
  = H(A)+\mathsf I(S;Y)-\mathsf I(S;A)
  \le H(A)+2\mathbb E_p |A|.                                      \tag{4}
$$
The left side uses the full Walsh entropy of each unit section. The identity follows by subtracting $H(S\mid Y)$ from $H(S,A)$. Mutual informations here use the indicated pair laws and require no simultaneous coupling of $Y$ and $A$.

To bound $\mathsf I(S;Y)$, expose sites of $Y$ one at a time. For each already fixed prefix, the information with the next bit can only increase when the label $S$ is enlarged to include the Walsh labels of all other remaining sites by partial Parseval. The information for this larger label is exactly the second term $\sum_s w_s(\ln2-h(1/2+z_s))$ of (1), bounded by $2q$ there. Averaging over prior assignments and summing gives $2\mathbb E |A|$. This extends the scalar restriction calculation of [PARTITIONS](../activation/PARTITIONS.md). The same computation works for a field with one or no remaining data sites.

Now suppose the weights on a node's $Y$-edges depend only on the edge in the $j$-cube $Y$, with no dependence on $x$. Let $w_y$ be the concatenation of $v(x,y)/\sqrt{2^{|X|}}$ over $x$. This is a unit field on the $j$-cube with spectrum the marginal on $A$. It has exactly the original node's energy on $Y$ in the reduced weights by summing squared norms. The reciprocal sum on that block also agrees. Thus (4) is at most $(A_j+2)V(w)$. If the node energy and reciprocal sum on $Y$ within its subcube are $E_u,R_u$, respectively, its contribution to entropy minus energy is at most
$$
       (A_j+2)\sqrt{E_u R_u}-E_u\le (A_j+2)^2 R_u/4.
$$
The child weights in the other directions may have arbitrary dependence on $y$. Sum with node probabilities as in (2), each edge occurring once. For such a tree using blocks of size at most $b$,
$$
                D(c)\le (A_b+2)^2 R(c)/4.                         \tag{5}
$$
For a fully numerical bound one can replace $A_b$ by [PRICES (4)](PRICES.md) in dimension $b$, since entropy never exceeds the sum of marginal entropies. Use (3) for single-bit nodes if sharper. One can also replace $A_j$ in the node estimate by any bound valid for its particular field $w$, or use $D$ for the $Y$-weights reduced by one if all exceed one, since subtracting one from the conductances saves exactly $2\mathbb E |A|$ in energy. The dependence on $b$ in (5) is essential to the scope of this argument. Allowing an arbitrary single block and assuming $A_b$ bounded is the original gap.
