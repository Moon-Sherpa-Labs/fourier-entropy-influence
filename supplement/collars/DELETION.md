# Two one-site tests and the limits of the induction

Use [LOCAL](LOCAL.md) and [MATRIX](MATRIX.md) and put $Q=H_Z-L$. The strengthened question is $Q\le k I$ on all real fields. We derive the exact effect on $Q$ of measuring one coordinate. The resulting tests compare different children. They are not asserted to close the induction.

## 1. Exact losses

On the remaining sites project site $i$ onto either the input basis $X$ or the Walsh basis $Z$, with probabilities given by squared norms and normalized children. Omit zero-probability children. In either case the expected energy lost is $I_i$, since the other spectral marginals are unchanged on average.

For $j\ne i$ and $U\in\{X,Z\}$ use the mixed law of $(Z_j,U_i,X_R)$ with $R=[n]\setminus\{i,j\}$. Put
$$
 \ell_{j|U_i}=\sum_{b,x}\Pr(Z_j=1,U_i=b,X_R=x)
              \ln\frac{\Pr(U_i=b,X_R=x)}
                      {\Pr(Z_j=1,U_i=b,X_R=x)} .
$$
Zero terms contribute zero. This is the expected $L_j$ on the children, and $\ell_{j|X_i}=L_j$. Consequently, writing $\Delta_i^U$ for $Q$ minus the mean child $Q$, we have
$$
 \begin{split}
 \Delta_i^X
   &=H(Z_i\mid Z_{-i})+\mathsf I(X_i; Z_{-i})-L_i,\\
 \Delta_i^Z
   &=h(I_i)-L_i+\sum_{j\ne i}(\ell_{j|Z_i}-L_j).
 \end{split}                                                       \tag{1}
$$
These follow by using $H(Z_{-i}\mid U_i)$ for the mean child entropy and the entropy chain rule. In particular the sum in the second line cannot just be omitted. If each nonconstant input had some positive-energy coordinate and choice of basis satisfying $\Delta_i^U\le k I_i$, induction from constants would prove the strengthened bound. For an actual maximizer at a fixed dimension with $Q=k I$, the reverse weak inequalities hold on every coordinate, by padding the children with a dummy bit. The implication also holds with a strict reverse inequality on every positive-energy site if the value is first attained in this dimension and exceeds all previous suprema.

For full conditional cost $A$ in place of $L$ the counterpart of $\ell_{j|Z_i}-L_j$ is
$$
        \mathsf I(Z_j;X_i\mid X_R)-\mathsf I(Z_j;Z_i\mid X_R)
$$
by subtracting the two conditional entropies. These mutual informations use separate compatible laws.

For a sign, $L_i=0$ and the correction in (1) for each $j$ is precisely
$$
             \ell_{j|Z_i}=\tfrac12(\ln2)\,
        \Pr[\text{the four signs on the }i,j\text{ face multiply to }-1].  \tag{2}
$$
On a face of product $+1$ the sign is a character up to a sign and $Z_j$ is deterministic. With product $-1$ the four Walsh probabilities are equal and $Z_j$ is uniform even given $Z_i$. The input marginal on $R$ is uniform. Thus e.g. for the two-bit one-point sign $\Delta_i^Z=\tfrac32\ln2$ even though $h(I_i)=\ln2$. Its $X$ loss is $2\ln2$. For general real tables the correction may even reverse sign. Apply a Walsh change at $i$ of that same sign. The two possible measurements then interchange roles in the calculation for site $j$ and the correction is $-\tfrac12\ln2$. On a single changing one-bit sign the cost (1) of LOCAL at that bit is zero. Assigning it $\ln2$ from counting the two input values would conflate the uniform input bit and the deterministic Walsh bit.

## 2. The worst real ratio is strictly larger in each fixed dimension

For every $n\ge2$ write $C_n$ for the largest sign ratio on $n$ bits. Then
$$
                    C_n<K^{\rm sc}_n\le K^{\rm vec}_n .            \tag{3}
$$
This concerns these particular ratios, with no assertion about a strict gap of their dimension suprema.

Indeed $C_n\ge2\ln2$ by padding the two-bit one-point sign. Take any maximizing sign $f$ with real coefficients $a_s$, $p_s=a_s^2$, $c=C_n$. On its support put $z_s=-\ln p_s-c|s|$. We have $\sum p_s z_s=0$ and $V=\sum p_s z_s^2>0$. To see strictness, let $r\ge1$ be the true degree of $f$. A top coefficient has magnitude at least $2^{1-r}$. This follows by expanding $(1-f)/2$ in the input bits, whose multilinear coefficients are integer alternating sums of its values, and substituting $(1-\chi_i)/2$ for each bit. Thus $z_s\le 2(r-1)\ln2-cr\le-2\ln2$ at that label.

Vary the real table by taking coefficients
$$
           a_s(t)=a_s(1+t z_s)/\sqrt{1+t^2 V}
$$
on the original support, zero elsewhere. Its norm is one. At zero the derivative of $H_Z-cI$ is $2\sum p_s z_s(z_s-1)=2V>0$. Meanwhile $L=O_f(t^2\ln(1/|t|))$. Indeed on an unchanged edge $q_i=O_f(t^2)$ and $w_i$ stays close to one, while on a changing edge $w_i-q_i=O_f(t^2)$ and $q_i\ln(w_i/q_i)\le w_i-q_i$. There are finitely many edges. Hence for small positive $t$ the ratio strictly increases. The same perturbation works with $A$ in place of $L$, by symmetry of the binary entropy. It changes amplitudes and need not remain Boolean.

## 3. What happens at vanishing energy

For a **fixed** $n$,
$$
            \limsup_{I\downarrow0} Q/I\le 1                      \tag{4}
$$
over arbitrary unit fields, with equality approached by one-bit fields. Here is a uniform argument in the target vector dimension. Write $\lambda=I$ and $r_s=p_s/\lambda$ for $s\ne\varnothing$. Then $\sum |s|r_s=1$, $a=\sum r_s\le1$. Set $b_i'=b_i/\sqrt\lambda$ and $v_i=\|b_i'\|^2$. Each $v_i$ is bounded by a fixed constant depending on $n$ by Cauchy–Schwarz on the finitely many Walsh labels. Also $w_i=1+O_n(\sqrt\lambda)$ uniformly by the same inequality and $\|\widehat u(0)\|^2=1-\lambda a$. Direct expansion gives
$$
 \frac{Q}{\lambda}
   =-(1-a)\ln(1/\lambda)+a+\sum_{s\ne\varnothing}\eta(r_s)
                      +\sum_i\mathbb E v_i\ln v_i+O_n(\sqrt\lambda),
 \quad \eta(z)=-z\ln z .
$$
The $O_n$ term uses $\sum_i\mathbb E v_i=1$. The other terms apart from the leading logarithm are bounded. Along any sequence with ratio bounded below the total $r_s$ on sets of size at least two must therefore tend to zero. Hence uniformly on the sites and inputs $v_i=r_{\{i\}}+o(1)$ since only the singleton term in $b_i'$ remains up to a vanishing norm. The two sums then cancel up to $o(1)$ by continuity at zero. This proves (4). Compactness of the scalar sphere and of the trace-one Gram matrices now implies that both suprema in (3) are attained away from zero energy. No uniformity in $n$ is used here.

## 4. A necessary condition on spectral zeros

For a maximizing vector field with $n\ge2$ let $W$ be the set of sites $x$ of positive input mass, and connect two such neighbors when their vectors are equal. For any real scalar table $v$ supported on $W$ and constant along these connections, **every zero Walsh coefficient of the field must also be zero for $v$**.

Indeed normalize a nonzero $v$ and form the direct sum field $\sqrt{1-t}\,u\oplus\sqrt t\,v$. Spectral masses and edge masses mix linearly. At edges with $q_e=0<m_e$ the new antisymmetric mass stays zero. At edges with $m_e=0$ both tables vanish. The local cost is differentiable along this segment at all remaining edges, including $q_e=m_e>0$. So $L$ changes by $O(t)$ as does $I$. Newly occupied Walsh labels would increase $H_Z$ by a positive multiple of $t\ln(1/t)$ plus $O(t)$, impossible at a maximum. In particular a single isolated vertex of this graph forces full Walsh support, by taking a point indicator there. This last argument uses the vector class. It does not assert an allowable scalar perturbation with the same masses.
