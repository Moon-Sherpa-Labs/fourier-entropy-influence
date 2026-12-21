# Prices that see the actual restricted table

We now allow the prices in [PRICES](PRICES.md) to depend on all the revealed inputs as well as the order in which they were fixed. This requires specifying the correct distribution of the inputs **conditional on a label**. We also retain an entropy saving for dependence. All entropies below use nats.

## 1. Generating the joint law

Start with $S\sim p$ the squared Walsh law of the original sign, and independently choose a uniform permutation for deletion. After deleting down to a surviving set $R$, let $\xi$ contain the ordered deleted sites and their assigned input bits. Let $g$ be the current restricted sign with spectrum $p^\xi$ and $U=S\cap R$. For the next site $i$ put $T=U\setminus\{i\}$,
$$
       a=\widehat g(T),\quad b=\widehat g(T+i),\quad w=a^2+b^2.
$$
Assign the bit with character value $y\in\{+1,-1\}$ with probability
$$
                  K(y\mid \xi,T,i)=\frac{(a+y b)^2}{2w}.          \tag{1}
$$
Only $w>0$ is reached. This kernel ignores the deleted frequency bit. Pass $T$ to the child. These rules apply without any conditioning or selection in the initial law unless specified.

At every positive-probability history $U$ has law $p^\xi$. Indeed the two original labels give mass $w$ to $T$, so the joint mass of $T,y$ is $(a+yb)^2/2$. This is half the squared child coefficient. Summing over $T$ gives $1/2$ by Parseval for each child sign. This also proves the input bits are independent fair bits conditional on the permutation. Zero coefficients from cancellation are never sampled.

Write $z=p^\xi_U/w$ and $u=b^2/w$. In fact for every fixed sign and every original label of positive mass, for any fixed deletion order,
$$
 \ln(1/p_s)=\mathbb E\!\left[
     \sum_{\rm deletions}\{-\ln z+\psi(u)\}\ \middle|\ S=s\right]. \tag{2}
$$
At a deletion the log of the new mass at $T$ divided by the old mass at $U$ is $-\ln z+\ln(2K(y\mid\xi,T,i))$. Summing telescopes since the final mass is one. Averaging the last term conditional on the past and $S$ gives $\psi(u)=\ln2-h(1/2+\sqrt{u(1-u)})$ regardless of signs. This proves (2). With $X$ the assigned input, the mean sum of $\psi$ for a fixed order is $\mathsf I(S;X)$ by the likelihood chain rule. It is at most $2I$ since $\psi(u)\le2u$ and the mean sum of $u$ is $\mathbb E|S|=I$. The mean of the remaining sum in (2) is $H(S\mid X)$. Thus this coupling alone does not bound the latter quantity by $O(I)$.

## 2. A price theorem with a subtracted dependence term

Fix a family $B$ of original labels. At each history $\xi$ assign nonnegative prices $P_\xi$ to the currently possible projections of labels from $B$ with sizes at least two. It suffices to price those reached with positive probability from $S\in B$. Require
$$
        \sum_{U\in A}P_\xi(U)\ge 2|E(A)|                           \tag{3}
$$
for every subfamily of those labels at this history. Put zero on smaller sets. For each original $s\in B$ of positive mass let
$$
    G(s)=n\sum_{l=2}^n
        \frac{\mathbb E[P_{\xi_l}(S\cap R_l)\mid S=s]}{l(l-1)}
$$
where the subscript denotes the number of remaining sites. In these expectations use the random permutation and (1). Input bits are generally biased under this conditioning. The equivalent integral uses $dt/t^2$ and a remaining size sampled from $\operatorname{Binomial}(n,t)$ independently of the path. The beta integrals agree with [PRICES](PRICES.md).

For any event $E_0\subseteq B$ of original labels write $q=\Pr(S\in E_0)>0$, and denote expectation under conditioning on this event by $\mathbb E_*$. Let $\gamma_\xi$ be the conditional law of $U$ given $\xi$ under this selection, and put
$$
          D(\gamma)=H(\gamma)-\sum_i H_\gamma(U_i\mid U_{-i}) .
$$
Then
$$
 \boxed{\
 \sum_{s\in E_0}p_s[\ln(1/p_s)-G(s)]
   +q n\sum_{l=2}^n\frac{\mathbb E_* D(\gamma_{\xi_l})}{l(l-1)}
          \le21 I .\ }                                           \tag{4}
$$
Taking exactly the positive summands gives the positive-part result even if one omits the nonnegative second term. The zero-probability case gives zero with no conditional law needed.

To prove it set $r_U=\Pr(S\in E_0,U\mid\xi)$ at each history in the original experiment, $q_\xi=\sum_U r_U$. By (1) the child fraction $r'_T/p^{\xi'}_T$ at positive mass is $(r_T+r_{T+i})/w$, precisely the update in [RESTRICTIONS §2](RESTRICTIONS.md). At $q_\xi>0$, $r=q_\xi\gamma_\xi$. Keep the loss $q_\xi D(\gamma_\xi)$ from $\sum R h(\tau)\le\mathsf H(r)$ in that proof. Its (5) becomes
$$
  \mathcal L(\mathsf H(r)-4P)
     \le \sum_U r_U P_\xi(U)-q_\xi D(\gamma_\xi)
                                 +(12+2\sqrt5)P_2 .
$$
Here $P$ without a subscript is the nonpositive logarithmic selection potential there and $P_2$ is the actual unrestricted-by-selection spectral mass on sizes at least two. The weighted edge step applies by (3) to all positive superlevels. Zero $q_\xi$ contributes no dependence or selected price.

Subtract $(12+2\sqrt5)\sum p^\xi_U(|U|-1)_++(4/e)I(g)$ from the potential on the left as in that proof, obtaining $V_\xi$ with $V_\xi\le0$ when $|R|\le1$. At $l=|R|\ge2$, divide by $l(l-1)$ and average under the original history distribution. The left side is now
$\mathbb E V_{\xi_l}/l-\mathbb E V_{\xi_{l-1}}/(l-1)$, by the uniform next site and the uniform **marginal** assigned bit. Telescope, multiply by $n$ and convert the selected terms using $\mathbb E q_\xi Z_\xi=q\mathbb E_* Z_\xi$. Initially $P=0$ and the difference between selected surprise and $\mathsf H(r)$ is $\eta(q)$, at most $3(\ln2)I$ as before. This proves (4), including the same rounding of the constant. At $n=0,1$ all surprises vanish.

## 3. Exact budget for a selection to change the next bit probabilities

Let $u_i=\Pr_{p^\xi}(i\in U\mid U_{-i})$ and $\tau_i=\Pr_{\gamma_\xi}(i\in U\mid U_{-i})$, using the same other bits in both. Define
$$
       A_l=\mathbb E_*\sum_{i\in R_l}
          {\rm KL}(\operatorname{Bern}(\tau_i)\Vert
                    \operatorname{Bern}(u_i)).
$$
The expectation includes the conditioning bits. Then
$$
 \sum_{l=1}^n A_l/l
      +{\rm KL}(\mathcal L_*(\xi_0)\Vert\mathcal L_{\rm orig}(\xi_0))
       =\ln(1/q).                                                 \tag{5}
$$
Here $\mathcal L_*$ and $\mathcal L_{\rm orig}$ denote probability laws. To see this, start with the divergence of the joint laws of $(\xi_l,U)$ under selection and originally. Append the next site and $y$ from (1). Their conditional laws agree because the next site is uniform given the entire past and current label, and selection leaves (1) unchanged. Erasing $U_i$ leaves the next joint state. The chain rule subtracts exactly the mean conditional divergence of $U_i$ given the rest, $\xi_l$, $i$ and $y$. The value $y$ can be dropped in both bit probabilities since (1) does not use $U_i$. Thus the decrease is $A_l/l$. The initial divergence is $\ln(1/q)$ and the last label is empty. In integral form
$$
      \int_0^1 \mathbb E_{l\sim{\rm Bin}(n,t)} A_l\,dt/t
               \le\ln(1/q),\qquad A_0=0
$$
where the zero-site cost is set to zero. This follows by integrating each binomial mass over $dt/t$. The result enables a [quantitative obstruction for (3)](CANCELLATION.md).
