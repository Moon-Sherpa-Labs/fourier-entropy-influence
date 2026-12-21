# A concentration estimate for random signs in a linear map

This finite-dimensional lemma is used in [the adaptive example](POLICIES.md). It handles dependence across input points when estimating the effect of the **same** random signs on many partial coefficients.

Let $\Omega$ have a finite probability law and let $V$ be a real linear map from Euclidean space to $L^2(\Omega;\mathbb R^2)$. Write $v_i$ for its columns, $\|V\|_{\rm op}^2\le\lambda$ and $\sum_i\|v_i\|_2^2\le4$. For independent fair signs $\epsilon_i$ and any fixed offset $w$, put
$$
 \phi(t)=t^2/(1+t^2),\qquad
 G(\epsilon)=\mathbb E_{\Omega}
          [\phi((V\epsilon+w)_1)\phi((V\epsilon+w)_2)] .
$$
Then for $\lambda>0$,
$$
       \Pr(G\le\mathbb E G-s)\le
                         \exp[-s^2/(4\cdot10^5\lambda)]\qquad(s>0).  \tag{1}
$$
At zero operator norm it is deterministic.

In fact extend $G$ to real arguments. Both first partials of $\phi(u)\phi(v)$ have magnitude at most two, and the Hessian has operator norm at most 16, by $\phi'(t)=2t/(1+t^2)^2$ and $\phi''(t)=(2-6t^2)/(1+t^2)^3$. Thus $\|\nabla G\|^2\le8\lambda$ and $|\partial_{ii}G|\le16\|v_i\|_2^2$ everywhere. Flipping sign $i$ to get $\epsilon^{(i)}$, Taylor's theorem at $\epsilon$ gives
$$
 \sum_i [G(\epsilon)-G(\epsilon^{(i)})]^2
 \le 8\|\nabla G\|^2+2048\sum_i\|v_i\|_2^4
 \le 10^5\lambda .
$$
Here $\|v_i\|_2^2\le\lambda$ for each column. The sum of squares is controlled at each point, without taking a separate supremum for each coordinate.

For completeness put $\operatorname{Ent}(F)=\mathbb E F\ln F-\mathbb E F\ln\mathbb E F$ for positive $F$. On a product probability space
$\operatorname{Ent}(F)\le\sum_i\mathbb E\operatorname{Ent}_i(F)$ with the other variables fixed in each term. Indeed splitting off one coordinate gives the exact decomposition into its mean conditional entropy and the entropy of its conditional mean. Bound the latter by the mean entropy on the other coordinates by convexity, then induct. Convexity follows from Cauchy–Schwarz applied to the second variation $\mathbb E d^2/F-(\mathbb E d)^2/\mathbb E F$.

On one coordinate $\operatorname{Ent}(e^u)\le\operatorname{Cov}(e^u,u)$ by Jensen. The covariance is half the expectation of $(e^u-e^{u'})(u-u')$ for an independent copy $u'$. Bound this product by $(e^u+e^{u'})(u-u')^2$ using the mean value theorem. On a binary coordinate the squared difference is at most the squared flip difference. With $u=-tG$ this proves
$$
        \operatorname{Ent}(e^{-tG})\le 10^5\lambda t^2\,\mathbb E e^{-tG}.
$$
Writing $L(t)=\ln\mathbb E e^{-tG}$ gives $(L(t)/t)'\le10^5\lambda$ for $t>0$ and $L(t)/t\to-\mathbb E G$ at zero. Integrate and use Markov's inequality at $t=s/(2\cdot10^5\lambda)$ to prove (1).
