# A nonconstant two-bit optimum with a nonzero diagonal

Here is a direct example of both directions of [DUAL (2)](DUAL.md), in nats. Use vertex and label order $00,01,10,11$. Take unit vectors $v_0,v_3$ with inner product $-1/4$, and a perpendicular unit vector $e$. Set
$$
 v_1=v_0+v_3/4+e/4,\qquad v_2=v_0+v_3/4-e/4,\qquad
 u=(-2,1,1,-1/2)^{\mathsf T}.
$$
These too have norm one. Thus $K_{ij}=\langle v_i,v_j\rangle/4$ is feasible, of rank three, with $Ku=0$. The four Walsh vector sums before dividing by four are $3v_0+3v_3/2$, $v_0-v_3-e/2$, $v_0-v_3+e/2$, $-v_0+v_3/2$. Their squared norms give
$$
    p=(36,11,11,6)/64,\qquad
    \lambda=\tfrac14\ln(216/121)>0,\qquad t=\tfrac14\ln6 .
$$
Give both edges at $00$ weight $a=t+2\lambda$ and both at $11$ weight $b=t+\lambda/2$. Write $g=(1/4)\sum_s\ln(1/p_s)$. The exact value and attaining pair are
$$
 D=g+\tfrac{25}{16}\lambda-a-b,\qquad
 b_s=\ln(1/p_s)-D,\qquad
 m=(15,-9,-9,3)\lambda/16 .
$$
In fact the matrix $B=\sum b_sP_s$ has diagonal $g-D$, entries $-t$ at distance one, and $-\lambda$ at distance two by direct Walsh inversion. Hence
$$
                        L_c+\operatorname{diag}m-B=\lambda uu^{\mathsf T}.
$$
This checks both positivity and annihilation of $K$. The diagonal sum is zero and the Gibbs law is $p$, so the certificate is exact. In particular $D\simeq0.58441864$, with reciprocal cost $(1/a+1/b)/2$.

Moreover every optimal certificate has that diagonal. The prices are forced by DUAL. The difference matrix must be positive and annihilate $K$, so its range is contained in the one-dimensional kernel of $K$. The distance-two entries force the multiple $\lambda$ of $uu^{\mathsf T}$. This example requires a nonzero diagonal for **exact** attainment. [EXCEPTIONS §3](EXCEPTIONS.md) gives the stronger obstruction to any dimension-independent factor without the diagonal. This is a fixed-conductance optimum in the unit field problem. It does not assert a two-bit Boolean entropy ratio.
