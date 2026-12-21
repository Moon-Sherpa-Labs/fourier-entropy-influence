# A separate bound at each time loses a logarithm

Use [the heat prices](HEAT.md) on the regular test graphs. Here we use the larger test class **without** the optional lower bound on $I_A/d$. The example has $I_A/d\to1/2$, $I_B=0$, and a bounded Boolean ratio. It concerns a limitation of bounding the integrand separately for all graphs and signs. It does not rule out a bound specific to the almost saturated class.

For every sufficiently large $d$ and every real time $0\le t\le(\ln d)/4$ there is a balanced sign on $n=d^2$ and a $d$-regular choice of $A$ such that
$$
             \frac1d\sum_s p_s b_s'(t)\ge\frac{c}{1+t}             \tag{1}
$$
for an absolute $c>0$. Thus the integral of the pointwise supremum through $\ln d$ is at least of order $\ln\ln d$.

## 1. One addressed bit

Use $r\ge1$ control bits $y$ indexing $M=2^r$ data bits $x_j$. Output $(-1)^{x_y}$. Put in $A$ every control edge and only the data edges in direction $y$ at control word $y$. This is well-defined and regular of degree $r+1$. Its complement $B$ leaves the address and the selected bit fixed and is the full cube on the remaining bits within each slice. The Walsh sample comprises one uniform data site and an independent uniform control label, by expanding each control-word indicator. Its entropy is $2r\ln2$, the influence is $1+r/2$ and $I_B=0$.

For every supported label $s$, the Walsh character on the free data bits is either constant with probability $1/M$ over the slices or has degree one. Thus the unnormalized heat diagonal and its logarithmic derivative are
$$
    q_s(t)=\frac{1+(M-1)e^{-2t}}M,\qquad
    b_s'(t)=\frac{2(M-1)}{M-1+e^{2t}} .                            \tag{2}
$$
The derivative is positive even though the sign is fixed by the walk. For instance $r=1$ gives an explicit failure of the attempted matrix comparison $\sum b_s(t) w_sw_s^{\mathsf T}\preceq t L_B$ at any positive time, by testing the sign. Adding any centered input diagonal on the right does not change this test.

## 2. Choosing the dimension and time

Given $d,t$, take $r=\lceil 2t/\ln2\rceil+1$. Then $M-1\ge e^{2t}$ and $M\le4\sqrt d$. Use $k=\lfloor d/(r+1)\rfloor$ disjoint copies with the product of their signs. Add parity on $l=d-k(r+1)$ new bits, placing all those edges in $A$, and pad by unused sites to dimension $d^2$, placing those edges in $B$. There is room since $kM+kr+l\le d(4\sqrt d+1)$ eventually. This is exactly $d$-regular. The heat kernel factors across blocks, since the corresponding Laplacians act on separate coordinates. Hence the left side of (1) is $k/d$ times (2), at least $1/(2(r+1))$ for large $d$ uniformly over the time interval. This gives (1), for example with $c=1/6$ because $r+1\le3(1+t)$.

For each **fixed** graph and sign constructed this way the full integral even to infinite time is $kr\ln2\le d\ln2$. Its actual entropy is $2kr\ln2$, and its ratio is at most $4\ln2$. The displayed limit $I_A/d\to1/2$ is along choices $t\to\infty$ with $d\to\infty$ in the stated interval, since $I_A=k(1+r/2)+l$. The example depends on the tested time. It is consistent with a uniformly bounded area for each individual test.
