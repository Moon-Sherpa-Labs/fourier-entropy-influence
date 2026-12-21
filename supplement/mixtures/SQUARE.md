# A second way to certify the binomial ratio and its slack

This supplements the [symmetric sign proof](../radial/SYMMETRIC.md) and [earlier corrections](../capped/RADIAL.md). Use $n\ge1$, $0\le r<n/2$, $c_j=\binom nj$, $B=\max c_j$, $N=2^n$, $u=\sum_{j\le r}c_j$, $v=N-u$, $W=(n-r)c_r$, $k=n-2r-1$. Let $V=4uv/N^2$ and $I=2W/N$. We get the stronger sufficient inequality
$$
                  \frac{V}{I}\le\frac{2}{u/c_r+v/B}
                                 \le\frac{2B}N .                   \tag{1}
$$
This does not require the separate [monotonicity proof](../sampling/RADIAL.md) or any assumption about where a ratio is maximized.

## Direct proof

For a finite list $0\le a_i\le C$, $0\le i\le m$, put
$$
 L_C(a)=\sum_{i=0}^m a_i\left[(C-a_i)+2\sum_{j<i}(C-a_j)\right]\ge0.
$$
Grouping the square by the **larger index** gives
$$
    \Big(\sum_i a_i\Big)^2+L_C(a)=C\sum_i (2i+1)a_i .
$$
Apply this to the lists $a_i=c_{r-i}$ for $0\le i\le r$ and $b_i=c_{r+1+i}$ for $0\le i<n-r$. Their upper bounds are respectively $c_r$ by the successive binomial ratios, and $B$. The two weighted sums on the right before multiplication by their bounds are
$$
    A=\sum_{j\le r}(2r+1-2j)c_j=W-ku,\qquad
    D=\sum_{j>r}(2j-2r-1)c_j=W+kv.
$$
Indeed $(n-2j)c_j=(n-j)c_j-(n-j+1)c_{j-1}$ with $c_{-1}=0$ telescopes on the left, and its full sum is zero. Multiply the square identities divided by $c_r$ and $B$ by $v$ and $u$, respectively, and add. The resulting exact slack is
$$
 NW-uv(u/c_r+v/B)=v L_{c_r}(a)/c_r+u L_B(b)/B .                 \tag{2}
$$
This proves (1) using $V/I=2uv/(NW)$. Since all entries are positive, the first inequality is strict unless both lists are constant at their stated bounds. For $n>1$, if $r\ge1$ the left list contains $1$ and $n$. If $r=0$ the right list contains $1$ and $n$. Thus only $n=1$ has equality there. The second inequality in (1) is an equality exactly when $c_r=B$.

For even $n$ including zero, $(B/N)^2\le2/(3n+2)$ follows from the central probability multiplier $(n+1)/(n+2)$ when increasing $n$ by two, since
$$
        (n+2)^2(3n+2)-(n+1)^2(3n+8)=n.
$$
Odd $n$ has the same central probability as $n+1$. Finally $W\ge(n-2r)u$ by the same telescoping sum. This proves the two bounds
$V/I\le\min(2/(n-2r),1.64/\sqrt n)$ since $8/3<1.64^2$. At $n=3,r=1$ the lists are both $(3,1)$, $A=D=6$, $W=6$, $B=3$, $u=v=4$ and $V/I=2/3$. The slack in (2) is $16/3$. At $n=1,r=0$ both lists are $(1)$ and $V=I=1$.
