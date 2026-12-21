#set document(title:"Fourier entropy and influence on the Boolean cube",author:"Austin Archuleta", date:none,
  description:"A reduction to uniform biases, an exact cutoff identity and counterexamples to stronger comparisons.")
#let ink = rgb("#112f40")
#let teal = rgb("#006f69")
#let rust = rgb("#ab4022")
#let gray = rgb("#486473")
#let linecolor = rgb("#c1d4d5")
#let tint = rgb("#edf6f4")
#let sans = "Bitstream Vera Sans"
#let url = "https://github.com/Moon-Sherpa-Labs/fourier-entropy-influence"
#let doi = "10.5281/zenodo.25505739"
#let small(body, color:gray, size:8.6pt) = text(font:sans,size:size,fill:color,body)
#let caps(body,color:teal) = text(font:sans,weight:"bold",size:8pt,tracking:0.72pt,fill:color,body)
#let rule = line(length:100%,stroke:0.65pt+linecolor)
#let avg = $bb(E)$
#let prb = $bb(P)$
#let Gm = $overline(G)$
#let Dm = $overline(D)$
#let path(dest,body) = link(url + "/blob/v1.0/supplement/" + dest,body)
#set page(width:612pt,height:792pt,margin:(x:58pt,top:65pt,bottom:64pt),
  header:[#caps[MOON SHERPA LABS] #h(1fr) #small[Boolean analysis  #h(5pt) / #h(5pt) Research preprint   #h(5pt) 1.0] #v(4pt) #rule],
  footer:[#rule #v(4pt) #small[Archuleta #h(10pt) / #h(10pt) #link("https://doi.org/"+doi)[doi.org/#doi]] #h(1fr) #context caps[#counter(page).display("1 / 1",both:true)]])
#set text(font:"Libertinus Serif",size:11.85pt,lang:"en",fill:ink)
#set par(leading:0.64em,spacing:0.85em,justify:true)
#show math.equation.where(block:true): set block(above:0.73em,below:0.73em)
#show link: set text(fill:teal)
#let chapter(k,section,title) = {
  pagebreak()
  block(above:0pt,below:8pt)[#caps[#k #h(4pt) / #h(4pt) #section]]
  block(above:0pt,below:14pt)[#text(size:24pt,weight:"bold",title)]
}
#let sub(body) = block(above:14pt,below:7pt)[#text(font:sans,weight:"bold",size:10.4pt,fill:teal,body)]
#let boxnote(body) = block(width:100%,stroke:(left:2pt+teal),fill:tint,inset:(x:13pt,y:10pt),above:10pt,below:10pt,body)
#let note(body) = block(above:8pt,below:1pt)[#set par(leading:0.42em,justify:false)
#small(body,size:9pt)]
#let tail(body) = [#v(1fr)#rule #v(1pt) #note(body)]
#let mark(body) = text(fill:rust,weight:"bold",body)
#let tabrow(..a) = table(columns:(1.45fr,0.6fr,0.65fr,0.66fr,1.6fr),inset:(x:6pt,y:6pt),stroke:none,
  fill:(x,y)=>if y==0 {tint} else if calc.even(y) {rgb("#f5f8f9")},..a)
#v(4pt)
#caps[FOURIER ANALYSIS #h(5pt) / #h(5pt) 21 DECEMBER 2026]
#v(9pt)
#block[#set par(leading:11pt)
#text(weight:"bold",size:36pt)[Fourier entropy and influence \ on the Boolean cube]]
#v(2pt)
#text(fill:teal,size:17pt)[Uniform biases, cutoff limits, and counterexamples]
#v(14pt)
#text(size:14pt,weight:"bold")[Austin Archuleta] #h(7pt) #small[Moon Sherpa Labs]
#v(2pt)
#small[B.S. in Civil Engineering, The University of Texas at Austin]
#v(18pt)
#image("cube.pdf",width:100%,alt:"Two negative vertices form one internal edge. Four crossing edges correspond to influence one. The squared Fourier coefficients occupy four masks equally.")
#note[#mark[Figure 1] #h(3pt) The sign is negative only at 000 and 001. Four of the twelve edges change sign. The four occupied frequencies have the same mass. This gives influence one and entropy two bits.]
#v(23pt)
#caps[ABSTRACT]
#v(8pt)
#set text(size:12.5pt)
How much spectral entropy can a Boolean function carry per unit of influence? We reduce the optimal ratio to a single experiment with independent uniform biases. In each dimension the two optima differ by less than $3.345$ nats per unit of influence. An exact cutoff identity recovers the same supremum in either order of limits, even though a family with vanishing influence rules out uniform convergence. For symmetric signs, a fourteen-bit example shows why adding the entropies of individual thresholds fails.
#set text(size:11.85pt)
#v(1fr)
#rule
#note[Published by Austin Archuleta #h(1fr) #link("https://orcid.org/0009-0000-5698-7113")[ORCID 0009-0000-5698-7113]]
#note[*Scope* #h(4pt) The reduction leaves the existence of a universal upper bound unresolved.]

#chapter("01","CONVENTIONS","What a changing edge contributes")
The vertices of $Q_n$ are the binary strings $x in {0,1}^n$. Each unordered pair differing in one position forms an edge. Give the vertices equal weight and let $f$ take values $plus.minus 1$. For a set $S$ of coordinates write
$ chi_(S)(x)=(-1)^(sum_(i in S)x_i), quad hat(f)(S)=avg_x f(x) chi_(S)(x), quad p_S=hat(f)(S)^2. $
Parseval gives $sum_S p_S=1$. We use natural logarithms, with $0 ln 0=0$. Divide by $ln 2$ to obtain bits. Write $x^((i))$ for a flip in coordinate $i$. Then
$ H(f)=-sum_S p_S ln p_S, quad I(f)=sum_i prb[f(x)!=f(x^((i)))] = sum_S |S| p_S. $
Indeed the signed half-difference $(f(x)-f(x^((i))))/2$ has squared norm equal to the flip probability. It keeps just the frequencies containing $i$.

#sub[The minority set]
Reverse the sign if needed so that $A={x:f(x)=-1}$ has size $k<=2^(n-1)$. Let $e$ count undirected edges inside $A$, and $b$ those crossing from $A$ to its complement. Summing degrees on $A$ gives $n k=2e+b$. Both endpoints of a crossing edge count in the flip sum. An internal edge contributes zero.
#boxnote[$ I(f)=(2 b)/(2^n)=(n k-2e)/2^(n-1). $]
#tabrow([*Three-bit sign*],[$k$],[$e$],[$b$],[$I$ *from the spectrum*],
  [Constant], [0],[0],[0],[$0$],
  [One negative point],[1],[0],[3],[$12/16=3/4$],
  [Adjacent negatives],[2],[1],[4],[$(0+1+1+2)/4=1$],
  [Parity],[4],[0],[12],[$3$])
#note[For one point the seven nonempty masses are $1/16$ each, with total degree 12. A character puts all its mass at its own frequency. Figure 1 shows the adjacent pair.]
#sub[Two appearances of 9/8]
The incorrect formula $(e+2b)/2^n$ gives $9/8$ for the adjacent pair. A separate comparison embeds the output as the unit vector $(1/2,(sqrt(3)f)/2)$. Its squared spectral law is $delta_emptyset/4+(3p)/4$, with entropy at least $(3H(f))/4$ by concavity. Its angular cost, the sum of mean angles divided by $pi$, is $(2I(f))/3$. Thus the *angular ratio* is at least $(9/8) (H(f))/(I(f))$ for every nonconstant sign.
#tail[See #path("reconciliation/TRACE.md")[Two calculations that produce 9/8] for the integer Walsh transform and the finite regression checks.]

#chapter("02","MAIN RESULT","One experiment with uniform biases")
Represent the inputs by signs $sigma_i=(-1)^(x_i)$. Let $F$ be the multilinear extension of $f$, so $F(x)=sum_S hat(f)(S) product_(i in S) x_i$ for $x in [-1,1]^n$. From here onward $x$ denotes the vector of input means. Write
$ u_i=1-x_i^2, quad u_T=product_(j in T)u_j, quad b_T=partial_T F(x). $
For a marked site $i$ and $T subset.eq [n] without {i}$ set $a=b_T|_(x_i=0)$ and $b=b_(T union {i})$. Neither depends on $x_i$. The neighboring derivatives are $a+x_i b$ and $b$.

#sub[The logarithmic weight]
Let $V$ be uniform in the solid unit ball in three dimensions and $e_1$ a unit vector. Define the even function
$ Omega(r)=avg_V ln (norm(V+r e_1)^2 / norm(V)^2). $
Take $Q=2/3$. At each exterior site independently draw a uniform mean in $[-1,1]$ with probability $q/Q$, and otherwise a fair endpoint in ${-1,1}$. For $0<=q<=Q$, put
$ Y_(f)(q)=sum_i avg_(-i) sum_(T subset.eq [n] without {i}) u_T b^2 Omega(a/b). $
Set the summand to zero at $b=0$. At $q=Q$ all exterior means are uniform. The weights $u_T b^2$ have expected total $I(f)$, as shown on the next page.
#boxnote[
#caps[THEOREM 1 #h(4pt) / #h(4pt) FINITE DIMENSION]
#v(3pt)
Fix $n>=1$. Over nonconstant Boolean signs on at most $n$ coordinates let $C_n$ be the maximum of $(H(f))/(I(f))$ and $M_n$ the maximum of $(Y_(f)(Q))/(I(f))$. Then
$ M_n <= C_n <= M_n + 2+1/3+1/5+2 ln(3/2) < M_n+3.345. $
]
#sub[What remains to prove]
A bound on the weighted average of $Omega$ independent of $n$ would give the desired universal inequality. The converse holds as well. The theorem isolates one law on biases and one nonnegative weight. It does not bound that average across dimensions.
#tail[Proof on pages 4–8. The #path("interior/RATE.md")[supplementary derivation] also treats every fixed terminal retention $0<q<=Q$.]
#chapter("03","PROOF OF THEOREM 1","Where the ball enters the calculation")
At fixed means $x$, let the sign inputs be independent with these means. Delete coordinates fixed at endpoints. Expanding $F$ about $x$ in the orthonormal products of $(sigma_i-x_i)/sqrt(u_i)$ gives spectral probabilities $p_(S)(x)=u_S b_S^2$. For exterior inputs let $pi_i$ be the probability that flipping $i$ changes $f$. Parseval for $partial_i F$, which takes values $0,plus.minus 1$ on these inputs, gives
$ sum_T u_T b^2=pi_i, quad v_i:=sum_(i in S)p_(S)(x)=u_i pi_i, quad avg_(-i) pi_i=I_(i)(f). $
Here $I_(i)(f)$ is the fair flip probability. The last equality follows by averaging the independent symmetric means. Define $eta(z)=-z ln z$ and $phi(t)=eta(t^2)$ continuously at zero. For a random spectral label $S$ write $S_i$ for its membership bit. Put
$ G=sum_S u_S phi(b_S)=H(p(x))+sum_i v_i ln u_i, quad
D=H(p(x))-sum_i H(S_i | S_(-i)). $
Use zero for $v_i ln u_i$ at a fixed site. The entropy chain rule and conditioning give $D>=0$. Denote averages over all random means by bars. With $I=I(f)$ we claim
#boxnote[$ Gm(q)-Dm(q)= q (Y_(f)(q)+I/3), quad
  Gm'(q)=Y_(f)(q)+I/3+J(q). $]
#sub[Condition on every membership bit except one]
For a pair indexed by $T$, write $t=x_i$, $m(t)=a^2+b^2+2a b t$. The pair contributes $u_T eta(m)$ after merging the two terms in the pair before applying $eta$. The excess over that sum is the conditional entropy contribution plus its correction $u_T (1-t^2)b^2 ln(1-t^2)$. For $b!=0$, division by $u_T b^2$ on positive weights gives, with $r=a/b$ and $m_r=1+r^2+2r t$,
$ L_(r)(t)=m_r ln m_r-(r+t)^2 ln (r+t)^2. $
The excess vanishes at the endpoints and when $b=0$. Its uniform mean divided by $Q$ equals $1/3+Omega(r)$. Indeed $(3/4) integral_(-1)^1 L_(0)(t) dif t=1/3$, and the remaining integral is
$ 3/4 integral_(-1)^1 integral_0^(1-t^2) ln ( ((t+r)^2+s)/(t^2+s) ) dif s dif t. $
Use the primitive of $1+ln s$ for this subtraction. At first coordinate $t$, the transverse area element of the ball is $pi dif s$ in squared radius $s$. This proves the first identity after summing and using the live probability $q/Q$.
#tail[The logarithmic singularities are integrable in polar coordinates. The second identity follows by changing one coordinate law at a time, as shown next.]

#chapter("04","PROOF OF THEOREM 1","The cost of varying a single mean")
All averages over the choices of live sites are polynomials in $q$. Differentiating the product law replaces one endpoint average by the uniform average and divides the difference by $Q$. For each pair, page 4 gives the excess term. The merged term gives
$ Gamma(a,b)=1/Q (1/2 integral_(-1)^1 eta(m(t)) dif t - (eta(m(1))+eta(m(-1)))/2), $
$ J(q)=sum_i avg_(-i) sum_T u_T Gamma(a,b). $
This proves the derivative identity. Concavity gives $Gamma>=0$. Since $Gamma$ is symmetric and homogeneous of degree two, take $(a,b)=(r,1)$ with $0<r<1$. Integrating $eta$ by the primitive $-z^2 ln(z)/2+z^2/4$ gives
$ Gamma(r,1) = 3/4 (1+r^2-(1-r^2)^2 ("arctanh" r)/r)
  = 2r^2-6 sum_(k>=2) r^(2k)/((2k+1)(2k-1)(2k-3)). $
The series follows by integrating the geometric series for $1/(1-r^2)$. Continuity covers $0$ and $1$. Thus $Gamma(a,b)<=2 min(a^2,b^2)$ and $0<=J(q)<=2I$.

#sub[Why the weight is nonnegative]
For $r>=0$, differentiating the translated ball integral by the divergence theorem and integrating by parts on the sphere gives
$ Omega'(r)=3/2 integral_(-1)^1 t ln(1+r^2+2r t) dif t
  =(3r)/2 integral_(-1)^1 (1-t^2)/(1+r^2+2r t) dif t. $
One may first add $epsilon>0$ inside both logarithms. Near $r=1$ the denominator dominates $2r(1+t)$, so the final integrand with its prefactor is bounded. Integrate in $r$ and pass to the limit by domination. Jensen's inequality for the reciprocal with density $(3(1-t^2))/4$ now gives $Omega'(r)>=(2r)/(1+r^2)$. Jensen on the ball gives the other side, since $avg norm(V)^2=3/5$ and $avg ln norm(V)^2=-2/3$.
$ ln(1+r^2)<=Omega(r)<=ln(3/5+r^2)+2/3. $
#image("price.pdf",width:100%,alt:"The three-dimensional ball weight and its logarithmic lower bound plotted for ratios from zero to three.")
#note[#mark[Figure 2] #h(3pt) The solid curve is $Omega(r)$. The dashed curve is $ln(1+r^2)$. The proof uses the integral inequalities above. The plot illustrates their size.]

#chapter("05","PROOF OF THEOREM 1","Hard restrictions and entropy loss")
Keep each coordinate free independently with probability $q$, fixing the rest to fair signs. For the resulting sign $g_q$, write $B(q)=(avg H(g_q))/q$ for $0<q<=1$. A direction survives with probability $q$. Conditional on survival, its mean flip probability is unchanged because the fixed bits are fair. Thus $avg I(g_q)=q I$. In particular $B(q)<=C_n I$. Constants have zero entropy and influence throughout.

#sub[Freeing a coordinate]
Use the fair spectrum of a fixed sign $g$ on the free sites. In direction $i$, pair coefficients $a=hat(g)(T)$ and $b=hat(g)(T union {i})$. Their total mass is $w=a^2+b^2$. The two signs of a restriction give masses $(a plus.minus b)^2$. Merging the pair loses its conditional entropy contribution. Fixing the input then loses an additional amount on average,
$ eta(w)-(eta((a+b)^2)+eta((a-b)^2))/2=w psi((2a b)/w), $
$ psi(z)= ((1+z)ln(1+z)+(1-z)ln(1-z))/2. $
Use zero at $w=0$. Let $U(g)$ sum the additional losses over all pairs and free sites. Writing $D(g)$ for the quantity on page 4 at fair means, we have
$ sum_i (H(g)-avg_(plus.minus) H(g|_(i=plus.minus 1)))=H(g)-D(g)+U(g). $
The free probability $q$ times the derivative of $avg H(g_q)$ equals the average of this sum. To see this, differentiate the product of the retention laws and then multiply by the probability that the marked site is free. Consequently
#boxnote[$ q^2 B'(q)=avg [U(g_q)-D(g_q)]. $]
#sub[Integrating from two thirds to one]
On $0<=z<1$, the derivative of $psi$ is $"arctanh" z <= z/sqrt(1-z^2)$, as follows by comparing derivatives starting at zero. Evenness and continuity give $psi(z)<=1-sqrt(1-z^2)$ on the full interval. Hence each loss satisfies
$ w psi((2a b)/w)<=w-|a^2-b^2|=2min(a^2,b^2)<=2b^2. $
Summing gives $U(g)<=2I(g)$. Drop $D(g)>=0$ to obtain $B'(q)<=(2I)/q$. Since $B(1)=H(f)$ we conclude
$ H(f)<=B(Q)+2 ln(3/2) I. $
#tail[The integral starts at a fixed positive retention. Integrating the bound $(2I)/q$ down to zero would diverge. The continuous experiment supplies a separate estimate near zero.]
#chapter("06","PROOF OF THEOREM 1","Matching the second moments")
The hard law takes $x_i=0$ with probability $q$ and otherwise a fair endpoint. Both laws have $avg x_i^2=1-q$. The hard-law mean of $G$ equals $q B(q)$. We compare the two laws by replacing one coordinate at a time. Put $X(q)=Gm(q)/q-I/3$.
#boxnote[$ X(q)<= B(q) <= X(q)+(1/3+1/5)I, quad 0<q<=Q. $]

#sub[One secant estimate]
At fixed exterior means let $z=|a/b|$ for $b!=0$ and $y=x_i^2$. Define
$ g_(z)(y)=(phi(z+sqrt(y))+phi(z-sqrt(y)))/2, quad d_(z)(y)=(g_(z)(y)-g_(z)(1))/(1-y). $
Use the left limit at $y=1$. Differentiating gives
$ -g_z'(u)=3+K_(z)(u), quad K_(z)(u)=integral_(-1)^1 ln|z+t sqrt(u)| dif t. $
The primitive $v ln|v|-v$ is continuous at zero, so crossings cause no extra term. The logarithm at $u=0$ when $z=0$ is integrable. For $0<u<=v<=1$ we have
$ -1<= K_(z)(v)-K_(z)(u) <= ln v-ln u. $
For the upper bound, $K_(z)(u)-ln u$ is the integral of $ln|z/sqrt(u)+t|$. As a function of $r=z/sqrt(u)>=0$ that integral increases, with derivative $ln|(r+1)/(r-1)|$ away from one. For the lower bound $z=0$ is immediate. Otherwise subtract $2ln z$ to obtain, at $w=sqrt(u)/z$,
$ L(w)=ln|1-w^2|+w^(-1) ln|(1+w)/(1-w)|-2, quad
 L'(w)=(2w-ln|(1+w)/(1-w)|)/w^2. $
By continuity $L(0)=0$. It decreases to a unique minimum at $w_*>1$, then increases, by the sign of the numerator. In fact $w_*>19/16$ since $e^(19/8)<(11/4)^(12/5)<35/3$ by fifth powers and $e<11/4$. Thus $L(w_*)=ln(w_*^2-1)>-1$ since $105/256>3/8>1/e$. The bounds $8/3<e<11/4$ follow from the factorial series.
#sub[Average the estimate]
The secant $d_(z)(y)$ averages $3+K_z$ over $[y,1]$. Subtract its average over $[0,1]$. This is $y$ times the difference of the means on $[y,1]$ and $[0,y]$. Applying the bounds above and integrating $ln u$ gives $-y<=d_(z)(y)-d_(z)(0)<=eta(y)/(1-y)$.
#tail[The logarithm at $w=1$ cancels in $L$ by its defining integral. The secant estimate is valid even when one derivative in the pair vanishes.]

#chapter("07","PROOF OF THEOREM 1","Putting the estimates together")
In a single replacement the change in expected $G$ from hard to continuous is the sum of the means of
$ u_T b^2 (1-y)[d_(z)(y)-d_(z)(0)]. $
Indeed the $b$ term of $G$ is affine in $y$, and the scale term involving $ln b^2$ is affine after averaging the two signs of $x_i$. Both cancel by matched moments. If $b=0$ the pair is unchanged. The secant bound traps the bracket times $1-y$ between $-y(1-y)$ and $eta(y)$. For the continuous mixture,
$ avg y(1-y)=q/5, quad avg eta(y)=q/3. $
Use $avg_(-i) sum_T u_T b^2=I_(i)(f)$ at each replacement. This proves the comparison on page 7 after summation and division by $q$.

#sub[Average over the retention interval]
Write $Y=Y_f$ and $Z_(f)(q)=q^(-1) integral_0^q Y(s) dif s$. Since $Gm(0)=0$, page 4 gives
$ 0<=Y(q)=X(q)-Dm(q)/q <= X(q)<=B(q)<=C_n I, $
$ X(q)=Z_(f)(q)+1/q integral_0^q J(s) dif s <= Z_(f)(q)+2I. $
Consequently $M_n<=C_n$. For the other direction, first make a hard restriction $g_t$ at retention $0<t<=1$. Each marked coordinate must survive. The other sites are live with probability $t q/Q$ and fair endpoints otherwise. Thus
$ avg Y_(g_t)(q)=t Y_(f)(t q), quad avg I(g_t)=t I. $
Apply the definition of $M_n$ to $g_t$ at $q=Q$. Constants contribute zero. Cancelling $t$ gives $Y_(f)(t Q)<=M_n I$, hence $Z_(f)(Q)<=M_n I$. Putting pages 6 and 7 together,
#boxnote[$ H(f) <= Z_(f)(Q) + (2+1/3+1/5+2 ln(3/2)) I. $]
This proves Theorem 1. The same calculation also compares $C_n$ with the maximum of $(Z_(f)(Q))/(I(f))$. Both reductions leave a weighted average to control.

#sub[At the zero boundary]
At $q=0$ the exterior inputs are fixed, so only the empty $T$ contributes. The two values of a sign force $a b=0$ there. Thus $Y(0)=J(0)=0$, and $X(q)$ tends to zero by its integral formula. This uses only convergence for each fixed sign.
#tail[The proof allows $n=1$. A constant has $H=I=Y=0$ and is omitted from every ratio.]

#chapter("08","THE CUTOFF","Two orders of limits")
For $0<=epsilon<=Q$ define the truncated integral below. Its integrand need not be nonnegative. All suprema use nonconstant signs and all maxima are in fixed finite dimension.
$ Z_f^epsilon=integral_epsilon^Q (1-q/Q) Y_f'(q) dif q, quad
 W=sup_n max_f Z_f^0/I(f), quad C=sup_n C_n. $
Integration by parts and $Y_(f)(0)=0$ give $Z_f^0=Z_(f)(Q)$ and $Z_f^Q=0$. The exact loss is
#boxnote[$ R_(f)(epsilon)=Z_f^0-Z_f^epsilon=(1-epsilon/Q)Y_(f)(epsilon)+1/Q integral_0^epsilon Y_(f)(q) dif q >=0. $]
#sub[Theorem 2 · A one-sided estimate suffices]
$ lim_(epsilon arrow.r 0^+) sup_n max_f Z_f^epsilon/I(f) = W =
 sup_n lim_(epsilon arrow.r 0^+) max_f Z_f^epsilon/I(f). $
For the first order, the loss is nonnegative simultaneously for all signs, so the upper limit is at most $W$. For the lower limit fix one finite sign. Its polynomial $Y_f$ is continuous and $R_(f)(epsilon)$ tends to zero. Take the supremum over these signs *after* the lower limit. In the other order there are only finitely many signs at each dimension. This proves both equalities, even when $W$ is infinite. By page 8, $W<=C<=W+2+1/3+1/5+2 ln(3/2)$.

#sub[Why the definition of the cutoff matters]
#image("limits.pdf",width:100%,alt:"For the retention cutoff both orders give W. For the separate amplitude cutoff the dimension supremum first gives C, and taking the cutoff limit first gives twice the natural logarithm of two.")
#note[#mark[Figure 3] #h(3pt) Read each row from left to right. The amplitude column concerns a separate restricted optimization on $d^2$ bits. The two columns have different objectives.]
#v(10pt)
The #path("leveled/LIMITS.md")[amplitude problem] uses nearly saturated functions on a grid, with edge errors controlled at each vertex. Its approximation tolerance shrinks to zero. At fixed dimension the finite grid forces exact constraints eventually. In increasing dimension this need not happen. The #path("leveled/ZERO.md")[zero-error construction] attains $2 ln 2$ in the supremum. At positive tolerance the dimension supremum recovers $C>=4 ln 2$ by the point-flip limit. The #path("leveled/LIMITS.md")[full comparison] specifies the grid, the edge conditions and the shrinking exceptional mass.
#tail[No rounding is used in Theorem 2. Control of mean influence after rounding does not in general control every vertex. See the #path("leveled/LIMITS.md")[rounding examples in §2].]

#chapter("09","NONUNIFORMITY","Rare vertices can retain a fixed loss")
The error on page 9 admits a useful estimate. Let $V_2=sum_S hat(f)(S)^2 |S| (|S|-1)$. From page 4, $q Gm'-Gm=q J-Dm$, hence $X'<=J/q$. For a marked site let $g=partial_i F$ on the exterior inputs. The nonempty terms of $sum_T u_T min(a^2,b^2)$ total at most $"Var"(g)$. In the empty term, $|a|<=1-pi_i$ and $|b|<=pi_i$ since at every exterior vertex exactly one of the midpoint and half-difference is nonzero. Thus this term is at most $pi_(i)(1-pi_i)<="Var"(g)$.
$ J(q)<=4 sum_i avg_(-i) "Var"(g)
  =4 sum_(S != emptyset) hat(f)(S)^2 |S|[1-(1-q)^(|S|-1)] <=4 q V_2. $
For the equality, expand the exterior mean of $g$ in fair coefficients and square. Mixed terms vanish by independence, with $avg x_i=0$ and $avg x_i^2=1-q$. Integrating from zero gives $Y(q)<=X(q)<=4q V_2$. Thus $R_(f)(epsilon)<=4epsilon V_2$, uniform after division by $I$ for bounded $V_2/I$.

#sub[An explicit family]
For $L>=2$ form products $U,V$ of two disjoint groups of $L$ fair signs. Add $k=ceil(2 log_2 L)$ controls, put $delta=2^(-k)$ and take $f=-1$ exactly when all controls are positive and $U=V=-1$. Each data bit and each control has flip probability $delta/2$. At every negative vertex all $2L+k$ directions are sensitive. Hence
$ I=delta(L+k/2) arrow.r 0, quad prb[f=-1]=delta/4. $
For each marked data site $i$, require all controls fixed positive, and all other data fixed except one live site $j$ in the opposite group. Each such two-bit restriction has a single negative vertex. With $T={j}$ it gives $|a|=|b|=1/2$. The $L$ choices of $j$ are disjoint, and the expected live weight $u_j$ is $q$. Using $Omega(1)>=ln 2$,
$ Y_(f)(q)>= 2 L^2 delta (1-(3q)/2)^(2L+k-2) (q ln 2)/4. $
Set $epsilon_L=1/(3L)$. The power tends to $e^(-1)$, while $k/L$ tends to zero. The first term of the loss alone proves
#boxnote[$ liminf_(L arrow.r infinity) (R_(f)(epsilon_L))/(I(f)) >= (ln 2)/(6e) > 0. $]
#sub[Entropy of the same family]
Every occupied frequency uses whole data groups, since $f$ depends on the two groups only through $U$ and $V$. Including the controls there are at most $2^(k+2)$ possibilities. The nonempty mass is $v=1-(1-delta/2)^2<=delta$. Splitting off the empty label gives $H(f)<=h(v)+v(k+2)ln 2$, where $h$ is binary entropy in nats. This is $O(delta(k+2))$, so $(H(f))/(I(f))$ tends to zero.
#tail[This family refutes dimension-uniform vanishing of the normalized loss. It provides no counterexample to the Fourier entropy–influence inequality.]

#chapter("10","SYMMETRIC SIGNS","Why the threshold entropies do not add")
Return to binary strings and set $f(x)=g(|x|)$. Write $f_r=1-2 bold(1)_(|x|<=r)$ and let $cal(R)$ consist of the weights $r$ where $g(r)!=g(r+1)$. Every changing edge belongs to just one cut. For a nonempty $S$, telescoping gives
$ I(f)=sum_(r in cal(R)) I(f_r), quad
 hat(f)(S) = sum_(r in cal(R)) (g(r+1)-g(r))/2 hat(f_r)(S). $
Squaring the second sum introduces signed cross terms. At $n=14$, take $f=f_0 f_(10)$, negative exactly at weights 1 through 10. Its two cuts have 14 and 4,004 edges, so $I=8036/16384$. Integer Walsh sums and enclosed logarithms give, in bits,
#boxnote[$ 0.002472314 < H_(2)(f)-H_(2)(f_0)-H_(2)(f_(10)) < 0.002472315. $]

#sub[An inequality that keeps cancellation]
Let $h$ denote binary entropy in nats. Set $z_d=1-(2d)/n$, $W_d=n h(d/n)+0.8d z_d^2$, $v=1-p_emptyset$ and $M(f)=sum_S p_S W_(|S|)$. Put $Z=sum_(S != emptyset) exp(-W_(|S|))$, $R(v)=v(1+ln max(1,Z)-ln v)$ and $R(0)=0$. For every positive dimension,
$ H(f)<=M(f)+R(v)<=sum_(r in cal(R)) [M(f_r)+R(v_r)], quad v_r=1-hat(f_r)(emptyset)^2. $
For the first step, compare the conditional law off the empty frequency with probabilities proportional to $exp(-W_(|S|))$. Nonnegative relative entropy gives $H(f)<=M(f)+v ln Z+h(v)$. Use $h(v)<=v-v ln v$.

For the second step, integrate the series of $"arctanh"$ in the entropy formula. This gives $W_d=n sum_(j>=1) a_(j)(1-z_d^j)$ with $a_2=0.1$, $a_3=0.4$, $a_(2k)=1/(2k(2k-1))$ for $k>=2$ and zero otherwise. One random flip has character eigenvalues $z_d$. For a stationary walk of $j$ flips, let $N_j$ count cuts between the two endpoint weights. The disagreement probability is half of $sum_S p_S(1-z_(|S|)^j)$ by the eigenvalue formula. The disagreement indicator is $N_j-2 floor(N_j/2)$, so
$ M(f)=sum_r M(f_r)-4n sum_j a_j avg floor(N_j/2). $
Independent endpoints disagree with probability $v/2$, giving $v<=sum_r v_r$. Since $R$ increases on $[0,1]$ and $R(v)/v$ decreases, shrink the $v_r$ proportionally to sum to $v$ and obtain $R(v)<=sum_r R(v_r)$. The case $v=0$ is immediate.
#tail[See #path("curvature/TRANSITIONS.md")[the exact identity] for all three nonnegative subtractions, the integer Walsh rows and the certified interval for the fourteen-bit discrepancy.]

#chapter("11","EVIDENCE AND LIMITS","What the computations establish")
#sub[Symmetric functions]
For $n>=1$ the supplement combines the comparison on page 11 with the single-cut estimate $M(f_r)+R(v_r)<=(4-1/(10000n))(ln 2)I(f_r)$. This yields the following result for the symmetric class in bits.
#boxnote[$ H_(2)(f) <= (4-1/(10000 n)) I(f). $]
The #path("curvature/independent_cert.py")[integer certificate] treats 262,144 threshold representatives up to reflection across dimensions 1 through 1,023. The #path("mixtures/LARGE.md")[large-dimension argument] covers $n>=1024$. Separately, the #path("curvature/transition_checks.py")[profile calculation] tested 262,142 symmetric signs up to global sign reversal in dimensions 1 through 17. The two counts refer to different sets. The transfer on page 11 is needed even after every threshold has passed.

#sub[Small cubes without a symmetry assumption]
The #path("extremal/SEARCH.md")[search records] report direct evaluation of all truth tables through five bits. At six bits the scan uses a proved exclusion criterion. For a minority of size $k$ the internal edge count is at most $P(k)=sum_(t=0)^(k-1) "popcount"(t)$, attained by the first $k$ binary strings in integer order. Together with page 2 this gives a lower bound on influence. The #path("extremal/PRUNING.md")[full proof] includes the equality conditions, the entropy estimate and the strict test preserving ties.

There are 2,633,124 retained nonconstant six-bit signs. The supplement preserves the disposition rules, witness records and discrepancies. No direct scan of all $2^64$ truth tables is claimed. The release replay checks arithmetic and stored records. It does not rerun the large sweeps.

#sub[A separate lower-bound construction]
In bits, the #path("PROOF.md")[composition note] gives a computer-assisted argument for a finite balanced monotone sign $F$ satisfying
$ H_(2)(F)>6.5218511676905 (I(F)-1), quad I(F)>1. $
For $m$ levels of balanced self-composition the entropy is $H_(2)(F) sum_(j=0)^(m-1) I(F)^j$ and the influence is $I(F)^m$. This follows by the conditional spectrum construction in the note. The limiting ratio is $(H_(2)(F))/(I(F)-1)$. A lower bound obtained this way gives no upper estimate for general signs.
#tail[The release includes 160-bit and 192-bit interval calculations. Reproducing program output does not certify the translation of a proof into code. No priority or independent verification claim is made.]
#chapter("12","READING GUIDE","Proofs, records, and sources")
#sub[Routes through the supplement]
The supplementary notes include working arguments, failed inequalities, exact certificates and numerical diagnostics. Notation and logarithm bases are local to each note. The following paths lead to the main dependencies.
#v(4pt)
#table(columns:(0.8fr,2fr),stroke:(x,y)=>(bottom:0.5pt+linecolor),inset:(x:4pt,y:7pt),
  [*Bias comparison*],[#path("curvature/BIASES.md")[Averaging a bias] · #path("curvature/SHARP.md")[Secants] · #path("curvature/PARITY.md")[Parity correction]],
  [*Uniform biases*],[#path("interior/AVERAGING.md")[Averaging] · #path("interior/BALL.md")[Ball integral] · #path("interior/RATE.md")[One terminal law]],
  [*Cutoff limits*],[#path("interior/CUTOFF.md")[Retention] · #path("leveled/LIMITS.md")[Amplitude] · #path("replacements/KERNEL.md")[Graph constraints]],
  [*Symmetric signs*],[#path("curvature/TRANSITIONS.md")[Cancellation] · #path("curvature/AUDIT.md")[Finite certificate] · #path("mixtures/LARGE.md")[Large dimensions]],
  [*Counterexamples*],[#path("reconciliation/TRACE.md")[Three bits] · #path("extremal/DISCREPANCIES.md")[Pruning] · #path("interior/OBSTRUCTION.md")[Local estimates]],
)
#sub[Reproducing the calculations]
From the root of the archived source tree, use Python 3.11 and the standard library. The first command runs 104 comparisons sequentially. The second checks the lower-bound calculation twice and runs the four-bit rounding diagnostic.
#boxnote[#set text(size:10.3pt)
#raw("python3.11 -B -W error supplement/interior/replay.py --certificates") \
#raw("python3.11 -B -W error supplement/replay.py")]
See the #link(url+"/tree/v1.0/verification")[verification records] for outputs and the file manifest. The checks include integer and rational tests alongside floating-point diagnostics. The paper's proof of Theorems 1 and 2 does not depend on the numerical experiments.

#sub[Problem and antecedents]
The #link("https://teorth.github.io/optimizationproblems/constants/71a.html")[Friedgut–Kalai problem statement] defines the target constant. Ryan O'Donnell and Li-Yang Tan, #link("https://arxiv.org/abs/1304.1347")[#emph[A composition theorem for the Fourier Entropy-Influence conjecture]], develop the composition method and product-measure framework.

The separate construction on page 12 builds on work by Numaro, Jagrit Vats, Alex Gu, Reid Ryo Kawane, Nakul Tiruviluamala and G. Du. The #path("PROOF.md")[composition note, §9] lists the works and describes each contribution.
#v(1fr)
#rule
#note[*Citation* #h(4pt) Austin Archuleta. #emph[Fourier entropy and influence on the Boolean cube.] Moon Sherpa Labs, December 2026. Version 1.0. #link("https://doi.org/"+doi)[doi.org/#doi]]
#note[Text, original figures and data · #link("https://creativecommons.org/licenses/by/4.0/")[CC BY 4.0] #h(1fr) Standalone programs · #link(url+"/blob/v1.0/LICENSE-MIT.txt")[MIT]]
