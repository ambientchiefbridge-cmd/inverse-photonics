# Where the two-block law ends

This extends [the original proof](PROOF.md) in the same lossless, nondispersive, normal-incidence, equal-optical-thickness model. The wavelengths are λ and 2λ. Every cell costs λ/4 in optical thickness. Words run from substrate to incident medium. All statements are about limiting attenuation per **cell**, including adjacent repeats. The verification is partly analytic and partly by exact computation. Priority and experimental usefulness remain unverified.

Write $h=\log(r)/2$, $a=e^h$, $C=\cosh h$, $S=\sinh h$, $D=\sqrt{1+C^2}$, $g=\operatorname{arcosh}(C^2)$, $E=e^g=C^2+SD$. Use the signed products $U_s$ and $V_s$ from the original proof. A word $s_1\ldots s_n$ denotes the product with $s_n$ on the left. The letter sum is $d$. A simultaneous sign change preserves the norm and spectral radius. Take $d\ge0$ when applying a supporting line. Our dimensionless objective is

$$
t(r)=\lim_{N\to\infty}\max_{|w|=N}\frac{\min(x_1,x_2)}{Nh},
\qquad x_i=\operatorname{atanh}\sqrt{R_i}.
$$

The actual limiting exponent of the larger power transmission is $2h\,t(r)$. Fixed positive ports change either $x_i$ by at most a constant. [The all-contrast construction](REPLACEMENTS.md) proves existence of the limit, including the cases between exact solutions.

## 1. Exact first transition

Let $a_*$ be the unique root greater than one of

$$
p(a)=a^9-a^8+10a^7-13a^6+26a^5-38a^4+10a^3-12a^2+a-1.
$$

**Theorem.** Put $r_*=a_*^2=1.817622660329747848573606375\ldots$, $\alpha=1-g/(2h)$ and $t_0=1/[2(1+\alpha)]$. Then

$$
t(r)=t_0(r)\quad(1<r\le r_*),\qquad
t(r)>t_0(r)\quad(r>r_*).
$$

The original finite bound $x_2+\alpha x_1\le Nh/2+\log(5/4)$ with geometric-mean ports holds through the endpoint. No fixed repeating period attains $t_0$ on this closed-right interval. This is the exact loss of optimality for the old construction. The ordering theorem **within** fixed counts of the two physical motifs continues to hold for all $r>1$.

### Two switches that control the endpoint

Use $P=(++--)$, $Q=(+++-)$ and the weighted matrices

$$
V_+=\sqrt{a/E}\,U_+,\qquad V_-=\sqrt{E/a^3}\,U_-.
$$

Set $X=-V(P)$, $Y=-V(Q)$, $v=a^{-4}$, $u=E^{-2}$. Here $X,Y$ are normalized matrices local to this document. They have eigenvalues $(1,v)$ and $(1,u)$ respectively. Use the starting vectors

$$
p_0=(a,1)^T,\qquad q_0=b(a,(D-C)/a)^T,\qquad
b=(D+C+a)/(2D),\qquad f=b\sqrt{E/(2a)}.
$$

As in the first proof, use the first $i$ signs of $P,Q$ to define $p_i,q_i$. Let $\ell_P=(1/a,1)/2$ and $\ell_Q=(D+C,a^2)/(2aDb)$. They are left eigenvectors with $\ell_Pp_0=\ell_Qq_0=\ell_Qp_0=1$. Direct multiplication gives $\ell_P q_1=f$. Consequently

$$
X=vI+(1-v)p_0\ell_P,\qquad Y=uI+(1-u)q_0\ell_Q.
$$

Two exceptional alternative images now have **exact** decompositions

$$
V_-q_0=Xq_1=f(1-v)p_0+vq_1,\qquad
V_+p_2=(1-u)q_3+up_3.
$$

For the second identity apply $-V_-$ to both sides and use the formula for $Yp_0$. Each alternative lands on its corresponding edge when $f=1$. For $f<1$ the first image is strictly inside by the unused positive coefficient at the origin. The second is on an edge throughout this normalization.

To locate the transition define

$$
A=a^5-2a^4+4a^3-12a^2+a-2,\quad B=2(a^4+a^2),\quad K=A+BD.
$$

Then $8a^2D^2(f^2-1)=K$ and $(A+BD)(A-BD)=-4p(a)$. The coefficients of $p(1+x)$ in increasing degree are $(-17,-22,73,236,303,228,113,38,8,1)$. There is exactly one positive root in $x$ by the sign change and the opposite limiting signs. At $a=1$, $K<0$. At large $a$, $K>0$. A zero of $K$ must be a zero of $p$. It follows by continuity that $f$ crosses one exactly once, with no extraneous squared root. The crossing is simple since the sign count includes multiplicity and $A-BD\ne0$ there.

[critical.py](critical.py) checks the polynomial and projector algebra using exact Laurent coefficients, isolates the root between consecutive multiples of $10^{-30}$ in $a$, and checks the remaining inequalities from 1.8175 through 1.818 using the new scale. The latter check omits precisely the two images above and their negatives. It includes strict convexity, the radius ratio and every other alternative branch. Combine with the old 151-interval certificate below 1.8175 and the analytic decompositions up to $r_*$. Above $r_*$ the first coefficient sum exceeds one, so the omission would no longer be justified. The original grouped physical construction supplies the lower bound.

### Why the endpoint still excludes every fixed repeating period

A repeated word at weighted spectral radius one must leave at least one starting vertex on the boundary forever. Otherwise some common power maps all vertices strictly inside. A positive mixture can stay on the boundary only if **all** positively weighted descendants avoid the interior.

From the exceptional $p_2$ choice, the pair $(q_3,p_3)$ forces a minus, then two pluses from $(q_0,p_0)$, then a plus from $(q_2,p_2)$, returning to the original pair among the descendants. The only infinite continuation repeats a cyclic shift of $Q$. From the exceptional $q_0$ choice at equality, the pair $(p_0,q_1)$ forces two pluses then two minuses, returning to that same pair. At the third step $q_3$ forbids a plus. At the fourth $p_3$ forbids a plus. The forced tail repeats $P$. Signs on vectors may reverse and do not change any of these tests. All unlisted alternatives are strict. A periodic sign sequence with a periodic tail of one of those types is itself that type up to phase. Neither cycle balances the two rates. This also proves strict weighted loss for every other period.

### A better design at every larger contrast

Use the signed cycle $Q^k\,(-)\,P^j$ with $k,j$ large. Up to a sign, its weighted matrix is $X^j V_-Y^k$. Its limiting trace as $j,k\to\infty$ is

$$
\operatorname{tr}(p_0\ell_P V_- q_0\ell_Q)=f.
$$

Its determinant tends to zero. For $r>r_*$ choose finite $k,j$ large enough that its weighted spectral radius exceeds one. Its periodic rate point $(x,y)=(d/n,\log\rho(U(w))/(nh))$ therefore lies strictly above the old supporting line $y+\alpha x=1/2$. Here $d=2k-1>0$. If $x<y$, mix this period with $Q$. If $x>y$, mix it with $P$. If equal, use the period alone. In each case the diagonal intersection is strictly above $t_0$. The two-run lemma in [REPLACEMENTS.md](REPLACEMENTS.md) justifies the mixture for actual products even if a particular interface cancels the leading direction. This proves strict improvement for **all** larger contrasts, including arbitrarily close to the root.

There cannot be a fixed finite list of periods whose long runs suffice in an entire right neighborhood of $r_*$. Each period other than the two old cycles has strictly negative weighted excess at the root and retains it by continuity on some neighborhood. A finite list has a common neighborhood. This statement allows any proportions and a sublinear number of joins between long repetitions. It does not exclude a finite alphabet of short motifs used with a positive density of switches.

## 2. How fast the improvement turns on

**Theorem.** Let $\delta=\log f(r)$, $L=\log(1/\delta)$ and approach $r_*$ from above. Then

$$
t(r)-t_0(r)\ \sim\ \frac{1-2t_0(r)}{1+\alpha(r)}\,\frac{\delta}{L}.
$$

Equivalently the leading term is approximately $0.02664\,(r-r_*)/\log(1/(r-r_*))$. The coefficient in this last form is exactly $(1-2t_0(r_*))(\log f)'(r_*)/(1+\alpha(r_*))$, with derivative in **r**. The expression is asymptotic and gives no finite-distance error guarantee.

### Upper bound with a family of convex sets

Use the same $b$ as above. For all sufficiently small positive $\delta$ set

$$
z=\frac{h\delta}{L-3\log L},\qquad W_+=e^z V_+,\qquad W_-=e^{-3z}V_- .
$$

Take the symmetric convex hull $K_z$ of $p'_i=e^{iz}p_i$ and $q'_i=e^{iz}q_i$ for **integer indices** $0\le i\le3$ (ordinary real exponentials). The strict vertex and image inequalities at the transition persist in a neighborhood by continuity. The $Q$ orbit closes exactly. The prescribed $p'_2$ image is $e^{-4z}p'_3$, and $W_-p'_3=-p'_0$. The $p'_2$ alternative remains the convex combination of $q'_3,p'_3$ above. Thus the only branch requiring new points is $W_-q'_0$.

Add both signs of the vectors
$$
t_j=(-W(P))^j W_-q'_0
=e^{-(4j+3)z}X^{j+1}q_1
=A_jp'_0+B_jq'_1,\qquad j\ge0,
$$
and their first three prefix images along $P$, where
$$
w=v^{j+1},\qquad A_j=e^{\delta-(4j+3)z}(1-w),\qquad B_j=e^{-4(j+1)z}w .
$$

Take the closed convex hull together with $K_z$. It is bounded, since the displayed coefficients are bounded and only four prefixes occur. The prescribed steps close onto the next signed point. To check every other step let $\|\cdot\|_z$ be the norm with unit ball $K_z$. For prefix length $i=0,1,2,3$, consider the prefix of $P$ followed by the opposite of its next sign. At the transition its action on the two starting points has the following norm bounds.

| Prefix length | On $p'_0$ | On $q'_1$ |
|---:|---|---|
| 0 | strict | strict |
| 1 | strict | strict |
| 2 | at most one | strict |
| 3 | strict | at most one |

Indeed the first three common signs send the second point through $q'_2,q'_3,-q'_0$. In row 2 the first image is the exact edge combination. In row 3 the second image is $-q'_1$. These weak inequalities therefore persist exactly, and all strict entries are bounded by $1-c$ for some common $c>0$ by continuity. In every row the image norm of $t_j$ is at most $A_j+B_j-c\min(A_j,B_j)$.

If $4h(j+1)\ge L-2\log L$, then $(4j+3)z\ge\delta$ for sufficiently large $L$, so $A_j+B_j\le1$. Otherwise $w>\delta L^2$, while $w\le v$ stays bounded away from one. The exponential prefactors are uniformly $1+O(\delta)$ in this second case, so $\min(A_j,B_j)$ is at least a fixed positive multiple of $\delta L^2$ and $A_j+B_j\le e^\delta$. This proves invariance uniformly in $j$. The countably many points are a proof device. For each fixed $z>0$ the tails eventually lie inside the original ball.

The scalar added to a length-$N$ product is $e^{-z(N-2d)}$. The induced upper bound is
$$
t(r)\le\frac{1/2+z/h}{1+\alpha+2z/h}
=t_0+\left(\frac{1-2t_0}{1+\alpha}+o(1)\right)\frac{\delta}{L}.
$$

### Matching construction

Choose $j=\lceil(L+2\log L)/(4h)\rceil$. Use $Q^k\,(-)\,P^j$ with $k$ near the solution of
$$
\frac{2k-1}{4(k+j)+1}=t_0.
$$
Take the floor minus one and the ceiling plus one to bracket the diagonal with room to spare. Then $k/j\to 2t_0(r_*)/(1-2t_0(r_*))>2$ and $2h/g<2$. Thus $v^j=o(\delta)$ and $u^k=o(\delta)$. In the projector expansion the trace differs from $f$ by $O(v^j+u^k)$, the determinant is $O(v^ju^k)$, and the leading eigenvalue is simple near one. The weighted log spectral radius is $\delta+o(\delta)$ for each of the two choices.

With $n=4(k+j)+1$ their normalized rate points therefore satisfy
$$
y+\alpha x-\tfrac12=\frac{\delta+o(\delta)}{nh}
=(1-2t_0+o(1))\frac{\delta}{L}.
$$
The two $x$ coordinates straddle $t_0$ at distances of order $1/L$, much larger than the excess. The diagonal intersection of their segment attains the matching leading term. This is a constructive **first-order** replacement near the threshold. It neither asserts an exact integer spacing at fixed contrast nor requires every optimal word to have these runs.
