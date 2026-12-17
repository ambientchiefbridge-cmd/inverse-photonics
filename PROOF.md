# Two-wavelength reflectance with a fixed optical thickness per cell

**Scope of this file.** This is the original certificate through 1.8175. The [transition proof](TRANSITION.md) extends it to the exact endpoint and shows failure for every larger ratio. [Replacement designs](REPLACEMENTS.md) supersede the original open question about the higher-contrast examples.

Working result, 17 December 2026. This is a mathematical claim about an idealized model. It has a computer-assisted proof and regression checks, with no independent peer review or established priority.

## Model and result

Assume normal incidence, lossless nonmagnetic media, real nondispersive indices $H>L>0$ and fixed positive incident and substrate admittances. Each cell has **optical** thickness $\lambda/4$ and therefore phase $\pi/2$ at $\lambda$ and $\pi/4$ at $2\lambda$. Adjacent identical cells are allowed. Merging them reduces the number of interfaces but retains their full thickness cost. Write words from **substrate to incident medium**. Define

$$
r=H/L,\quad a=\sqrt r,\quad h=\log a,\quad C=\cosh h,\quad S=\sinh h,\quad
D=\sqrt{C^2+1},\quad g=\operatorname{arcosh}(C^2),\quad E=e^g=C^2+SD.
$$

Write $x_j=\operatorname{atanh}\sqrt{R_j}$ for the two power reflectances, short wavelength first. This transformation is strictly increasing, and $\log(1/(1-R_j))=2\log\cosh(x_j)$ differs from $2x_j$ by at most $2\log 2$. Optimizing the worse $x_j$ at a fixed length is exactly equivalent to optimizing the worse power reflectance. The limiting rate distinguishes designs even when both reflectances approach one.

**Theorem 1.** For every $1<r\le727/400=1.8175$,

$$
\lim_{N\to\infty}\frac1N\max_{|w|=N}\min(x_1(w),x_2(w))
=\gamma=\frac{h}{4-g/h}.
$$

For geometric-mean terminations $n_i=n_s=\sqrt{HL}$ each individual word also satisfies, with $\alpha=1-g/(2h)$,

$$
x_2+\alpha x_1\ \le\ Nh/2+\log(5/4).
$$

No fixed finite period repeated indefinitely attains $\gamma$. A sequence of designs attaining the limit groups two motifs. For $N=4m$, use $k$ copies of $A=\mathrm{HHLH}$ followed by $m-k$ copies of $B=\mathrm{HLLH}$, with $k$ nearest to $2m/(4-g/h)$. The theorem concerns the best asymptotic rate. The rounded construction need not win at finite $N$.

**Theorem 2.** For *every* $r>1$ with geometric-mean terminations, among all permutations of fixed positive counts of the two aligned motifs $A,B$, the unique maximum of $R_2$ is $A^k B^{m-k}$. Every permutation has the same $R_1$, so the sorted word maximizes the worse of the two, with possible ties for that objective. This is a restricted finite theorem. It does not rank all binary words of the same length.

## 1. Reduction to signed matrix products

Normalize admittances by $n_*=\sqrt{HL}$. The real form of the usual characteristic matrix for a cell of normalized index $n$ and phase $\delta$ is

$$
M(n,\delta)=
\begin{pmatrix}\cos\delta&\sin\delta/n\\-n\sin\delta&\cos\delta\end{pmatrix}.
$$

It has determinant one. Adding a cell on the incident side multiplies on the left. For unit ports and total matrix $M=(m_{ij})$, the amplitude formula gives

$$
R=\frac{(m_{11}-m_{22})^2+(m_{12}+m_{21})^2}
{(m_{11}+m_{22})^2+(m_{12}-m_{21})^2}
=\frac{\|M\|_F^2-2}{\|M\|_F^2+2}.
$$

Since its singular values are $\sigma,1/\sigma$ with $\sigma\ge1$, this yields $x=\log\|M\|_2$. For arbitrary fixed port indices put $u=n_i/n_*$ and $v=n_s/n_*$. Replace $M$ by $D_u M D_v^{-1}$ with $D_z=\operatorname{diag}(\sqrt z,1/\sqrt z)$. Submultiplicativity in both directions bounds the change in either $x$ by $K=(|\log u|+|\log v|)/2$, independent of length. Thus the finite bound on $\min x_j$ acquires at most $K$ and the limiting rate is unchanged.

Let $\sigma_j=+1$ for H, $-1$ for L and put $s_j=(-1)^{j-1}\sigma_j$, $d=\sum_j s_j$. Use $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$. Factor each $M$ as $(MJ^{-1})J$. Conjugation by $J$ exchanges the two normalized indices. Moving all $J$ factors to the right leaves signs $(-1)^{N-j}\sigma_j$, which differ from $s_j$ at most by a global sign flip. That flip is an orthogonal conjugation. Multiplication by $J^N$ preserves the norm.

At the short wavelength the remaining factors are diagonal, so $x_1=h|d|$. At the long wavelength

$$
x_2=\log\|U_{s_N}\cdots U_{s_1}\|_2,\qquad
U_+=\frac1{\sqrt2}\begin{pmatrix}1/a&-1\\1&a\end{pmatrix},\qquad
U_-=\frac1{\sqrt2}\begin{pmatrix}a&-1\\1&1/a\end{pmatrix}.
$$

These identities hold for geometric-mean ports. All remaining norm arguments use these ports unless stated otherwise.

## 2. Continuous upper certificate

By the sign symmetry choose $d\ge0$. Weight the matrices by

$$
V_+=\sqrt{a/E}\,U_+,\qquad V_-=\sqrt{E/a^3}\,U_- .
$$

The log of the scalar multiplying a length-$N$ product is $\alpha h d-Nh/2$. We exhibit a centrally symmetric convex polygon invariant under both weighted matrices. Here and below a sign word is applied left to right, with each new factor multiplying on the left.

Take the two sign words $P=(+,+,-,-)$ and $Q=(+,+,+,-)$, and put

$$
p_0=(a,1)^T,\qquad q_0=\frac{13273}{10000}\left(a,\frac{D-C}{a}\right)^T .
$$

Obtain $p_j,q_j$ by applying the first $j$ weighted signs of their respective words. The unweighted products for $P,Q$ send the indicated starting vectors to $-a^2p_0,-E q_0$ respectively. Hence $p_4=-p_0$, $q_4=-q_0$. These are exact identities. The code in identities.py verifies them coefficient by coefficient in the Laurent polynomial ring in $a$ extended by $D^2=1+C^2$. The rational relative scale was chosen during exploration to make a common polygon feasible. It is not an optical parameter.

Use the following cyclic vertex order, with $v_{i+8}=-v_i$ for $0\le i<8$.

$$
(v_0,\ldots,v_7)=(q_0,p_0,q_1,p_1,q_2,p_2,q_3,p_3).
$$

One weighted matrix maps each vertex $v_i$ to $v_{i+2}$ modulo 16. Write $w_i$ for the image under the *other* matrix. Put $e_j=v_{j+1}-v_j$ and $[u,v]=u_1 v_2-u_2 v_1$. The finite list of inequalities checked for $1<a\le\sqrt{727/400}$ is

1. $[v_j,v_{j+1}]>0$ and $[e_j,v_i-v_j]>0$ for every nonincident vertex.
2. $[e_j,w_i-v_j]>0$ for every $i,j$.
3. $16\|v_i\|^2\|e_j\|^2 <25 [v_j,v_{j+1}]^2$ for every $i,j$.

Central symmetry permits checking just the first eight edges against **all sixteen** points of each type. The first condition makes each edge a supporting edge of the convex hull and puts the origin strictly inside. The second proves invariance by convexity, with every nonprescribed branch strictly interior. The third bounds the ratio of the outer vertex radius to the inscribed disk radius by $5/4$. A linear map preserving the polygon has Euclidean operator norm at most that ratio. Applying this to arbitrary products gives the stated inequality. Because $0<g<2h$, $\alpha>0$ and

$$
\min(x_1,x_2)\le\frac{Nh/2+\log(5/4)}{1+\alpha}.
$$

### What the computer checks

Run `python verify.py --proof-only`. The proof covers the entire interval with closed adjacent subintervals in $a$. Each endpoint is an integer times $2^{-96}$. The last endpoint is rounded up. For addition, sign, product, positive denominator division and square root, enclose.py uses integer endpoints with outward rounding. Integer square root is exact. No comparisons of rounded display values enter the proof.

If the direct enclosure of a margin is too wide, polygon.py uses a midpoint enclosure plus the full interval derivative times the displacement. Derivatives use the chain, product and quotient rules. At $a=1$ the two matrices coincide. An alternative image is then exactly $v_{i+2}$. For its two incident edges only, a strictly positive interval derivative suffices to prove strict positivity to the right of one. All other margins must pass directly or via the midpoint enclosure. A failed test triggers bisection or a hard failure. The saved cover has 151 intervals with maximum depth 10. The replay regenerates the cover and checks adjacency. The analytic argument and Python code are part of the trust base.

## 3. Why repeating a fixed word loses

Double a physical period if needed so its length is even. Its sign pattern then repeats too. Choose the global sign for nonnegative $d$ per period. Suppose the weighted period matrix has spectral radius one. If no vertex could follow the repeated signs along prescribed edges indefinitely, then after finitely many periods **all** starting vertices would be strictly interior. Indeed there are only sixteen vertices, and each invertible matrix sends an interior point to an interior point of the polygon. By convexity that power would contract the polygon by a factor strictly less than one, contradicting spectral radius one.

Consequently the repeated signs must follow one of the two cycles, up to cyclic shift. The $P$ cycle has short rate zero. The $Q$ cycle has short and long rates $h/2$ and $g/4$, which are unequal. Neither reaches equality for the minimum. Any other cycle has weighted spectral radius strictly below one, so its weighted linear bound is strict in the limit by the spectral radius formula. This proves the fixed-period claim. There is no claim of a uniform gap over all periods.

## 4. Construction and the exact finite ordering rule

The physical word for $P$ is $B$. The physical word for $Q$ is HLHH. We use its reverse $A$ for a favorable boundary phase. In the signed frame, up to a common minus sign per four-cell block, direct multiplication gives

$$
X=-U_-^2 U_+^2 = \cosh(2h) I + \sinh(2h) F,\quad
F=\begin{pmatrix}0&a\\1/a&0\end{pmatrix},
$$

$$
Z=-U_-^3 U_+ = \cosh(g) I + \sinh(g) G,\quad
G=\frac1D\begin{pmatrix}-C&a^2\\a^{-2}&C\end{pmatrix}.
$$

These represent B and A respectively. Here $F^2=G^2=I$ and $\operatorname{tr}(FG)/2=C/D$. Each A contributes $-2$ to $d$ and each B contributes zero. For $k$ A and $l$ B the sorted word has product $X^l Z^k$ and $x_1=2hk$. With $u=2hl$, $v=gk$,

$$
\frac12\operatorname{tr}(X^l Z^k)=
\cosh u\cosh v + (C/D)\sinh u\sinh v .
$$

This is at least $e^{u+v}/4$. Thus $x_2\ge u+v-\log 4$. Conversely the two fixed diagonalizable matrices give $x_2\le u+v+O_r(1)$ by submultiplicativity. Balancing $2hk=2hl+gk$ gives $k/(k+l)=2/(4-g/h)$. Rounding $k$ changes either exponent by a bounded amount. Appending up to three cells costs another bounded amount by the inverse norm inequality. Dividing by $N$ proves attainability for all lengths in the limit.

### Proof of Theorem 2

Let $P_0=(I+F)/2$ and $Q_0=(I+G)/2$ be positive rank-one idempotents. Expand each X as $e^{-2h}I+2\sinh(2h)P_0$ and each Z as $e^{-g}I+2\sinh(g)Q_0$. All coefficients are positive. The coefficient of any particular selected subsequence depends only on its counts. Pair terms across different orders by labeling copies of each type. Pure subsequences are unchanged.

For mixed subsequences define $\kappa=\operatorname{tr}(P_0Q_0)=(1+C/D)/2\in(0,1)$. We have $P_0Q_0P_0=\kappa P_0$ and $Q_0P_0Q_0=\kappa Q_0$. After collapsing repeated letters, every mixed product is either $\kappa^j P_0Q_0$ or $\kappa^j Q_0P_0$ with $j\ge0$, or $\kappa^j P_0$ or $\kappa^j Q_0$ with $j\ge1$. Each has trace at most $\kappa$. The sorted product selects $P_0Q_0$ in every mixed term.

For a matrix $W$ put $b(W)=W_{12}-W_{21}$. Direct multiplication yields

$$
b(P_0)=S,\quad b(Q_0)=2SC/D,\quad
b(P_0Q_0), b(Q_0P_0)=\frac12(S+2SC/D\ \pm C^2/D)
$$

with plus for $P_0Q_0$. The positive plus value strictly exceeds the absolute minus value and also both $\kappa S$ and $\kappa\,2SC/D$. For the latter comparison use $C^2/D>S$ (squaring leaves a difference of one before division by $D^2$) and $C^2/D^2<1$. The triangle inequality bounds the absolute skew of the entire product by the sorted skew. It is strict for any unsorted product since some selected pair occurs in reverse order and has positive coefficient.

Finally $\|W\|_F^2=\operatorname{tr}(W)^2+b(W)^2-2$ for determinant one. The sorted trace is positive and maximal, and its absolute skew is strictly maximal. Hence its long-wavelength reflectance is strictly maximal. A shorter-band bottleneck can still make the minimum a tie. This argument uses geometric-mean ports.

## 5. Counterexamples outside the certified contrast interval

For rational $r=p/q$ conjugate $U_s$ by $\operatorname{diag}(1,a)$, using its inverse on the left. Multiply by $\sqrt{2pq}$ to obtain integer representatives

$$
F_+=\begin{pmatrix}q&-p\\q&p\end{pmatrix},\qquad
F_-=\begin{pmatrix}p&-p\\q&q\end{pmatrix}.
$$

For an $n$-sign word let $z=\operatorname{tr}(F_w)^2/(2pq)^n$. The long-wavelength limiting exponent per cell of the repeated signs is zero for $z\le4$. Otherwise it is

$$
\frac1{2n}\log\!\left(\frac{z-2+\sqrt{z(z-4)}}2\right).
$$

The short one is $h|d|/n$. For odd $n$, repeat the sign word twice **before** converting to physical letters. The second half is the material complement of the first. Simply repeating the first physical half would change the result.

At $r=909/500$, take $Q^{89}(+++--)P^{25}$, length 461 in signs, 922 in physical cells. The two rates divided by $h$ are approximately 0.3882863341 and 0.3882859777, both above the extrapolation 0.3882857308. At $r=2$, take $Q^{13}(+++--)P^3$. Both normalized rates again exceed the proposed extension. The code proves strict separation of enclosures. Logarithms use binary range reduction and 36 positive terms of the atanh series with a geometric upper bound on the tail. The tests independently reconstruct the trace ratio from the doubled physical cells. These witnesses disprove extension to all contrasts. They do not identify a precise transition or prove those designs optimal.
