# A second proof at index ratio exactly two

**Target of the audit.** The ratio 2 conclusion in [the original rotation argument](ALIGNMENT.md). The same assistant built this cross-check, after reading the original. The methods and code are separate. No independent person has reviewed either proof.

**Verdict.** The claim survives. For the ideal two-wavelength problem below, the optimal limiting rate exists, is irrational, and is attained by an explicit aperiodic coding. No repeating physical period or fixed finite menu of periods in long runs with a vanishing density of joins attains it. Finite optima and statements about actual fabricated mirrors are outside the claim.

The key independent step is a reduction to two words of lengths 29 and 33. It uses an upper and a lower approximation to an unknown norm. It does not assume a circle ordering, the earlier rotation bounds, the all-contrast theorem, the 528-cell replacement argument or the earlier general parity lemma. The optical model, some trial words and the idea of supporting a two-coordinate optimum by a line are shared. The other proof treats a substantially broader range of ratios.

[The verifier](audit_two.py) needs only Python's standard library. Copy that one file into an empty directory and run `python -I -S audit_two.py`. It reads no files. [Saved output](results/audit_two.json) includes the three vertex lists, scales, exact margins, candidate words, surviving windows, both reduced matrices and outward decimal bounds. The proof below is necessary. Python does the finite arithmetic, not the arguments about stationary laws or limits.

## 1. Optical reduction and choice of objective

Use normal incidence, two lossless nonmagnetic, nondispersive materials $H/L=2$, positive fixed incident and substrate admittances, and equal optical thickness $\lambda/4$ per cell. Read from substrate to incident side. Consecutive identical cells retain their full cost. Maximize the limiting value of
$$
\frac{\min(x_1,x_2)}{nh},\qquad x_j=\operatorname{atanh}\sqrt{R_j},\qquad h=\tfrac12\log 2,
$$
where $R_1,R_2$ are power reflectances at $\lambda,2\lambda$. This is normalized attenuation per cell. Both reflectances tending to one is a weaker property.

Scale indices by $\sqrt{HL}$, so they are $a=\sqrt2$ and $1/a$. A cell at phase $\gamma$ has real characteristic matrix
$$
M(b,\gamma)=
\begin{pmatrix}\cos\gamma&\sin\gamma/b\\-b\sin\gamma&\cos\gamma\end{pmatrix}.
$$
Use $\gamma=\pi/2,\pi/4$ respectively. The unit-port transmission is $4/(2+\|M_{\rm total}\|_F^2)$ by matching the two travelling waves at the ends. For determinant one this gives $x=\log\|M_{\rm total}\|_2$. Fixed changes of ports multiply by fixed nonsingular matrices on each end, changing either $x$ by a bounded amount.

Let $J$ be the clockwise quarter turn. Factor each layer as $(MJ^{-1})J$. Conjugating by $J$ reciprocates the index, so moving every $J$ to the right flips alternate material signs, up to a simultaneous flip. The latter is an orthogonal conjugation. Use plus for H on odd positions starting at 1, and for L on even positions. Set $d=\#(+)-\#(-)$ and orient the whole signed word so $d\ge0$. The short factors are diagonal, giving $x_1=h|d|$. At the long wavelength conjugate the remaining factors by $\operatorname{diag}(a,1)$ to obtain $P/2,D/2$ with
$$
P=\begin{pmatrix}1&-2\\1&2\end{pmatrix},\qquad
D=\begin{pmatrix}2&-2\\1&1\end{pmatrix}.
$$
Each new letter multiplies on the left. This fixed basis change again costs only a bounded endpoint term. An odd repeating material word may be doubled before translating to signs.

## 2. An upper optimization attained later in the proof

Write $F_+=P,F_-=D$. Consider stationary probability laws on bi-infinite paths of signs $s_i=\pm1$ and unoriented lines $z_i$ with $z_{i+1}=F_{s_i}z_i$ projectively. Define $g_i=2\log_2\|F_{s_i}v_i/2\|_2$ for any Euclidean unit representative of $z_i$. The possible means $(x,y)=(\mathbb E s_i,\mathbb E g_i)$ form a compact convex set by continuity, closed compatibility and compactness of the path space. Write $t$ for the largest smaller coordinate of this set.

Every finite design has an input maximizing its long product norm. Extend such paths in both directions using invertibility. Empirical limits are stationary because the two end contributions vanish. Hence the limsup of optimal finite rates is at most $t$. Section 7 produces words achieving $t$ at all sufficiently large lengths up to a vanishing error, so this relaxation is exact.

A hyperbolic periodic product of $n$ letters gives a point
$$
x=d/n,\qquad y=2\log_2(\rho(F_w)/2^n)/n
$$
by its expanding line. Set Q = `+++-`, T = `-++--`, $A=Q^6T$, $B=Q^7T$, with lengths 29 and 33. These names apply only in this audit. With $C=ABB$ and $E=ABBB$, take **different** bracketing words $CCE$ and $CE$ of lengths 318 and 223. For each, round down the square root in the quadratic eigenvalue formula using integer square root. The points $(x,y),(X,Y)$ with these lower estimates still bracket the diagonal. Interpolating to the diagonal gives the lower bound $t_-$, even if the true long gains are larger.

For the upper bound let $u_0,v_0$ be the exact positive decimal proposals in the verifier, divided by its scale. The 650-vertex polygon is centrally symmetric, contains zero strictly, and is mapped strictly inward by both $u_0P,v_0D$. Every vertex is tested against every edge by integer comparisons. The iterations that produced the proposal have no authority on their own. Write $p_0=\log_2(2u_0)$ and $q_0=\log_2(2v_0)$. Bounded products imply
$$
y+(p_0-q_0)x\le -p_0-q_0
$$
by integrating finite gains and dividing by length. Thus $t\le(-p_0-q_0)/(1+p_0-q_0)$ since $p_0>q_0$. The verifier uses an outward upper bound $t_+$.

As a sensitivity check, rounding both trial scalars down to 15 decimal places yields a different 256-vertex certificate. Its rate width is about $2.10\times10^{-15}$. It still verifies the same coarse rectangle for the supporting scalars below. Every subsequent sign exclusion uses only this rectangle. The irrationality conclusion survives the lower precision.

For clarity, all logarithms are enclosed by first reducing the positive rational to $[1,2)$ times an integral power of two. Square the mantissa and divide by two if the square is at least two. Each such decision gives the next binary digit of the logarithm. Integer endpoints in units of $2^{-512}$ enclose each mantissa, with an error if a decision is ambiguous. After 160 digits the uncomputed logarithm is in an interval of width $2^{-160}$. No floating-point transcendental functions enter. The computed interval is contained in
$$
[0.389980011614368031238240801223023631,\,0.389980011614368031238240801223023865].
$$

Separate the compact set from the open quadrant above $(t,t)$. The supporting normal is nonnegative and cannot be horizontal in the sense of weighting only $x$, since a constant positive sign has $x=1>t$ (an invariant law on its compact line space exists by averaging). Normalize to
$$
y+\mu x\le (1+\mu)t,\qquad
\frac{y_{\rm low}-t_+}{t_+-x}\le\mu\le
\frac{t_+-Y_{\rm low}}{X-t_+}.
$$
Here the two inequalities on $\mu$ use the two lower spectral estimates above. They give $0<\mu<1$, so any optimum has both means equal to $t$. Put
$$
u=2^{-1+(\mu-(1+\mu)t)/2},\quad
v=2^{-1+(-\mu-(1+\mu)t)/2}.
$$
The log checks give $0.46503224280<u<0.46503224282$ and $0.37867786277<v<0.37867786279$. Denote these lower and upper bounds by subscripts $L,H$. All subsequent exclusions work for this entire rectangle at the true optimum.

## 3. A bounded norm without a rotation argument

The maximum stationary mean log gain of $uP,vD$ is zero. For any Euclidean unit vectors $z,w$, one can choose $K\in\{I,uP\}$ with $|w^T Kz|\ge c$ for a uniform $0<c\le1$. Indeed, $\det[z,Pz]=z_1^2+z_1z_2+2z_2^2\ge1/2$, so $z,uPz$ span the plane, and compactness gives the bound.

Suppose a product $M$ of length $n\ge1$ has $S=\|M\|_2>1/c$. Fix unit singular vectors with $M^T y=Sw$. For each unit input $z$, choose $K$ as above. Then

$$
 \|MKz\|_2\ge |y^T MKz|=S|w^T Kz|\ge Sc.
$$

Normalize the output and choose $K$ afresh for the next copy of $M$. After $k$ copies the length lies between $kn$ and $k(n+1)$ and the accumulated log gain is at least $k\log(Sc)$. A subsequential limit of the empirical laws is therefore stationary with mean log gain at least $\log(Sc)/(n+1)>0$, a contradiction. Thus every product has norm at most $1/c$.

Define $N(w)$ as the supremum of the Euclidean output lengths under all these products, including identity. This finite norm makes both letters nonexpanding. At a stationary optimum every step preserves $N$ on its transported line almost surely. Indeed the log norm change differs from Euclidean log gain by a bounded coboundary, has mean zero and is everywhere nonpositive. Call such paths calibrated. They exist, and every subword on them has weighted operator norm one. The set of calibrated bi-infinite paths is closed.

For Euclidean unit vectors $z,w$, expressing $w$ in the basis $z,Pz$ gives coefficients bounded by $8,2$, using $\|P\|_2<4$ and the determinant bound. Then $N(w)\le(8+2/u)N(z)<16N(z)$. This controls the ratio of the largest to smallest value of $N$ on the unit circle.

## 4. Excluding 13 blocks by two polygons

The following calculation bounds the unknown unit ball on both sides. It does not assume the trial polygon of section 2 is the true unit ball.

### Exact construction in version 1.1

Take the 62-sign anchor $AB$ and put
$$
F_{AB}=\begin{pmatrix}a&b\\ c&d\end{pmatrix},\qquad
g=u_L^{43}v_L^{19},\qquad z=(a,c)^T,\qquad \ell=(g/a)(a,b).
$$
Here $a\ne0$. Normalize $N(z)=1$. Subtracting $z\ell$ from $gF_{AB}$ leaves only its bottom-right entry, $g4^{62}/a$, by the determinant identity. Since the lower-scaled product is nonexpanding and the eccentricity is bounded by 16,
$$
N^*(\ell)=\|z\ell\|_N\le 1+\eta,\qquad
\eta=16g4^{62}/|a|<1.30\times10^{-6}.
$$
The bound is an exact consequence of the chosen word and the supporting rectangle.

Start with $\pm z$ and $\pm\ell$. At each round take the convex hull of the current points and both lower-scaled images, using transposes on the dual side. After 28 rounds the primal and dual polygons $K,L$ have 66 and 80 vertices. Convexity gives $K\subset\mathbb B_N$ and $L\subset(1+\eta)\mathbb B_{N^*}$ at every step. The integer lists use the unscaled seeds $(a,c)$ and $(a,b)$, raising the common denominator by a factor of $10^{11}$ per round. Multiply the final coordinates by $c_K=10^{-308}$ and $c_L=|g/a|10^{-308}$, respectively. There is no rounding in this step.

For a word $w$ let $G$ be the product of its **upper** scalars. Exclude it if
$$
(1+\eta)G F_w L^\circ\subset\operatorname{int} K.
$$
Indeed $\mathbb B_N\subset(1+\eta)L^\circ$ by polarity. The test gives strict contraction even before decreasing the scalar to its true value. For a raw dual edge with integer endpoints $(x,y),(X,Y)$ the polar vertex is $(Y-y,x-X)/(c_L(xY-yX))$. The verifier tests every such vertex against every scaled primal edge. The largest upper ratio for the 13 words is below 0.999819. The saved record includes all 15 ratios, counting the two inconclusive mixed controls.

The 13 candidate words are explicit in the manuscript and in the verifier. Each exclusion must pass the rational test before use. Starting with the empty word, extend surviving words by each sign and discard any extension containing an excluded factor. Every avoiding word has an avoiding prefix, so induction covers all lengths through 27. There are 34 remaining windows at length 27. The graph uses each window as an edge from its length-26 prefix to its length-26 suffix. There is one branching vertex, and every vertex must reach it in bounded time. The two first returns spell $TQ^6$ and $QTQ^6$. Moving the common final $Q^6$ to the start of the next return shows that **every bi-infinite calibrated sign path is a concatenation of $A,B$ up to shift**. This establishes necessity. It does not assert that arbitrary concatenations work.

### Sensitivity and previous construction

The 62-sign exact construction proved only 9 of 13 exclusions at 20 rounds. It proved all 13 at 28 and 32 rounds. These overlapping trials do not establish a minimum depth. For a separate check of all eight anchor and depth choices see the [review guide](manuscript/README.md).

The [version 1.0 rounded construction](https://github.com/ambientchiefbridge-cmd/inverse-photonics/blob/v1.0.0/AUDIT_TWO.md#4-excluding-13-blocks-by-two-polygons) is retained as a regression control. With mesh $10^{-48}$ and up to 60 rounds, the error charges for $C$ (95 signs) and $CE$ (223 signs) are about $3.57\times10^{-10}$ and $3.41\times10^{-25}$. Both fail at $10^{-25}$. Only $CE$ passes at $10^{-19}$. The 80- and 120-vertex control polygons produce the same excluded words, survivor counts and final windows. The 650-vertex rate bound in section 2 is a separate calculation used by both versions.

## 5. The order of the two blocks

The following elementary argument proves the balance property here. It is also consistent with [Gao's general theorem on balanced matrix pairs](https://arxiv.org/pdf/2512.07340), as detailed in [the literature comparison](PRIORITY_TWO.md).

At a cut between blocks on a calibrated path transport a vector of $N$-norm one along the calibrated lines. There is also a supporting covector of dual norm one at every cut, pulled back by transpose from the future. For a finite segment choose a supporting covector at its end and pull it back. Its value on the transported vector remains one and nonexpansion bounds its norm by one, giving equality. Compactness on increasing segments gives a coherent family on the full path.

The two block matrices have strictly positive entries after removing a common sign per matrix. Scalar weights do not affect directions. A matrix with entries $(a,b,c,d)$ in row order acts on the slope $r$ of $(1,r)$ by $(c+dr)/(a+br)$, and on the covector slope $l$ by $(b+dl)/(a+cl)$. Both functions are strictly increasing. The verifier checks on
$$
I=[0.5364,0.5366],\qquad J=[1.119,1.122]
$$
that $B(I)$ lies strictly below $A(I)$ inside $I$, and $A^T(J)$ lies strictly below $B^T(J)$ inside $J$.

The transported lines really do belong to these intervals. For the last $k$ full blocks take their weighted product $W$. Its norm in $N$ is one. Its determinant tends to zero uniformly since $4u_H^2,4v_H^2<1$. Its entries have one common sign. Hence for a fixed strictly positive vector of slope in $I$, its image has Euclidean length bounded below independent of $k$ (use the largest entry and $\|W\|_2\ge1/16$). The calibrated output also has length bounded below. The determinant formula for the area of their images makes the angle between their lines tend to zero. The positive test image has slope in $I$, which is closed. Apply the same argument to transposed future products for $J$.

Compare any two such cuts. Looking backwards, the first unequal block strictly orders the two vector slopes, with $A$ larger than $B$. Looking forwards, the first unequal block strictly orders the covector slopes, with $A$ smaller than $B$. This follows from strict separation and monotonicity through the common intervening blocks. But the two orders cannot be opposite. For the two vector and covector pairs normalized as above, duality requires
$$
\frac{(1+l_1r_2)(1+l_2r_1)}{(1+l_1r_1)(1+l_2r_2)}\le1.
$$
The numerator minus denominator is $(l_1-l_2)(r_2-r_1)$. Thus when comparing any two aligned block sequences, successive nonzero differences of their $B$ indicators **must alternate**. Otherwise a cut between consecutive differences of the same sign violates duality.

Consequently any two length-$k$ block windows differ by at most one in their number of $B$ blocks. This holds across all cuts and paths. The maximal counts are subadditive, the minima superadditive, and their difference is at most one. Dividing by $k$ gives a common limiting $B$ frequency $p$ with every count between $kp-1$ and $kp+1$. A complete block contributes $(29,11)$ or $(33,13)$ to (length, signed sum). Therefore
$$
t=\frac{11+2p}{29+4p},\qquad p=\frac{29t-11}{2-4t}.
$$
Indeed the limiting signed mean is common, and integrating under a stationary optimum identifies it with $t$. Here $p$ is about $0.703100276042843$, measured per **block**, not per cell.

## 6. A two-matrix parity contradiction

If $p=a/b$ were rational, windows of $b$ blocks would have counts all equal to $a$, or $a$ and one adjacent value. The average of these sliding counts tends to $a$ because the frequency is $p$. The exceptional windows therefore have zero density. There are arbitrarily long stretches of count exactly $a$. Consecutive equal counts imply equality of the symbols $b$ places apart. Shifting to the middle of these stretches and using compactness gives a calibrated periodic block word, of period dividing $b$, with frequency $p$.

For one period let its sign length be $n$, with $k$ pluses and $j$ minuses. Its signed mean is $t=(k-j)/n>0$. The weighted period product has bounded powers and preserves a vector norm on every repeat, so its spectral radius is one. Undoing the weights gives long spectral radius $2^{(k-j)/2}$ for the determinant-one product. Thus the **integer** trace must be
$$
\operatorname{tr} F_w=\pm2^{n/2}(2^k+2^j).
$$
For odd $n$ this is irrational. For even $n$ its valuation at two must be $n/2+j$.

Use the common basis $C=\left(\begin{smallmatrix}2&0\\1&2\end{smallmatrix}\right)$. Direct multiplication gives
$$
2^{-16}C^{-1}F_A C=
\begin{pmatrix}-415126&-297829\\-15178&-11051\end{pmatrix},\qquad
2^{-18}C^{-1}F_B C=
\begin{pmatrix}2725350&1958333\\99322&71763\end{pmatrix}.
$$
Both reduce modulo two to the same idempotent $\left(\begin{smallmatrix}0&1\\0&1\end{smallmatrix}\right)$ of odd trace. For $a_0,b_0$ copies of the blocks, in any order, the actual trace valuation is **exactly** $16a_0+18b_0$. The required value is $(29/2+9)a_0+(33/2+10)b_0$, strictly larger. This contradiction proves $p$ and $t$ irrational. It uses just two explicit integer matrices.

## 7. Attainment and the independent check of the seven-step identity

Every calibrated block sequence has uniform limiting frequency $p$. The true log gain of its long product is the negative log of its scalar weight up to a bounded norm conversion, since its weighted operator norm is one. Its signed mean tends to $t$ and hence its unweighted normalized long rate tends to $(1+\mu)t-\mu t=t$. This proves existence, attains the upper optimization in section 2 and gives the finite optimal limit by taking prefixes.

Every asymptotically optimal family, after orienting the global sign, has only optimal stationary empirical limits when fed its maximizing input vectors. Those limits are supported on calibrated paths. A fixed finite menu of periodic runs with a vanishing density of joins has every symbolic limit supported on a finite union of periodic orbits. All their signed means are rational, while **each** calibrated path has the same irrational signed mean. This rules out such families, including eventual periods. Isolated defects are not ruled out. Either physical material assignment under the simultaneous flip gives the same limiting rates.

For an explicit code, any length-$k$ block count is either $\lfloor kp\rfloor$ or $\lceil kp\rceil$ by balance and irrationality. In any finite factor with prefix counts $b_i$ starting at $b_0=0$, the numbers $b_i-ip$ consequently have range strictly less than one, by subtracting two prefixes. Taking their maximum as $\theta$ gives $b_i=\lfloor\theta+ip\rfloor$. Thus each calibrated block sequence lies in the orbit closure of the mechanical sequence with step $p$ and symbol $B$ at phase $[1-p,1)$. Conversely every finite mechanical word occurs with bounded gaps in every such coding. Its phase interval contains an open interval by right continuity, and finitely many backward translates cover the circle by irrational rotation and compactness. This remains true on taking limits. Therefore every mechanical coding has all its finite factors on calibrated paths and attains the optimum.

Put $\omega=(7+p)/(29+4p)=(3+t)/14$, $f=(1+t)/2$ and $\delta=1/(29+4p)$. In particular **$7\omega=1+f$**. The turn also counts plus-to-minus changes per cell, since there are 7 or 8 per block. Start the sign rotation at phase $f+s\delta$ for $0\le s<1$, using plus on $[0,f)$. Starting two cells later the rotation spells $A$ for $s<1-p$ and $B$ otherwise. After 29 or 33 steps respectively the original phase coordinate $s$ becomes $s+p$ modulo one. To verify the spelling, measure angles in units of $\delta$. The circumference, step and cut are $29+4p$, $7+p$ and $20+3p$. For each letter the verifier fixes its wrap count and checks both endpoints of the half-open $s$ interval at both endpoints of the certified $p$ interval. These inequalities are affine. The upper endpoint is excluded, allowing equality there. This proves the spelling throughout.

Irrationality of $\omega$ and the same open-interval argument give every phase of the rotation, including phase zero. This derives the original seven-step calibration by a different route. It also checks the conversion between the two-block alphabet and the actual sign alphabet. The elementary signs themselves are not a Sturmian sequence. For example both double plus and double minus occur. The block sequence is Sturmian.

## 8. What was independently checked

- The second route requires one ratio only. It gives an independent mathematical reason for irrationality, including the possibility of mixtures of periodic words. Replaying the old code alone would not have done this.
- The numerical details of the two original proof branches remain available. The slope and turn here lie inside the earlier bounds. [Regression tests](tests/test_audit_two.py) cross-check old outputs separately, test deliberate failures, and compare physical transfer calculations. The standalone script has no dependency on those tests.
- There is no formal proof-assistant verification. The upper polygon alone would only prove an upper bound. A near-periodic pattern or a long irrational-looking decimal alone could never decide the question. The graph reduction, balance argument and trace contradiction carry the necessity claim.
- The [priority screen](PRIORITY_TWO.md) treats the contribution of prior results separately. For the earlier finite misses, ties, counterexamples, port sensitivity and exploration failures see [the controls](README.md#where-the-claims-fail).

### A short direct check on the original disputed comparison

The [earlier proof](ALIGNMENT.md) relies on its circular-order lemma, which follows from the common polar rotation, inverse stretches, convex secant inequalities and the monotone inverse on directions. Its stationary optimum must use equality in the supporting norm at every step. The requirement matters because a very small probability of a bad window would otherwise be compatible with a numerical near-optimum.

For ratio 2, even the coarse bounds $0.24<\omega<0.243$ and $0.69<f<0.70$ suffice for the middle six signs near zero phase. Indices 1 and 2 are plus, 3 and 4 are minus, and 5 and 6 are plus again after one wrap. The former 528-cell hypothetical words therefore contain one of these cores at indices 260 through 267, zero based.

| Choices at the two cuts | Core | Exact construction, upper bound | Rounded control, upper bound |
|---|---|---:|---:|
| Both plus | +++--+++ | < 0.977522 | < 0.977521 |
| Both minus | -++--++- | < 0.999819 | < 0.999818 |
| Plus then minus | +++--++- | Inconclusive | Inconclusive |
| Minus then plus | -++--+++ | Inconclusive | Inconclusive |

These exact rational tests are in the regression suite. Both misaligned choices contract strictly. Neither mixed choice was eliminated by this test. The key contradiction in the original proof therefore follows even without its 528-letter gain estimate. Taking a tiny phase on the appropriate side of zero would give one forbidden core positive probability unless $7\omega=1+f$. The new graph proof in sections 4–7 additionally removes the need to assume any phase description at the outset.

The regression suite also compares squared normalized traces in physical coordinates at both wavelengths for 510 signed words of lengths 1 through 8 plus five longer cases, and directly checks the valuation formula on all 126 block words of lengths 1 through 6. These are consistency tests. The proof for arbitrarily long words uses the idempotent matrix argument. The phase-zero comparison samples four 256-cell windows, including one starting at index one billion. No billion-cell enumeration is claimed.
