# Designs beyond the first transition

See [the model](PROOF.md) and [the critical ratio and onset law](TRANSITION.md). This document gives an exact characterization for all contrasts, several closed solutions, and rigorous numerical intervals where a particular pair is only near-optimal.

The [rotation classification](CLASSIFICATION.md) sharpens these results. The ten pairs with a nonzero certified gap bound below 10⁻¹⁷ have different component turns and are now proved strictly suboptimal. Their earlier numerical bounds remain valid. The [local comparison](ALIGNMENT.md) proves that all ten of these ratios require aperiodic optima.

## 1. A two-run formula for any contrast

For a nonempty signed word $w$ of length $n$ define its **periodic** point
$$
p(w)=\left(\frac{|d(w)|}{n},\,\frac{\log\rho(U(w))}{nh}\right).
$$
Here $\rho$ is the spectral radius. For finite stacks the second coordinate would use the largest singular value. Choose the global sign of each word to make $d\ge0$.

**Theorem.** For every $r>1$ the normalized optimal limiting rate exists and equals
$$
t(r)=\sup_{u,v}\ \max_{0\le\theta\le1}
\min_{j=1,2}\big(\theta p_j(u)+(1-\theta)p_j(v)\big).
$$
Thus two long runs of periods suffice to any desired accuracy. Period lengths may grow without bound as the requested gap shrinks. The fraction $\theta$ measures **cells** allocated to the first run. Different period lengths generally require a different ratio of repeat counts.

**Lower bound.** Repeat the two sign words in runs with lengths approaching the indicated fractions, using even numbers of repetitions if needed. For a fixed hyperbolic product, powers divided by the signed leading eigenvalue to that power converge to a rank-one projector. If the second projector times the first is nonzero, the log norm of the concatenation differs from the sum of the two log spectral growths by $O(1)$. If either has spectral radius one, its powers and their inverses have at most polynomial norm growth, so the loss is at most $O(\log N)$. The short exponent adds exactly because the sums have the same sign.

Cancellation of two hyperbolic leading directions can always be avoided. For arbitrary real unit vectors $x,y$, one of $B=I,U_+,U_-$ satisfies
$$
|y^T Bx|\ge c=1/[\sqrt2(1+a)].
$$
Indeed the determinants $[x,U_\pm x]$ are $(1\pm 2S x_1x_2)/\sqrt2$, so at least one has magnitude $\ge1/\sqrt2$. Express $y$ in the basis $x,U_sx$ for this sign. The coefficients have absolute values at most $\sqrt2 a,\sqrt2$, since $\|U_s\|_2\le a$. Indeed, if $\sigma\ge1$ is its top singular value, $\sigma^2+\sigma^{-2}=\|U_s\|_F^2=(a^2+2+a^{-2})/2\le a^2+a^{-2}$. This also covers hyperbolic generators, for which conjugacy to a rotation would be false. Take the inner product with $y$ to get the claim. Apply it to the outgoing and incoming rank-one directions, inserting at most one sign. Rounding the repetitions and padding to any requested length cost only bounded amounts for fixed periods.

Alternatively choose a cyclic phase with nonzero overlap. For a period containing both signs the leading lines of its cyclic shifts cannot all coincide. Each next line is the image by the shifted letter. A common line would be invariant under both $U_+$ and $U_-$, impossible since their difference is diagonal with distinct entries and neither preserves a coordinate axis. The same argument applies to the left lines by reversing and transposing. If both periods are constant, use the same positive sign for each. The code checks the actual junction, using the weak condition that the projector product has a nonzero entry. The designs in the table require no extra bridge.

**Upper bound and approximation error.** Split an arbitrary long word into consecutive chunks of length $n$, leaving a remainder shorter than $n$. The absolute short sum and log norm are subadditive. Therefore the limsup is bounded by the maximum of the smaller coordinate on the convex hull of the length-$n$ finite points. In two dimensions this maximum is attained at a vertex or on a boundary segment. It suffices to keep only the best second coordinate at each first coordinate.

A chunk product $M$ with largest singular value $s$ has a rank-one leading term plus a remainder of norm $1/s$. Close the leading term by choosing $B$ as above. Then $|\operatorname{tr}(BM)|\ge cs-a/s$, since $\|B\|\le a$ and the remainder is rank one. If $s^2\ge 2a/c$, the spectral radius is at least $cs/4$. Otherwise $\rho(BM)\ge1\ge cs/4$, using $ac<1$. A period of length $n$ or $n+1$ thus loses at most $2/(n+1)$ in the short coordinate and $(1+\log(4/c)/h)/(n+1)$ in the long coordinate, since $\log s\le nh$. Take the same convex proportions after closing. Both errors vanish. This proves equality, including existence of the limit by the lower bound for all large lengths.

[design.py](design.py) implements a general version for rational $r=p/q$. It keeps integer first columns at each signed sum, replacing the set by its convex hull after every step. Linear maps preserve convex combinations. A convex squared length attains a maximum at some vertex, so the pruning is exact for that objective. After conjugating back, the squared column length of $(x,y)$ is $(qx^2+py^2)/(q(2pq)^n)$. A global sign change exchanges the two column lengths. If $m$ is the largest column norm at given $|d|$, $m\le s_{\max}\le\sqrt2 m$. Use the upper value in the upper hull. Try all three closings of a word attaining $m$ for the lower hull. Relative to the preceding argument the upper and lower hulls are separated by at most
$$
\max\left(\frac{2}{n+1},\ \frac{1+\log(4/c)/h}{n+1}+\frac{\log\sqrt2}{nh}\right)
$$
before outward numerical rounding. This bound can be loose. For example at ratio 2, lengths 30, 100 and 200 give approximately [0.3589, 0.4255], [0.3893, 0.4007], [0.3899, 0.3953] with outward rounding. The specialized certificates below give much tighter bounds. Increasing $n$ need not improve every individual result. The algorithm is a convergence proof, with no polynomial complexity claim. The implementation uses 96-bit fractional precision and can fail to resolve tiny quantities.

## 2. Exact and approximate fronts from two cycles

For signed periods with points $(x,y)$ and $(X,Y)$ with $x<y$, $X>Y$, $X>x$ and $y>Y$, put
$$
\mu=\frac{y-Y}{X-x},\quad \beta=y+\mu x,\quad
t_{\rm pair}=\frac{\beta}{1+\mu},\quad
\theta=\frac{X-Y}{(X-Y)+(y-x)}.
$$
The preceding construction proves $t\ge t_{\rm pair}$. Weight each matrix by $\exp(h(\mu s-\beta))$, $s=\pm1$. Any bounded, centrally symmetric, invariant convex set with nonempty interior gives $y+\mu x\le\beta$ asymptotically for **every** word, hence $t=t_{\rm pair}$. More precisely, the finite long log norm plus $\mu$ times the short exponent is at most $Nh\beta+O(1)$. At fixed $d<0$ first flip all signs.

### Exact examples

Define $R=(+++--)$, $T=(++++-)$, $Q=(+++-)$, $P=(++--)$ and $W(i,j)=Q^i R P^j$. These are signs, with $R$ here denoting a word. Each entry describes two long runs. Use the cell fractions from the formula above. Rates and fractions in this table are rounded for display.

| Ratio | First period | Second period | First share | Optimal $t$ |
|---:|---|---|---:|---:|
| 1.987 | W(6,2) | W(7,1) | 0.288539 | 0.389808717 |
| 1.997 | W(5,2) | W(6,1) | 0.065995 | 0.389939708 |
| 2.198 | W(5,1) | W(6,0) | 0.812048 | 0.392272569 |
| 2.215 | W(4,1) | W(5,0) | 0.594059 | 0.392475271 |
| 2.25 | W(3,1) | W(4,0) | 0.373830 | 0.392968604 |
| 2.35 | W(2,1) | W(3,0) | 0.145146 | 0.394688759 |
| 4 | R | T | 0.449540 | 0.420183933 |
| 4.5 | R | T | 0.425540 | 0.429783833 |

**The same R,T pair is exact throughout $4\le r\le4.5$.** The endpoint rows are included in that interval. There is no interpolation claim for the six isolated ratios.

[post.py](post.py) starts with a unit leading eigenvector for each cycle and multiplies the second by a rational scale from [transition.py](transition.py). Follow the prescribed signs, retaining each point and its negative. Each orbit closes up to sign because its spectral radius after weighting is exactly one by definition of $\mu,\beta$. Eigenvectors are obtained from integer products using the signed real eigenvalue of greater magnitude. Check that all vertices support a strictly convex polygon containing zero, and that every alternative image is strictly inside every supporting edge. The order suggested by interval centers has no proof role until all inequalities are verified. At these contrasts no single repeating physical period attains the optimum. The argument of [the first proof](PROOF.md#3-why-repeating-a-fixed-word-loses) applies since the two cycles have strictly unequal coordinates and all deviations are strict.

For the whole interval [band.py](band.py) constructs the same proof on 33 adjacent closed subintervals in **r**. Let $L,H$ be the natural logs of the positive spectral radii for $R,T$. The log multipliers for plus and minus are $X=(L-2H)/5$ and $Y=-H-4X$ since $3X+2Y=-L$, $4X+Y=-H$. The second unit vector is scaled by $6/5+(r-4)/20$. The negative traces, real eigenvalues, $e^L>e^H>1$, $e^L>a$, $e^H<a^3$ verify the sign, slope and bracketing conditions. Direct interval arithmetic and midpoint values plus first derivative enclosures check the geometry. The two physical periods are **HLHHLLHLLH** and **HLHLLLHLHH**, respectively. Allocate the computed fraction of cells to the first. Both negated cycle matrices have strictly positive entries throughout the band, as checked on the same intervals. Their positive leading directions and left eigenvectors give a nonzero junction, so no bridge is needed.

### Ten narrower numerical intervals without an exact pair claim

[designs.csv](results/designs.csv) gives the bounds, cell allocations and complete physical periods. For each of ten other selected ratios the exact optimum is bracketed to width less than $10^{-17}$ in $t$. Each chosen pair gives a lower bound. Increase the supporting intercept by $10^{-17}$ and verify a common polygon for the new weights. This leaves a **nonzero** gap in the certificate. It does not certify that the named periods attain the supremum. The file stores the two extremities of an outward decimal enclosure, which includes decimal rounding. An odd-length sign period must be doubled in **sign space** before translating to repeated physical letters.

The upper test uses the integer representatives from the first proof. Round each entire positive scalar factor divided by $\sqrt{2pq}$ upward to a multiple of $2^{-96}$. The exact image is on the line segment from zero to this outer image. Starting from a diamond and iterating a rounded hull only proposes candidate vertices. A separate check uses every proposed vertex, both integer maps and every edge, without rounding the mapped coordinates. Strict inward tests, a convex hull check and strict inclusion of the origin are required. All integer vertices and the two supporting parameters are in [transition.json](results/transition.json). The exponential uses 20 Taylor terms after division by 16, a tail no larger than the last term, four squarings and a reciprocal for negative arguments. Logarithms use the original bounded positive series.

**Failed simplifications.** Mixing adjacent patterns can help or hurt even with both run fractions reoptimized.

- At $r=2$, put $A'=W(5,1)$ and $B'=W(6,1)$. The best two-run interpolation of these alone gives 0.389980009232156… . Three rounds of replacing a bracketing member by the concatenation produce $A'B'B'$ and $A'B'B'B'$, lengths 95 and 128 in signs. Every round strictly improves, even the last one by only about $1.65\times10^{-17}$. The resulting allocation is about 56.022% of cells in the first run. The verified optimum lies in [0.389980011614368031, 0.389980011614368039]. The previous 138-cell witness at 0.38919968 remains valid and suboptimal.
- At 2.25, replacing the first of the exact pair $A',B'$ **for that ratio** by $A'B'$ decreases the optimized interpolation from approximately 0.392968604040 to 0.392957579016 . This refutes a universal preference for mixing. At 1.818, long runs of W(29,8) and W(30,8) reach at least 0.388286634972010926, improving on the earlier 922-cell witness. The old example was a counterexample to extrapolation and never an upper bound.
- The unrefined pairs at 1.85, 1.9 and 2 and the two-step pair at 2 failed to close in exploratory hull runs at the tighter intercept. The strict lower-bound improvements in the saved histories give a mathematical reason for those failures. A timeout alone would prove nothing. Equalities in the final eight rational cases and the ten narrow brackets were sought deliberately. The ratios are selected examples, not a random sample or a classification of the intervening ranges.

## 3. A second exact boundary at large contrast

**Theorem.** The constant positive sign period, physically alternating HL, is optimal exactly when
$$
r\ge r_\infty=5+2\sqrt6=9.89897948556\ldots .
$$
There the optimum is $t=\operatorname{arcosh}(C/\sqrt2)/h$. The normalized short rate is one, so only the longer wavelength is limiting.

For $C\le\sqrt2$ the single-letter spectral radius is one and the old grouped construction already has strictly positive rate. Otherwise put $\rho=e^{\operatorname{arcosh}(C/\sqrt2)}>1$ and let $\Pi_\pm=(U_\pm-\rho^{-1}I)/(\rho-\rho^{-1})$. Each is a rank-one projector. Since $\operatorname{tr}(U_+U_-)=0$,
$$
\kappa=\operatorname{tr}(\Pi_+\Pi_-)=-\frac{2}{(\rho-\rho^{-1})^2}
=-\frac1{C^2-2}.
$$
If $C^2\ge3$, then $|\kappa|\le1$. Expand each $U_s/\rho$ as $\rho^{-2} I+(1-\rho^{-2})\Pi_s$. All projector words have bounded norm, since consecutive duplicates collapse and every alternating triple reduces to $\kappa$ times a single projector. Convex combinations retain that bound. Hence every long-wavelength exponent per cell is at most $\log\rho$, and a constant sign attains it. The condition $C\ge\sqrt3$ is exactly $a\ge\sqrt3+\sqrt2$.

If $2<C^2<3$, normalized products of long equal runs of plus and minus converge to a product of projectors with spectral radius $|\kappa|>1$. Some finite run pair therefore has a strictly higher long rate than the single-letter word. Mix a small cell fraction of it into the single-letter construction. Since $\log\rho<h$, the short rate still has slack. Section 1 gives strict improvement. This establishes necessity as well as sufficiency. These large index ratios are mathematical regimes of the model, with no claim about feasibility of particular materials.
