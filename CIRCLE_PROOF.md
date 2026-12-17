# Verification and the rational-index obstruction

The main proof is in [CLASSIFICATION.md](CLASSIFICATION.md). All turns are in **half turns of the projective angle per optical cell**. Counts, bounds and the integer witnesses used below are available in [turns.csv](results/turns.csv) and [circle.json](results/circle.json). See also the [irrationality proof](ALIGNMENT.md). Run `python verify.py --proof-only` to regenerate and compare them. The inequalities and proofs in prose remain part of the trust base.

## 1. The global slope comparison

For $s=\pm1$ let $V_s=\exp(h(\mu s-\beta))U_s$. On a closed interval of $r$, [slope.py](slope.py) encloses each entry directly as a signed exponential divided by $\sqrt2$. For positive $s$ the exponential powers of $a=\sqrt r$ are $\mu s-\beta-1,\mu s-\beta,\mu s-\beta+1$ for the first diagonal, off-diagonals and second diagonal. The signs of the added ones reverse for negative $s$. Division of the exponent by two followed by squaring stays in the verified exponential range. Integer arithmetic, rectangle enclosures and all edge half-planes check that **both entire families** preserve a common polygon on each subinterval. Midpoint iteration only proposes vertices. No conclusion follows from a failed proposal.

Use trial slopes 0.35 through 6, 0.10 from 6 to 8, and zero afterwards. Write $\beta=(1+\mu)T$. A successful enclosure gives $J(\mu)/(1+\mu)\le T$. Cap $T$ at 0.499 through 6 and 0.599 afterwards, and also keep it strictly below a lower bound on $J(0.7)/1.7$. That lower bound uses the better certified lower estimate from the single plus and the four-plus one-minus word. Their absolute traces are increasing functions of $r$. A lower bound for the trace at the left endpoint and an upper bound for $h$ at the right give the spectral estimate. A zero spectral log is always safe. The minimum of $J(\mu)/(1+\mu)$ lies strictly to the left of 0.7 because this expression is a convex support function in the coordinate $\mu/(1+\mu)$ evaluated along a line. The replay checks adjacency on **160** intervals from 1.8 to 10. These endpoints contain both thresholds strictly.

For the second barrier, let $L,H,V$ denote log spectral radii of the words $+++--$, $++++-$ and $+++++--$. With $z=(a+1/a)/\sqrt2$ and $d=r+1/r$, their absolute traces on $[6,10]$ are $z(d-1),zd/2,zd(d-3)/2$. All increase. [parity.py](parity.py) checks the trace polynomials before determinant normalization by evaluation at eight distinct integers, sufficient for degree at most seven. Direct evaluation of the positive eigenvalue from trace magnitude on 64 adjacent intervals of width $1/16$ proves
$$
5V>3L+4H .
$$
Indeed use the left endpoint for $V$ and right endpoint for $L,H$. The seven-sign short coordinate $3/7$ is the combination of $1/5,3/5$ with weights $3/7,4/7$. This contradicts a common upper supporting line through the two five-sign points. Their counts 3 and 4 are both required if $\omega=1/5$ because $2/3<f<4/5$. The comparison excludes this turn on the part of the intermediate regime above 6.

## 2. No single optimal period at any rational index ratio in the open regime

This conclusion uses the analytic classification and a separate arithmetic argument. Suppose a periodically repeated physical word attains the optimum. Use an even physical period, doubling if necessary, to recover periodic signs. Its frequency law must equal the uniform-phase law of the theorem. An irrational coding cannot have finite orbit support. At a rational turn, a mixture of two different primitive cycles is not the orbit law of one periodic sequence. Thus the signs must be repetitions of a single $C(m,n,k)$ up to shift and global exchange. This code is primitive since a nonempty proper contiguous interval in a cyclic group has no nontrivial translation symmetry. Here $k=nf$ is an integer, and $j=n-k$ is strictly greater than $m$ since $\omega<1-f$. Both coordinates equal $t$.

For the rest of the proof use $r$ itself as the variable. The matrices before division by $\sqrt{2r}$ are
$$
A=\begin{pmatrix}1&-r\\1&r\end{pmatrix},\qquad
B=\begin{pmatrix}r&-r\\1&1\end{pmatrix}
$$
in the signed integer convention of the earlier proof, now allowing rational entries. Balance of exponents forces the trace of their length-$n$ product to be
$$
\pm 2^{n/2}(r^k+r^j).
$$
For rational $r$ this is impossible at odd $n$, since the left side is rational and the right side irrational.

The code has $m$ cyclic plus runs of lengths $i\ge2$, each followed by a minus run of length $b\ge1$. Conjugate by $D=\left(\begin{smallmatrix}0&r\\1&-1\end{smallmatrix}\right)$, using the inverse on the left. The conjugates are
$$
X=\begin{pmatrix}r-1&2\\-1&2\end{pmatrix},\qquad
Y=\begin{pmatrix}0&2r\\-1&r+1\end{pmatrix},\quad
M_{i,b}=\frac{Y^bX^i}{2r}
=Y^{b-1}\begin{pmatrix}-r-1&2\\-r&0\end{pmatrix}X^{i-2}.
$$
These are polynomial matrices over the integers. At $r=0$ each $M_{i,b}$ is the column $e_1$ times $(-1,2)$ for $b=1$, or $-e_2$ times $(-1,2)$ for $b\ge2$. If $e$ is the number of minus runs with length at least two, the absolute constant coefficient of the trace of the product of the $M$ matrices is therefore $2^e$. Meanwhile the required trace after division by $(2r)^m$ is
$$
\pm 2^{n/2-m}(r^{k-m}+r^{j-m}).
$$
Its constant term is zero. The rational root theorem forces the numerator of $r=p/q>1$ in lowest terms to divide $2^e$ at even $n$. It must be even, and the denominator odd.

Here is a contradiction using division only by powers of two and odd denominators. Set $E=\operatorname{diag}(1,2)$ and $N_{i,b}=M_{i,b}E^{-1}$. This is integral over rational numbers with odd denominator. The right recursion for $N$ uses $EXE^{-1}=\left(\begin{smallmatrix}r-1&1\\-2&2\end{smallmatrix}\right)$. For even numerator $r$, $N_{i,1}$ reduces modulo two to $e_1(1,1)$, using the base matrix and this recursion. Left multiplication by $Y$ gives $e_2(1,1)$ modulo two for every $b\ge2$. Its first row is divisible by four because $Y$ has first row $(0,2r)$. By cyclicity the product trace of the $M$ matrices is the product trace of $EN_{i,b}$. Divide each of these latter factors for $b\ge2$ by two. The resulting factors reduce modulo two to $e_1(1,1)$ for $b=1$ and $e_2(1,1)$ otherwise. Their product has odd trace.

Thus the left side has exactly $e$ factors of two. The proposed right side has at least $n/2-m+j-m>e$ since $m<n/4$ and $j-m\ge e$. This proves the claim. The same constant-term argument shows any possible exceptional real ratio is algebraic, squaring the trace equation at odd $n$. Section 5 gives examples where the exception occurs. This obstruction does not forbid two different periodic components with strictly unequal individual rates.

## 3. Certifying the turn

### General converging enclosures

For any fixed length $l\ge2$, a factor of the circle rule is a contiguous set of plus slots in the circular order of $0,\omega,\ldots,(l-1)\omega$. It suffices to split the turn interval at fractions of denominator less than $l$ and enumerate contiguous selections on each open piece. Factors at a rational boundary with positive phase probability also occur by a small perturbation, since a phase off the finitely many cuts can be used. [rotation.py](rotation.py) overcovers the interval through $1/2$. This takes $O(l^4)$ word candidates before deduplication, counting also the start and length of the plus interval.

For each such window, take its signed mean $x$, an upper bound $y=\log\|U(w)\|_F/(lh)$, its horizontal-ray floor advance $b$, and its count $c$ of internal plus-to-minus boundaries. Same-count bins retain the largest squared Frobenius norm exactly using integer matrices. If the product in the integer representation has entries $A,B,C,D$, the squared Frobenius norm in the original coordinates is
$$
\frac{pq(A^2+D^2)+q^2 B^2+p^2 C^2}{pq(2pq)^l}.
$$
The hull of the upper $(x,y)$ values bounds $t$ by the maximum smaller coordinate $U_l$. Select a dual weight $a\in[0,1]$ with $z=ax+(1-a)y\le U_l$ on all windows. The stationary optimal law gives a distribution on these windows satisfying $\mathbb E z\ge t\ge L_l$, where $L_l$ is a lower bound from the trace selector. Its mean turn is within $[-1/l,2/l]$ of $\mathbb E b/l$ by degree one and monotonicity of the entire product. It also equals $\mathbb E c/(l-1)$ exactly. Bound these means by linear optimization with one inequality in addition to total mass. Each extreme value requires a single point or a mixture of two on the cut, checked by rational arithmetic.

These enclosures converge as window size and lower search cutoff both grow in exact arithmetic. To see this, take any subsequential limits of the finite distributions. Represent each retained bin by an actual maximizing word in it with a top input singular vector. The Frobenius and operator log rates differ by at most $\log\sqrt2/(lh)$. The empirical lifts of these paths yield stationary laws in the limit, so $U_l$ tends to $t$. It remains to justify the dual argument with the reduced word list. For **every** trial slope $0\le\mu\le0.7$, the same two-switch lemma applies. Every stationary law maximizing that weighted growth is supported on the circle language, allowing the arc length to vary. The endpoint turns zero and one half also give factors in the list. Thus the window support at $a=\mu/(1+\mu)$ bounds the full stationary support from above. At $a=7/17$ it exceeds $t$ strictly by section 1. At a true minimizing weight the window support tends to $t$ by the same empirical-limit argument. Convexity therefore places the minimizing finite dual strictly below $7/17$ for all sufficiently large windows. Every limiting dual consequently supports the full stationary optimum.

For either extreme of the angular projection, any subsequential empirical limit has mean weighted gain at least $t$ in that limiting dual, by the cut at $L_l$. It therefore maximizes that dual. Even if its signed mean differs from $t$, the two-switch proof gives the same unique winding as the balanced optimal law for the dual. The floor bounds shrink to this winding. The extra boundary-count intersection cannot remove the true turn. This proves convergence without assuming that a representative word maximizes each individual window. The 96-bit implementation can run out of precision and memory. It is intended for finite certificates, with precision to be increased if taking mathematical limits.

### Narrow bounds for the ten prior near-optimal pairs

[angular.py](angular.py) rechecks the existing integer polygon and outward weighted maps for each ratio. Let $\mu,\beta$ be the slope and relaxed intercept of that polygon. In its norm the mean one-step negative log gain of an optimal path, with natural logarithms, is $s=h(\beta-(1+\mu)t)\ge0$. If a word $w$ has polygon operator norm at most $1-d$ with $d>0$, its stationary probability is at most $|w|s/d$. This follows by integrating the nonnegative loss of the entire window and using $-\log(1-d)\ge d$. The operator test maximizes each transformed supporting functional over polygon vertices. A local maximum among neighboring vertices is global for a linear functional on a convex polygon. A common positive scalar is rounded upward. Certified gaps are rounded down.

For each tested word fix one set of integer lifts $b_i$ of the phase conditions. At position $i$, require
$$
\theta+i\omega\in[b_i,b_i+f_{\min})\ \text{for plus},\qquad
\theta+i\omega\in[b_i+f_{\max},b_i+1)\ \text{for minus}.
$$
These smaller intervals work simultaneously for every permitted $f$. At $i=0$ we use $b_0=0$. The intersection has length above the probability cap whenever every shifted upper endpoint exceeds every shifted lower endpoint by more than the cap. This removes one open interval of $\omega$ by rational comparisons. Testing a subset of words and one lift each is safe, at the cost of weaker exclusions. The surviving closed intervals, loss ticks and both Farey parents are saved in [circle.json](results/circle.json).

A rational strictly between $a/b$ and $c/d$ with $bc-ad=1$ has denominator at least $b+d$ in lowest terms. The saved witnesses verify that both parents strictly enclose the survivor and that their mediant lies inside. No reliance on rounded decimals, the search for the mediant, or rationality of the true turn is needed. For instance, at $r=2$ the denominator is at least 9,288,394 **if rational**. This would be the common signed length of the two required primitive components. This preliminary test alone does not prove irrationality. The tighter [alignment proof](ALIGNMENT.md) uses the preliminary intervals to exclude all rational turns at these ten ratios. The table of turns reports the final bounds. The JSON retains both stages.

All ten previously bracketed pairs have distinct component turns. A mixture with positive weights on two different turns cannot be exactly optimal. At an exact optimum both components would have to maximize the same weighted objective, so they would have the same turn. The previous upper and lower bounds still hold. Strict suboptimality can be proved without resolving the gap in decimal digits.

## 4. Further exact rational-turn examples

[plateaus.py](plateaus.py) uses the same invariant polygon test as [the earlier interval proof](REPLACEMENTS.md). For $C(m,n,k)$ and $C(m,n,k+1)$ let $L,H$ be the respective natural log spectral radii. The log multipliers for plus and minus are
$$
X=((n-k-1)L-(n-k)H)/n,\qquad Y=(kH-(k+1)L)/n.
$$
Thus each weighted cycle closes up to sign. Check the sign of every entry after multiplication by $(-1)^m$, positive dominance, positive slope and diagonal bracketing. An exact eigenline turn at the left endpoint remains constant by continuity of the expanding line and its integer winding. The relative polygon scales were selected during exploration. Jet enclosures verify every edge, all alternative branches, and the strictly positive junction on each closed interval.

| Index ratio | Turn | Plus counts | Verification cells |
|---|---|---|---:|
| 3.2 through 3.4 | 2/9 | 6, 7 | 133 |
| 3.7 | 3/14 | 9, 10 | 1 |
| 3.9 through 4.7 | 1/5 | 3, 4 | 78 |
| 5.4 through 5.7 | 1/6 | 4, 5 | 49 |
| 8.2 | 1/9 | 6, 7 | 1 |

These selected intervals are sufficient ranges, with no claim that their endpoints are maximal. The second continuous band contains the earlier [4,4.5] certificate. The exploratory search tried the best bracketing point from a restricted rotation scan through denominator 31 at 75 tenths from 2.4 through 9.8. Only 18 of those 75 attempts gave a direct two-cycle certificate with the trial scales. The other 57 were inconclusive. The mathematical classification uses the unrestricted limit, and does not infer the winners from that scan.

## 5. Algebraic exceptions with one optimal period

An especially short example is the unique root in $(7,8)$ of
$$
r^6-7r^5-r^4-2r^3-r^2-7r+1=0,
$$
approximately $7.1832480220816540866$. Uniqueness follows on writing $z=r+1/r$, dividing by $r^3$, and observing that $z^3-7z^2-4z+12$ increases for $z>7$. The repeated signed word $++++++--$ translates to **HLHLHLLH**. Its short mean is $1/2$. Its signed integer trace equals $-16(r^6+r^2)$ at the root, giving a long mean of $1/2$ as well. For the upper bound use $\mu=17/100$ and $\beta=(1+\mu)/2$. Both weighted matrices preserve the convex hull of the eight successive images of the leading eigenvector and their negatives. The other image at each vertex is strictly interior. This certifies the optimum against every word and every length in the limiting problem. The printed finite decimal is rational and does not have this equality.

[singles.py](singles.py) certifies [14 distinct algebraic ratios](results/singles.json), including this one. For each proposed $(m,n,k)$ it brackets a zero of the exact squared trace equation from section 2 using integer bisection. The trace sign is checked separately. On the entire enclosure the derivative of
$$
(-1)^m\operatorname{tr}U(w)-a^{2k-n}-a^{n-2k}
$$
is positive by interval differentiation, and the trace magnitude exceeds two. Thus the sign-correct crossing exists and is unique in the interval. The unit leading vector uses the prescribed eigenvalue $(-1)^m a^{2k-n}$ at the root. Its successive images under the weighted maps close algebraically at that root. The edge tests are strict on the entire box, using the same vector formula even away from the root. No closure away from the root is assumed.

A separate interpreter uses 192-bit dyadic endpoints for the final checks. The exponential and logarithm series still have their explicit tail bounds, which may dominate the dyadic rounding. The bounds in this file use denominator $2^{192}$ for the index endpoints, unlike the other saved files. The polynomial identity for the eight-cell example uses nine exact evaluations for degree at most eight. Physical periods, signed periods, slopes, intervals and exact normalized rates are all retained.

These 14 cases were deliberately selected by looking for equality of the two rates through signed length 45 and screening approximate supporting slopes. The first 96-bit trial slopes gave 10 certificates and four inconclusive polygons at lengths 37, 39 and twice at 41. Refining the slopes and increasing precision certified all 14. The search does not count all possible algebraic exceptions, even below that length. Only the marked roots are certified by these tests.
