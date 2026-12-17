# Proving aperiodicity at ten explicit rational contrasts

This proof uses the [rotation classification](CLASSIFICATION.md), the [rational-index obstruction](CIRCLE_PROOF.md#2-no-single-optimal-period-at-any-rational-index-ratio-in-the-open-regime) and the earlier narrow rate bounds. It does not infer irrationality from a numerical estimate. The certificate excludes two finite blocks from any maximizing trajectory. Either block would have positive probability if the cuts of the circle failed to line up exactly after a prescribed number of steps.

## 1. Result

Write $f=(1+t)/2$. At each of the ten ratios in the table we have the **exact identity**
$$
d\omega=j+f.
$$
Both $\omega$ and $t$ are irrational there. Every phase of the circle code attains the optimum. No fixed finite collection of periodic words assembled in long runs with a vanishing density of joins can do so. The result allows finite truncations and repetitions that approach the optimum with growing period.

| H/L | d | j | Certified phase-zero prefix in cells |
|---|---:|---:|---:|
| 1.817622661 | 79 | 19 | 1,740,816,653 |
| 1.817623 | 59 | 14 | 4,114,026,500 |
| 1.81763 | 47 | 11 | 4,695,192,153 |
| 1.818 | 35 | 8 | 3,670,777,842 |
| 1.825 | 23 | 5 | 2,066,596,231 |
| 1.85 | 15 | 3 | 756,115,858 |
| 1.9 | 11 | 2 | 1,418,844,722 |
| 2 | 7 | 1 | 1,276,389,723 |
| 2.1 | 7 | 1 | 856,140,136 |
| 2.5 | 3 | 0 | 659,247,562 |

These are the same ten ratios as the earlier near-optimal pairs. The table reuses their rate certificates. The prefix lengths express how far the signs are determined by the current precision. They are neither fabrication recommendations nor periods. A finite prefix need not be a winner at its own length.

## 2. From an approximate turn to an exact identity

At each selected ratio [angular.py](angular.py) first gives a closed preliminary interval $[l,u]$ for $\omega$ by the [cylinder-loss argument](CIRCLE_PROOF.md#narrow-bounds-for-the-ten-prior-near-optimal-pairs). Use the previous rate bounds to get $f_-\le f\le f_+$. Pick $d=4j+3$ where $j$ is the minus-pair repetition count in the exploratory packet design. The guess is tested independently of the reason for choosing it.

Consider indices $-260,\ldots,d+260$ on the circle, with the phase at index zero near zero. Verify $0<dl-j\le du-j<1$. For each index $i$ except 0 and $d$, the closed range of $i[l,u]$ lies strictly inside one of
$$
(b,b+f_-),\quad (b+f_+,b+1)
$$
for some integer $b$ depending on $i$. Thus all these other signs are fixed in a neighborhood of phase zero. The two undecided signs occur exactly $d$ cells apart. If $d\omega-j<f$, a positive interval of small **positive** phases produces **++** at the two positions. If $d\omega-j>f$, small **negative** phases produce **−−**. These conclusions need no lower bound on the length of that positive interval.

In each case we prove the resulting block impossible by replacing just those two letters by **−+**. A block of positive phase probability would have to occur on a path preserving the weighted norm at every step. The next comparison excludes even one occurrence on any such path. Both strict inequalities being impossible proves equality.

## 3. A comparison independent of the unknown norm

Let $\mu$ be any minimizing slope, $J=(1+\mu)t$. For the earlier two periodic points $(x,y),(X,Y)$ with $x<t<X$, their supporting inequalities give
$$
(y-t)/(t-x)\le\mu\le(t-Y)/(X-t).
$$
The previous pairs give bounds here even though they fall strictly short of optimality. We do not set $\mu$ equal to their approximate slope.

In original orthonormal coordinates take the extremal norm $B_0$ of the classification. Its eccentricity, the maximum over unit vectors divided by the minimum, is bounded explicitly. For any unit $v$, one of $U_\pm v$ spans with $v$ a parallelogram of area at least $1/\sqrt2$ by the [closing lemma](REPLACEMENTS.md#1-a-two-run-formula-for-any-contrast). Express any other unit vector in this basis. The coefficients are bounded by $\sqrt2 a$ and $\sqrt2$ respectively, since $\|U_s\|_2\le a=\sqrt r$. As $B_0(U_s v)\le a^{J-\mu s} B_0(v)$, the eccentricity is at most $\sqrt2(a+a^{J+\mu})$.

Passing to the integer representatives conjugates by $\operatorname{diag}(a,1)$ and multiplies the eccentricity bound by at most $a$. Now $a<4$, $a^2\le10$ and $J+\mu<1.7\cdot0.6+0.7<2$. Hence **100** bounds the resulting eccentricity. Denote the transported norm by $B$. Its induced operator norm and the Euclidean operator norm each bound the other with factor $K=100$.

Let $A$ be the source block's integer product, $D$ the replacement's. Choose an entry $i$ with $|A_i|=\max|A_s|$ and set
$$
c=D_i/A_i,\qquad e=\max_s |D_s-cA_s|/|A_i|.
$$
The indices here run over the four matrix entries. If the source occurs on a maximizing path, its normalized weighted matrix $\alpha A$ has $B$-operator norm one. In particular $\alpha |A_i|\le K$. The replacement has the same length, hence its weighted matrix is $\alpha g D$ with $g=\exp(h\mu\Delta)$, where $\Delta$ is the change in sign sum. The reverse triangle inequality gives
$$
\|\alpha g D\|_B\ge g(c-2K^2 e).
$$
Indeed the Euclidean operator norm of a two-by-two matrix is at most twice its maximum absolute entry. The right hand side is **strictly greater than one** for both source blocks at all ten ratios. This contradicts nonexpansion of all weighted products.

[alignment.py](alignment.py) computes $c,e$ by exact integer cross products and encloses the weight over the entire supporting-slope interval. The [stored certificates](results/circle.json) give the context, slope interval and lower bounds on excess above one in units of $2^{-96}$. The smallest certified excess is above $1.5\times10^{-13}$, at 1.817622661 for the two minus signs. At ratio 2 both excesses exceed $0.00018$. These are bounds on the hypothetical weighted replacement under the calibration assumption, not reflectance improvements.

## 4. Why this forces irrationality

If $\omega=m/n$ in lowest terms, $nf=dm-jn$ would be an integer. The classification would give an optimal single period. All ten contrasts are rational, so the arithmetic obstruction excludes this possibility. Thus $\omega$ is irrational and so is $t=2d\omega-2j-1$.

The strict signs, slope bounds and comparisons persist in some open neighborhood of each listed contrast. Indeed $t,\omega$ are continuous, the two comparison periods stay hyperbolic and their bracketing inequalities persist, and the finite matrix comparisons can use the very same entry $i$ by continuity. If that entry ceases to be largest the argument still works since $\alpha|A_i|\le K$ for every entry. Consequently the identity persists locally. Every rational index ratio in that neighborhood requires an irrational turn. A rational turn there would require an algebraic exceptional contrast. No numerical interval endpoints for those neighborhoods are claimed, and we have not proved this form of alignment for every irrational turn.

## 5. Reading the optimal physical coating

For phase zero, use a plus at zero-based index $i$ exactly when
$$
\lfloor i\omega\rfloor-\lfloor(i-d)\omega\rfloor=j+1.
$$
This is the identity for the carry in subtracting $d\omega=j+f$. It also handles both boundaries of the half-open arc. For example, at $r=2$ we have $\omega=(3+t)/14$ with
$$
0.242141429401026287945\ \le\ \omega\ \le\ 0.242141429401026288497.
$$
The exact enclosure stored as fractions is used for calculations. The [Farey argument](CIRCLE_PROOF.md#narrow-bounds-for-the-ten-prior-near-optimal-pairs) finds the lowest denominator of a rational in the exact closed interval, call it $Q$. Every floor at a nonzero index of absolute value less than $Q$ is constant throughout that interval. Since $d<Q$, this determines the first $Q$ signs. It certifies a prefix by two rational comparisons and an integer determinant without enumerating billions of layers.

Run `python aperiodic.py 2 1 64` for the first 64 physical cells. Add `--start 1000000000` for a later slice. The sign conversion respects the absolute parity of the index. The generator reads the saved certificates. Run `python verify.py` to recheck them from scratch.

The floor formula also bounds the discrepancy of the number of plus signs in **any** length-$N$ block from $Nf$ by $d$. Subtract the two floor sums and cancel the overlapping terms, leaving two sums of at most $d$ fractional parts. In every phase the signed sum is therefore $Nt+O(d)$. The calibrated norm and norm equivalence then give both optical exponents $Nht+O(1)$ for fixed contrast and ports, a bounded additive error at all lengths. This does not guarantee finite optimality.
