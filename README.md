# Which layer sequences optimize a two-wavelength mirror?

**Review manuscript 1.1 · 17 December 2026 · Computer-assisted result, priority unverified**

[Read the paper (PDF)](output/pdf/aperiodic-mirror.pdf) · [Source and review guide](manuscript/) · [Exact verifier](review.py) · [Saved calculations](results/review.json) · [Licensing](LICENSE-CONTENT.md)

## Forced aperiodicity in a two-wavelength dielectric mirror

For an ideal binary mirror with **H/L = 2**, can a repeating stack give the best simultaneous attenuation at λ and 2λ? The two proofs in this paper find the same answer. A specific aperiodic sequence attains the limiting rate. Every fixed period falls strictly short, as does every fixed finite list of periodic motifs used in long runs with vanishing join density. Read cells from the substrate, each costing λ/4 in optical thickness.

### Changes in version 1.1

The proof now selects maximizing singular lines when lifting an optimal sign law and restricts the common turn to the maximizing relation. The second proof uses a 62-sign anchor and exact rational hulls. The rate interval and optimal coding are unchanged. Both replay commands now check the written inequalities and tables against recomputed results. The [review guide](manuscript/README.md) gives the controls and reproduction steps.

Reproduce the two certificates and the finite comparison from the repository root with Python 3.11 or later, standard library only.

```sh
python -B review.py --compare
```

The command checks the selected source displays and release file hashes as well as the finite calculations. A separate [arithmetic check](referee_check.py) runs with `python -I -S referee_check.py`. The proofs also use analytic arguments that require mathematical review. OpenAI Codex generated the arguments, programs and text under human direction. Both proofs share the optical reduction and some trial words. The manuscript has no independent human assessment, peer review or experimental validation.

**Finite check at ratio two.** With H = 2, L = 1 and incident index 1, the phase-zero prefix wins only at lengths 1, 2 and 4 of 16 for substrate 1 and only at length 1 for substrate 1.5. Both tests reuse the same 131,070 nonempty words. At length 16 the two best worst-band reflectances are 95.59% and 95.92%, with two and six tied words respectively. The coded prefix gives 93.94% and 91.05%. The [earlier controls](#where-the-claims-fail) below use other material indices.

## Research record

The manuscript focuses on the case H/L = 2. The following notes also cover the wider contrast problem. The earlier four-cell material motifs A and B are distinct from the signed blocks defined in the paper.

[Ratio-two audit](AUDIT_TWO.md) · [Isolated verifier](audit_two.py) · [Independent bounds](results/audit_two.json) · [Priority assessment](PRIORITY_TWO.md)

[Rotation classification](CLASSIFICATION.md) · [Ten aperiodic optima](ALIGNMENT.md) · [Verification and parity argument](CIRCLE_PROOF.md) · [Turn bounds](results/turns.csv) · [Rotation certificates](results/circle.json)

[Critical ratio and onset](TRANSITION.md) · [Replacement designs and proofs](REPLACEMENTS.md) · [18 designs](results/designs.csv) · [New certificates](results/transition.json)

[Original proof and hypotheses](PROOF.md) · [Prior art and search limits](PRIOR_ART.md) · [Exact certificate](results/certificate.json) · [Exhaustive benchmark](results/finite.csv) · [All tied optima](results/winners.csv) · [Controls](results/controls.csv)

A conventional alternating mirror can reflect nearly all the light at one design wavelength and almost none at twice that wavelength. How quickly can a binary stack make **both** power reflectances approach one?

## Independent calculation at ratio two

The [second proof](AUDIT_TWO.md) confirms that no periodic design attains the best limiting rate at H/L = 2. It uses two polygons to exclude 13 short sign patterns. Only 34 length-27 windows survive. Their overlaps force two signed blocks of length 29 and 33 on any optimal stationary path. The 33-sign block occurs with an irrational frequency of about 70.3100% **by block count**. An integer trace contradiction excludes every rational frequency. This recovers the earlier rotation formula without relying on the all-contrast classification. The rate is within 3 × 10⁻³⁴ of 0.389980011614368031238240801223023631.

Run `python -I -S audit_two.py` with just that file to reproduce the finite checks. The 62-sign anchor certifies 9 of the 13 exclusions after 20 rounds and all of them after 28 rounds, without rounding. The earlier 95- and 223-sign anchors both failed the original 10⁻²⁵ tolerance. Only the 223-sign anchor passed at 10⁻¹⁹. It remains a regression control. The same investigator developed the two arguments. The [priority review](PRIORITY_TWO.md) identifies an existing theorem covering the order of the reduced blocks. The forced aperiodicity of this specific optical optimum remains a candidate contribution, with no independent referee assessment.

## The full intermediate regime

There is an exact rule for the **form** of the optimum at every ratio between the two thresholds. The rule uses a circle with one arc marked plus. Walk around it by a fixed fraction ω of a turn per cell, reading the sign before each step. The plus arc occupies fraction f = (1+t)/2, where t is the normalized attenuation rate defined below. Convert signs to materials by using plus for H and minus for L at zero-based even indices and swapping that convention at odd indices. Equal terminal indices are unnecessary for the limiting result.

- **Rational step m/n.** Visit n equally spaced slots in jumps of m, with k consecutive slots marked plus. Use long runs of the two patterns with k = floor(nf) and k+1 plus slots. The share of cells assigned to the second pattern is the fractional part of nf. If that share is zero, only the first pattern is needed. Double an odd signed period before translating to repeating physical letters.
- **Irrational step.** A single aperiodic circle coding attains the optimum. Uncountably many contrasts have this property. For example, a step of √5 − 2 occurs somewhere between ratios 2.25 and 2.35.
- **No single repeating period at any rational material ratio strictly between the thresholds.** A separate integer argument excludes the zero-share exception there. This leaves both two-run and aperiodic possibilities.
- **Single periods do occur at special irrational ratios.** At the unique root of r⁶ − 7r⁵ − r⁴ − 2r³ − r² − 7r + 1 in (7,8), repeating `HLHLHLLH` gives the exact optimum t = 1/2. The root is about 7.183248022081654. Rounding the ratio to a finite decimal loses exact equality. [Fourteen selected algebraic examples](CIRCLE_PROOF.md#5-algebraic-exceptions-with-one-optimal-period) passed, including four initially inconclusive polygons at signed lengths 37, 39, 41 and 41. The final checks use refined slopes and a separate 192-bit run of [singles.py](singles.py). The [list of examples](results/singles.json) is partial.
- **Practical example at ratio 5.5.** Repeat `HLHLLH` for about 64.873% of cells, followed by repetitions of `HLHLHH` for the remainder. The six-slot pair is exact throughout 5.4–5.7 with the share recomputed at each contrast. The optical thickness is λ/4 per letter. Read substrate first.

The [classification proof](CLASSIFICATION.md) gives a trace-based limit for both parameters, a necessary and sufficient criterion for general optimal families with possible defects, and a continuity proof. Through denominator N, only O(N³) rotation triples need testing. The limit does **not** give a universally terminating rationality test. At ten selected rational ratios a [local replacement argument](ALIGNMENT.md) settles the branch exactly. In each case the step and t are irrational. No finite list of periodic patterns used in long runs can be optimal.

**At H/L = 2**, the exact step is ω = (3+t)/14, approximately 0.242141429401026288. For phase zero and cell i counted from zero, use plus when floor(iω) − floor((i−7)ω) = 2. Use minus otherwise. The result begins `HLHHLLHHLLHLLLHLLLHLLLHLLLHLLLHL` from the substrate. The certified input precision fixes the first 1,276,389,723 cells by integer comparisons. This is the length of a determined prefix of one infinite optimum. It is not a recommended coating thickness. Run `python aperiodic.py 2 1 64` to read the first 64 cells, or add `--start 1000000000` to read a later slice.

The step decreases from 1.997 to 2, increases at 2.1 and decreases again at 2.198. There is no monotone sequence of phase changes. All ten prior pairs with tight numerical bounds consist of components with **different turns**, so none of those particular mixtures can be exactly optimal. The certified error below 10⁻¹⁷ still holds. A restricted scan through signed denominator 31 gave direct polygon proofs for 18 of 75 trial ratios and was inconclusive at the other 57. The continuous classification is independent of those selected examples.

### What changes with index ratio

In this model the old two-block design is asymptotically optimal **if and only if** H/L ≤ 1.81762266032974784857… . The exact threshold is the square of the unique root above one of

```text
a^9 − a^8 + 10a^7 − 13a^6 + 26a^5 − 38a^4 + 10a^3 − 12a^2 + a − 1 = 0.
```

The design changes because two ways of switching between patterns stop costing attenuation at the threshold. Above it, a signed cycle containing an extra minus between the two old cycles earns more attenuation than their old rate bound permits. Very close to the transition the optimal gain is tiny. In normalized rate units it is asymptotic to about **0.02664 Δ / log(1/Δ)** for Δ = H/L − r* approaching zero from above. The proof constructs improved cycles with run lengths proportional to log(1/Δ). No fixed finite list of periods used in long runs is enough throughout a right neighborhood of r*.

Define t as the best limiting value of min(atanh √R₁, atanh √R₂)/(Nh), where h = log(H/L)/2. This measures attenuation per cell, with a larger value better. It is **not a reflectance percentage**. Fixed positive port indices do not affect t. The model assumes ideal lossless nondispersive layers, normal incidence, two wavelengths and exact optical thickness λ/4 per cell.

| Ratio H/L | Replacement or original design | Status |
|---|---|---|
| (1, r*] | HHLH followed by HLLH in long runs | Exact throughout |
| Just above r* | Repeat long cycles containing a five-sign interruption | Matching leading-order gain |
| 1.987, 1.997, 2.198, 2.215, 2.25, 2.35 | Two periods from the [pattern table](REPLACEMENTS.md#exact-examples) | Exact at these six ratios |
| 1.817622661, 1.817623, 1.81763, 1.818, 1.825, 1.85, 1.9, 2, 2.1, 2.5 | [Aperiodic rotation](ALIGNMENT.md) at each ratio | Exact branch. [Earlier pairs](results/designs.csv) strictly suboptimal by less than 10⁻¹⁷ in t |
| [3.2, 3.4] | Step 2/9 and 6 or 7 plus slots | Exact throughout |
| 3.7 | Step 3/14 and 9 or 10 plus slots | Exact at this ratio |
| [3.9, 4.7] | HLHHLLHLLH followed by HLHLLLHLHH in long runs | Exact throughout |
| [5.4, 5.7] | Step 1/6 and 4 or 5 plus slots | Exact throughout |
| 8.2 | Step 1/9 and 6 or 7 plus slots | Exact at this ratio |
| [5 + 2√6, ∞) | Alternating HL | Exact throughout |

For example, at **r = 4** allocate about 44.954% of cells to repetitions of the first ten-cell pattern, then 55.046% to the second. This gives t ≈ 0.420184 versus 0.394677 for the old rule. The verified bands are sufficient intervals. Their full endpoints have not been located. Run `python classify.py 11 2 20 --period-limit 24` for a rotation search at ratio 11/2, or `python design.py 3 1 50` for the earlier general bound. The finite classifiers return enclosures and a lower-bound design. Their bounds can be much looser than the specialized certificates. A winning finite search entry alone is insufficient to prove the best period.

### Original rule through the first transition

Use two materials, H and L, at normal incidence. Assign each cell optical thickness λ/4, so its physical thickness is λ/(4n). Count equal adjacent cells separately even when they are deposited as one thicker layer. The word is read **from substrate to incident medium**.

1. Make a run of **A = HHLH**, followed by a run of **B = HLLH**.
2. For index ratio r = H/L, set h = log(r)/2 and g = acosh(cosh² h). Use a fraction **2/(4 − g/h)** of A blocks and fill the rest with B. Round the number of A blocks to the nearest integer.
3. At short lengths always check the actual terminations and integer allocation. The rule optimizes a limiting rate. A finite winner may use different blocks.

For instance, at H = 2.25 and L = 1.44, the fraction is about 77.52%. At 20 cells the recipe is `HHLH HHLH HHLH HHLH HLLH`. This costs 20 quarter-wave cells, with some consecutive cells in the same material. For a fabrication list, combine adjacent equal letters and reverse the list only if the ordering convention changes.

### The original bound and ordering theorem

**All binary words, restricted contrast.** For 1 < r ≤ r*, let x = atanh(√R) at each wavelength. Among *all* N-cell words, the maximum of the smaller x, divided by N, tends to **h/(4 − g/h)**. This is equivalent to an optimal limiting rate 2h/(4 − g/h) for the negative log of the larger of the two power transmissions. Fixed positive terminal indices do not change the limiting rate. The construction above attains it. **No single fixed repeating period attains it**, even though arbitrarily long periods can approach it. Both reflectances tending to one alone would be a much weaker criterion.

With geometric-mean terminations every word satisfies the finite bound

```text
x(2λ) + [1 − g/(2h)] x(λ)  ≤  Nh/2 + log(5/4).
```

The proof weights the two transfer matrices and exhibits a common invariant 16-gon. Two of its cycles preserve the boundary. [polygon.py](polygon.py) verifies the original inequalities through 1.8175 on 151 adjacent closed subintervals using outward-rounded integer arithmetic. [critical.py](critical.py) covers the final interval with a different scale. Two alternate images require exact decompositions because strict interior containment fails at the endpoint. [identities.py](identities.py) checks the exact polynomial equalities. The bound covers a continuum of contrasts and all lengths, independently of the finite benchmark.

**Two motifs, all contrasts.** For any r > 1 and both ports equal to √(HL), fixing the counts of A and B fixes the short-wavelength reflectance. Grouping all A before all B uniquely maximizes the longer-wavelength reflectance among these permutations, provided both counts are positive. The worse reflectance can still tie. The [rank-one projector argument](PROOF.md#proof-of-theorem-2) is algebraic and does not use the polygon certificate.

### Where the claims fail

- The all-word formula cannot be extended to arbitrary contrast. At **r = 1.818** a 922-cell physical period beats the extrapolated optimum. Its normalized limiting rate is at least 0.3882859777 versus the extrapolation of about 0.3882857308. At **r = 2** a 138-cell period reaches about 0.38919968 versus 0.38881376. Strict comparisons use integer interval endpoints. Both remain valid counterexamples and **both are suboptimal**. The new rates are about 0.388286634972 and 0.389980011614, respectively.
- At r = 2, grouping two neighboring signed periods gives t ≈ 0.389980009232. Replacing selected periods by their concatenation improves it. At 2.25 that same tactic lowers the optimized interpolation from 0.392968604040 to 0.392957579016. Some early hull attempts at 1.85, 1.9 and 2 failed because the proposed upper lines were too low. The [replay](results/transition.json) retains the inferior rates. The 18 cases were selected during exploration, including the two endpoints of the 4–4.5 band.
- Finite successes and failures use the **same** H = 2.25 and L = 1.44. Each number below is the smaller of two power reflectances, in percent. The construction was explored using these instances. They are exhaustive checks of this model, not independent physical validation.

| Cells | 1.8 / 1.8 rule | Optimum | 1.0 / 1.5 rule | Optimum |
|---:|---:|---:|---:|---:|
| 4 | 10.28 | 10.28 | 8.67 | 20.69 |
| 8 | 33.60 | 33.60 | 32.37 | 44.68 |
| 12 | 50.79 | 57.20 | 63.81 | 66.11 |
| 16 | 75.93 | 75.93 | 83.25 | 83.25 |
| 20 | 88.64 | 88.64 | 91.33 | 91.51 |

- At 20 cells with geometric-mean ports, four of 1,048,576 stacks tie for first. The alternating HL control gives 99.95% at λ but just 1.24% at 2λ. All A gives 85.76% worst-band and all B gives zero. Inserting the single B in the middle gives 86.90% and moving it to the start gives 85.87%. The best air/glass word is uniquely `HHLHHHLHHHLHHLLHLLLH`. Its minimum is 91.51%.
- For one A and one B the sorting rule raises the long-wavelength reflectance from 37.86% to 41.40% under geometric-mean ports. Both minima remain **17.54%**, since the short wavelength limits them. Changing both external indices to 2.5 reverses the long-wavelength ranking, with AB at 37.63% and BA at 37.99%.
- There are no missing finite words. For each of two port choices, [verify.py](verify.py) checks all 2,097,150 nonempty words of lengths 1 through 20 without symmetry pruning. Both port checks reuse the same words. The optimum is for **exactly** N cells. Only multiples of four have a rounded recipe in this benchmark.
- The model assumes lossless, nondispersive indices, perfect planar interfaces, no thickness errors and exactly two wavelengths. It provides no guarantee between them, at oblique incidence or for a real coating. Index values illustrate the mathematics. They are not measured optical constants. Optical thickness, deposition count and physical thickness are distinct constraints.

### Exact replay

Python 3.11 or newer, standard library only. No network, package install or external solver. The repository guard also uses Git and Git LFS. From the repository root run

```text
python guard.py
python -m unittest discover -s tests -v
python verify.py
```

Run `python discovery.py` to repeat the restricted long-period search. It selects the largest count of P blocks that clears the short-wavelength target for each Q count from 1 to 100, with one five-cell interruption. The search finds both high-contrast witnesses. Its null at 1.8175 has no proof value on its own.

For a fast bound and witness check run `python verify.py --proof-only`. Full replay also enumerates the finite cases, checks rational power conservation, independently recomputes every tied winner by Fresnel recursion, and compares the regenerated outputs with the saved files. The opt-in `--write` mode regenerates the wider research records. It does not replace the paper record or its file manifest. The verifier never bases a pass on a printed decimal.

[optics.py](optics.py) provides a rational evaluator. For example

```python
from optics import MATCHED, response, fresnel
word = "HHLH" * 4 + "HLLH"
for long in (False, True):
    R, T = response(word, MATCHED, long)
    assert (R, T) == fresnel(word, MATCHED, long)
    assert R + T == 1
    print(float(R))
```

The mathematics includes analytic steps, particularly the rotation argument, its limiting selector, the local replacement argument, the arithmetic obstruction, the onset asymptotic and the high-contrast argument. Python checks the finite certificates, specified algebraic identities, interval inequalities, numerical bounds and counterexamples. These are computer-assisted results without a formal proof-assistant development, peer review or experimental validation. The manuscript has not been submitted to a journal.

## License

The [MIT License](LICENSE) covers software and tests. [CC BY 4.0](LICENSE-CONTENT.md) covers the original paper, figures, research notes and numerical data. Third-party material retains its original terms.
