# Prior art and limits of the novelty check

I searched public paper indexes, web results, arXiv and patent pages for a proof about **binary, equal-optical-thickness cells, two wavelengths in the ratio 2:1, and worst-band attenuation per cell over all words**. I also looked for the two letter patterns together, weighted joint spectral radius methods for optical coatings, dual-band harmonic reflectors, and rearrangement inequalities for matrix words. The search was conducted on 17 December 2026. It is neither a systematic review nor a legal priority search.

## What was already known

- [Byrnes, Multilayer optical calculations](https://arxiv.org/abs/1603.02720) develops the optical transfer matrix formalism. [Boonserm and Visser, Compound transfer matrices](https://arxiv.org/abs/1101.4014) derive general composition bounds for coherent scattering. The use of a matrix norm and hyperbolic functions has substantial prior art.
- [Osting, Bragg structure and the first spectral gap](https://www.sciencedirect.com/science/article/pii/S0893965912001553) treats optimization in periodic media. A first-gap objective differs from maximizing the smaller exponent at two specified frequencies.
- [Ben Ali et al., Slowing of optical signals in generalized Cantor structure](https://opticaapplicata.pwr.edu.pl/files/pdf/2018/no1/optappl_4801p65.pdf) uses both HHLH and HLLH strings in optical multilayers. [Multilayer stack with overlapping harmonics](https://patents.google.com/patent/EP2987008B1) illustrates prior design of multiple reflection bands. Neither the strings nor the idea of combining harmonics is a priority claim here.
- [Guglielmi and Protasov, Invariant polytopes of linear operators](https://arxiv.org/abs/1502.01192) provides geometric methods including multiple candidate products. The construction of the sixteen-sided norm draws on this approach. The particular matrices, balancing weight, two cycles, relative scale, certified domain and counterexamples are the parts to check for overlap with other work.
- [Alaifari, Cheng, Pierce and Steinerberger, On Matrix Rearrangement Inequalities](https://arxiv.org/abs/1904.05239) discusses ordering words in symmetric positive semidefinite matrices. Our optical matrices X and Z in the physical norm are generally nonsymmetric. A nonorthogonal change of coordinates can change a singular norm and hence the observable finite reflectance. The projector proof explicitly handles that norm, including a directional ordering that would be invisible under transposition of symmetric factors.

## Follow-up on the critical ratio

A follow-up search looked for this numerical threshold, binary harmonic reflectors, spectrum-maximizing products of real 2 × 2 matrices and periodic approximation of joint spectra.

- [Breuillard and Sert, The joint spectrum](https://arxiv.org/abs/1809.02404) provide a broader framework for asymptotic matrix products. Convexity and closing a long product by a bounded extra word have substantial prior art. The two-run argument here uses a direct estimate with a connector of length at most one.
- [Laskawiec, Partial classification of spectrum maximizing products for pairs of 2 × 2 matrices](https://arxiv.org/abs/2406.16680) studies which pairs have simple extremal words. [Gao, Lyapunov maximizing measures for balanced pairs of matrices](https://arxiv.org/abs/2512.07340) treats Sturmian maximizing measures for a specified class. The improving concatenations at ratio 2 are insufficient to establish membership in such a class or Sturmian optimality. At 2.25 the same proposed refinement loses.
- I found no direct identification of the ninth-degree transition polynomial or the small-excess asymptotic for this optical objective. I have not excluded equivalent statements under other normalizations, unpublished work or independent prior derivations. No external result is needed as an unchecked numerical premise of the certificates.

## Follow-up on circular order

- [Kozyakin, A Dynamical Systems Construction of a Counterexample to the Finiteness Conjecture](https://skoge.folk.ntnu.no/prost/proceedings/cdc-ecc05/pdffiles/papers/0339.pdf) connects extremal matrix trajectories, discontinuous circle maps and rotation numbers. [Kozyakin, Non-Sturmian sequences of matrices providing the maximum growth rate of matrix products](https://arxiv.org/abs/2112.00391) discusses numerical examples for pairs of matrices similar to rotations. The use of circle dynamics and extremal norms is established prior work.
- The usual Sturmian coding takes an interval length tied to the step. Here f and ω have separate roles. The proof uses the reciprocal polar stretches of the optical pair, a certified range for the supporting weight, and the two cuts to treat the constrained two-wavelength objective. The trace criterion, rational-index obstruction, local comparison proving irrational turns and observed reversal deserve comparison against additional work on matrix products, optical filters and rotation codings. The targeted search did not establish priority. The result is unreviewed.

## Ratio-two assessment

The [follow-up review](PRIORITY_TWO.md) supersedes the earlier uncertainty about Gao's applicability. The one-cell pair is outside his class. The 29- and 33-sign **block** matrices obtained by the [second proof](AUDIT_TWO.md) satisfy it. The reduction and the arithmetic obstruction are necessary additional steps for this optical conclusion.

## What may be new

I did not locate the combination of a sharp two-wavelength asymptotic rate, its nonattainment by every fixed repeating period, a verified failure at contrast 1.818 and the all-contrast finite ordering result in the specified port convention. This is a candidate contribution. The result could exist in a different notation in scattering theory, commensurate transmission-line filters, switched linear systems, harmonic mirror patents or work not found by the search. No claim of worldwide novelty is justified.

The rational polygon scale and contrast endpoint were selected by exploring which inequalities were feasible. The longer-period counterexamples were also sought deliberately. None is an untouched experimental test. The certificates can still establish the specific inequalities because they include all real contrasts in the stated interval, and an explicit counterexample needs only one valid witness.
