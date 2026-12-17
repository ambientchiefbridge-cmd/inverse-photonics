# Priority assessment for the ratio-two theorem

**17 December 2026.** The exact optical result is a plausible original contribution. I found no publication proving it or a theorem that yields it by direct substitution of the two one-cell matrices. I found substantial prior mathematics covering one crucial step once the right larger blocks are known. This is a targeted priority screen with unverified worldwide priority. The author of the second proof also performed the search.

## The claim under review

Fix binary lossless, nondispersive indices in ratio 2, normal incidence, fixed positive terminal indices and optical thickness $\lambda/4$ per cell. Among all words maximize the smaller asymptotic attenuation exponent at $\lambda,2\lambda$. The [audited result](AUDIT_TWO.md) forces an irrational frequency of two particular signed blocks. No periodic stack or finite set of periods deployed in long runs with a vanishing density of joins attains the optimum. More specifically, all optimal stationary sign laws, after global orientation, have the same recurrent block language, with the longer block frequency $p=(29t-11)/(2-4t)$ irrational. The objective can equivalently use the limiting negative log of the larger power transmission per cell, which multiplies the normalized rate by $\log 2$.

The wavelength ratio and the material ratio both equal two here. A result for a single wavelength, a specified quasiperiodic family, arbitrary layer thicknesses, an integrated stopband, or a finite numerical optimum does not establish this theorem. Equivalent prior work could use impedance, frequency doubling, another sign convention, a conjugate transfer pair or a complementary layer code.

## The closest mathematical overlap

[Rui Gao's published article](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/blms.70546) and [the preprint, Definition 1.1 and Theorem 1.1](https://arxiv.org/pdf/2512.07340) are directly relevant. The theorem gives uniqueness and the Sturmian form of the maximizing measure for a balanced pair of matrices. Here is the exact applicability check.

* The single-letter matrices $P/2,D/2$ have determinant one and trace $3/2$. They have complex conjugate eigenvalues. No nonzero real rescaling or change of basis can put them in Gao's real hyperbolic or parabolic classes.
* The 29- and 33-sign matrices from the reduction do qualify. Remove the common sign of the entries of each matrix and normalize determinants to one. They are strictly positive and hyperbolic. In Gao's coordinates an attracting line has representative $(s,1)$ and the other line $(u,1)$. With the right and left positive slopes $r,l$ of section 5 of the audit, $s=1/r$ and $u=-l$ since the second eigenline annihilates the leading covector. The verified intervals give $r_A>r_B>0$ and $0<l_A<l_B$. Therefore $u_B<u_A<0<s_A<s_B$, exactly case (h). Reversal of matrix notation can be accommodated by transposing the pair and reversing the order of the names.
* With the supporting weights included, arbitrary block products are bounded, since each letter is nonexpanding. At least one infinite calibrated block path exists and its subproducts have norm one. This gives joint spectral radius one in the block alphabet. A block-stationary maximizing measure follows by averaging at block boundaries. Thus Gao gives an alternative route to the balance conclusion. The [audit](AUDIT_TWO.md#5-the-order-of-the-two-blocks) proves the needed fact directly.
* A Sturmian **measure** in this convention can have rational slope and periodic support. Gao does not select the weight dictated by simultaneous attenuation, certify the 27-cell exclusion graph, or rule out rational slope at this physical contrast. The trace obstruction does the last step. Claiming a new general Sturmian theorem would be unjustified.

Other precedents matter as well.

| Precedent | What it establishes or studies | Distinction for this claim |
|---|---|---|
| [Hare, Morris, Sidorov and Theys](https://arxiv.org/abs/1006.2117) and [Jenkinson and Pollicott](https://arxiv.org/abs/1501.03419) | Nonattainment of joint spectral growth by periodic products and Sturmian maximizing measures | Nonperiodic maximizing products are established mathematics. Our two growth coordinates impose a specific supporting weight. |
| [Kozyakin on extremal trajectories](https://skoge.folk.ntnu.no/prost/proceedings/cdc-ecc05/pdffiles/papers/0339.pdf) and [his numerical study of matrices similar to rotations](https://arxiv.org/abs/2112.00391) | Circular ordering and the possibility of non-Sturmian symbol sequences | The one-cell signs in this problem contain both ++ and −−. Balance is recovered only after grouping into two longer words. |
| [Breuillard and Sert, section 6.9](https://arxiv.org/pdf/1809.02404) | Joint spectra with linked growth coordinates and a construction using Sturmian pairs | Strong conceptual precedent for simultaneous asymptotic growth. I found no identification of this optical pair or its selected diagonal optimum. |
| [Laskawiec](https://arxiv.org/abs/2406.16680) and [Guglielmi and Protasov](https://arxiv.org/abs/1502.01192) | Classes of spectrum-maximizing words and invariant polytope methods | The matrix classification problem and polytope machinery predate this work. |

**Important scope limit.** Rational entries of the optical representatives do not turn this into a counterexample to the ordinary finiteness problem for rational matrix pairs. The single support optimization uses $uP,vD$ with a relative multiplier whose rationality was never established. The arithmetic result concerns the intersection of two optical growth constraints. It does not resolve that separate matrix question.

## Optical precedents checked

* [Thelen, 1988](https://opg.optica.org/abstract.cfm?uri=OIC-1988-FA10) discusses equal-optical-thickness polynomial synthesis. [Byrnes](https://arxiv.org/abs/1603.02720) covers the transfer formalism. Neither method is a novel claim here.
* [Nonperiodic dual-band reflector at 17.1 and 19.5 nm](https://doi.org/10.1364/OME.589943) uses a genetic algorithm and reports a fabricated stack. Aperiodic dual-band designs already exist. [Single-stack dual-band reflection](https://doi.org/10.1364/OPTCON.584572) investigates constant bilayer thickness and different interference orders numerically. The global exclusion of every periodic optimum is a different assertion.
* [Tuncer and Kocuk](https://arxiv.org/pdf/2601.14828) study global optimization of finite multilayers with material and thickness choices, multiple wavelengths and a metallic substrate. An exact optimization formulation need not imply an all-length theorem.
* [EP2987008B1](https://patents.google.com/patent/EP2987008B1/en) concerns broad spectral coverage from overlapping harmonics. This was a topical patent check only.
* A seemingly close Crossref result, query 1 rank 13, says “reflection” in its index title. The [publisher's abstract for the same DOI](https://opg.optica.org/abstract.cfm?uri=OIC-2001-TuB4) concerns **antireflection**. The raw title is retained in the screen. An apparent match from title text alone can be misleading.

## Search coverage and limits

The [frozen title screen](results/priority_screen.csv) contains bibliographic metadata only. On 17 December 2026 I queried OpenAlex Works with search and a publication-date upper filter of 2026-12-17, and Crossref Works with query.bibliographic and the same until-pub-date. The first 25 hits per query per index were requested in default rank order. OpenAlex returned only four hits on query 3. The other 15 requests each returned 25. This gave **179 OpenAlex + 200 Crossref = 379 rows**, 374 distinct lowercased identifier URLs (349 DOI and 25 OpenAlex), four identifiers common to both indexes, and 368 distinct lowercased titles. Counts are search results, not independent studies. Titles can differ between versions and alternative identifiers can refer to one work.

| Query ID | Exact search string |
|---|---|
| 1 | aperiodic dielectric multilayer optimal reflection dual band |
| 2 | equal optical thickness two wavelength high reflectance optimized coating |
| 3 | quasiperiodic photonic multilayer Sturmian mirror |
| 4 | harmonic double wavelength quarter wave optical reflectors |
| 5 | commensurate transmission lines dual band optimal stopband |
| 6 | Lyapunov maximizing measure balanced pairs matrices joint spectral radius |
| 7 | finiteness conjecture elliptic matrices non-Sturmian growth maximal |
| 8 | joint spectrum simultaneous Lyapunov exponents matrix products rotation sets |

I screened title listings, some displayed as abbreviated titles, and inspected selected papers, definitions, abstracts and publisher records for the comparisons above. This was not a review of 379 full texts. Further searches used arXiv literature search, web and patent results, including quasiperiodic dielectric filters, extremal matrix trajectories, frequency constraints, dual-band optical bounds, rational matrices, and the numerical strings 0.389980011614, 0.242141429401 and 0.70310027604. Exact-string searches did not locate a match. Those searches have very little power against a change in normalization.

Results are sensitive to database ranking, query language and indexing date. Inaccessible texts, non-English literature, differently formulated theorems, patents and unpublished material could change the conclusion. A claim of being first would require more evidence. The defensible candidate is **the fixed optical instance with a rigorous all-word reduction and forced irrationality**.
