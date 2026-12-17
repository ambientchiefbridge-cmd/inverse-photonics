# Forced aperiodicity in a two-wavelength dielectric mirror

[Read the manuscript](../output/pdf/aperiodic-mirror.pdf) · [Calculation record](../results/review.json) · [Prior work](../PRIORITY_TWO.md) · [Licenses](../LICENSE-CONTENT.md)

Version 1.1 is an anonymous review draft. The public repository is identifiable. The paper discloses the use of OpenAI Codex. The proof calculations and finite example use Python 3.11 or later with only the standard library. Run the commands below from the repository root.

## Verify the paper

```sh
python -B review.py --compare
```

The default calculation starts from the trial words and proposed weights. It checks both proofs, requires nested rate, slope and turn enclosures, and then compares every length from 1 to 16 at two substrate indices. The [source checks](../paper_checks.py) compare the selected displays in their equation or table context. [SHA-256 digests](../results/paper.sha256) detect changes to the TeX, figures and distributed PDF. The saved JSON is read only after recomputation. Omit `--compare` to print the computed JSON. A failed comparison raises an exception and exits with a nonzero status.

| Manuscript | Entry point | What to inspect |
|---|---|---|
| Section 2 | [Optical evaluator](../optics.py) and [trace checks](../tests/test_audit_two.py) | Material order, transfer normalization and physical trace identities |
| Section 3 | `python -B review.py --proof I --compare` | 266 vertices, five losses, turn enclosure, both 528-sign comparisons and four run residues |
| Section 4 | `python -B review.py --proof II --compare` | 650 vertices for the rate, 66 and 80 for the exact 62-sign construction, 13 exclusions, 34 windows, return graph, separation, parity and rotation coding |
| Section 5 | [Finite calculation](../review.py) | 131,070 words per substrate, exact fractions and all tied winners. Both port choices reuse the same words. |
| Section 6 | [Audit tests](../tests/test_audit_two.py) | Rounding sensitivity, ambiguous comparisons, graph damage and mixed-sign controls |

For an isolated second calculation, copy [audit_two.py](../audit_two.py) alone into an empty folder and run `python -I -S audit_two.py` there. Its printed data should agree with section `II` of the JSON. The signs in the paper use a zero-based cell index, starting at the substrate. The paper's A and B denote signed blocks of lengths 29 and 33.

The compactness, supporting norm, circle dynamics, balance and limiting arguments are in the text. The executables check the finite steps. Independent mathematical review remains necessary.

## Changes from version 1.0

- An optimal empirical sign law admits a calibrated lift by choosing maximizing right singular lines. Starting with minimizing singular lines reverses the gain. The universal statement about lifts has been removed. The terminal error bound is uniform, though the correction varies with the word.
- Proof I restricts the common rotation step to the maximizing relation. The all-plus path illustrates the distinction. Table 1 gives 18-place losses rounded down. The previous eight-place entries alone give a slightly wider intermediate turn interval.
- Proof II uses AB (62 signs) and 28 exact rounds for the norm bounds. This removes the selected tolerance from the exclusions. The separate 650-vertex polygon still supplies the upper rate bound. See [the proof and controls](../AUDIT_TWO.md#4-excluding-13-blocks-by-two-polygons).
- The previous source tests could accept a reversed upper bound. The [new regression tests](../tests/test_review.py) require the correct order and direction in equation (2), the phase cut and material convention, certificate entries and table values. The two replay commands reject a changed source or PDF. The display comparisons cover specified statements. Hashes identify the released files and cannot by themselves establish that the PDF matches the mathematics.

## Separate arithmetic check

```sh
python -I -S referee_check.py
```

This second implementation uses right multiplication, a different hull algorithm, a positive-term logarithm series with error bounds and Gaussian-integer amplitude recursion for all finite scores. It imports no proof code. It shares the model, candidate inputs and the first polygon vertex list, compares with the saved record and recomputes the three second-proof polygons and their margins.

The following trials reuse the same 13 words. An inconclusive bound does not establish that a word is admissible.

| Anchor | Rounds | Exclusions certified |
|---|---:|---:|
| A | 13 | 8/13 |
| B | 13 | 9/13 |
| AB | 13 | 9/13 |
| C | 13 | 9/13 |
| AB | 20 | 9/13 |
| AB | 28 | 13/13 |
| AB | 32 | 13/13 |
| C | 32 | 13/13 |

The review record contains two sets of additional data in section II. For `upper_witness`, divide the vertex and scalar integers by `scale`. The two relative slacks are exact fractions in plus, minus order. For `exclusion_witness`, multiply the primal and dual vertex lists by their respective rational scales. The ratios include all 13 excluded words and the two mixed endpoint controls. Strict contraction requires a ratio below one. The older rounded construction survives in the tests. Both earlier anchors failed the 10⁻²⁵ tolerance. Only the 223-sign one passed at 10⁻¹⁹.

## Check the wider research record

```sh
python -m unittest discover -s tests -v
python verify.py
```

The wider replay includes different material ratios and the earlier 20-cell enumeration. The [main README](../README.md#where-the-claims-fail) documents strict counterexamples, failures and reversals. The optional `python guard.py` checks a Git index and is intended for a checkout with Git and Git LFS. A source ZIP needs only the commands above.

## Build the paper

The sources are [mirror.tex](mirror.tex), [rotation.tex](rotation.tex), [blocks.tex](blocks.tex), [checks.tex](checks.tex) and [refs.tex](refs.tex). Run the following from the repository root with Tectonic. Version 0.17.0 was used for the review PDF.

```sh
tectonic --outdir output/pdf manuscript/mirror.tex
```

The output is `output/pdf/mirror.pdf`. The distributed copy is named `aperiodic-mirror.pdf`. The first compilation may download TeX packages. Later builds can use `--only-cached` with the same bundle. PDF build dates may differ. Rebuilding leaves the distributed PDF in place. For a revision, inspect the rebuilt pages and verify the source comparisons before replacing the release copy. The manifest uses LF for text and unchanged bytes for PDFs. Regenerate it with `paper_checks.manifest()` after review, keeping the versioned artifact and sources together.

The two vector figures are included. Optionally run `python manuscript/figures.py` to regenerate them from the calculation record with ReportLab 5.0.1 and its bundled Bitstream Vera fonts. The verifier does not use the plots or require TeX or ReportLab.
