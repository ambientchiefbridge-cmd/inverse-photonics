# Forced aperiodicity in a two-wavelength dielectric mirror

[Read the manuscript](../output/pdf/aperiodic-mirror.pdf) · [Calculation record](../results/review.json) · [Prior work](../PRIORITY_TWO.md) · [Licenses](../LICENSE-CONTENT.md)

The PDF is an anonymous review draft. The public repository is identifiable. The paper discloses the use of OpenAI Codex. The proof calculations and finite example use Python 3.11 or later with only the standard library. Run the commands below from the repository root.

## Verify the paper

```sh
python -B review.py --compare
```

The default calculation starts from the trial words and proposed weights. It checks both proofs, requires nested rate, slope and turn enclosures, and then compares every length from 1 to 16 at two substrate indices. The saved JSON is read only after recomputation. Omit `--compare` to print the computed JSON. A failed comparison raises an exception and exits with a nonzero status.

| Manuscript | Entry point | What to inspect |
|---|---|---|
| Section 2 | [Optical evaluator](../optics.py) and [trace checks](../tests/test_audit_two.py) | Material order, transfer normalization and physical trace identities |
| Section 3 | `python -B review.py --proof I --compare` | 266 vertices, five losses, turn enclosure, both 528-sign comparisons and four run residues |
| Section 4 | `python -B review.py --proof II --compare` | 650, 80 and 120 vertices, 13 exclusions, 34 windows, return graph, separation, parity and rotation coding |
| Section 5 | [Finite calculation](../review.py) | 131,070 words per substrate, exact fractions and all tied winners. Both port choices reuse the same words. |
| Section 6 | [Audit tests](../tests/test_audit_two.py) | Rounding sensitivity, ambiguous comparisons, graph damage and mixed-sign controls |

For an isolated second calculation, copy [audit_two.py](../audit_two.py) alone into an empty folder and run `python -I -S audit_two.py` there. Its printed data should agree with section `II` of the JSON. The signs in the paper use a zero-based cell index, starting at the substrate. The paper's A and B denote signed blocks of lengths 29 and 33.

The compactness, supporting norm, circle dynamics, balance and limiting arguments are in the text. The executables check the finite steps. Independent mathematical review remains necessary.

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

The output is `output/pdf/mirror.pdf`. The distributed copy is named `aperiodic-mirror.pdf`. The first compilation may download TeX packages. Later builds can use `--only-cached` with the same bundle. PDF build dates may differ.

The two vector figures are included. Optionally run `python manuscript/figures.py` to regenerate them from the calculation record with ReportLab 5.0.1 and its bundled Bitstream Vera fonts. The verifier does not use the plots or require TeX or ReportLab.
