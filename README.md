# Local smoothing for the wave equation on real-analytic manifolds and sharp compression in negative curvature

[Haozun Huang](https://orcid.org/0009-0001-3656-0400) · Version 1.0.0 · 23 December 2026

[Read the paper](Real-Analytic-Local-Smoothing-1.0.0.pdf) (37 pages) · [Source and verification files](Real-Analytic-Local-Smoothing-1.0.0-source.zip) · [TeX](main.tex)

## Citing the main results

| Cite | Assumptions | Conclusion and location |
| --- | --- | --- |
| Theorem A | Fixed closed real-analytic metric of type $m$ in odd dimension at least three | Strict gain for $2<p<p_+$, including $s_3(g)<1/12$ in dimension three. §§3–6. |
| Theorem B | Any smooth neighborhood of a closed hyperbolic metric | A single smooth strictly negatively curved metric realizes compression at high frequencies. The analytic supremum in the odd-dimensional open range is unattained. §§2, 7. |
| Theorem B, varying metrics | Uniform ellipticity and smooth bounds, convergence in the stated finite norm | The upper estimate for $\gamma\ge1/2$ assumes Temur’s cone estimate with its inputs. The lower estimate for $\gamma<1/2$ applies to selected smooth families. §§7–8. |
| Theorem C | Analytic metric and semialgebraic space-time set of controlled format | A geodesic incidence estimate with independent directions at the initial points and a mass bound for the original half-wave. §3. |
| Theorem D | Closed three-manifold, specified spectral data norm and target $X_d$ | Infima for the local $C^1$ solution map. Cubic thresholds $5/12,1/2$ and quintic thresholds $7/8,23/24$ on the two model metrics. §§10–11. |
| Theorem E | Smooth closed metric in even dimension at least four | Scalar comparison from Schippa and Wang, leaving a gap of $1/42$ in dimension four. §9 also retains a density factor. |

## BibTeX

```bibtex
@unpublished{Huang2026AnalyticSmoothing,
  author = {Huang, Haozun},
  title = {{Local smoothing for the wave equation on real-analytic manifolds and sharp compression in negative curvature}},
  year = {2026},
  note = {Preprint, version 1.0.0},
  url = {https://github.com/u5n/real-analytic-local-smoothing/tree/v1.0.0}
}
```

## Earlier results

[Gan, He, Li and Wu](https://arxiv.org/abs/2502.05973v2) give the smooth odd-dimensional threshold. Section 4 proves a centered version of the endpoint packet bound. Section 6 recovers mass of the original wave on distinct terminal cubes. [Schippa, §9](https://doi.org/10.1007/s11854-023-0320-1) and [Wang, Theorem 2.3](https://arxiv.org/abs/2609.34675v7) give the scalar inputs for even dimensions. The [additional cone estimate](https://arxiv.org/abs/2611.07085v1) enters only in the varying-metric argument.

## Contributions

AI systems wrote the manuscript. Haozun Huang understood parts of the argument and helped choose the overall research direction. Multiple AI agents reviewed successive drafts, and scripts checked selected calculations.

## Reproduce the checks

Use Python 3.11 or later with the packages in [requirements.txt](requirements.txt) installed locally. The recorded run used Python 3.13.18. The verifier works offline and needs no TeX installation.

```sh
python -X utf8 -B verify.py
```

The program runs 408 checks of coordinate changes, focusing and compression exponents, rational Jacobian bounds, angular rescaling and the oblique shear, the incidence budget across generations, autocorrelation support, frequency margins, weighted strip selection, distant chord inversion, tangent caps, finite type, successive geodesic differentials, interpolation powers, wave estimates and nonlinear thresholds. The additional identities cover the even-dimensional comparison and the strict interpolation gain. Use `--list` to print the individual identities. The counts cover arithmetic, model examples and comparison estimates. The paper supplies the analytic arguments.

The program also validates the bundled [CFF 1.2.0 schema](https://github.com/citation-file-format/citation-file-format/tree/1.2.0), citation metadata, licensing, statement hierarchy and references. It reads the [TeX log](scripts/compile.log), checks embedded fonts and internal PDF destinations, and matches source links to PDF links without querying the web. It verifies [SHA256SUMS](SHA256SUMS) and, when present, the ZIP member order, CRCs and file contents.

### Optional external comparison

[frozen_sha256.json](frozen_sha256.json) contains the SHA-256 digests of the UTF-8 relative paths and bytes of 263 original research files. When the source archive is adjacent, the verifier checks for changes, omissions and additions. A standalone extraction reports that only the inventory digest was checked. For a full comparison, place the source ZIP next to the PDF and specify the research archive directory.

```sh
python -X utf8 -B verify.py --frozen-root /path/to/archive --require-frozen --require-zip
```

## Typeset and package

The bibliography is part of `main.tex`. Run three passes in a clean directory with a recent TeX Live installation. The distributed log replaces the machine-specific installation directory with `TEXROOT/`.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
```

For a new distribution copy the resulting PDF to `Real-Analytic-Local-Smoothing-1.0.0.pdf` and the final log to `scripts/compile.log` in the repository root. Compilation timestamps can change PDF bytes. Recreate the manifest and the ZIP only when assembling a distribution.

```sh
python -X utf8 -B scripts/package.py
python -X utf8 -B verify.py --require-zip
```

## Rights

The manuscript and documentation use [CC BY 4.0](LICENSE-paper.txt). The original programs use the [MIT License](LICENSE). The bundled CFF schema retains its [own attribution and terms](scripts/cff-1.2.0/LICENSE).
