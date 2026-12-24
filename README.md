# The areas of the black hole and cosmological horizons of rotating and time-dependent spacetimes with matter

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The result
Consider a region of a spacetime with cosmological constant Λ > 0 (units G = c = 1) between a past horizon of a black hole, with area A_b, and a future cosmological horizon, with area A_c.

**Theorem 1.** The inequality

(A) A_b + A_c + √(A_b A_c) ≤ 12π/Λ

holds under these hypotheses:
- (H0) the matter obeys the dominant energy condition;
- (H1) both horizons are smooth null hypersurfaces whose cross sections do not expand; the black hole horizon is the past boundary and the cosmological horizon the future boundary of the region;
- (H2) compact spacelike slices from one horizon to the other fill the region, labelled by a time that runs from −∞ to ∞, and closed surfaces inside a slice separate it;
- (H3) light from every point of the region reaches the second horizon, and light from each point of the first horizon reaches each generator of the second, with delays that are under control at late times. This cannot be dropped: in the extended Schwarzschild-de Sitter spacetime there is a region with (H0) to (H2) for which (A) is false.

No Killing field is assumed.

**Corollary 2.** (A) holds for stationary regions with one slice of this kind, with light rays of the same kind, and with surface gravities of the usual signs (zero is allowed). The horizons may rotate with different angular velocities, an ergoregion may reach from one horizon to the other, and no axis is assumed. The Kerr-de Sitter solutions are an example.

**Theorem 3.** For static regions with several nondegenerate horizons, in which closed surfaces separate, (A) holds for each pair of horizons.

**Theorem 4.** With an axis and matter without angular momentum, a bound that contains the angular momentum J and the length of the longest circle around the axis.

**Proposition 12.** An example that is not stationary: light-like dust that falls into a black hole. There A_b is the area of the early black hole (past horizon) and A_c that of the late cosmological horizon.

## What was known
- K. Maeda, T. Koike, M. Narita, A. Ishibashi ([arXiv:gr-qc/9712029](https://arxiv.org/abs/gr-qc/9712029), Theorem 2) derived (A) in 1997 without equilibrium, for two future event horizons that may grow, under the hypothesis that null hypersurfaces between them carry a suitable foliation. Here no foliation is assumed, but the horizons do not expand; two future horizons that grow are not covered. Neither result contains the other.
- The static case with one black hole: [the first paper](https://github.com/arhancanli/quantavane-horizon-area-law-matter). The proof here extends it.
- For Kerr-de Sitter itself (A) follows from known formulas: J. Hennig ([arXiv:1402.5198](https://arxiv.org/abs/1402.5198), (21)); M. Caldarelli, G. Cognola, D. Klemm ([arXiv:hep-th/9908022](https://arxiv.org/abs/hep-th/9908022), (41)).
- The level set method: D. Stern ([arXiv:1908.09754](https://arxiv.org/abs/1908.09754)); S. Hirsch, D. Kazaras, M. Khuri ([arXiv:2002.01534](https://arxiv.org/abs/2002.01534)).
- The potentials in Section 5: their existence is a case of a theorem of G. Nöldeke and L. Samuelson (Econometrica 86 (2018) 1283, Proposition 6). They belong to the generated Jacobian equations of N. Trudinger ([arXiv:1211.4661](https://arxiv.org/abs/1211.4661)); see N. Guillen, J. Kitagawa ([arXiv:1501.07332](https://arxiv.org/abs/1501.07332)).

## What is not shown
- Horizons that grow, black holes that form by collapse and have no past horizon, black holes that merge.
- Further examples that are not stationary. We know of none in vacuum.
- Anything about sums over several black holes, or about several rotating ones.
- Which regions give equality in (A).
- Λ = 0 and quantum corrections. Under the null energy condition alone (A) is false: Schwarzschild-de Sitter with a smaller constant Λ' < Λ, which has negative energy density, is a counterexample.

## Programs
Python 3.9 or newer; numpy and scipy for `kds_slice.py`. Each program ends with one RESULT line and contains controls: wrong formulas that it has to reject. No proof depends on a program.

| Program | What it tests |
|---|---|
| `exact_checks.py` | exact: relations between areas and angular momentum for Kerr-de Sitter, the spacelike slices, the numbers of the dust example, the boundary terms of Proposition 5 |
| `time_dependent.py` | floating point: formula (9) in a metric that depends on time; the light rays of the dust example |
| `kds_slice.py` | floating point: Proposition 5 on a slice of Kerr-de Sitter, where it is an equality; the numbers for Theorem 4 |

    cd programs && ./run_and_check.sh python3 exact_checks.py

The paper compiles with any LaTeX: `pdflatex main.tex` twice.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
