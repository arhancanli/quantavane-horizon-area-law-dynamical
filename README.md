# The areas of black hole and cosmological horizons with matter: rotating and time-dependent regions, and final areas of growing horizons

**Arhan Canli** (Quantavane). Preprint, version 2.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The inequality
For a black hole horizon of area A_b and a cosmological horizon of area A_c in a spacetime with cosmological constant Λ > 0 (units G = c = 1):

(A) A_b + A_c + √(A_b A_c) ≤ 12π/Λ

## Two horizons that may grow (added in version 2.0)
For the final areas of two future event horizons that may grow, (A) is Theorem 2 of K. Maeda, T. Koike, M. Narita and A. Ishibashi ([arXiv:gr-qc/9712029](https://arxiv.org/abs/gr-qc/9712029), 1997); what is different here are the hypotheses. The idea to follow light-like hypersurfaces from late sections back to the hole is also theirs.

**Theorem 13.** (A) holds for the final areas under these hypotheses, all of them at late times only:
- (H0) the matter obeys the dominant energy condition;
- (G1) the cross sections of both horizons do not shrink; the horizons are smooth with connected sections, and compact spacelike slices, in which closed surfaces separate, run from one to the other;
- (G2) the geometry stays bounded, up to both horizons; it need not converge;
- (G3) light from every point between the horizons reaches every generator of one of them, in a time that depends only on the distance of the point from both horizons;
- (G4) the other horizon has a redshift: its surface gravity is positive on average along each generator.

| Maeda, Koike, Narita, Ishibashi | Theorem 13 |
|---|---|
| asymptotically de Sitter, cosmic censorship, also for the apparent horizon | no condition at infinity or inside the hole; no singularity between the horizons at late times |
| marginal surfaces around the hole at late times | not assumed |
| a suitable foliation of the light-like hypersurfaces between the horizons | not assumed; creases are allowed |
| the hole's generators are complete to the future | (G4), which is stronger, but only at one of the two horizons |
| dominant energy condition | the same, at late times |
| not assumed | bounded geometry (G2), light (G3), compact slices |

Neither theorem contains the other.

**Corollary 14.** If the null energy condition holds on the earlier parts of the two event horizons, (A) holds for all pairs of earlier sections, also if the hole formed by collapse or by mergers. For holes that merge into one, A_b may be the sum of their areas.

If the final state is known to be Kerr-de Sitter, this adds nothing: then (A) is algebra together with the area theorem. In spherical symmetry there is a short direct proof (Proposition 17). Proposition 18 is an example in which both horizons grow at all times and the matter between them never settles.

## Two horizons that do not expand (version 1.0)
**Theorem 1.** (A) holds for a region between a past horizon of a black hole and a future cosmological horizon if: (H0) the dominant energy condition holds; (H1) the cross sections of both horizons do not expand; (H2) compact spacelike slices from one horizon to the other fill the region, and closed surfaces inside a slice separate it; (H3) light from every point of the region reaches the second horizon, and light from each point of the first horizon reaches each generator of the second, with delays that are under control at late times. No Killing field is assumed. (H3) cannot be dropped.

**Corollary 2.** (A) holds for stationary regions with one slice of this kind, with light rays of the same kind, and with surface gravities of the usual signs (zero is allowed). The horizons may rotate with different angular velocities, an ergoregion may reach from one to the other, and no axis is assumed. The Kerr-de Sitter solutions are an example.

**Theorem 3.** For static regions with several nondegenerate horizons, in which closed surfaces separate, (A) holds for each pair of horizons.

**Theorem 4.** With an axis and matter without angular momentum, a bound that contains the angular momentum J and the length of the longest circle around the axis.

**Proposition 12.** An example that is not stationary: light-like dust that falls into a black hole.

## What was known
- (A) for final areas: Maeda, Koike, Narita, Ishibashi, see above.
- For time symmetric slices G. W. Gibbons ([arXiv:hep-th/9809167](https://arxiv.org/abs/hep-th/9809167), p. 9, (44)) derived the inequality by a formal argument with the inverse mean curvature flow. Version 1.0 did not cite this.
- A hypothesis on late times that is weaker than convergence to a stationary state: A. Ellithy ([arXiv:2605.18730](https://arxiv.org/abs/2605.18730)), for a Penrose inequality with Λ = 0.
- The static case with one black hole: [an earlier paper](https://github.com/arhancanli/quantavane-horizon-area-law-matter). The proof here extends it.
- For Kerr-de Sitter itself (A) follows from known formulas: J. Hennig ([arXiv:1402.5198](https://arxiv.org/abs/1402.5198), (21)); M. Caldarelli, G. Cognola, D. Klemm ([arXiv:hep-th/9908022](https://arxiv.org/abs/hep-th/9908022), (41)).
- The level set method: D. Stern ([arXiv:1908.09754](https://arxiv.org/abs/1908.09754)); S. Hirsch, D. Kazaras, M. Khuri ([arXiv:2002.01534](https://arxiv.org/abs/2002.01534)).
- The area theorem without smoothness: P. Chruściel, E. Delay, G. Galloway, R. Howard ([arXiv:gr-qc/0001003](https://arxiv.org/abs/gr-qc/0001003)).
- The potentials in Section 5: their existence is a case of a theorem of G. Nöldeke and L. Samuelson (Econometrica 86 (2018) 1283, Proposition 6). They belong to the generated Jacobian equations of N. Trudinger ([arXiv:1211.4661](https://arxiv.org/abs/1211.4661)); see N. Guillen, J. Kitagawa ([arXiv:1501.07332](https://arxiv.org/abs/1501.07332)).

## What is not shown
- Growing horizons if neither of them has a redshift, or in a region whose geometry does not stay bounded; horizons that never become smooth.
- (A) at one moment while the horizons grow, other than through the final areas.
- Anything about sums over several black holes that stay apart, or about several rotating ones.
- Examples for Theorem 1 in vacuum that are not stationary. We know of none.
- Which regions give equality in (A).
- Λ = 0 and quantum corrections. Under the null energy condition alone (A) is false: Schwarzschild-de Sitter with a smaller constant Λ' < Λ, which has negative energy density, is a counterexample.

## Programs
Python 3.9 or newer; numpy and scipy for `kds_slice.py`. Each program ends with one RESULT line and contains controls: wrong formulas that it has to reject. No proof depends on a program.

| Program | What it tests |
|---|---|
| `exact_checks.py` | exact: relations between areas and angular momentum for Kerr-de Sitter, the spacelike slices, the numbers of the dust example, the boundary terms of Proposition 5 |
| `time_dependent.py` | floating point: formula (9) in a metric that depends on time; the light rays of the dust example |
| `kds_slice.py` | floating point: Proposition 5 on a slice of Kerr-de Sitter, where it is an equality; the numbers for Theorem 4 |
| `growing_horizons.py` | exact: the boundary terms (16) in Schwarzschild-de Sitter and (22) in Vaidya-de Sitter; floating point: formula (21) along light rays through infalling dust, and a region in which both horizons grow |

    cd programs && ./run_and_check.sh python3 growing_horizons.py

The paper compiles with any LaTeX: `pdflatex main.tex` twice.

## Changes since version 1.0
Sections 11 to 13 and `growing_horizons.py` were added; title, abstract and the text on earlier work were changed; the formula of Gibbons is now cited. The statements and formulas of version 1.0 have kept their numbers.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
