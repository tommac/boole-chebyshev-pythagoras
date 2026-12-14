# Dynamical defect rigidity under the Boole–Chebyshev doubling map, dyadic ghost functions, and an altitude-free proof of the Pythagorean theorem

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25182230.svg)](https://doi.org/10.5281/zenodo.25182230)

## Abstract

Fix a unit segment in an Archimedean Hilbert plane satisfying Playfair's parallel postulate (without assuming Dedekind completeness), and let $\mathcal{R}^+ \subseteq (0, \infty)$ be the set of realizable segment lengths. Without dropping an altitude to any hypotenuse, defining area, drawing circles, using trigonometry, or leaving the plane, parallel-intercept constructions prove that $\mathcal{R}^+ = \mathbb{F} \cap (0, \infty)$ for an ordered subfield $\mathbb{F} \subseteq \mathbb{R}$ on which $\varphi(u) = H(1, u) \in \mathcal{R}^+$ satisfies $\varphi(u)\varphi(v) = (1 - uv)\varphi((u+v)/(1-uv))$ whenever $u, v \in \mathcal{R}^+$ and $uv < 1$. Setting $v = u \in \mathcal{R}^+ \cap (0, 1)$ with leg-swap symmetry shows that $Q(u) = \varphi(u)^2/(1 + u^2)$ obeys $Q(T(u)) = Q(u)^2$ on $\mathcal{R}^+ \setminus \{1\}$ under the folded Boole–Chebyshev map $T(u) = 2u/|1 - u^2|$. Assuming zero regularity on $\varphi : \mathcal{R}^+ \to (0, \infty)$ for any subfield $\mathbb{F} \subseteq \mathbb{R}$, we classify all solutions of leg-swap symmetry, sub-unit doubling, and coarse ratio boundedness as the restricted dyadic ghost functions $\{\varphi_\alpha|_{\mathcal{R}^+}\}_{\alpha > 0}$ supported on $E = \bigcup_{k \ge 0} T^{-k}(\{1\})$: on every Pythagorean subfield $\mathbb{F} \subseteq \mathbb{R}$, the strict right-triangle side bounds $\max(1, u) < \varphi_\alpha(u) < 1 + u$ hold everywhere if and only if $1 \le \alpha < 2$. On any subfield $\mathbb{F} \subseteq \mathbb{R}$, the single rational instance $(1, 1/2)$ forces $\alpha = 1$ and $a^2 + b^2 = c^2$ for all right triangles. Four Choice-free ($\mathrm{ZF}$) counterexamples prove mutual independence on $(0, \infty)$.

## What was done

- Zero-regularity functional classification on ordered-subfield cones and dyadic ghost functions (Theorem 1): on the positive cone R^+ = F cap (0, infty) of any subfield F <= R (without continuity, monotonicity, or measurability on phi : R^+ -> (0, infty)), leg-swap symmetry, sub-unit doubling under the folded Boole-Chebyshev rational map T(u) = 2u / |1 - u^2|, and coarse ratio boundedness classify all solutions as the restricted dyadic ghost functions {phi_alpha|_{R^+}}, whose strict right-triangle side-bound window max(1, u) < phi_alpha(u) < 1 + u is [1, 2) on every Pythagorean subfield F <= R (including R and R cap Q-bar) and (1/2, 2) on Q.
- Thales parallel-intercept subfield closure and altitude-free, area-free Pythagorean theorem (Lemma 4, Proposition 5 & Theorem 3): proves purely from Hilbert's planar Incidence, Order, Congruence, Playfair's parallel postulate, and Archimedes (without Dedekind completeness, circles, area, or altitudes dropped to hypotenuses) that realizable segment-length ratios form the positive cone R^+ of an ordered Pythagorean subfield of R on which SAS right-triangle similarity and the five-point sub-unit rectangle law phi(u) phi(v) = (1 - uv) phi((u + v)/(1 - uv)) (uv < 1) hold, forcing a^2 + b^2 = c^2 via either dense-rational leg-monotonicity or the single rational instance (1, 1/2).
- Choice-free (ZF) mutual independence (Proposition 2): constructs four explicit ZF counterexample functions showing leg-swap symmetry, sub-unit doubling, coarse ratio boundedness, and the single asymmetric instance (1, 1/2) are mutually independent.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (11 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic polynomial identities in Q[u, v, Phi_u] and Q[alpha], exhaustive coprime parity invariants, exact Q(sqrt(26)) arithmetic and two-step (0,1)-exit of 1/5, and finite-level E_0..E_10 dyadic ghost checks. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026boolepythagoras,
  author = {Maciejewski, Tom},
  title  = {Dynamical defect rigidity under the {Boole}–Chebyshev doubling map, dyadic ghost functions, and an altitude-free proof of the {Pythagorean} theorem},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25182230},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
