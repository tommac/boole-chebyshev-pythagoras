# Dynamical defect rigidity under the Boole–Chebyshev doubling map, dyadic ghost functions, and an altitude-free proof of the Pythagorean theorem

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25215567.svg)](https://doi.org/10.5281/zenodo.25215567)

## Abstract

For any subfield $\mathbb{F} \subseteq \mathbb{R}$ with positive cone $\mathcal{R}^+ := \mathbb{F} \cap (0, \infty)$ and any function $\varphi : \mathcal{R}^+ \to (0, \infty)$ without continuity, monotonicity, or measurability hypotheses, reciprocal leg-swap symmetry (R1) and sub-unit doubling (R2) imply that $Q(u) := \varphi(u)^2/(1 + u^2)$ satisfies $Q(T(u)) = Q(u)^2$ on $\mathcal{R}^+ \setminus \{1\}$ under the piecewise-rational folded tangent-doubling map $T(u) = 2u/|1 - u^2|$. Adjoining coarse ratio boundedness (R3) classifies all solutions on $\mathcal{R}^+$ as the restricted dyadic ghost functions $\{\varphi_\alpha|_{\mathcal{R}^+}\}_{\alpha > 0}$ whose deviations $\varphi_\alpha(u) - \sqrt{1 + u^2}$ vanish outside $E = \bigcup_{k \ge 0} T^{-k}(\{1\})$, with strict right-triangle side-bound window $\max(1, u) < \varphi_\alpha(u) < 1 + u$ given by $1 \le \alpha < 2$ on every Pythagorean subfield $\mathbb{F} \subseteq \mathbb{R}$ and $1/2 < \alpha < 2$ on $\mathbb{Q}$. Together with (R1)–(R2), the single rational identity $\varphi(1)\varphi(1/2) = \frac{1}{2}\varphi(3)$ already forces $Q(1/2) = Q(3)$ and $\varphi(1) = \sqrt{2}$, and adjoining (R3) eliminates nonterminating-orbit defects to force $\varphi(u) = \sqrt{1 + u^2}$ on $\mathcal{R}^+$. Four Choice-free ($\mathrm{ZF}$) witnesses establish mutual independence on $(0, \infty)$. In any Archimedean Hilbert plane satisfying Playfair's parallel postulate (without geometric Dedekind completeness), rational-cut segment measurement and an orthogonal-grid sub-unit rectangle construction—using no altitudes dropped to hypotenuses, area, circles, or trigonometry—verify these laws on realizable lengths $\mathcal{R}^+$, yielding $a^2 + b^2 = c^2$.

## What was done

- Zero-regularity functional classification on ordered-subfield cones and dyadic ghost functions (Theorem 1): on the positive cone R^+ = F cap (0, infty) of any subfield F <= R (without continuity, monotonicity, or measurability on phi : R^+ -> (0, infty)), leg-swap symmetry (R1), sub-unit doubling (R2) under the piecewise-rational folded tangent-doubling map T(u) = 2u / |1 - u^2| (whose unfolded map 2u/(1-u^2) conjugates via x = -1/u to half of Boole's transformation (x - 1/x)/2 and satisfies z(T(u)) = 2 z(u)^2 - 1 for z(u) = (1 - u^2)/(1 + u^2)), and coarse ratio boundedness (R3) classify all solutions as the restricted dyadic ghost functions {phi_alpha|_{R^+}} whose deviations from sqrt(1 + u^2) vanish outside E, with strict right-triangle side-bound window [1, 2) on every Pythagorean subfield F <= R and (1/2, 2) on Q; moreover (R1)-(R2) and phi(1) phi(1/2) = (1/2) phi(3) already force Q(1/2) = Q(3) and Q(1) = 1 prior to (R3).
- Archimedean segment-length representation, Thales subfield closure, and orthogonal-grid Pythagorean theorem (Lemmas 3-4, Proposition 5 & Theorem 3): constructs the normalized real length embedding from Hilbert's Archimedean segment axioms via rational cuts (without geometric Dedekind completeness), proves ordered-subfield closure of realizable lengths R^+ and SAS right-triangle similarity with explicit parallel-projection order transfer and degenerate-scale handling, and derives the orthogonal-grid sub-unit composition law phi(u) phi(v) = (1 - uv) phi((u + v)/(1 - uv)) (uv < 1) without altitudes dropped to hypotenuses, area, circles, or trigonometry.
- Choice-free (ZF) mutual independence with explicit negative-failure witnesses (Proposition 2): constructs four explicit ZF functions separating (R1), (R2) (failing at u = 1/4 with 81/64 != 17/16), (R3) (unbounded grand-orbit witness on [4]_T with Q = 1 on E), and the single rational instance (1, 1/2).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (13 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking symbolic polynomial identities in Q[u, v, phi(u)^2] and Q[alpha] (including normalized half-Boole conjugacy and signed Chebyshev lift z(T(u)) = 2 z(u)^2 - 1), coprime parity transitions across 1 <= p, q <= 25 (p != q), floating-point dyadic preimage levels E_0..E_10 (2,047 distinct points, parent-image and reciprocal consistency), and exact Q / Q(sqrt(26)) plus 15-step floating-point and negative-direction checks for all four ZF independence witnesses. |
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
  doi    = {10.5281/zenodo.25215567},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
