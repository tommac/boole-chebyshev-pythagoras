# Dynamical defect rigidity under the Boole–Chebyshev doubling map, dyadic ghost geometries, and an altitude-free proof of the Pythagorean theorem

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24940754.svg)](https://doi.org/10.5281/zenodo.24940754)

## Abstract

Let $\varphi(u) = H(1, u)$ denote the hypotenuse length of a right triangle with legs $(1, u)$ in an Archimedean Hilbert plane satisfying Playfair's parallel postulate. Without dropping an altitude to any hypotenuse, introducing any notion of area, drawing any circle, invoking trigonometric functions, leaving two dimensions, or assuming continuity or monotonicity of $\varphi$, an elementary five-point rectangle construction yields $\varphi(u)\varphi(v) = (1 - uv)\varphi((u+v)/(1-uv))$ for all $u, v > 0$ with $uv < 1$. Setting $v = u \in (0, 1)$ and combining with leg-swap symmetry shows that the normalized Pythagorean quotient $Q(u) = \varphi(u)^2/(1 + u^2)$ obeys the exact squaring law $Q(T(u)) = Q(u)^2$ for all $u \neq 1$ under the Boole–Chebyshev doubling map $T(u) = 2u/|1 - u^2|$. Assuming zero regularity on $\varphi : (0, \infty) \to (0, \infty)$, we classify all solutions of leg-swap symmetry, sub-unit doubling, and coarse ratio boundedness: $\varphi(u) = \sqrt{1 + u^2}$ holds unconditionally outside the countable preimage tree $E = \bigcup_{k \ge 0} T^{-k}(\{1\})$, while on $E$ the complete solution space is a one-parameter family of dyadic ghost functions $\{\varphi_\alpha\}_{\alpha > 0}$, which satisfy the strict triangle inequality $\max(1, u) < \varphi_\alpha(u) < 1 + u$ everywhere if and only if $1 \le \alpha < 2$. A single asymmetric instance $(u, v) = (1, 1/2)$ eliminates every ghost $\alpha \neq 1$ via coprime parity invariants of $T$-orbits, forcing $a^2 + b^2 = c^2$. Explicit Choice-free ($\mathrm{ZF}$) counterexamples establish the strict mutual independence of all four hypotheses.

## What was done

- Zero-regularity functional classification and dyadic ghost family (Theorem 1): without continuity, monotonicity, or measurability assumptions on phi : (0, infty) -> (0, infty), leg-swap symmetry, sub-unit doubling under the Boole-Chebyshev rational map T(u) = 2u / |1 - u^2|, and coarse ratio boundedness classify the complete solution space as the one-parameter dyadic ghost family {phi_alpha}_{alpha > 0}, which satisfies the strict geometric triangle inequality max(1, u) < phi_alpha(u) < 1 + u everywhere if and only if 1 <= alpha < 2.
- Coprime parity elimination and altitude-free, area-free Pythagorean theorem (Theorem 1(4) & Theorem 3): proves via a five-point sub-unit rectangle construction in an Archimedean Hilbert plane with Playfair's parallel postulate—using no altitudes to hypotenuses, no area, no circles, no trigonometry, and no 3D embeddings—that phi(u) phi(v) = (1 - uv) phi((u + v)/(1 - uv)) for uv < 1, and shows the single asymmetric instance (u, v) = (1, 1/2) eliminates every ghost alpha != 1 to force a^2 + b^2 = c^2.
- Choice-free (ZF) mutual independence (Proposition 2): constructs four explicit ZF counterexamples showing leg-swap symmetry, sub-unit doubling, coarse ratio boundedness, and the single asymmetric instance are strictly independent.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (12 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; under a second) checking exact rational sub-unit composition and defect amplification, coprime parity sum-of-squares squaring, the [1, 2) dyadic ghost window across E_0..E_10, and all four ZF counterexamples. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026boolepythagoras,
  author = {Maciejewski, Tom},
  title  = {Dynamical defect rigidity under the {Boole}–Chebyshev doubling map, dyadic ghost geometries, and an altitude-free proof of the {Pythagorean} theorem},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24940754},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
