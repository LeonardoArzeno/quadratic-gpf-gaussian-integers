# The Greatest Prime Factor of $\alpha^2 \pm i$ and $\alpha^4 + 1$ in the Gaussian Integers

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25568818.svg)](https://doi.org/10.5281/zenodo.25568818)

**Author:** Leonardo Arzeno ([ORCID: 0009-0006-0536-4673](https://orcid.org/0009-0006-0536-4673))  
**Zenodo Preprint (v1.0.0):** [https://doi.org/10.5281/zenodo.25568818](https://doi.org/10.5281/zenodo.25568818) (Concept DOI: [10.5281/zenodo.25568817](https://doi.org/10.5281/zenodo.25568817))

## Main Results

Over $\mathbb{Z}[i]$, $z^2 + 1 = (z - i)(z + i)$ is reducible, while the level-2 cyclotomic polynomial $\alpha^4 + 1 = (\alpha^2 - i)(\alpha^2 + i)$ splits into two **irreducible** quadratic polynomials over $\mathbb{Q}(i)$. Combining a new exact smooth $8$-to-$1$ Gauss correspondence on the class-number-one cyclotomic ring $\mathbb{Z}[\zeta_8]/\mathbb{Z}[i]$ (handling the infinite unit group $\langle 1 + \sqrt{2} \rangle$ via a smooth partition of unity on $|r + s\zeta_8| / |r - s\zeta_8|$ and twin Gaussian reciprocity laws) with our additively structured spectral large sieve on $\mathrm{SL}_2(\mathbb{Z}[i])$ ([doi:10.5281/zenodo.25559789](https://doi.org/10.5281/zenodo.25559789)), Watt's Kuznetsov trace formula at trivial nebentypus ($q_0 = 1$), Blomer–Brumley's $\theta = \frac{7}{64}$, and Harman's sieve:

- **Theorem 1.1 (Greatest prime factor beyond $\mathrm{N}(\alpha)^{1.3}$):**
  For every sufficiently large $X$, there exists $\alpha \in \mathbb{Z}[i]$ with $\mathrm{N}(\alpha) \in [X, 2X]$ such that
  $$P^+_{\mathbb{Z}[i]}(\alpha^2 - i) > \mathrm{N}(\alpha)^{1.30008} > \mathrm{N}(\alpha)^{1.3}$$
  (and identically for $\alpha^2 + i$). Consequently, $P^+_{\mathbb{Z}[i]}(\alpha^4 + 1) > \mathrm{N}(\alpha)^{1.3}$ infinitely often.

- **Theorem 1.2 (2D equidistribution of quadratic roots modulo Gaussian primes):**
  The normalized roots $\nu / p \in \mathbb{C}/\mathbb{Z}[i]$ of $\nu^2 \equiv \pm i \pmod{p}$ are equidistributed in the 2D complex torus $\mathbb{C}/\mathbb{Z}[i]$ as $p$ ranges over Gaussian primes of norm $\le X$.

- **Theorem 1.3 (Type I and Type II equidistribution in $\mathbb{Z}[i]$):**
  Full Gaussian-integer analogues of Pascadi's Type I ($D \ll X^{-\varepsilon}\min(X^{1/2}, X^{(1-2\theta\alpha)/(2-5\theta)})$) and Type II estimates at $\theta = \frac{7}{64}$.

## Repository Contents

- `paper/quadratic_gpf_gaussian_integers.tex` & `.pdf` — Complete self-contained manuscript (including the pointwise exceptional bound over $\mathbb{Z}[i]$ via Watt's Kuznetsov + Weil–Estermann, smooth level-averaged exponential-sum bounds via Watt Theorem 8 + Mellin inversion, full Type II dispersion derivation, and the $\mathbb{Z}[i]$ analogue of Duke–Friedlander–Iwaniec's Theorem S).
- `scripts/verify_quadratic_gpf_Zi.py` & `_output.txt` — Independent Python/SymPy + finite $\mathbb{Z}[i]$ verification suite (`PY_EXIT=0`, 51 odd primes + 4 composites to `5.33e-15`, 37,232 reciprocity pairs to `2.22e-16`, all 6 Harman integrals confirming conservative $\bar{\omega} = 1.300086 > 1.30008$, numerical ODE estimate $\approx 1.30031$).
- `lean/QuadraticGpfZi.lean` & `_compile.log` — Lean 4 + Mathlib formal certification (7 theorems, zero `sorry`, zero warnings, standard axioms only).
