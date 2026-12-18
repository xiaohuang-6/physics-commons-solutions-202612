# PC-90317: Range-One Chern Spectrum Flatness as Band Rank Grows

## Summary

For range-one Hermitian Bloch matrices $H(x) = \sum_{a,b=-1}^1 H_{ab} e^{2\pi i(a x_1 + b x_2)}$ on $\mathbb{T}^2 = \mathbb{R}^2/\mathbb{Z}^2$ with finite orbital dimension $N > k$, $k$ upper bands within $\varepsilon \in [0, 1/2)$ of $1$, $N-k$ lower bands within $\varepsilon$ of $0$, and upper Chern number $c(P) = 1$, this solution establishes:

1. **Unrestricted-$N$ positivity ($\varepsilon_k > 0$ for all $k \ge 1$):** Proved rigorously via an explicit $9k$-orbital dimension reduction theorem ($K_3$ trigonometric interpolation on $G_3 = \{0, 1/3, 2/3\}^2$ with $\|K_3\|_1 = 25/9$ and gap-open compression for $\varepsilon < 1/10$), combined with compactness, exterior power $\Lambda^k P$, UFD factorization over $\mathbb{C}[z_1, z_2]$, and Stokes' theorem ([`proof.md`](file:./proof.md), Theorems 1–2).
2. **Asymptotic constructive lower bound ($\liminf_{k\to\infty}\frac{\log(1/\varepsilon_k)}{k} \ge \frac{\pi}{2}$):** Proved constructively by discretizing the continuum Lowest Landau Level (LLL) projection on $L\times L$ supercells with pixel mesh $M = \max(20, 2L)$ ($N = L^2 M^2$), folding into range-1 supercells, bounding idempotency via Poisson summation ($\le 9 e^{-\frac{\pi}{2}M^2}$) and truncation via Schur's test ($\le \frac{1.81}{L} e^{-\frac{\pi}{2}L^2}$), and padding arbitrary $k$ via $L = \lfloor\sqrt{k}\rfloor$ ([`proof.md`](file:./proof.md), Theorems 3–4).
3. **Optimality within magnetic/convex-tiling mechanisms:** Constant $B \equiv 2\pi k$ maximizes horizontal/vertical Agmon crossing action ($\le \frac{\pi}{2}k$ by Cauchy-Schwarz), and Steiner's area formula bounds non-range-1 convex tile separation by $d_{\min}^2 \le 4/\pi$ (Voronoi maximum $1.000000$ at the square lattice) ([`proof.md`](file:./proof.md), Theorem 5).
4. **Zero-float certified small-$k$ bounds:** Pure-integer 2D/3D De Casteljau Bernstein subdivision over 4 Weierstrass charts certifies $\varepsilon_1 \le \frac{514}{100000}$ ($N=2$, $\log(1/\varepsilon_1) \ge 5.2707$) and $\varepsilon_2 \le \frac{19}{1000000}$ ($N=4$, $\frac{1}{2}\log(1/\varepsilon_2) \ge 5.4355$) with exact homotopy Chern $c=1$ ([`verify.py`](file:./verify.py), [`submission/certificate.json`](file:./submission/certificate.json)).
5. **Open boundary:** A matching general upper bound on $\limsup_{k\to\infty}\frac{\log(1/\varepsilon_k)}{k}$ remains open. In particular, whether both limits equal $\pi/2$, converge to a larger finite constant, or diverge to $+\infty$ is not resolved here.

## Results Summary

| Construction / Witness | $k$ | $N$ | Certified / Computed $\varepsilon$ | $\frac{\log(1/\varepsilon)}{k}$ | Chern $c$ | Status |
| --- | ---: | ---: | --- | ---: | ---: | --- |
| Exact witness (`k1_N2`) | 1 | 2 | $\le 514/100000 = 0.00514$ | $\ge 5.2707$ | $+1$ | Zero-float certified (`verify.py`) |
| Exact PH witness (`k2_N4`) | 2 | 4 | $\le 19/1000000 = 1.9\times 10^{-5}$ | $\ge 5.4355$ | $+1$ | Zero-float certified (`verify.py`) |
| LLL supercell $(L=1, M=4)$ | 1 | 16 | $5.316560\times 10^{-2}$ | $2.9343$ | $+1$ | Numerical cross-check (`independent_check.py`) |
| LLL supercell $(L=2, M=4)$ | 4 | 64 | $1.567562\times 10^{-4}$ | $2.1902$ | $+1$ | Numerical cross-check (`independent_check.py`) |
| LLL supercell $(L=3, M=4)$ | 9 | 144 | $2.542732\times 10^{-8}$ | $1.9430$ | $+1$ | Numerical cross-check (`independent_check.py`) |
| LLL supercell $(L=3, M=6)$ | 9 | 324 | $3.905798\times 10^{-8}$ | $1.8954$ | $+1$ | Numerical cross-check (`independent_check.py`) |
| LLL supercell $(L=4, M=5)$ | 16 | 400 | $2.907063\times 10^{-13}$ | $1.8042$ | $+1$ | Numerical cross-check (`independent_check.py`) |
| Asymptotic LLL theorem | $k \to \infty$ | $O(k^2)$ | $\le \frac{2}{\sqrt{k}-1} e^{-\frac{\pi}{2}(k - 2\sqrt{k} + 1)}$ | $\ge \frac{\pi}{2} \approx 1.5708$ | $+1$ | Proved (`proof.md`, Thm. 4) |

## Files and Verification

- [`proof.md`](file:./proof.md) — Complete proofs of Theorems 1–6 and explicit boundary of the remaining open problem.
- [`submission/certificate.json`](file:./submission/certificate.json) — Exact rational witnesses for `(k=1, N=2)` and `(k=2, N=4)`, theorem constants, and LLL/folded benchmark parameters.
- [`verify.py`](file:./verify.py) — Zero-float pure-Python (`Fraction`/integer) verifier implementing 2D & 3D Weierstrass-Bernstein certification, exact `K_3` & LLL rational inequalities, and 5 adversarial negative/mutation controls.
- [`independent_check.py`](file:./independent_check.py) — Independent NumPy/SciPy numerical cross-check (dense grids, Nelder-Mead continuous refinement, Fukui-Hatsugai-Suzuki Chern numbers, exact analytical Berry curvature quadrature, SVD $9k$-compression test, LLL scaling, 2-band folded QWZ models, and Voronoi search).
- [`check_output.txt`](file:./check_output.txt) — Verbatim output from running `verify.py` and `independent_check.py`.
- [`log.md`](file:./log.md) — Chronological record of exploration, derivations, fixes, and verification runs.
- [`issue_draft.md`](file:./issue_draft.md) — Ready-to-review Physics Commons submission draft (checkboxes left unchecked pending approval).
- [`LICENSE`](file:./LICENSE) — Dual Apache-2.0 / CC BY 4.0 license.

## Reproduction

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py
```

## Sources

1. *The impossibility of exactly flat non-trivial Chern bands in strictly local periodic tight binding models* — [arXiv:1311.4956](https://arxiv.org/abs/1311.4956)
2. *Compactly-supported Wannier functions and algebraic K-theory* — [arXiv:1608.04696](https://arxiv.org/abs/1608.04696)
3. *Band flatness optimization through complex analysis* — [arXiv:1511.03295](https://arxiv.org/abs/1511.03295)
4. *Correlations and entanglement in flat band models with variable Chern numbers* — [arXiv:1407.0329](https://arxiv.org/abs/1407.0329)
