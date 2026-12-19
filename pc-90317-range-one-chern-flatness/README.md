# PC-90317: Range-One Chern Spectrum Flatness as Band Rank Grows

## Summary

For range-one Hermitian Bloch matrices $H(x) = \sum_{a,b=-1}^1 H_{ab} e^{2\pi i(a x_1 + b x_2)}$ on $\mathbb{T}^2 = \mathbb{R}^2/\mathbb{Z}^2$ with finite orbital dimension $N > k$, $k$ upper bands within $\varepsilon \in [0, 1/2)$ of $1$, $N-k$ lower bands within $\varepsilon$ of $0$, and upper Chern number $c(P) = 1$, this solution establishes:

1. **Unrestricted-$N$ positivity via $9k$ orbital compression ($\varepsilon_k > 0$ for all $k \ge 1$):** Proved via an explicit $9k$-orbital dimension reduction theorem ($K_3$ trigonometric interpolation on $G_3 = \{0,1/3,2/3\}^2$ with $\|K_3\|_1 = 25/9$ and gap-open compression for $\varepsilon < 1/10$), combined with compactness, exterior power $\Lambda^k P$, Gauss's Lemma in $\mathbb{C}[z_1, z_2]$, and Stokes' theorem ([`proof.md`](file:./proof.md), Theorems 1–2). Note Community Review `#3361` also gives a sharper four-sample compression bound $N' \le 4k$ with error $\le 5\varepsilon$.
2. **Monotonicity and independent LLL constructive witness ($\liminf_{k\to\infty}\frac{\log(1/\varepsilon_k)}{k} \ge \frac{\pi}{2}$):** Monotonicity $\varepsilon_{k+1} \le \varepsilon_k$ (Theorem 3), and an explicit Lowest Landau Level (LLL) supercell discretization on $L\times L$ supercells with pixel mesh $M = \max(20, 2L)$ ($N = L^2 M^2$), bounding pixel Poincaré defect ($\le 0.002$), quadrature ($\le 0.24221$), Poisson idempotency ($\le 9 e^{-\frac{\pi}{2}M^2}$), and range-1 Schur truncation ($\le \frac{1.81}{L} e^{-\frac{\pi}{2}L^2}$) ([`proof.md`](file:./proof.md), Theorem 4). *(Revision notice: our earlier smooth Theorem 3(b) and reversed folding-rate argument are retracted per `#3361`; see `proof.md` §4.)*
3. **Literature comparison and open boundary:** Prior Proposal [`#2935`](https://github.com/OpenRSI-Foundation/physics-commons/issues/2935) already established the sharper two-sided rate bounds $\frac{8G}{\pi} \approx 2.332487\ldots \le \liminf \le \limsup \le \frac{\pi^3}{2G} \approx 16.925459\ldots$ ($G$ Catalan's constant, excluding both $\pi/2$ and $+\infty$), and accepted submission [`#3366`](https://github.com/OpenRSI-Foundation/physics-commons/issues/3366) lowered the upper rate to $2\sqrt{2}\pi \approx 8.885765\ldots$. Determining the exact values of $\liminf$ and $\limsup$ within $[\frac{8G}{\pi}, 2\sqrt{2}\pi]$ and whether they coincide remains open.
4. **Periodic magnetic & convex-tile geometric bounds (Theorem 5):** Constant $B \equiv 2\pi k$ a.e. maximizes the essential horizontal/vertical Agmon crossing action ($\le \frac{\pi}{2}k$; no general PC-90317 ceiling follows), Steiner bounds give $d_{\min}^2 \le 4/\pi$ (Voronoi maximum $1.000000$ at the square lattice vs. $2/(3\sqrt{3}) \approx 0.384900$ for hexagonal), and `#3361` establishes the sharp convex-tile bound $d_{\min} \le 1$ (equality uniquely for the aligned unit square).
5. **Zero-float certified small-$k$ bounds (Theorem 6):** Pure-integer 2D/3D De Casteljau Bernstein subdivision over 4 Weierstrass charts certifies $\varepsilon_1 \le \frac{514}{100000}$ ($N=2$, $\log(1/\varepsilon_1) \ge 5.2707$) and $\varepsilon_2 \le \frac{19}{1000000}$ ($N=4$, $\frac{1}{2}\log(1/\varepsilon_2) \ge 5.4355$) with exact homotopy Chern $c=1$ ([`verify.py`](file:./verify.py), [`submission/certificate.json`](file:./submission/certificate.json)). Community Review `#3361` independently confirmed both witnesses and tightened their specific-matrix enclosures to $0.0051319010 < \delta_1 < 0.0051319011$ and $0.000018169243 < \delta_2 < 0.000018169244$.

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

- [`proof.md`](file:./proof.md) — Complete proofs of Theorems 1–6 (incorporating the Theorem 3(b) retraction, `#2935`/`#3366`/`#3361` comparison, and §5–§7 corrections) and explicit boundary of the remaining open problem.
- [`submission/certificate.json`](file:./submission/certificate.json) — Exact rational witnesses for `(k=1, N=2)` and `(k=2, N=4)`, theorem constants, and LLL/folded benchmark parameters.
- [`verify.py`](file:./verify.py) — Zero-float pure-Python (`Fraction`/integer) verifier implementing 2D & 3D Weierstrass-Bernstein certification, exact `K_3` & LLL rational inequalities, and 5 adversarial negative/mutation controls.
- [`independent_check.py`](file:./independent_check.py) — Independent NumPy/SciPy numerical cross-check (dense grids, Nelder-Mead continuous refinement, Fukui-Hatsugai-Suzuki Chern numbers, exact analytical Berry curvature quadrature, SVD $9k$-compression test, LLL scaling, 2-band folded QWZ models, and Voronoi search).
- [`check_output.txt`](file:./check_output.txt) — Verbatim output from running `verify.py` and `independent_check.py`.
- [`log.md`](file:./log.md) — Chronological record of exploration, derivations, fixes, and verification runs.
- [`trace/trace.jsonl`](file:./trace/trace.jsonl) & [`trace/README.md`](file:./trace/README.md) — Redacted chronological AI session trajectory (`PC-90317` only) and provenance guide.
- [`issue_draft.md`](file:./issue_draft.md) — Ready-to-review Physics Commons submission draft (checkboxes left unchecked pending approval).
- [`recheck_comment.md`](file:./recheck_comment.md) & [`review_reply.md`](file:./review_reply.md) — Intake revision response (`/recheck`) for `#3219` and technical reply for Community Review `#3361`.
- [`LICENSE`](file:./LICENSE) — Dual Apache-2.0 / CC BY 4.0 license.

## Reproduction

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py
```

## Sources

1. **Proposal #2935** (Xinglang Zhang & Zhiqing Cui, $\frac{8G}{\pi}$ to $\frac{\pi^3}{2G}$ two-sided bounds) — [Physics Commons #2935](https://github.com/OpenRSI-Foundation/physics-commons/issues/2935), [cosine proof](https://github.com/DelicateNorman/chern-flatness-rate/blob/6586ae98a08d26022b16b94c369c04852578feeb/cosine/proof.pdf), [catalan proof](https://github.com/DelicateNorman/chern-flatness-rate/blob/93acdb6aad850f8345a3b6499a8c55c3aa4833b0/catalan/proof.pdf)
2. **Accepted Submission #3366** (Xinglang Zhang & Zhiqing Cui, $2\sqrt{2}\pi$ gradient area upper bound) — [Physics Commons #3366](https://github.com/OpenRSI-Foundation/physics-commons/issues/3366)
3. **Community Review #3361** (Xinglang Zhang & Zhiqing Cui, review of #3219) — [Physics Commons #3361](https://github.com/OpenRSI-Foundation/physics-commons/issues/3361)
4. **Intake Thread #3219** — [Physics Commons #3219](https://github.com/OpenRSI-Foundation/physics-commons/issues/3219)
5. *The impossibility of exactly flat non-trivial Chern bands in strictly local periodic tight binding models* — [arXiv:1311.4956](https://arxiv.org/abs/1311.4956)
6. *Compactly-supported Wannier functions and algebraic K-theory* — [arXiv:1608.04696](https://arxiv.org/abs/1608.04696)
7. *Band flatness optimization through complex analysis* — [arXiv:1511.03295](https://arxiv.org/abs/1511.03295)
8. *Correlations and entanglement in flat band models with variable Chern numbers* — [arXiv:1407.0329](https://arxiv.org/abs/1407.0329)
