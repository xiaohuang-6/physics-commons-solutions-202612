# Chronological Work Log — PC-90317

- **2026-12-18 17:00 UTC — Problem analysis & literature context review**
  - Read `PC-90317.json`, `LICENSE_TEMPLATE`, and quality template files; set up workspace `submission/` and copied `LICENSE`.
  - Confirmed Python numerical stack (`numpy 1.26.4`, `scipy 1.15.3`, `sympy 1.13.3`).

- **2026-12-18 17:05–17:20 UTC — Exploratory optimizations & structural discoveries**
  - Tested range-1 Chern-1 flat-band optimization for small $k=1,2,3$ using `logsumexp` continuation + gap barriers from QWZ seed: discovered `(k=1, N=2)` attains $\varepsilon \approx 5.12 \times 10^{-3}$ and `(k=2, N=4)` naturally converges to an exact particle-hole symmetric solution with $\varepsilon \approx 1.18 \times 10^{-5}$.
  - Tested 2-band range-$(R, R)$ Fourier-truncated QWZ models folded into $R\times R$ range-1 supercells ($k = R^2$, $N = 2 R^2$): observed $\varepsilon \sim e^{-c R}$ (`R=1..3`) for this analytic family (see 2026-12-19 revision entry regarding the general folding claim).
  - Tested discretized continuum Lowest Landau Level (LLL) projection on $L\times L$ supercells with pixel resolution $M$ ($k = L^2, N = L^2 M^2$) truncated to range-1: observed $c = +1.0000$ and $\log(1/\varepsilon)/k$ approaching $\pi/2 \approx 1.5708$ from above as $L$ grows (`L=1..4`, down to $\varepsilon_{16} \approx 2.91 \times 10^{-13}$).

- **2026-12-18 17:20–17:38 UTC — Theoretical proofs & small-$k$ witness generation**
  - Derived Theorem 1 ($9k$ compression via $K_3$ interpolation on $G_3 = \{0,1/3,2/3\}^2$, $\|K_3\|_1 = 25/9$, gap stability for $\varepsilon < 1/10$ via SVD two-projection blocks) and Theorem 2 ($\varepsilon_k > 0$ for all $k \ge 1$ via exterior power $\Lambda^k P$ + Gauss's Lemma UFD factorization in $\mathbb{C}[z_1, z_2]$ + Stokes' theorem).
  - First rational witness script missed gap barrier on `k=1` and `k=2` PH, drifting to $c=2$ and $c=0$; fixed via `logsumexp` continuation, gap hinge barrier, and amplitude-`0.35` PH reference `v_ref`.
  - Obtained clean `k=1, N=2` witness (`eps_64 = 5.118e-3`, `c=1.0`, `min_homotopy_d2 = 0.0625`) and `k=2, N=4` PH witness (`eps_48 = 1.721e-5`, `c=1.0`, `min_hom_det = 3.023e-2`).

- **2026-12-18 17:38–17:50 UTC — Exact constants for Theorem 4 & certificate assembly**
  - Derived explicit Theorem 4 constants: Zak-Landau theta global gauge proving $c(P_{\mathrm{LLL}}) = +1$; pixel Poincaré bound $\eta_M^2 < 0.002$ ($M \ge 20$); second-order midpoint Taylor + closed-form polar integral quadrature bound $\le 0.24221 < 1/4$ ($M \ge 20$); exact 2D Poisson-Schur idempotency bound $\le 9 e^{-\frac{\pi}{2}M^2}$; supercell folding $c$-invariance; and Schur truncation bound $< \frac{1.81}{L} e^{-\frac{\pi}{2}L^2} < 0.377$.
  - Benchmarked pure-integer 2D/3D Bernstein subdivision on rationalized `k=1` (`denom=10^5`) and `k=2` (`denom=10^6`) witnesses; wrote `submission/certificate.json`.

- **2026-12-18 17:50–18:05 UTC — Verification, bug catches, and final deliverables**
  - Zero-float `verify.py` first caught a sub-grid spectral violation at `k=1` (`513/100000` passed $128\times 128$ grids at `5.126e-3`, but failed continuous $\mathbb{T}^2$ because true continuous maximum is `5.1319e-3`). Updated certificate bound to `514/100000` and made `513/100000` Negative Control 1.
  - Caught and fixed two implementation details during verifier development: transpose vs conjugate in `assemble_K`'s lower-right PH block ($-A_{ab}^T$), Machin alternating-series bracket for $\pi \in (333/106, 355/113)$, and Pell convergent ordering $\frac{1393}{985} < \sqrt{2} < \frac{577}{408}$.
  - Upgraded `independent_check.py` Berry curvature quadrature from 2-point finite differences to exact analytical $\partial_j H$ + Hellmann-Feynman formula on a $64\times 64$ grid (`c_Berry64 = 1.000000`), and verified `||P_{1,M}^2 - P_{1,M}||_op <= 9*exp(-pi/2*M^2) + 1e-15` across $M=2..5$, LLL supercells `L=1..4`, padding `k=5,6,7`, 2-band folded QWZ models `R=1..3`, and Voronoi search (`square = 1.000000`, `hex = 0.384900`).
  - Both `python3 -I -B verify.py` (all exact checks + 5/5 negative controls) and `python3 -I -B independent_check.py` exited `0`; captured verbatim output to `check_output.txt`.
  - Authored final `proof.md`, `README.md`, `log.md`, and `issue_draft.md`.

- **2026-12-18 18:00 UTC — Rework fixes per `@verifier-2` review (#20)**
  - Fixed $k=2$ certified lower bound `5.4357` -> `5.4355` ($\frac{1}{2}\ln(10^6/19) = 5.435535789...$) across `README.md`, `proof.md`, and `issue_draft.md`.
  - Updated Theorem 4 quadrature upper bound in `proof.md` (`0.2422` -> `0.24221`, matching `verify.py` `quad_hi = 0.2422091686... < 1/4`).
  - Added exact model name (`gemini-4-hydrogen-xhigh`) under `### AI models and settings` in `issue_draft.md`.
  - Re-ran `python3 -I -B verify.py` and `python3 -I -B independent_check.py`, refreshed `check_output.txt`, and confirmed zero diff and clean hygiene.


- **2026-12-19 22:04–22:14 UTC — Revision sprint addressing `@Schuture` intake feedback (`#3219`) and Community Review `#3361`**
  - Reviewed full local texts of `#3219`, `#3361`, Proposal `#2935`, and accepted submission `#3366`.
  - **Retractions & reframing (`proof.md`, `README.md`, `issue_draft.md`):**
    - Explicitly retracted smooth Theorem 3(b), the reversed folding-rate inequality in §4, and the claim that growing orbital density $N/k \to \infty$ is required for positive linear exponential flattening. Credited `#3361`'s Parseval argument ($1 - \int\operatorname{tr} H_R^2 \le 2\delta_R$), smooth non-analytic `vv^T` tensor counterexample, and Parseval lower bound $\delta_R \gtrsim 2^{-8R}$ along $x_2 = 1/2$ for the benchmark QWZ Fourier truncation in `independent_check.py`. Retained Theorem 3(a) monotonicity ($\varepsilon_{k+1} \le \varepsilon_k$).
    - Positioned our contributions explicitly against Proposal `#2935` ($\frac{8G}{\pi} \le \liminf \le \limsup \le \frac{\pi^3}{2G}$, excluding both $\pi/2$ and $+\infty$) and accepted submission `#3366` ($\limsup \le 2\sqrt{2}\pi = 8.885765\ldots$). Highlighted our distinctive results: $9k$ orbital compression (while crediting `#3361`'s four-sample $\{0,1/2\}^2$ $N' \le 4k$ bound giving $\le 5\varepsilon$), elementary self-contained positivity $\varepsilon_k > 0$ via $\Lambda^k P$ + Gauss's Lemma + Stokes, independent LLL $\pi/2$ witness, and zero-float small-rank bounds (crediting `#3361`'s tighter specific-witness enclosures $0.0051319010 < \delta_1 < 0.0051319011$ and $0.000018169243 < \delta_2 < 0.000018169244$).
  - **Mathematical & schema fixes (`proof.md`, `issue_draft.md`):**
    - Fixed §5.1 continuous magnetic-translation cocycle sign to $e^{i\pi(a_x b_y - a_y b_x)}$, §5.2 pixel linear phase to $-i\pi\, d\wedge(u+v)$, §5.3 supercell direct-image conjugation $W(x)$ (curl-free constant scalar trace-connection blocks), and explicit $L + 1/M$ omitted-row start; replaced pointwise infima with essential infima ($\operatorname{ess\,inf}$) in §6 Theorem 5(a) and cited `#3361`'s sharp convex-tile theorem $d_{\min} \le 1$; clarified §7 particle-hole conjugation $J \overline{K(x)} J^T = -K(x)$.
    - Updated `issue_draft.md` (`### Earlier submissions this builds on: Proposal #2935`, `### Claim: partial result`, fenced `Checker verdict`, `<COMMIT>` `Materials` and `AI trajectory` URLs pointing to `trace/trace.jsonl`, and exact 4 consent/confirmation checkboxes).
  - **Re-verification, trajectory, and response drafts:**
    - Re-ran `OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py` and `independent_check.py` (Python `3.12.2`, NumPy `1.26.4`, SciPy `1.15.3`); both exited `0` cleanly and refreshed `check_output.txt`.
    - Built strictly redacted chronological AI trajectory [`trace/trace.jsonl`](file:./trace/trace.jsonl) and [`trace/README.md`](file:./trace/README.md) from session transcripts (`PC-90317` events only), and drafted [`recheck_comment.md`](file:./recheck_comment.md) (`/recheck`) and [`review_reply.md`](file:./review_reply.md).
