# Chronological Work Log — PC-90317

- **2026-12-18 17:00 UTC — Problem analysis & literature context review**
  - Read `PC-90317.json`, `LICENSE_TEMPLATE`, and quality template files; set up workspace `submission/` and copied `LICENSE`.
  - Confirmed Python numerical stack (`numpy 1.26.4`, `scipy 1.15.3`, `sympy 1.13.3`).

- **2026-12-18 17:05–17:20 UTC — Exploratory optimizations & structural discoveries**
  - Tested range-1 Chern-1 flat-band optimization for small $k=1,2,3$ using `logsumexp` continuation + gap barriers from QWZ seed: discovered `(k=1, N=2)` attains $\varepsilon \approx 5.12 \times 10^{-3}$ and `(k=2, N=4)` naturally converges to an exact particle-hole symmetric solution with $\varepsilon \approx 1.18 \times 10^{-5}$.
  - Tested 2-band range-$(R, R)$ models folded into $R\times R$ range-1 supercells ($k = R^2$, $N = 2 R^2$): confirmed exponential decay in $R = \sqrt{k}$ ($\varepsilon \sim e^{-c\sqrt{k}}$), yielding $\log(1/\varepsilon)/k \to 0$ and showing why fixed-$N_0$ folding cannot give a positive linear rate in $k$.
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
