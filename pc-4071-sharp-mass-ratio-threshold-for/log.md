# Work Log — PC-4071

## 1. Problem Analysis & Exact Reductions
- Read `PC-4071.json` completely (`alpha = M/m`, uniform-in-$N$ stability for $N$ spin-polarized fermions of mass $M$ + $1$ contact impurity of mass $m$ at infinite scattering length). Confirmed prior published threshold $m^* \approx 0.36$ ($\alpha \approx 2.77$, CMP 2017).
- Derived the exact **Partition-of-Unity $N$-Reduction Lemma** reducing $\Phi_N^\lambda[\xi] \ge 0$ uniformly in $N \ge 2, \lambda > 0$ to positivity of the 1-variable quadratic form $\mathcal{Q}_{E, P}$ parameterized by spectator energy $E > 0$ and momentum $P \in \mathbb{R}^3$.
- Derived the **Centered Shift & Parity Lemma** ($t = k - q_0$, $q_0 = -\frac{\alpha}{1+2\alpha}P$), yielding exact radial $H_{E, P}(t + q_0) = \frac{1+2\alpha}{1+\alpha} t^2 + \widetilde{E}$ and Bochner positivity of the even-parity sector via Gaussian representation of $(A - B)^{-1}$.
- Applied Schur's test with $\psi = (W H)^{-1/2}$ and proved the **$S^2$ Antipodal Rearrangement Theorem**, collapsing the $4$-dimensional supremum $(\tau, \hat{q}, \theta_2, \phi_2)$ + 3D integral (`7D` naive outer/inner complexity) down to the exact maximizing configuration $\hat{t}_2 = \hat{e}_z$ and explicit 2D integral $\mathcal{R}^\star(\alpha, \hat{q}, \tau)$ (`2D + 3D` total).
- Verified $N=2$ odd-sector ($p=1$) Efimov limit in `independent_check.py`: matched published `alpha_Efimov = 13.6069657` (`eig`/`Mellin` exact cross-check).

## 2. Numerical Exploration & Certificate Design
- Measured non-certified pointwise Schur ceiling $\max_{\hat{q}, \tau} \mathcal{R}^\star(\alpha, \hat{q}, \tau)$ via 64-pt Gauss-Legendre:
  - $\alpha = 2.77$: $0.557579$
  - $\alpha = 3.50$: $0.720442$
  - $\alpha = 3.60$: $0.743155$
  - $\alpha = 4.00$: $0.840100$
  - $\alpha = 4.86$: $1.053462$ (crosses $1$ below $4.86$).
- Resolved two algorithmic bottlenecks during rigorous bounding:
  1. Replaced coarse $O(h^2)$ derivative/Lipschitz bounds (which blew up due to integrable $\ln|q - t_{1z}|$ curvature spikes when $B = 0$ crosses $k_1 = 0$) with a **$1/r_1$-rescaled convex SOS denominator lower bound** over $[r_0, r_1]$ plus exact $\frac{1}{r_1}$ minimum via $\operatorname{clip}(\sqrt{c_{0,\min}/c_2}, r_0, r_1)$ and explicit IR ($r_1 < e^{-5.8}$) and UV ($r_1 > e^{3.8}$) tail bounds.
  2. Eliminated `r1/r0` ratio bloat in the outer logarithmic tail bins by using bounded-step fixed bins `[-5.8, -5.2, -4.6, -4.1, -3.6]` and `[2.8, 3.3, 3.8]` while keeping dense adaptive `(Ns, Nu)` refinement inside $[-3.6, 2.8]$. This reduced the `[2.8, 3.2]` standard-mode cell count by `5.7x` (`15.79M -> 2.76M` cells).
- Generated exact `Fraction` recursive dyadic tree certificate `submission/certificate.json` (`688.7 KB`) covering $\alpha \in [0, 18/5]$ across `std_slabs` ($\tau \in [0, 2]$) and `inv_slabs` ($\sigma = 1/\tau \in [0, 1/2]$), totaling `4,967` active leaves and `18,725,208` cells.

## 3. Zero-Float & Independent Verification (2026-12-18)
- Implemented `verify.py` strictly using Python 3 standard library `int`, `Fraction`, and `math.isqrt` (`BITS = 64, S = 2^64`, `HI_BITS = 96` constants `I_PI`, `I_LN2`), zero floats and zero NumPy/SciPy. Caught and fixed a `2^64` scale mismatch in `min_convex_r_int` (`c0_min * S2`) and `b_lo/b_hi` (`at_0/at_1` pre-shift) before final verification.
- Ran final checks cleanly inside the output directory with `OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4`:
  - `python3 -I -B verify.py`: exited `0` in `34.52 s`; verified Step 1 exact rational algebraic identities, Step 2 exhaustive dyadic tiling of `[0, 18/5] x [0, sqrt(a/(1+2a))] x ([0, 2] U [2, inf))`, Step 3 pure-integer interval upper bound across all `4,967` active leaves (`18,725,208` cells, `max_R*_upper = 0.991997 < 1`), and all `4` adversarial negative/mutation controls (`alpha=15` rejected at `10.395071`, `4x2` under-resolved grid rejected at `15.213350`, gapped tree rejected, truncated `q_top=1/2` rejected).
  - `python3 -I -B independent_check.py`: exited `0` in `1.34 s`; confirmed $N=2$ Efimov $p=1$ threshold `13.6069657`, radial identity max error `1.776e-15`, $S^2$ rearrangement max ratio `0.9996454 <= 1`, explicit $N=3$ Slater reduction inequality `Phi3 = 587.94067 >= red = 549.08801 > 0`, and pointwise $\mathcal{R}^\star$ survey.
- Saved verbatim outputs of both runs into `check_output.txt`.

## 4. Verification Review Fixes (2026-12-18)
- Addressed minor documentation items flagged during peer verification (zero code or certificate changes): aligned axis sign convention $q_0 = -|q_0|\hat{e}_z$ and $H^{1/2}_{\mathrm{as}}(\mathbb{R}^{3(N-1)})$ domain in `proof.md` (§3), clarified the exact $1/r_1$ convex polynomial identity via $k_{1\perp}^2 + (r_1 u_1)^2 = r_1^2$ (§4), and specified `Gemini 4 Hydrogen (XHigh)` in `issue_draft.md`.

## 5. Community Review #3325 Polish (2026-12-19)
- Kept accepted/closed `#3286` certificate (`submission/certificate.json`, `alpha_cert = 18/5`) completely unchanged (no `/recheck`).
- Polished `proof.md` per `#3325`: aligned normalization note with Moser–Seiringer (2017, Eqs. (2.2)–(2.7)), restricted Lemmas 1–2 initially to $C_c^\infty$ compactly supported Fourier charges (noting $f(k) = (1+|k|)^{-2} \in L^2 \setminus H^{1/2}$) with density passage via §§2–3 form bounds, isolated $\alpha = 0$ prior to $\hat{q}^2/\alpha$, retained strict coercivity constant $\rho \le 0.991997 < 1$ (`Phi_N^lambda >= (1-rho) D_0`) for form-norm equivalence and closedness, clarified Step 1 rational identities as spot-tests backed by §§3–4 expansions, and added citations to Castin (`doi:10.5802/crphys.244`, pp. 437–438), `#3325`, and `#3324`.
- Hardened `verify.py` per `#3325`: added strict `int` bounds in `make_s_edges`/`get_worker_grid` (`Ns >= 8`, `Nu > 0`, strictly increasing `Ns + 7` edges over `[-5.8, 3.8]`), refactored Controls 3–4 to `try/except/else` checking error substrings, updated Control 2 to valid under-resolved `(8, 2)` grid, added Control 5 verifying `ValueError` rejection for `Nu = -2` and `Ns = 4 < 8`, and explicitly asserted `alpha_cert == 18/5` and exact `(Ns, Nu)` counts (`(80,40): 3288`, `(96,48): 1458`, `(48,24): 210`, `(24,12): 11`, totaling `4,967` leaves and `18,725,208` cells).
- Re-ran checks cleanly after final code & doc edits (`python3 -I -B verify.py`: exit `0` in `37.78 s`, 5/5 controls PASS; `python3 -I -B independent_check.py`: exit `0` in `1.38 s`) and refreshed `check_output.txt`.
- Minimally updated `README.md` and wrote `review_reply.md` and `archival_note.md`.
