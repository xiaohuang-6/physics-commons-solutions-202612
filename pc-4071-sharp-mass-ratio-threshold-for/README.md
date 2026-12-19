# Rigorous Uniform-in-$N$ Stability for Mass Ratios $\alpha = M/m \le 18/5$ with One Point-Interacting Impurity (PC-4071)

Solution materials for Physics Commons problem **[PC-4071](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4071)**: *Sharp mass-ratio threshold for uniform stability with one point-interacting impurity*.

## Summary of Results

We prove rigorously that for $N$ identical spin-polarized fermions of mass $M$ in $\mathbb{R}^3$ interacting with one distinguishable impurity of mass $m$ via zero-range $s$-wave Bethe–Peierls contact interactions at infinite scattering length ($a_s^{-1} = 0$), the Bethe–Peierls quadratic form satisfies $\Phi_N^\lambda[\xi] \ge 0$ uniformly in $N \ge 1$ and $\lambda > 0$ for all mass ratios

$$\alpha = \frac{M}{m} \;\in\; \Bigl[0,\, \frac{18}{5}\Bigr] = [0,\, 3.60] \qquad \Longleftrightarrow \qquad \frac{m}{M} \;\ge\; \frac{5}{18} \approx 0.27778.$$

This improves the published CMP 2017 uniform-stability bound ($m/M > m^* \approx 0.36$, $\alpha \approx 2.77$) by $+30.0\%$ in $\alpha$.

| Result / Check | Value | Status | Evidence |
|---|---|---|---|
| $N = 1$ (one fermion + impurity) | $\Phi_1^\lambda \ge 0$ for all $\alpha \ge 0$ | Exact trivial bound | `proof.md` §1 |
| Prior published uniform bound | $m/M > m^* \approx 0.36$ ($\alpha \approx 2.77$) | Prior record | `PC-4071` / CMP 2017 |
| **Certified uniform stability (Theorem 1)** | **$\alpha \le 18/5 = 3.60$ ($m/M \ge 5/18 \approx 0.27778$)** | **Zero-float pure-integer proof** | `verify.py`, `submission/certificate.json` |
| Certified Schur bound global max | $\max \mathcal{R}^\star_{\mathrm{upper}} = 0.991997 < 1$ (`4,967` active leaves, `18,725,208` cells) | Pure-integer `2^64` intervals (`37.78 s`) | `check_output.txt` |
| Pointwise $64$-pt numerical Schur peak at $\alpha = 3.60$ | $\max \mathcal{R}^\star = 0.743155$ | Independent NumPy cross-check | `independent_check.py` |
| Pointwise Schur ceiling ($\mathcal{R}^\star < 1$) | Holds at $\alpha = 4.00$ ($0.8401$), fails before $\alpha = 4.86$ ($1.0535$) | Non-certified numerical indication | `independent_check.py` |
| $N = 2$ Efimov $p=1$ collapse check | $\alpha_{\mathrm{Efimov}} = 13.6069657$ | Numerical consistency check | `independent_check.py` |
| Exact sharp threshold $\alpha_c$ | Open in $(3.60, 13.6069657]$ | Open | `proof.md` §5 |

## Method Overview

1. **Exact $N$-Reduction Lemma (`proof.md` Lemma 1):** Applying the partition of unity $1 \ge \sum_{j=2}^N \frac{k_j^2}{\sum_{m=2}^N k_m^2 + \lambda}$ and $S_{N-1}$ symmetry of $|\xi|^2\sqrt{H_{\mathrm{diag}}}$ isolates the identical $(N-1)$ prefactors on both diagonal and off-diagonal parts, reducing $\Phi_N^\lambda[\xi] \ge 0$ for all $N \ge 2$ to positivity of the 1-variable quadratic form $\mathcal{Q}_{E, P}$ parameterized by $(E, P)$.
2. **Centered Shift and $K_{\mathrm{even}} \succeq 0$ (`proof.md` Lemma 2):** Treating $\alpha = 0$ separately and working on $C_c^\infty(\mathbb{R}^3)$ before extending to $H^{1/2}$ by density, shifting $t = k - q_0$ with $q_0 = -\frac{\alpha}{1+2\alpha} P$ diagonalizes $H_{E, P}(t + q_0) = \frac{1+2\alpha}{1+\alpha}|t|^2 + \widetilde{E}$ identically and reduces the even-parity sector to the Bochner-positive Gaussian convolution kernel $e^{-\alpha s |t_1 - t_2|^2}$, leaving only $K_{\mathrm{odd}} = P_o K_{\mathrm{odd}} P_o$ (yielding strict coercivity $1 - \rho > 0$ via Lemma 3).
3. **$S^2$ Antipodal Rearrangement (`proof.md` Lemma 3):** After Schur's test with $\psi(k) = (W_{E,P}(k) H_{E,P}(k))^{-1/2}$, symmetrizing the radial weight over $\omega \leftrightarrow -\omega$ reduces the angular integral over $\hat{t}_2 \in S^2$ to an antipodal cap-overlap problem maximized globally at $\hat{t}_2 = \hat{e}_z$. Integrating out the azimuthal angle $\phi$ leaves a 2D integral $\mathcal{R}^\star(\alpha, \hat{q}, \tau)$.
4. **$1/r_1$ Convex SOS + Pure-Integer Dyadic Certification (`verify.py`):** Splitting $\tau \in [0, 2]$ (standard) and $\sigma = 1/\tau \in [0, 1/2]$ (inverse), we bound the $(A \mp B)/r_1$ denominators from below via exact convex minimization over radial cells $[r_{\mathrm{lo}}, r_{\mathrm{hi}}]$ plus exact analytic IR ($r_1 < e^{-5.8}$) and UV ($r_1 > e^{3.8}$) tails. All checks run using only Python 3 integers, `Fraction`, and `math.isqrt`.

## Deliverables

- `submission/certificate.json`: Exact rational binary dyadic subdivision trees for $\alpha \in [0, 18/5]$ across both $\tau \in [0, 2]$ (`std_slabs`) and $\sigma = 1/\tau \in [0, 1/2]$ (`inv_slabs`).
- `verify.py`: Zero-float standard-library verifier checking algebraic spot-tests, complete dyadic tiling and grid counts (`4,967` leaves, `18,725,208` cells), `2^64`-scaled interval bounds (`37.78 s` on 4 cores), and 5 adversarial negative/mutation controls (including `try/except/else` tiling assertions and `Nu=-2`/`Ns=4` grid rejection).
- `independent_check.py`: Independent NumPy cross-check of the $N=2$ Efimov threshold ($13.6069657$), radial identity ($1.78 \times 10^{-15}$), $S^2$ rearrangement ($\le 1$), $N=3$ Slater reduction inequality, and pointwise $\mathcal{R}^\star$ survey (`1.38 s`).
- `check_output.txt`: Verbatim stdout of running `verify.py` and `independent_check.py`.
- `proof.md`: Full mathematical derivations, form-domain density and coercivity analysis, certificate construction, and boundary between certified bounds and open questions.
- `log.md`: Chronological research and verification log.
- `issue_draft.md`: Draft Physics Commons solution issue (`#3286`, accepted/closed).
- `review_reply.md` & `archival_note.md`: Technical reply and archival erratum note addressing community review `#3325`.
- `LICENSE`: Apache-2.0 / CC BY 4.0 license template.

## Reproduction

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py
```

`verify.py` requires only Python 3 standard library (`~38 s` on 4 CPU threads). `independent_check.py` requires Python 3 with `numpy` (`~1.4 s`).

## Sources Used

- Physics Commons problem **PC-4071**: *Sharp mass-ratio threshold for uniform stability with one point-interacting impurity*, https://openrsi.foundation/openrsi-physics/#commons/p/PC-4071
- *Communications in Mathematical Physics* (2017), problem-listed source (`role: posed`): https://link.springer.com/content/pdf/10.1007/s00220-017-2980-0.pdf?error=cookies_not_supported&code=888d7be0-888d-4257-9a89-d41bd1d7b8ec
- Y. Castin, *Comptes Rendus Physique* (2025), pp. 437–438, `doi:10.5802/crphys.244`, https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.244.pdf
- Community review **#3325** (`https://github.com/OpenRSI-Foundation/physics-commons/issues/3325`) and follow-up **#3324** (`https://github.com/OpenRSI-Foundation/physics-commons/issues/3324`) of closed submission **#3286**
