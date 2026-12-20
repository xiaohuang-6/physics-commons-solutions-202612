# PC-8724: Unassisted Quantum Capacity Bounds for the Equal-Rate XZ Pauli (BB84) Channel

Rigorous finite-blocklength constructive lower bounds via $Y$-parity permutation-invariant codes in $\mathrm{Sym}^n(\mathbb{C}^2)$ ($p \le 0.1180$), exact $\mathbb{Q}(\sqrt{2})$ antidegradability at $p_0 = (2-\sqrt{2})/4$, and a quantitative upper-bound comparison situating the Smith–Smolin flagged-AD bound (`arXiv:0712.2471`) against LLS (`arXiv:1705.04335`), Wang (`[Wan21]`), KFG $Q_{f\min}$ (`arXiv:2008.02461`), and Bell-diagonal max-Rains across the equal-rate XZ channel $\mathcal{C}_p(\rho) = (1-p)^2\rho + p(1-p)(X\rho X + Z\rho Z) + p^2 Y\rho Y$.

## Summary of Main Results

1. **Exact $\mathbb{Q}(\sqrt{2})$ Antidegradability Certificate at $p_0 = (2-\sqrt{2})/4$**:
   Using the rotated amplitude-damping identity $\mathcal{C}_p = \frac{1}{2} V \mathcal{A}_\gamma V^\dagger + \frac{1}{2} (XV) \mathcal{A}_\gamma (XV)^\dagger$ ($\gamma = 4p(1-p)$, $V = (I + iX)/\sqrt{2}$), at $p_0 = (2-\sqrt{2})/4$ we have $\gamma(p_0) = 1/2$ and $\mathcal{A}_{1/2}^c = \mathcal{A}_{1/2}$, giving an explicit CPTP antidegrading map $\Phi \circ \mathcal{C}_{p_0}^c = \mathcal{C}_{p_0}$ proving $Q(\mathcal{C}_p) = 0$ for all $p \in [p_0, 1/2]$.
2. **Smith–Smolin (`arXiv:0712.2471` §IV.B) Flagged-AD Upper Bound & Literature Comparison ($0 < p \le p_0$)**:
   Evaluating the degradable flagged extension $\hat{\mathcal{C}}_p(\rho) = \frac{1}{2}\mathcal{D}_+(\rho)\otimes|0\rangle\langle 0| + \frac{1}{2}\mathcal{D}_-(\rho)\otimes|1\rangle\langle 1|$ recovers the **Smith–Smolin** bound (`arXiv:0712.2471`, Eqs. (42)–(45)):
   $$Q(\mathcal{C}_p) \le P(\mathcal{C}_p) \le H_2\!\left(\frac{(1-2p)^2}{2}\right) - H_2\big(2p(1-p)\big) \qquad \forall p \in [0, p_0].$$
   - Strictly tightens Bell-diagonal max-Rains $1 + 2\log_2(1-p)$ across $(0, 1-1/\sqrt{2})$ (proved analytically using $-\ln(1-p) \le p/(1-p)$ on $(0, p_0]$ and the antidegradability zero-capacity result $Q(\mathcal{C}_p) = 0$ on $(p_0, 1-1/\sqrt{2})$, since the Smith–Smolin entropy formula applies only up to $p_0$).
   - At small $p$, it exceeds $Q^{(1)}(\mathcal{C}_p) = 1 - 2H_2(p)$ by $+2p + O(p^2\log(1/p))$ (`+0.020139` at $p=0.01$, `+0.039831` at $p=0.02$). Based on the sampled feasible upper bounds in `independent_check.py` Section 4 (not global lower bounds on the non-convex 3-parameter KFG minimum), the crossovers are **numerically estimated** at $p^*_{\mathrm{LLS/SS}} \approx 0.008234$ (LLS, `arXiv:1705.04335`), $p^*_{\mathrm{Wang/SS}} \approx 0.063763$ (Wang, `[Wan21]`, KFG $a=b=1, c=0$), and $p^*_{\mathrm{KFG/SS}} \approx 0.099597$ (KFG $Q_{f\min}$, `arXiv:2008.02461` Sec. 5.5).
   - Accordingly, KFG $Q_{f\min}$ is **numerically estimated** tightest on $(0, 0.099597)$ (strictly below Smith–Smolin at every sampled $p \le 0.090$), and **Smith–Smolin is numerically estimated tightest** among the five compared families on **$p \in [0.0996, p_0 \approx 0.14645]$**, closing cleanly to $0$ at $p_0$.
3. **Certified Shorter-Block Permutation-Invariant $Y$-Parity Dicke Lower Bounds ($n \le 29$, $p \le 0.1180$) & Literature Positioning**:
   Generalizing Bhalerao–Leditzky (`arXiv:2508.09978`, Sec. 5.1.2 & Sec. 6.2.1, convex i.i.d. mixtures $\frac{1}{2}(\psi_1^{\otimes n} + \psi_2^{\otimes n})$ peaking around $n=18$) to entangled $Y$-parity $\mathrm{Sym}^n(\mathbb{C}^2)$ purifications beats exact $Q^{(1)}(\mathcal{C}_p) = \max\{0, 1-2H_2(p)\}$ at $p = 0.1095$ ($n=3$: $[+0.0037717580028, +0.0037717580029] > +0.003189$) and certifies positive rates up to $p = 59/500 = 0.1180$ ($n=29$: $[+0.0000197571658, +0.0000197572264]$).
   - **Higher thresholds in subsequent literature**: Agarwal et al. (`arXiv:2605.09138v2`, §4.2, full symmetric-subspace rank-two inputs) report $p \approx 0.118371$ at $n = 30$ (floating-point $I_c = 10^{-7}$ thresholds, starting to beat Bhalerao–Leditzky at $n=12$), and Épi (`arXiv:2610.24944`, App. A.11) reports an interval-certified 40-qubit threshold $p_{\mathrm{XZ}} = 1198803/10000000 = 0.1198803$ (giving the current open interval $p_{\mathrm{th}} \in [0.1198803, (2-\sqrt{2})/4]$).
   - **Specific contribution here**: explicit shorter-block ($n = 3, 5, 7, 11, 15, 19, 25, 27, 29$) rational $Y$-parity Dicke witnesses (denominator $10^7$) with certified positive per-qubit rates well above $10^{-7}$ (including block lengths $n = 5, 7, 11, 19, 25, 29$ not plotted in Agarwal et al. Fig. 2), verified by a stdlib-only zero-float 65-digit interval verifier (`verify.py`) and independently cross-checked without Schur–Weyl/Vandermonde code via 100-digit elementary $Y$-basis Krawtchouk–singlet Gram reduction (`independent_check.py`).

## Results Table

All certified $Y$-$\mathrm{Sym}^n$ bounds below are strict 65-digit outward-rounded brackets (`verify.py`) confirmed by 100-digit elementary $Y$-basis Krawtchouk–singlet reduction (`independent_check.py`):

| $p$ | $Q^{(1)}$ | Shor $[[5\times 39,1]]$ | Certified $Y$-$\mathrm{Sym}^n$ Outward Interval ($n$) | LLS (`opt_s`) | KFG (sampled) | Smith–Smolin | Max-Rains $\Upsilon$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 0.0100 | +0.838414 | — | — | 0.862048 | **0.841360** | 0.858552 | 0.971001 |
| 0.0200 | +0.717119 | +0.005020 | — | 0.799788 | **0.727307** | 0.756950 | 0.941707 |
| 0.0600 | +0.345110 | — | — | 0.915205 | **0.414139** | 0.454665 | 0.821465 |
| 0.0900 | +0.127060 | — | — | 1.234965 | **0.263817** | 0.277813 | 0.727877 |
| 0.1000 | +0.062009 | +0.000847 | — | 1.366558 | 0.224947 | **0.224304** | 0.695994 |
| 0.1095 | +0.003188 | +0.000211 | `[+0.0037717580028, +0.0037717580029]` ($n=3$) | — | — | **0.175440** | 0.665375 |
| 0.1100 | +0.000168 | +0.000177 | `[+0.0028428388096, +0.0028428388097]` ($n=3$) | 1.506026 | 0.190899 | **0.172916** | 0.663754 |
| 0.1120 | 0.000000 | +0.000043 | `[+0.0006179699841, +0.0006179699842]` ($n=5$) | — | — | **0.162870** | 0.657263 |
| 0.1130 | 0.000000 | -0.000024 | `[+0.0002269912474, +0.0002269912475]` ($n=7$) | — | — | **0.157874** | 0.654012 |
| 0.1140 | 0.000000 | -0.000091 | `[+0.0001255081667, +0.0001255081668]` ($n=11$) | — | — | **0.152897** | 0.650757 |
| 0.1150 | 0.000000 | -0.000158 | `[+0.0001032960660, +0.0001032960661]` ($n=15$) | — | — | **0.147936** | 0.647499 |
| 0.1160 | 0.000000 | -0.000224 | `[+0.0000672990154, +0.0000672990155]` ($n=19$) | — | — | **0.142994** | 0.644237 |
| 0.1170 | 0.000000 | -0.000291 | `[+0.0000631821436, +0.0000631821467]` ($n=25$) | — | — | **0.138069** | 0.640971 |
| 0.1175 | 0.000000 | -0.000324 | `[+0.0000397924760, +0.0000397924903]` ($n=27$) | — | — | **0.135613** | 0.639336 |
| 0.1180 | 0.000000 | -0.000358 | `[+0.0000197571658, +0.0000197572264]` ($n=29$) | 1.668931 | 0.166893 | **0.133161** | 0.637701 |
| 0.1300 | 0.000000 | -0.001146 | — | 1.914907 | 0.135907 | **0.075537** | 0.598175 |
| 0.1400 | 0.000000 | -0.001773 | — | 2.119607 | 0.114404 | **0.029169** | 0.564817 |

## Method & Repository Contents

- `submission/certificates.json`: Exact rational witnesses (`Y`-basis Dicke coefficients), comparison baselines, and bound specifications.
- `verify.py`: Stdlib-only zero-float verifier using 65-digit fixed-point integer intervals, $\mathbb{Q}(\sqrt{2})$ exact algebra, Vandermonde Schur–Weyl block reduction, checkerboard parity splitting, exact Pythagorean Givens Jacobi rotations, Weyl-Loewner sorted Gershgorin eigenvalue intervals, outward rounding (`iv_format_bound`), `bounds_table` checks (Smith–Smolin, $Q^{(1)}$, Max-Rains), and 6 adversarial negative controls.
- `independent_check.py`: Independent verifier checking (1) Smith–Smolin Choi/Kraus identities ($< 10^{-15}$), (2) direct $2^{n+1}$-dimensional full Kraus density-matrix simulations for $n \in \{3, 5, 7, 9\}$ ($< 7\times 10^{-16}$), (3) **elementary 100-digit `mpmath` $Y$-basis Krawtchouk–singlet Gram reduction** (zero Schur–Weyl/Vandermonde code) covering all 10 certified witnesses ($n=3..29$) plus float64 Fourier Schur–Weyl checks, (4) `bounds_table` 100-digit checks, and (5) global mixed-input $Q^{(1)}$ optimality + 5-way literature UB comparison (`LLS`, `Wang`, `KFG Q_fmin`, `Smith–Smolin`, `Max-Rains`).
- `check_output.txt`: Verbatim stdout of running both checks (`VERIFY_EXIT=0`, `INDEP_EXIT=0`).
- `proof.md`: Complete rigorous proofs, prior-literature attribution/comparisons, and open-part boundaries.
- `log.md`, `trace/trace.jsonl`, `trace/README.md`, `LICENSE`.

## Reproduction

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py
```

## Sources

- G. Smith and J. A. Smolin, *Additive extensions of a quantum channel*, IEEE ITW (2008) (arXiv:0712.2471).
- F. Leditzky, D. Leung, and G. Smith, *Quantum and private capacities of low-noise channels*, Phys. Rev. Lett. 120, 160503 (2018) (arXiv:1705.04335).
- F. Kianvash, M. Fanizza, and V. Giovannetti, *Bounding the quantum capacity with flagged extensions*, Quantum 6, 647 (2022) (arXiv:2008.02461).
- S. Bhalerao and F. Leditzky, *Improving quantum communication rates with permutation-invariant codes*, IEEE Trans. Inf. Theory (2026) (arXiv:2508.09978).
- J. Fern and K. B. Whaley, *New lower bounds on the non-zero capacity of Pauli channels*, Phys. Rev. A (2008) (arXiv:0708.1597).
- A. Agarwal, A. R. Kalra, S. Lee, D. Leung, L. Schaeffer, P. Sinha, and G. Smith, *Enhanced quantum capacity thresholds from symmetry*, arXiv:2605.09138v2 (2026).
- Y. Huang et al., *Épi: Towards a Persistent, Self-Improving Agent for Autonomous Research*, arXiv:2610.24944 (2026).
