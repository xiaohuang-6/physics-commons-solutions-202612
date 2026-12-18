# Work Log — PC-8724

## 2026-12-18 (UTC)

1. **Channel Specification & Literature Context**:
   - Read problem specification for PC-8724: unassisted quantum capacity $Q(\mathcal{C}_p)$ of the independent equal-rate $XZ$ (BB84) channel $\mathcal{C}_p(\rho) = (1-p)^2 \rho + p(1-p)(X\rho X + Z\rho Z) + p^2 Y\rho Y$, $p \in (0, (1 - 1/\sqrt{2})/2)$.
   - Reviewed referenced lines of work (`arXiv:1705.04335`, `arXiv:2008.02461`, `arXiv:2508.09978`, `arXiv:0708.1597`).

2. **Upper Bound & Exact Threshold Derivations**:
   - Constructed exact Bell-diagonal Rains / Wang–Duan $\Upsilon(\mathcal{C}_p) = 1 + 2\log_2(1-p)$ and approximate-antidegradability baselines; noted $\Upsilon$ remains positive ($0.543107$) at $p_0$.
   - Discovered exact rotated amplitude-damping decomposition $\mathcal{C}_p = \frac{1}{2} V \mathcal{A}_\gamma V^\dagger + \frac{1}{2} (XV) \mathcal{A}_\gamma (XV)^\dagger$ for $\gamma = 4p(1-p)$ and $V = (I + iX)/\sqrt{2}$, verified numerically to $4.44\times 10^{-16}$ and symbolically in $\mathbb{Q}(\sqrt{2})$.
   - Proved exact antidegradability at $p_0 = (2-\sqrt{2})/4$ ($\gamma_0 = 1/2$, $\mathcal{A}_{1/2}^c = \mathcal{A}_{1/2}$) with explicit CPTP antidegrading map $\Phi(E) = V E_{00} V^\dagger + (XV) E_{11} (XV)^\dagger$ ($4.44\times 10^{-16}$ error).
   - Proved closed-form upper bound $Q(\mathcal{C}_p) \le H_2((1-2p)^2/2) - H_2(2p(1-p))$ via classical-flagged degradability ($\mathcal{A}_\lambda \circ \mathcal{A}_\gamma = \mathcal{A}_\gamma^c$, $\lambda = (1-2\gamma)/(1-\gamma)$), concavity, and Pauli covariance ($\rho_A = I/2$). Tested linear programs over general RSW rank-2 degradable qubit channel mixtures (`LP_all_RSW_UB`) and verified `pure_AD_UB` strictly beats both Rains and approximate-antidegradability across $(0, p_0]$. Also checked non-orthogonal 2-branch quantum flags (`c = cos(2*alpha) > 0`), observing non-degradability for $c > 0$.

3. **Lower Bound Constructions**:
   - Evaluated baseline codes: $[[5,1,3]]$ (`-0.001119` at $p=0.110$), Steane $[[7,1,3]]$ (`-0.000822` at $p=0.110$), $m$-qubit bit-flip repetition (peaks at $m=5, p=0.112$ with $+5.88\times 10^{-5}$, negative at $0.1125$), and 2-level concatenated Shor $[[m_1 m_2, 1]]$ codes (reaching $+9.64\times 10^{-6}$ for $(5, 39)$ at $p=0.1125$, vanishing below $0.1128$).
   - Optimized permutation-invariant encodings in $\mathrm{Sym}^n(\mathbb{C}^2)$ using Schur–Weyl block diagonalization ($\mathrm{End}_{S_n}((\mathbb{C}^2)^{\otimes n})$). Observed that optimal states align along the $Y$-eigenbasis and strictly separate into even $Y$-Dicke weights (coupled to $|0\rangle_R$) and odd $Y$-Dicke weights (coupled to $|1\rangle_R$).
   - Implemented analytic-gradient $Y$-parity $\mathrm{Sym}^n$ optimization and obtained rationalized witnesses (`denominator = 10^7`) proving:
     - Superadditive crossover below $p_{\mathrm{hash}} \approx 0.11002786$: $n=3$ at $p=0.1095$ achieves $+0.0037717580$ vs $Q^{(1)} = +0.00318807$, and at $p=0.1100$ achieves $+0.0028428388$ vs $Q^{(1)} = +0.00016808$.
     - Monotonic threshold climb through $n=5$ ($p=0.1120$), $n=7$ ($p=0.1130$), $n=11$ ($p=0.1140$), $n=15$ ($p=0.1150$), $n=19$ ($p=0.1160$), $n=25$ ($p=0.1170$), $n=27$ ($p=0.1175$), and $n=29$ ($p=0.1180$, $I_c/29 \in [+0.0000197571, +0.0000197572]$).

4. **Verification & Precision Audit**:
   - Built `verify.py` using stdlib-only 65-digit fixed-point integer intervals, exact rational Vandermonde Schur–Weyl reduction, checkerboard parity splitting, exact Pythagorean Givens Jacobi rotations, Gershgorin disks, $\mathbb{Q}(\sqrt{2})$ exact antidegradability verification, and 5 adversarial negative controls.
   - Caught and diagnosed a $3.2\times 10^{-8}$ discrepancy at $n=29$ between `float64` Fourier Schur–Weyl (`1.97897e-5`) and 65-digit `verify.py` (`1.97572e-5`); 50-digit `mpmath` Fourier evaluation (`1.975719610368796e-5`) confirmed `verify.py`'s exact interval and exposed `float64` Fourier cancellation noise at $n=25..29$.
   - Updated `submission/certificates.json` with exact 50-digit / 65-digit-certified values and ran `python3 -I -B verify.py` (`VERIFY_EXIT=0`) and `python3 -I -B independent_check.py` (`INDEP_EXIT=0`), recording verbatim stdout in `check_output.txt`.

5. **Verifier-2 Rework Fixes (post-verification doc polish)**:
   - Corrected $V$-conjugation signs in `proof.md` Section 2 ($V Z V^\dagger = +Y$, $V Y V^\dagger = -Z$).
   - Updated problem URL in `issue_draft.md` to canonical `https://openrsi.foundation/openrsi-physics/#commons/p/PC-8724`.
   - Added explicit semigroup data-processing monotonicity proof ($\mathcal{C}_p = \mathcal{C}_{(p-p')/(1-2p')} \circ \mathcal{C}_{p'}$ for $0 \le p' \le p < 1/2$) in `proof.md` Section 3.3 and `issue_draft.md` to establish $Q(\mathcal{C}_p) > 0$ continuously on $[0, 0.1180]$.
   - `certificates.json`, `verify.py`, `independent_check.py`, and `check_output.txt` were untouched (`VERIFY_EXIT=0`, `INDEP_EXIT=0`).

