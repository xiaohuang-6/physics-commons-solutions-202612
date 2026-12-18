# PC-8724: Unassisted Quantum Capacity Bounds for the Equal-Rate XZ Pauli (BB84) Channel

Rigorous finite-blocklength constructive lower bounds, exact closed-form flagged-extension upper bounds, and an explicit algebraic antidegradability proof at $p_0 = (2-\sqrt{2})/4$ for the equal-rate independent $XZ$ channel $\mathcal{C}_p(\rho) = (1-p)^2 \rho + p(1-p)(X\rho X + Z\rho Z) + p^2 Y\rho Y$.

## Summary of Main Results

1. **Exact Flagged Rotated Amplitude-Damping Upper Bound ($0 \le p \le p_0$)**:
   $$\mathcal{C}_p = \frac{1}{2} V \mathcal{A}_\gamma V^\dagger + \frac{1}{2} (XV) \mathcal{A}_\gamma (XV)^\dagger, \qquad \gamma = 4p(1-p), \quad V = \frac{I + iX}{\sqrt{2}}.$$
   Since $\mathcal{A}_\gamma$ is degradable for $\gamma < 1/2$ ($p < p_0$) and Pauli-covariant on the classical flag, data processing and concavity give:
   $$Q(\mathcal{C}_p) \le H_2\!\left(\frac{(1-2p)^2}{2}\right) - H_2\big(2p(1-p)\big) \qquad \forall p \in [0, p_0],$$
   strictly tightening the Bell-diagonal max-Rains bound $1 + 2\log_2(1-p)$ across $(0, p_0]$ and matching $Q(0)=1$, the $-2p\log_2(1/p)$ low-noise asymptotics, and exact vanishing at $p_0 = (2-\sqrt{2})/4$.
2. **Exact $\mathbb{Q}(\sqrt{2})$ Antidegradability Certificate at $p_0 = (2-\sqrt{2})/4$**:
   At $p_0$, $\gamma(p_0) = 1/2$ and $\mathcal{A}_{1/2}^c = \mathcal{A}_{1/2}$, yielding an explicit CPTP map $\Phi \circ \mathcal{C}_{p_0}^c = \mathcal{C}_{p_0}$ proving $Q(\mathcal{C}_p) = 0$ for all $p \in [p_0, 1/2]$.
3. **Certified Permutation-Invariant $Y$-Parity Dicke Lower Bounds ($p \le 0.1180$)**:
   Rational encodings in $\mathbb{C}^2 \otimes \mathrm{Sym}^n(\mathbb{C}^2)$ pairing even/odd $Y$-basis Dicke sectors outperform single-letter hashing $Q^{(1)} = 1 - 2H_2(p)$ already at $p = 0.1095$ (`+0.0037717580` vs `+0.00318807`), surpass Steane $[[7,1,3]]$, $[[5,1,3]]$, single repetition, and concatenated Shor $[[5\times 39, 1]]$ codes, and achieve certified strictly positive rates up to $p = 59/500 = 0.1180$ at blocklength $n = 29$ (`+0.0000197571`).

## Results Table

| $p$ | $Q^{(1)}$ Hashing | Shor $[[5\times 39, 1]]$ | Best $Y$-Sym$^n$ ($n$) | Best Provable LB | Flagged-AD UB | Max-Rains $\Upsilon$ UB |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 0.0200 | +0.71711891 | +0.00501963 | — | +0.71711891 | 0.75694952 | 0.94170731 |
| 0.0500 | +0.42720609 | +0.00399402 | — | +0.42720609 | 0.52085782 | 0.85199884 |
| 0.0800 | +0.19564162 | +0.00217005 | — | +0.19564162 | 0.33375515 | 0.75941153 |
| 0.1000 | +0.06200881 | +0.00084661 | — | +0.06200881 | 0.22430441 | 0.69599381 |
| 0.1095 | +0.00318807 | +0.00021062 | +0.0037717580 ($n=3$) | +0.0037717580 | 0.17543953 | 0.66537503 |
| 0.1100 | +0.00016808 | +0.00017711 | +0.0028428388 ($n=3$) | +0.0028428388 | 0.17291637 | 0.66375448 |
| 0.1120 | -0.01183849 | +0.00004312 | +0.0006179699 ($n=5$) | +0.0006179699 | 0.16287005 | 0.65726316 |
| 0.1130 | -0.01779814 | -0.00002383 | +0.0002269912 ($n=7$) | +0.0002269912 | 0.15787429 | 0.65401202 |
| 0.1140 | -0.02372901 | -0.00009075 | +0.0001255081 ($n=11$) | +0.0001255081 | 0.15289651 | 0.65075721 |
| 0.1150 | -0.02963131 | -0.00015761 | +0.0001032960 ($n=15$) | +0.0001032960 | 0.14793649 | 0.64749872 |
| 0.1160 | -0.03550525 | -0.00022441 | +0.0000672990 ($n=19$) | +0.0000672990 | 0.14299404 | 0.64423655 |
| 0.1170 | -0.04135106 | -0.00029113 | +0.0000631821 ($n=25$) | +0.0000631821 | 0.13806894 | 0.64097069 |
| 0.1175 | -0.04426348 | -0.00032446 | +0.0000397924 ($n=27$) | +0.0000397924 | 0.13561284 | 0.63933637 |
| 0.1180 | -0.04716894 | -0.00035777 | +0.0000197571 ($n=29$) | +0.0000197571 | 0.13316101 | 0.63770112 |
| 0.1300 | -0.11487637 | -0.00114562 | — | 0.00000000 | 0.07553670 | 0.59817461 |
| 0.1400 | -0.16847762 | -0.00177272 | — | 0.00000000 | 0.02916864 | 0.56481713 |

## Method & Repository Contents

- `submission/certificates.json`: Exact rational witnesses (`Y`-basis Dicke coefficients), comparison baselines, and exact algebraic/closed-form bound specifications.
- `verify.py`: Stdlib-only zero-float exact verifier using 65-digit fixed-point integer intervals (`fractions.Fraction` + `math.isqrt`), $\mathbb{Q}(\sqrt{2})$ exact algebra, rational Vandermonde Schur–Weyl block reduction, exact Pythagorean Givens Jacobi rotations ($c^2 + s^2 \equiv 1$), Gershgorin eigenvalue intervals, and 5 adversarial negative controls.
- `independent_check.py`: Independent NumPy / `mpmath` (100-digit) verifier checking direct Choi/Kraus operator identities ($< 10^{-15}$), full $2^{n+1}$-dimensional density-matrix simulations ($n \le 7$), and complex roots-of-unity Fourier Schur–Weyl diagonalization ($n \le 29$).
- `check_output.txt`: Verbatim stdout of running both checks (`VERIFY_EXIT=0`, `INDEP_EXIT=0`).
- `proof.md`: Complete rigorous proofs and explicit open-part boundaries.
- `log.md`: Chronological derivation and verification log.
- `issue_draft.md`: Physics Commons solution issue draft.
- `LICENSE`: Dual Apache-2.0 / CC BY 4.0 license.

## Reproduction

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py
```

## Sources

- F. Leditzky, D. Leung, and G. Smith, *Quantum and private capacities of low-noise channels*, Phys. Rev. Lett. (arXiv:1705.04335).
- F. Kianvash, M. Fanizza, and V. Giovannetti, *Bounding the quantum capacity with flagged extensions*, Quantum 6, 647 (2022) (arXiv:2008.02461).
- S. Bhalerao and F. Leditzky, *Improving quantum communication rates with permutation-invariant codes*, IEEE Trans. Inf. Theory (2026) (arXiv:2508.09978).
- J. Fern and K. B. Whaley, *New lower bounds on the non-zero capacity of Pauli channels*, Phys. Rev. A (2008) (arXiv:0708.1597).
