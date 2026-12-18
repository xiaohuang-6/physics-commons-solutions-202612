# PC-12410: Maximum Uniformity of Pure $n$-Qubit States

Rigorous derivations, explicit witness constructions, exact rational Farkas LP duals, an exact rational Terwilliger SDP infeasibility certificate for $(n=7, k=3)$, and zero-float verified asymptotic bounds for the $k$-uniformity problem (`PC-12410`).

## Summary of Main Results

1. **19 Exact Values of $k_{\max}(n)$ Determined:**
   - $k_{\max}(n)$ is completely pinned down for $n \in \{1..12, 14..18, 20, 22\}$ by explicit graph-state witnesses and exact LP/SDP upper-bound refutations:
     - $k_{\max}(1)=0$, $k_{\max}(2..4)=1$, $k_{\max}(5)=2$, $k_{\max}(6)=3$, **$k_{\max}(7)=2$** (Terwilliger SDP refutation of `(7,3)`), $k_{\max}(8..10)=3$, $k_{\max}(11)=4$, $k_{\max}(12)=5$, $k_{\max}(14..16)=5$, $k_{\max}(17)=6$, $k_{\max}(18)=7$, $k_{\max}(20)=7$, $k_{\max}(22)=7$.
   - Tight certified brackets for open small-$n$ values: $k_{\max}(13) \in \{4,5\}$, $k_{\max}(19) \in \{6,7\}$, $k_{\max}(21) \in \{6,7\}$, $k_{\max}(23) \in \{7,8\}$, $k_{\max}(24) \in \{7,8,9\}$.

2. **Exact Rational Terwilliger SDP Refutation of $(n=7, k=3)$:**
   - Exploiting $S_7 \ltimes S_3^7$ and $(b,c,d)$ symmetry, the degree-3 real Pauli moment matrix $\Gamma_{P,Q} = c_P c_Q \operatorname{Re}\langle \psi | PQ | \psi \rangle$ reduces to 23 active orbits, 9 exact linear purity equations ($\dim \ker = 14$), and 20 integer Schur–Weyl blocks.
   - `submission/certificate.json` stores exact rational strictly positive-definite dual blocks $Y_b \in \mathbb{Q}^{(q+1)\times(q+1)}$ satisfying $\langle Y, B_{N_r} \rangle = 0$ identically ($r=1..14$) and $\langle Y, B_{g_0} \rangle \approx -0.997375 < 0$, proved PD via exact rational $LDL^T$ pivots ($\min D_i = 53/50000000$).

3. **Self-Contained Analytic Proof of Rains' Bound & LP Breakthroughs at $n=101, 102$:**
   - We give a complete contour-integral proof of $k_{\max}(n) \le k_{\mathrm{Rains}}(n) = 2\lfloor n/6 \rfloor + 1 + \mathbf{1}_{n \equiv 5 \pmod 6}$ ($n \ge 2$).
   - Exact rational `gmpy2.mpq` simplex duals refute $k_{\mathrm{Rains}}(n)$ itself at **$n = 101$** ($k_{\max}(101) \le 33 < 34$) and **$n = 102$** ($k_{\max}(102) \le 34 < 35$).

4. **Asymptotic and Finite-$n$ Rate Bounds ($\delta_{\mathrm{GV}} \le \liminf \le \limsup \le \delta_{\mathrm{MRRW1}} < 1/3$):**
   - Lower bound via symplectic Gilbert–Varshamov: $\delta_{\mathrm{GV}} \approx 0.189289624915$ (`205/1083 < \delta_{\mathrm{GV}} < 152/803`); finite-$n$ witness $k_{\max}(1000) \ge 190$.
   - Upper bound via quaternary Krawtchouk Christoffel–Darboux MRRW1: $\delta_{\mathrm{MRRW1}} \approx 0.316099683370$ (`31609/100000 < \delta_{\mathrm{MRRW1}} < 31611/100000`); finite-$n$ witness $k_{\max}(2000) \le 651$.
   - **Open Boundary:** Closing the asymptotic gap $(\delta_{\mathrm{GV}}, \delta_{\mathrm{MRRW1}}) \approx (0.18929, 0.31610)$ and resolving non-stabilizer existence at $n \in \{13, 19, 21, 23, 24\}$ remain open.

## Files in This Repository

- `submission/certificate.json`: Exact JSON data containing all 23 graph-state witnesses (`n=2..24`), 32 rational Farkas LP duals (`n=1..30` plus `n=101, 102`), the rational `(7,3)` Terwilliger SDP dual blocks, and rational GV/MRRW1 brackets and finite-$n$ certificates.
- `verify.py`: Pure standard-library, zero-float (`fractions.Fraction` and `int`) exact verifier plus 6 adversarial negative controls.
- `independent_check.py`: Independent NumPy / SciPy / SymPy / 200-digit `mpmath` cross-check (explicit $2^n$ statevector partial traces up to $n=10$, symbolic identities, eigenvalues, Jacobi roots).
- `check_output.txt`: Verbatim stdout from running `python3 -I -B verify.py` and `python3 -I -B independent_check.py`.
- `proof.md`: Complete rigorous mathematical derivations, open-part boundaries, and full finite-$n$ results table.
- `log.md`: Chronological computation and verification log.
- `issue_draft.md`: Structured Physics Commons solution submission draft (checkboxes left unchecked pending human review).
- `LICENSE`: Dual license (Apache-2.0 for code, CC BY 4.0 for text/data).

## Reproduction

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py
```

Expected: both scripts exit with status `0`, zero failures, and `verify.py` completes in ~2.2 s while rejecting all 6 adversarial controls.

## Sources

- E. M. Rains, *Quantum shadow enumerators*, IEEE Trans. Inf. Theory 45(7), 2361–2366 (1999), arXiv:quant-ph/9611001.
- A. Ashikhmin and S. Litsyn, *Upper bounds on the size of quantum codes*, IEEE Trans. Inf. Theory 45(4), 1206–1215 (1999), arXiv:quant-ph/9709049.
- I. Bengtsson and K. Życzkowski, *A brief introduction to multipartite entanglement*, arXiv:1612.07747 (2016).
- F. Huber, O. Gühne, and J. Siewert, *Absolutely maximally entangled states of seven qubits do not exist*, Phys. Rev. Lett. 118, 200502 (2017), arXiv:1608.06228.
- F. Huber, C. Eltschka, J. Siewert, and O. Gühne, *Bounds on absolutely maximally entangled states from shadow inequalities, and the quantum MacWilliams identity*, J. Phys. A 51, 175301 (2018), arXiv:1708.06298.
- G. A. Munné, A. Nemec, and F. Huber, *SDP bounds on quantum codes*, arXiv:2408.10323 (2024).
- G. A. Munné and F. Huber, *SDP bounds on quantum codes: rational certificates*, arXiv:2603.19901 (2026).
