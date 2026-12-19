# PC-12410: Maximum Uniformity of Pure $n$-Qubit States

Rigorous derivations, explicit witness constructions, exact rational Farkas LP duals, an exact rational Terwilliger SDP infeasibility certificate for $(n=7, k=3)$, and zero-float verified asymptotic bounds for the $k$-uniformity problem (`PC-12410`).

## Summary of Main Results

### Attribution of Prior Results vs. New Contributions

- **Known literature results reproduced & machine-certified here:** All 19 small-$n$ exact values of $k_{\max}(n)$ ($n \in \{1..12, 14..18, 20, 22\}$) already follow from Rains' quantum shadow bound (**Rains 1999**, `quant-ph/9611001`) combined with known stabilizer/graph-state constructions (cf. **Bengtsson–Życzkowski 2016**, `arXiv:1612.07747`; **Huber–Eltschka–Siewert–Gühne 2018**, `arXiv:1708.06298`), and specifically for $n=7$ ($k_{\max}(7)=2$, refuting `((7,1,4))_2`) from **Huber, Gühne, and Siewert** (*Phys. Rev. Lett.* 118, 200502 (2017), `arXiv:1608.06228`).
- **New certificates, bounds, and proofs contributed in this package:**

1. **Exact Rational Farkas LP Certificates Beating Rains' Bound at $n=101, 102$:**
   - Exact rational `gmpy2.mpq` simplex duals refute $k_{\mathrm{Rains}}(n)$ itself at **$n = 101$** ($k_{\max}(101) \le 33 < 34$) and **$n = 102$** ($k_{\max}(102) \le 34 < 35$) — beyond the $\sim 29$-qubit regime where double-precision solvers lose conditioning from $3^n$ scaling — alongside exact rational Farkas certificates for $n = 1..30$.

2. **Standalone Exact Rational Terwilliger SDP Certificate for $(n=7, k=3)$:**
   - Exploiting $S_7 \ltimes S_3^7$ and $(b,c,d)$ symmetry, the degree-3 real Pauli moment matrix $\Gamma_{P,Q} = c_P c_Q \operatorname{Re}\langle \psi | PQ | \psi \rangle$ reduces to 23 active orbits, 9 exact linear purity equations ($\dim \ker = 14$), and 20 integer Schur–Weyl blocks.
   - `submission/certificate.json` stores exact rational strictly positive-definite dual blocks $Y_b \in \mathbb{Q}^{(q+1)\times(q+1)}$ satisfying $\langle Y, B_{N_r} \rangle = 0$ identically ($r=1..14$) and $\langle Y, B_{g_0} \rangle \approx -0.997375 < 0$, proved PD via exact rational $LDL^T$ pivots ($\min D_i = 53/50000000$), giving a standalone zero-float witness for $k_{\max}(7) \le 2$ (complementing [HGS17] and rational-SDP framework [MH26]).

3. **Self-Contained Contour Proof of Rains' Bound, Graph-State Table ($n=2..24$), and Tight Brackets:**
   - Complete Lagrange–Bürmann / Cauchy contour sign proof of $k_{\max}(n) \le k_{\mathrm{Rains}}(n) = 2\lfloor n/6 \rfloor + 1 + \mathbf{1}_{n \equiv 5 \pmod 6}$ ($n \ge 2$).
   - Exhaustively verified explicit graph-state witnesses for $n=2..24$ recovering all 19 literature exact values ($n \in \{1..12, 14..18, 20, 22\}$) and establishing tight certified brackets at open lengths: $k_{\max}(13) \in \{4,5\}$, $k_{\max}(19) \in \{6,7\}$, $k_{\max}(21) \in \{6,7\}$, $k_{\max}(23) \in \{7,8\}$, $k_{\max}(24) \in \{7,8,9\}$.

4. **Asymptotic Bounds ($\delta_{\mathrm{GV}} \le \liminf \le \limsup \le \delta_{\mathrm{MRRW1}} < 1/3$), Finite-$n$ Certificates, and Positioning Against `arXiv:2611.35732`:**
   - Symplectic Gilbert–Varshamov lower bound: $\delta_{\mathrm{GV}} \approx 0.189289624915$ (`205/1083 < \delta_{\mathrm{GV}} < 152/803`); finite-$n$ witness $k_{\max}(1000) \ge 190$.
   - Quaternary Krawtchouk Christoffel–Darboux MRRW1 upper bound: $\delta_{\mathrm{MRRW1}} \approx 0.316099683370$ (`31609/100000 < \delta_{\mathrm{MRRW1}} < 31611/100000`); finite-$n$ witness $k_{\max}(2000) \le 651$.
   - **Zero-rate positioning vs. Zhang & Chen (`arXiv:2611.35732` v2, 2026):** Proved analytically and verified both zero-float (`verify.py`) and to 100 digits (`independent_check.py`) that `arXiv:2611.35732`'s spectral first bound strictly improves positive rates below $\delta_c \approx 0.315298 < \delta_{\mathrm{MRRW1}}$ (and its second/channel bounds yield zero-rate endpoint $\delta_* \approx 0.322620 > \delta_{\mathrm{MRRW1}}$ with $\inf_a G_{a,\delta_{\mathrm{MRRW1}}}(0) \approx 0.001569 > 0$), leaving the $R=0$ single-state endpoint for $k$-uniform states unchanged at $\delta_{\mathrm{MRRW1}} \approx 0.316100$.
   - **Open Boundary:** Closing the asymptotic gap $(\delta_{\mathrm{GV}}, \delta_{\mathrm{MRRW1}}) \approx (0.18929, 0.31610)$ and resolving non-stabilizer existence at $n \in \{13, 19, 21, 23, 24\}$ remain open.

## Files in This Repository

- `submission/certificate.json`: Exact JSON data containing all 23 graph-state witnesses (`n=2..24`), 32 rational Farkas LP duals (`n=1..30` plus `n=101, 102`), the rational `(7,3)` Terwilliger SDP dual blocks, and rational GV/MRRW1 brackets and finite-$n$ certificates.
- `verify.py`: Pure standard-library, zero-float (`fractions.Fraction` and `int`) exact verifier plus 8 adversarial negative controls.
- `independent_check.py`: Independent NumPy / SciPy / SymPy / 200-digit `mpmath` cross-check (explicit $2^n$ statevector partial traces up to $n=10$, symbolic identities, eigenvalues, Jacobi roots, and `arXiv:2611.35732` endpoint checks).
- `check_output.txt`: Verbatim stdout from running `python3 -I -B verify.py` and `python3 -I -B independent_check.py`.
- `proof.md`: Complete rigorous mathematical derivations, attribution of prior literature vs. new results, positioning against `arXiv:2611.35732`, open-part boundaries, and full finite-$n$ results table.
- `log.md`: Chronological computation and verification log.
- `issue_draft.md`: Structured Physics Commons solution submission draft (checkboxes left unchecked pending human review).
- `recheck_comment.md`: Point-by-point response to `@Schuture` intake feedback ending with `/recheck`.
- `LICENSE`: Dual license (Apache-2.0 for code, CC BY 4.0 for text/data).

## Reproduction

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py
```

Expected: both scripts exit with status `0`, zero failures, `verify.py` completes in ~5.0 s while rejecting all 8 adversarial controls, and `independent_check.py` completes in ~7.4 s.

## Sources

- E. M. Rains, *Quantum shadow enumerators*, IEEE Trans. Inf. Theory 45(7), 2361–2366 (1999), arXiv:quant-ph/9611001.
- A. Ashikhmin and S. Litsyn, *Upper bounds on the size of quantum codes*, IEEE Trans. Inf. Theory 45(4), 1206–1215 (1999), arXiv:quant-ph/9709049.
- I. Bengtsson and K. Życzkowski, *A brief introduction to multipartite entanglement*, arXiv:1612.07747 (2016).
- F. Huber, O. Gühne, and J. Siewert, *Absolutely maximally entangled states of seven qubits do not exist*, Phys. Rev. Lett. 118, 200502 (2017), arXiv:1608.06228.
- F. Huber, C. Eltschka, J. Siewert, and O. Gühne, *Bounds on absolutely maximally entangled states from shadow inequalities, and the quantum MacWilliams identity*, J. Phys. A 51, 175301 (2018), arXiv:1708.06298.
- G. A. Munné, A. Nemec, and F. Huber, *SDP bounds on quantum codes*, arXiv:2408.10323 (2024).
- G. A. Munné and F. Huber, *SDP bounds on quantum codes: rational certificates*, arXiv:2603.19901 (2026).
- Y.-X. Zhang and J.-L. Chen, *The first and second linear programming bounds for quantum codes and their spectral improvements*, arXiv:2611.35732v2 (2026).
