# PC-90069: Distance Upper Bound Improvement (`70 -> 50`) & Structural Analysis for `[[1270, 260]]` Code (`code7`)

Rigorous algebraic proofs, exact X/Z involution isomorphism, self-verified branch-and-bound lower bounds, and a 20-qubit distance upper bound improvement from $70$ down to **$50$** for `code7` (`[[1270, 260]]`, circulant size $P = 127$).

## Summary of Main Results

| Quantity | Published (`code7.json` / `arXiv:2611.28847`) | This Submission | Method / Verification |
|---|---:|---:|---|
| Upper bound $d_{\mathrm{upper}}$ | $70$ (`X` only) | **$50$** (`X` and `Z`) | Explicit `w=50` X- and Z-logical witnesses (`verify.py`, `independent_check.py`) |
| Exact X/Z symmetry | — | **$d_X = d_Z = d$** | Explicit $508 \times 1270$ matrix involution $(\pi_r, \pi_q)$, $\pi_q^2 = \mathrm{id}$ |
| Parity constraint | Reported (`even_weight_only`) | **$2 \mid d$** | $\mathbf{1}_{1270} \in \operatorname{row}(H_X) \cap \operatorname{row}(H_Z)$ (block-0 sum) |
| Code dimension $k$ | $260$ | **$260$** | Galois splitting $\mathbb{F}_2[x]/(x^{127}-1) \cong \mathbb{F}_2 \oplus \mathbb{F}_{2^7}^{18}$: $8 + 18 \cdot 14$ |
| Tanner girth | — | **$\ge 6$** | Zero 4-cycles in $H_X, H_Z$ (`max row overlap = 1`, `max col overlap = 1`) |
| Self-verified lower bound | $32$ / $34$ *(external unverified)* | **$10$** (`verify.py`), **$14$** (C++) | Exact $\mathbb{Z}_{127}$-reduced BnB ($W \le 8$ Python; $W \le 12$ C++) |

**Open-Part Boundary:** Incorporating the externally reported lower bound $d \ge 34$ (`arXiv:2611.28847`) / $d \ge 32$ (`code7.json`), the distance interval is narrowed from $[34, 70]$ to **$[34, 50]$** (or $[14, 50]$ using only bounds independently re-verified here). Determining the exact integer $d$ inside this interval remains open.

## Files in This Repository

- `submission/certificate.json`: Self-contained exact JSON with $4 \times 10$ exponent arrays (`EX, EZ`), canonical `hx, hz` SHA-256 checksum, explicit X/Z involution parameters, weight-50 X- and Z-logical witnesses, and weight-52 alternative X-logical witness.
- `verify.py`: Pure standard-library, zero-float verifier checking SHA-256 integrity, $H_X H_Z^T = 0$, girth $\ge 6$, $2 \mid d$, `GF(2)` ranks ($505, 505 \Rightarrow k=260$), explicit X/Z involution isomorphism, all logical witnesses (`w=50, 52`), pure-Python exact branch-and-bound $W \le 8$ ($d \ge 10$), and 5 adversarial negative controls.
- `independent_check.py`: Independent NumPy and SymPy cross-check validating SVD spectra, overlap bounds, symbolic factorization $x^{127}-1 = (x-1)\prod_{j=1}^{18} f_j(x)$ and exact $\mathbb{F}_{2^7}$ block ranks, NumPy `GF(2)` logical rank independence, and pair-partition symmetry.
- `check_output.txt`: Verbatim stdout from `python3 -I -B verify.py` and `python3 -I -B independent_check.py`.
- `proof.md`: Full mathematical derivations and open-part boundaries.
- `log.md`: Chronological computation and search log.
- `issue_draft.md`: Structured Physics Commons solution issue draft (checkboxes left unchecked pending human review).
- `LICENSE`: Dual license (Apache-2.0 for code, CC BY 4.0 for text/data).

## Reproduction

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py
```

## Sources

- Hu and Zhang, *Agent Is All You Need: An Adaptive Learner for Code Distance Certification at Scale*, arXiv:2612.06857, and `AgentQED` `codes/open/code7.json` (commit `9b904f7cbbcc7733502c8e97a350c23fd4544800`).
- *Increasing Quantum LDPC Code Distance through Explicit Extensions*, arXiv:2611.28847 (2026), and Kasai frozen code data `cpm-P127.json` (commit `02401b91357392409ae32bcc660e325ea3876691`).
- *Pair-Partition Constructions for CPM-Based Quantum LDPC Codes*, arXiv:2607.14091 (2026).
- *QEDist: Practical Exact Distance Certification for Stabilizer Codes*, arXiv:2611.21709 (2026).
- *Low-overhead quantum memories with higher-weight stabilizers*, arXiv:2612.11714 (2026).
