# PC-90069: Exact X/Z Involution, Algebraic Proofs, Self-Certified BnB Lower Bounds ($d \ge 14$), and Independent Weight-50 Witnesses for `[[1270, 260]]` Code (`code7`)

Rigorous structural proofs (`d_X = d_Z = d`, `2 | d`, `k = 260`, Tanner girth $\ge 6$), reproducible $\mathbb{Z}_{127}$-reduced branch-and-bound lower bounds (`d >= 10` pure Python; `d >= 14` C++ source), and independent weight-50 logical witnesses (`d <= 50`) for `code7` (`[[1270, 260]]`, circulant size $P = 127$).

> **Prior Record Acknowledgment (`34 <= d <= 48`):** Hu and Zhang (`arXiv:2612.06857`, Table I, p. 4; `AgentQED/results/code7.json`, commit `9b904f7`) and problem issue `#1136` previously established $32 \le d \le 48$ (combined $34 \le d \le 48$ with Kasai `arXiv:2611.28847`), including an explicit weight-48 Z-logical witness (while `AgentQED/codes/open/code7.json` carried stale `70` metadata). Our independent weight-50 witnesses verify $d \le 50$, which is **weaker** than the published weight-48 upper bound; our submission's new contributions are the exact X/Z involution isomorphism (which maps the published weight-48 Z-logical to a weight-48 X-logical), algebraic structure proofs, reproducible self-certified BnB bounds ($d \ge 10$ / $d \ge 14$), and a negative 64-CPU search below weight 48.

## Summary of Main Results

| Quantity | Prior Literature (`#1136` / `arXiv:2612.06857` / `arXiv:2611.28847`) | This Submission (`partial result`) | Method / Verification |
|---|---:|---:|---|
| Upper bound $d_{\mathrm{upper}}$ | **$48$** (`results/code7.json` Z-witness; `70` in stale `codes/open/code7.json`) | **$50$** *(independent, weaker than 48)* | Explicit `w=50` X- and Z-logicals + `w=52` X-logical (`verify.py`, `independent_check.py`) |
| Exact X/Z symmetry | Stated in `results/code7.json` note | **$d_X = d_Z = d$** | Explicit $508 \times 1270$ matrix involution $(\pi_r, \pi_q)$, $\pi_q^2 = \mathrm{id}$ (maps `w_Z=48` to `w_X=48`) |
| Parity constraint | Stated in `results/code7.json` note | **$2 \mid d$** | $\mathbf{1}_{1270} \in \operatorname{row}(H_X) \cap \operatorname{row}(H_Z)$ (block-0 sum) |
| Code dimension $k$ | $260$ | **$260$** | Galois splitting $\mathbb{F}_2[x]/(x^{127}-1) \cong \mathbb{F}_2 \oplus \mathbb{F}_{2^7}^{18}$: $8 + 18 \cdot 14$ |
| Tanner girth | — | **$\ge 6$** | Zero 4-cycles in $H_X, H_Z$ (`max row overlap = 1`, `max col overlap = 1`) |
| Self-verified lower bound | $32$ (`results/code7.json`), $34$ (`arXiv:2611.28847`) *(external)* | **$10$** (`verify.py`), **$14$** (`src/bnb_lower.cpp`) | Exact $\mathbb{Z}_{127}$-reduced BnB ($W \le 8$ Python; $W \le 12$ C++, `30,695,444` nodes) |

**Open-Part Boundary:** Incorporating the externally established bounds $34 \le d \le 48$ (`arXiv:2611.28847`, `arXiv:2612.06857`, `#1136`, `#3295`), the exact distance remains open inside **$[34, 48]$** (or **$[14, 48]$** using only bounds self-verified here / `#3295`, and **$[14, 50]$** purely from our own witnesses + BnB). A 64-CPU 355-second search (`35.65B` SA steps, `3.01M` BP+OSD-2 trials, `1.08M` Stern RREFs) found no logical operator of weight $\le 46$.

## Files in This Repository

- `submission/certificate.json`: Self-contained exact JSON with $4 \times 10$ exponent arrays (`EX, EZ`), canonical `(hx, hz)` SHA-256 checksum, raw `code7.json` SHA-256 checksum, explicit X/Z involution parameters, independent weight-50 X/Z logical witnesses, and weight-52 alternative X-logical witness.
- `submission/code7.json` & `submission/code7.LICENSE.txt`: Vendored copy of the frozen public `code7.json` benchmark file (MIT License, Hong-Ye Hu / `AgentQED`, matching Kasai's `cpm-P127.json` entrywise).
- `src/bnb_lower.cpp`: Clean standalone C++17 $\mathbb{Z}_{127}$-reduced branch-and-bound prover reproducing all four node counts (`8,984 / 132,080 / 1,876,805 / 30,695,444` through $W \le 12$, proving $d \ge 14$).
- `verify.py`: Pure standard-library, zero-float verifier checking raw + canonical SHA-256 and exact entrywise equality against public `code7.json` (via `--code7-json`, defaulting to `submission/code7.json`), $H_X H_Z^T = 0$, girth $\ge 6$, $2 \mid d$, `GF(2)` ranks ($505, 505 \Rightarrow k=260$), explicit X/Z involution isomorphism, all independent logical witnesses (`w=50, 52`), pure-Python exact BnB $W \le 8$ ($d \ge 10$), and 7 adversarial negative controls (including mutated `code7.json`).
- `independent_check.py`: Independent NumPy and SymPy cross-check validating entrywise equality with `code7.json`, SVD spectra, overlap bounds, symbolic factorization $x^{127}-1 = (x-1)\prod_{j=1}^{18} f_j(x)$ and exact $\mathbb{F}_{2^7}$ block ranks, NumPy `GF(2)` logical rank independence, and pair-partition symmetry.
- `check_output.txt`: Verbatim stdout from `python3 -I -B verify.py` and `python3 -I -B independent_check.py`.
- `proof.md`: Full mathematical derivations, literature attribution, and open-part boundaries.
- `log.md`: Chronological computation and search log (including the 64-CPU Slurm search below weight 48).
- `issue_draft.md`, `recheck_comment.md`, `review_reply.md`: Structured Physics Commons issue draft (checkboxes left unchecked pending human review), revision `/recheck` response, and `#3295` reviewer reply.
- `LICENSE`: Dual license (Apache-2.0 for original code, CC BY 4.0 for text/data; `submission/code7.json` under MIT License in `submission/code7.LICENSE.txt`).

## Reproduction

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py --code7-json submission/code7.json
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py

# Optional C++ branch-and-bound lower bound through W <= 12 (d >= 14, ~6.5s):
g++ -O3 -std=c++17 src/bnb_lower.cpp -o /tmp/bnb_lower && /tmp/bnb_lower submission/certificate.json 12
```

## Sources

- Hu and Zhang, *Agent Is All You Need: An Adaptive Learner for Code Distance Certification at Scale*, `arXiv:2612.06857` (Table I, p. 4, 2026), and `AgentQED` `codes/open/code7.json` & `results/code7.json` (commit `9b904f7cbbcc7733502c8e97a350c23fd4544800`, MIT License).
- *Increasing Quantum LDPC Code Distance through Explicit Extensions*, `arXiv:2611.28847` (2026), and Kasai frozen code data `cpm-P127.json` (commit `02401b91357392409ae32bcc660e325ea3876691`).
- K. Okada and K. Kasai, *Pair-partition constructions for CPM-based quantum LDPC codes*, `arXiv:2607.14091` (2026).
- *QEDist: Practical Exact Distance Certification for Stabilizer Codes*, `arXiv:2611.21709` (2026).
- *Low-overhead quantum memories with higher-weight stabilizers*, `arXiv:2612.11714` (2026).
- Physics Commons Issue `#1136` and Community Review `#3295` (Huai-Ming Yu, pinned materials at `reviews/sol-3238-pc90069-distance`).
