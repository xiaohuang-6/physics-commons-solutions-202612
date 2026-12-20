# PC-90069: Independent Structural Derivations, Self-Certified BnB Lower Bounds ($d \ge 14$), and Independent Weight-50 Witnesses for `[[1270, 260]]` Code (`code7`)

Independent derivations and self-contained checks of the known structural properties from Kenta Kasai's `arXiv:2611.28847v1` (X/Z exchange symmetry `sector_exchange` composed with a simultaneous cyclic shift of $+82 \bmod 127$, even-weight kernels $2 \mid d$, dimension $k = 260$, and Table 1 Tanner girth $g = 6$), reproducible $\mathbb{Z}_{127}$-reduced branch-and-bound lower bounds (`d >= 10` pure Python; `d >= 14` C++ source), and independent weight-50 logical witnesses (`d <= 50`) for `code7` (`[[1270, 260]]`, circulant size $P = 127$).

> **Prior Record & Structural Attribution (`34 <= d <= 48`):** Kenta Kasai (`arXiv:2611.28847v1`, November 21, 2026) already established `[[1270, 260, >= 34]]`, **girth $g = 6$** (Table 1, `\label{tab:codes}`), **even-weight kernels** (Sec. 2.1; `anc/j4__lower34_independent_review.json`), and the explicit **X/Z involution `sector_exchange`** (`anc/j4__campaign_input_P127.json`, verified in `anc/j4__lower34_independent_review.json` and `anc/j4__certificate_w32.json`). Hu and Zhang (`arXiv:2612.06857`, Table I, p. 4; `AgentQED/results/code7.json`, commit `9b904f7`) and problem issue `#1136` established $32 \le d \le 48$ (combined **$34 \le d \le 48$**), including an explicit weight-48 Z-logical witness (while `AgentQED/codes/open/code7.json` carried stale `70` metadata). Our compact affine-block involution $(\pi_r, \pi_q)$ equals Kasai's published `sector_exchange` **followed by a simultaneous cyclic shift of $+82 \bmod 127$** (equivalently preceded by $+45 \bmod 127$); our compact formula, even-weight proof, Galois rank decomposition, and girth-$6$ check are **independent derivations/checks of these known structural properties** (not novel discoveries). Our independent weight-50 witnesses verify $d \le 50$, which is **weaker** than the published weight-48 upper bound. Additional artifacts here are the reproducible self-certified BnB bounds ($d \ge 10$ / $d \ge 14$), direct `code7.json` and `sector_exchange` verification, and a negative 64-CPU search below weight 48.

## Summary of Main Results

| Quantity | Prior Literature (`arXiv:2611.28847v1` / `arXiv:2612.06857` / `#1136`) | This Submission (`partial result`) | Method / Status |
|---|---:|---:|---|
| Upper bound $d_{\mathrm{upper}}$ | **$48$** (`results/code7.json` Z-witness; `70` in `arXiv:2611.28847v1` and stale `codes/open/code7.json`) | **$50$** *(independent, weaker than 48)* | Explicit `w=50` X- and Z-logicals + `w=52` X-logical (`verify.py`, `independent_check.py`) |
| Exact X/Z symmetry | **Published `sector_exchange`** (`arXiv:2611.28847v1`, `anc/j4__campaign_input_P127.json`; verified in `anc/j4__lower34_independent_review.json`) | **$T_{82} \circ \text{sector\_exchange}$** *(same symmetry, shifted)* | Compact affine-block formula $(\pi_r, \pi_q) = (T_{82}^{\mathrm{row}} \circ \tau_K, T_{82} \circ \sigma_K) = (\tau_K \circ T_{45}^{\mathrm{row}}, \sigma_K \circ T_{45})$; maps `w_Z=48` to `w_X=48` |
| Parity constraint | **$2 \mid d$** (`arXiv:2611.28847v1` Sec. 2.1; `anc/j4__lower34_independent_review.json`) | **$2 \mid d$** *(independent check)* | $\mathbf{1}_{1270} \in \operatorname{row}(H_X) \cap \operatorname{row}(H_Z)$ (block-0 sum) |
| Code dimension $k$ | **$260$** (`arXiv:2611.28847v1` Table 1; `anc/j4__lower34_independent_review.json`) | **$260$** *(independent derivation)* | Galois splitting $\mathbb{F}_2[x]/(x^{127}-1) \cong \mathbb{F}_2 \oplus \mathbb{F}_{2^7}^{18}$: $8 + 18 \cdot 14$ |
| Tanner girth | **$6$** (`arXiv:2611.28847v1` Table 1, `\label{tab:codes}`) | **$6$** *(independent check)* | Zero 4-cycles in $H_X, H_Z$ + explicit 6-cycle from row 0 |
| Self-verified lower bound | $32$ (`results/code7.json`), $34$ (`arXiv:2611.28847v1`) *(external)* | **$10$** (`verify.py`), **$14$** (`src/bnb_lower.cpp`) | Exact $\mathbb{Z}_{127}$-reduced BnB ($W \le 8$ Python; $W \le 12$ C++, `30,695,444` nodes) |

**Open-Part Boundary:** Incorporating the externally established bounds $34 \le d \le 48$ (`arXiv:2611.28847v1`, `arXiv:2612.06857`, `#1136`, `#3295`), the exact distance remains open inside **$[34, 48]$** (or **$[14, 48]$** using only bounds self-verified here / `#3295`, and **$[14, 50]$** purely from our own witnesses + BnB). A 64-CPU 355-second search (`35.65B` SA steps, `3.01M` BP+OSD-2 trials, `1.08M` Stern RREFs) found no logical operator of weight $\le 46$.

## Files in This Repository

- `submission/certificate.json`: Self-contained exact JSON with $4 \times 10$ exponent arrays (`EX, EZ`), canonical `(hx, hz)` SHA-256 checksum, raw `code7.json` SHA-256 checksum, compact involution parameters (`x_z_isomorphism`), explicit reference to Kasai's published `sector_exchange` (`kasai_sector_exchange_reference`, SHA-256s, shift $+82 \bmod 127$ / pre-shift $+45 \bmod 127$), independent weight-50 X/Z logical witnesses, and weight-52 alternative X-logical witness.
- `submission/code7.json` & `submission/code7.LICENSE.txt`: Vendored copy of the frozen public `code7.json` benchmark file (MIT License, Hong-Ye Hu / `AgentQED`, matching `arXiv:2611.28847v1` `anc/j4__campaign_input_P127.json` and `cpm-P127.json` entrywise).
- `src/bnb_lower.cpp`: Clean standalone C++17 $\mathbb{Z}_{127}$-reduced branch-and-bound prover reproducing all four node counts (`8,984 / 132,080 / 1,876,805 / 30,695,444` through $W \le 12$, proving $d \ge 14$).
- `verify.py`: Pure standard-library, zero-float verifier checking raw + canonical SHA-256 and exact entrywise equality against public `code7.json` (`--code7-json`), independent checks of $H_X H_Z^T = 0$, girth $6$ (Table 1), $2 \mid d$, `GF(2)` ranks ($505, 505 \Rightarrow k=260$), the exact identity `q_perm = T_82 o sector_exchange = sector_exchange o T_45` against Kasai's published `sector_exchange` (canonical SHA-256, plus optional `--kasai-campaign-json <path>`), all independent logical witnesses (`w=50, 52`), pure-Python exact BnB $W \le 8$ ($d \ge 10$), and 8 adversarial negative controls (including mutated `code7.json` and corrupted shift `82 -> 83`).
- `independent_check.py`: Independent NumPy and SymPy cross-check validating entrywise equality with `code7.json`, SVD spectra, overlap bounds, symbolic factorization $x^{127}-1 = (x-1)\prod_{j=1}^{18} f_j(x)$ and exact $\mathbb{F}_{2^7}$ block ranks, NumPy verification of `q_perm = T_82 o sector_exchange = sector_exchange o T_45` (plus optional `--kasai-campaign-json`), `GF(2)` logical rank independence, and pair-partition symmetry.
- `check_output.txt`: Verbatim stdout from `python3 -I -B verify.py` and `python3 -I -B independent_check.py`.
- `proof.md`: Full independent derivations, `arXiv:2611.28847v1` / `arXiv:2612.06857` literature attribution, and open-part boundaries.
- `log.md`: Chronological computation and revision log (including the 64-CPU Slurm search below weight 48 and the `arXiv:2611.28847v1` attribution audit).
- `trace/`: Redacted chronological research and revision trace (`trace/trace.jsonl` and `trace/README.md`).
- `LICENSE`: Dual license (Apache-2.0 for original code, CC BY 4.0 for text/data; `submission/code7.json` under MIT License in `submission/code7.LICENSE.txt`).

## Reproduction

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py --code7-json submission/code7.json
# Optional direct check against arXiv:2611.28847v1 ancillary file:
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py --kasai-campaign-json /path/to/j4__campaign_input_P127.json
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py

# Optional C++ branch-and-bound lower bound through W <= 12 (d >= 14, ~6.5s):
g++ -O3 -std=c++17 src/bnb_lower.cpp -o /tmp/bnb_lower && /tmp/bnb_lower submission/certificate.json 12
```

## Sources

- K. Kasai, *Increasing Quantum LDPC Code Distance through Explicit Extensions*, `arXiv:2611.28847v1` (`quant-ph`, Institute of Science Tokyo, November 21, 2026), Table 1 (`g = 6`, `[[1270, 260, >= 34]]`), Sec. 2.1 (even-weight kernels), ancillary files `anc/j4__campaign_input_P127.json` (`sector_exchange`), `anc/j4__lower34_independent_review.json` (`physical_sector_exchange_verified: true`), and `anc/j4__certificate_w32.json`; plus frozen code data `cpm-P127.json` (commit `02401b91357392409ae32bcc660e325ea3876691`).
- Hu and Zhang, *Agent Is All You Need: An Adaptive Learner for Code Distance Certification at Scale*, `arXiv:2612.06857` (Table I, p. 4, 2026), and `AgentQED` `codes/open/code7.json` & `results/code7.json` (commit `9b904f7cbbcc7733502c8e97a350c23fd4544800`, MIT License).
- K. Okada and K. Kasai, *Pair-partition constructions for CPM-based quantum LDPC codes*, `arXiv:2607.14091v4` (2026).
- *QEDist: Practical Exact Distance Certification for Stabilizer Codes*, `arXiv:2611.21709` (2026).
- *Low-overhead quantum memories with higher-weight stabilizers*, `arXiv:2612.11714` (2026).
- Physics Commons Issue `#1136` and Community Review `#3295` (Huai-Ming Yu, pinned materials at `reviews/sol-3238-pc90069-distance`).
