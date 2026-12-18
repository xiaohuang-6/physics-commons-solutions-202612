# Chronological Work Log — PC-90069

- **2026-12-18 13:17 EST — Problem inspection & algebraic structure:**
  - Read `PC-90069.json` and `code7.json` (`n=1270`, `k=260`, $508 \times 1270$ weight-10 row matrices with circulant size $P = 127$, published `d_lower = 32` / paper `34`, `d_upper = 70` X-logical only).
  - Verified $4 \times 10$ CPM circulant structure ($E_X, E_Z \in \mathbb{Z}_{127}^{4 \times 10}$), commutativity, `rank(H_X) = rank(H_Z) = 505`, `k = 260`, `111...1` in `row(H_X) cap row(H_Z)` (`2 | d`), and zero 4-cycles in both $H_X$ and $H_Z$ (`max off-diag = 1`).
  - Identified exact X/Z involution isomorphism `(m=126, row_perm=(2,1,0,3), col_perm=[8,7,9,4,3,6,5,1,0,2], t_r=[0,30,45,112], s_c=[82,107,78,108,108,48,48,107,82,78])` proving $d_X = d_Z = d$.

- **2026-12-18 13:18 EST — Stern ISD, subset, and BP-OSD upper-bound searches:**
  - `search_code7` (`6,000` Stern `p=2+2` iters per side, `19.31s`) and `deep_code7` (`462` 5/6-block subsets + `6,000` biased Stern iters, `10.41s`): stayed at `70` (showing `p=2+2` info-set search misses denser low-weight words in `r=505`).
  - `bp_lz_code7` (Min-Sum BP + OSD-1 on `[H_Z; L_Z]`, `1.18s`): rapidly broke `70` down to **$68 \to 56 \to 54 \to 52 \to 50$** (weight-50 X-logical at trial 999).
  - `bp_osd2_code7` (`35,000` multi-mode BP-OSD-2 trials, `15.41s`), `bnb_and_bp_code7` (`15,000` focused BP-OSD-1 trials, `5.85s`), and `push_code7` (`10,000` pure-$H_Z$ BP-OSD trials, `4.02s`) corroborated `best = 50`.

- **2026-12-18 13:22 EST — Exact Branch-and-Bound lower bounds & final verification:**
  - Ran $\mathbb{Z}_{127}$-reduced BnB (`bnb_and_bp_code7`, `push_code7`): $W=6$ (`8,984` nodes, `0.0020s`), $W=8$ (`132,080` nodes, `0.030s`), $W=10$ (`1,876,805` nodes, `0.391s`), $W=12$ (`30,695,444` nodes excluding stabilizers, `6.322s`), proving **$d \ge 14$** self-verified.
  - Built `submission/certificate.json` (`3,245` bytes), `verify.py` (stdlib-only, zero floats, `W <= 8` BnB proving $d \ge 10$, 5 negative controls), and `independent_check.py` (NumPy + SymPy $x^{127}-1$ 19-factor $\mathbb{F}_{2^7}$ rank check).
  - Ran `python3 -I -B verify.py` (`1.10s`, exit `0`) and `python3 -I -B independent_check.py` (`3.72s`, exit `0`); saved verbatim stdout to `check_output.txt`.
