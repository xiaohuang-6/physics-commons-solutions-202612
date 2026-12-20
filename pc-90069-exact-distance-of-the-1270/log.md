# Chronological Work Log — PC-90069

- **2026-12-18 13:17 EST — Problem inspection & algebraic structure:**
  - Read `PC-90069.json` and `code7.json` (`n=1270`, `k=260`, $508 \times 1270$ weight-10 row matrices with circulant size $P = 127$).
  - Verified $4 \times 10$ CPM circulant structure ($E_X, E_Z \in \mathbb{Z}_{127}^{4 \times 10}$), commutativity, `rank(H_X) = rank(H_Z) = 505`, `k = 260`, `111...1` in `row(H_X) cap row(H_Z)` (`2 | d`), and zero 4-cycles in both $H_X$ and $H_Z$ (`max off-diag = 1`).
  - Identified exact X/Z involution isomorphism `(m=126, row_perm=(2,1,0,3), col_perm=[8,7,9,4,3,6,5,1,0,2], t_r=[0,30,45,112], s_c=[82,107,78,108,108,48,48,107,82,78])` proving $d_X = d_Z = d$.

- **2026-12-18 13:18 EST — Stern ISD, subset, and BP-OSD upper-bound searches:**
  - `search_code7` (`6,000` Stern `p=2+2` iters per side, `19.31s`) and `deep_code7` (`462` 5/6-block subsets + `6,000` biased Stern iters, `10.41s`): stayed at `70`.
  - `bp_lz_code7` (Min-Sum BP + OSD-1 on `[H_Z; L_Z]`, `1.18s`): found independent witnesses down to **$68 \to 56 \to 54 \to 52 \to 50$** (weight-50 X-logical at trial 999).
  - `bp_osd2_code7` (`35,000` multi-mode BP-OSD-2 trials, `15.41s`), `bnb_and_bp_code7` (`15,000` focused BP-OSD-1 trials, `5.85s`), and `push_code7` (`10,000` pure-$H_Z$ BP-OSD trials, `4.02s`) corroborated `best = 50`.

- **2026-12-18 13:22 EST — Exact Branch-and-Bound lower bounds & initial verification:**
  - Ran $\mathbb{Z}_{127}$-reduced BnB (`bnb_and_bp_code7`, `push_code7`): $W=6$ (`8,984` nodes, `0.0020s`), $W=8$ (`132,080` nodes, `0.030s`), $W=10$ (`1,876,805` nodes, `0.391s`), $W=12$ (`30,695,444` nodes excluding stabilizers, `6.322s`), proving **$d \ge 14$** self-verified.
  - Built initial `submission/certificate.json`, `verify.py`, `independent_check.py`, `check_output.txt`.

- **2026-12-19 17:04 EST — Revision per `@Schuture` (#3238) and Community Review `#3295`:**
  - Read `issue_3238.json`, `review_3295.json`, `issue_1136.json`, `arxiv_2612_06857.txt` (Table I, p. 4), `results_code7.json` (weight-48 Z-logical witness `w_Z`), `code7.json`, `code7_sha256.txt`, and `LICENSE` (MIT).
  - Confirmed `results_code7.json` weight-48 Z-logical satisfies $H_X w_Z^T = 0$ and maps under our X/Z involution $\pi_q$ to a valid weight-48 X-logical starting at `[80, 98, 112, 128, 188, ...]`. Verified exact involution congruence `EX[rp[r]][cp[c]] == (126*EZ[r][c] + t_r[r] + s_c[c]) mod 127` across all 40 block entries.
  - **64-CPU Slurm Search for Weight $\le 46$ (Job `3408840` on `et2024`, `--cpus-per-task=64`, `--time=00:08:00`):**
    - Built and local-smoked `search_code7_w46.cpp` (`3.00s` on 4 threads: `logical_basis=260`, `best_wt=48`, `21,768,193` SA steps) combining 3 engines: (1) stabilizer-coset Boltzmann SA + 2-row moves seeded from `w_Z` (48), all 127 cyclic shifts, `v_Z` (50), and logical combinations; (2) multi-mode normalized/offset Min-Sum BP + OSD-2 over `[H_X; l_X]` with seed erasure/LLR hints; (3) randomized RREF Stern `p=2+2` search.
    - Slurm Job `3408840` ran for `355.00s` across 64 CPUs: `DONE in 355.00s | best_wt=48 | SA_steps=35654498000 | BP_OSD2_trials=3011319 | Stern_iters=1078113`. No logical operator of weight $\le 46$ was found.
  - **Clean C++ BnB Source (`src/bnb_lower.cpp`):**
    - Added standalone `src/bnb_lower.cpp`, compiled locally and verified exact node counts on `submission/certificate.json`:
      - `W<= 6 | nodes=8984 | trivial_leaves=0 | nontrivial=NO | time=0.0027s`
      - `W<= 8 | nodes=132080 | trivial_leaves=0 | nontrivial=NO | time=0.0398s`
      - `W<=10 | nodes=1876805 | trivial_leaves=20 | nontrivial=NO | time=0.4002s`
      - `W<=12 | nodes=30695444 | trivial_leaves=20 | nontrivial=NO | time=6.5352s`
  - **Direct `code7.json` Check & Vendoring:**
    - Vendored MIT-licensed `submission/code7.json` (`raw SHA-256 = 4b2165611b7dbd049880c12cfea8dc6622e4179a0fedd2d9f777569ab8b3a4a2`) and `submission/code7.LICENSE.txt`.
    - Updated `submission/certificate.json` metadata fields cleanly (`d_upper_independent_witness = 50`, `d_upper_published_record_reference = 48`, `raw_code7_json_sha256`).
    - Upgraded `verify.py` (`--code7-json`, checking raw SHA-256, canonical `(hx, hz)` SHA-256, and entrywise equality `hx_rebuilt == hx`, `hz_rebuilt == hz`, plus 7 negative controls including mutated `code7.json` entry and raw bytes) and `independent_check.py` (entrywise + SHA-256 check against `code7.json`, `src/bnb_lower.cpp` presence check).
  - **Re-verification & Honest Reframing:**
    - Ran `python3 -I -B verify.py` (`1.13s`, exit `0`), `python3 -I -B verify.py --code7-json .../code7.json` (`1.10s`, exit `0`), and `python3 -I -B independent_check.py` (`3.06s`, exit `0`); refreshed `check_output.txt`.
    - Rewrote `proof.md`, `README.md`, `issue_draft.md` (`Claim: partial result`, honest title, `arXiv:2612.06857` / `results/code7.json` / `#1136` / `#3295` citations), `recheck_comment.md`, and `review_reply.md`.

- **2026-12-20 UTC — Revision 2 per `@Schuture` (`#3238` comment `7879697816`):**
  - Fetched and inspected Kenta Kasai's `arXiv:2611.28847v1` (*Increasing Quantum LDPC Code Distance through Explicit Extensions*, November 21, 2026), including `main.tex`, `code-table-en.tex` (Table 1, `\label{tab:codes}`, listing `[[1270, 260, >= 34]]`, `J = 4`, `L = 10`, prior Tanner girth `g = 6`), `anc/j4__campaign_input_P127.json` (SHA-256 `20d438ee2fdfb8fc0090adeaaba5321657386fae4f96ee54f08690451d3f3d79`, matching `submission/code7.json` entrywise and publishing the 1270-element involution `sector_exchange` with canonical JSON SHA-256 `04e3856a94d88f510c0909c3914f14d8d29504ea44e6d2b9019216c0b2cb09d6`), `anc/j4__lower34_independent_review.json` (SHA-256 `c1a0272ed07a12a25dc823243ff511e62019217b8114b144113848fb7d26a1ad`, `"physical_sector_exchange_verified": true`, `"physical_even_kernels_verified": true`, `"physical_k": 260`, `"distance_lower": 34`, `"distance_upper": 70`), and `anc/j4__certificate_w32.json` (`"sector_exchange_verified": true`).
  - Verified programmatically across all `1270` qubits and `508` checks that our compact affine-block involution $(\pi_r, \pi_q)$ equals Kasai's published `sector_exchange` $(\tau_K, \sigma_K)$ (where $m = 126$, $\sigma_{\mathrm{row}} = (2, 1, 0, 3)$, $\sigma_{\mathrm{col}} = [8, 7, 9, 4, 3, 6, 5, 1, 0, 2]$, $t^K = [82, 112, 0, 67]$, $s^K = [0, 25, 123, 26, 26, 93, 93, 25, 0, 123]$) **followed by a simultaneous cyclic shift of $+82 \bmod 127$** (equivalently preceded by $+45 \equiv -82 \bmod 127$): $\pi_q = T_{82} \circ \sigma_K = \sigma_K \circ T_{45}$ and $\pi_r = T_{82}^{\mathrm{row}} \circ \tau_K = \tau_K \circ T_{45}^{\mathrm{row}}$.
  - Confirmed via BFS from row `0` that both $H_X$ and $H_Z$ have exact Tanner girth `6` (matching Table 1 of `arXiv:2611.28847v1`).
  - Added `kasai_sector_exchange_reference` and `tanner_girth_published_table1_reference` to `submission/certificate.json` (leaving `arXiv` nonexclusive ancillary files unvendored), updated `verify.py` (girth-`6` check, exact `sector_exchange` shift check, optional `--kasai-campaign-json`, and Control 8 rejecting shift `82 -> 83`) and `independent_check.py`, and reframed `proof.md` and `README.md` to describe the compact formula and checks accurately as independent derivations/verifications of the known structural properties.
