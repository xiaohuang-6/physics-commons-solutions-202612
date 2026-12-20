# PC-90233: Certified Bounds $0.004993000000 \le \delta \le 0.004994505239986041183408$ on $\mathrm{Cu}_4\mathrm{O}_{12}$ Four-Hole Oxygen-Occupation Separation

Solution materials for Physics Commons problem **[PC-90233](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90233)**, revising issue `#3292` and closing every gap identified by `@Schuture` and community review `#3322`.

## Summary of Results

We strictly improve both the lower and upper bounds on $\delta = \inf_{A\in\mathcal{A},\, B\in\mathcal{B}} |N_p(A) - N_p(B)|$ over the prescribed 4D cluster domain $D_0$ relative to `#2466`, `#2474`, and `#3322`:

$$\mathbf{0.004993000000 \;\le\; \delta \;\le\; 0.004994505239986041183408}$$

Total certified open interval width: **`1.505e-06 <= 0.001`** holes per cluster.

| Source | Lower Bound $\delta_{\mathrm{lo}}$ | Upper Bound $\delta_{\mathrm{hi}}$ | Interval Width | Status |
| :--- | :---: | :---: | :---: | :--- |
| Prior Issue `#2466` | `0.0047` | `0.00499606822163` | `0.00029607` | Accepted prior record |
| Prior Review `#2474` | `> 0.00496` | `0.00499606822163` | `< 0.00003607` | Community refinement |
| Community Review `#3322` | `> 0.004985` | `< 0.004994505240007` | `< 9.505e-6` | Independent benchmark |
| **This Revised Submission** | **`0.004993000000`** | **`0.004994505239986041183408`** | **`1.505e-6`** | **100% zero-float verified** |

*(Note: The initial v1 C++17 `partition_leaves.json.gz` bundle covering `[0.004970, 0.004995310640]` has been retired and replaced completely by `src/` and `submission/cover_cert.json.gz`.)*

## Method Overview

1. **Exact $D_4 \times \mathbb{Z}_2^{\mathrm{SF}}$ Orbit Blocking & Rational OLS (`src/model.py`, `verify.py [1/6]`)**: Decomposes $n=4$ (`14,400`), $n=3$ (`1,920`), $n=5$ (`67,200`), and pure $S=5/2$ $n=5$ (`4,368`) Fock spaces completely across orthogonal symmetry orbits, and computes exact rational OLS filter vectors $c_1, c_2, w_1, w_2$.
2. **Vertex-Lift Exact Bareiss Inertia Certification (`src/exact_linalg.py`, `verify.py [2/6], [4/6]`)**: Proves outer polytope nesting $D_0 \subset \hat{D}_0 \subset O_{\mathrm{aux}}$ and runs all `928` zero-float Bareiss/Schur-peel inertia checks across all $16$ vertices of $\hat{D}_0$ (`448`), $B_{\mathrm{aux}}$ (`448`), and `S=2` separation (`32`, $E_{4, S=2} \ge C_4 - 12$), rigorously eliminating missed lower eigenvalues and sector misindexing.
3. **Full Per-Leaf Zero-Float Polynomial + Farkas Dual Replay (`src/poly_cell.py`, `src/lp_dual.py`, `src/prover.py`, `verify.py [5/6]`)**: Reconstructs bijective binary trees across `219` Stage-1 leaves (`n4_only: 131`, `all_feas: 70`, `code0_empty: 18`) and `145` Stage-2 leaves (`all_feas: 39`, `n4_only: 49`, `all_obs: 57`) stored in `submission/cover_cert.json.gz` (`16,156` bytes), certifying every Taylor energy/residual bound (`certify_poly_block`), Temple energy error, `#2474`/`#3322`-style centered $(O-I)^2$ observable bound, and exact integer Farkas dual vector (`check_exact_dual_cert`) across every non-excluded $n=4$ permutation.
4. **Exact $10^{-28}$ Rational Witnesses (`src/optimize_witnesses.py`, `submission/witnesses.json`, `verify.py [3/6]`)**: Certifies Class A ($N_p \approx 0.76416922232764$) and Class B ($N_p \approx 0.75917471708765$) witnesses with `max b^2 = 8.28e-54` and `spin_res = 2.64e-56`, giving $\delta_{\mathrm{hi}} \le 0.004994505239986041183408$.
5. **Adversarial Controls & Unblocked Cross-Check (`verify.py [6/6]`, `independent_check.py`)**: Rejects `11/11` adversarial mutations including `#3322`'s `falsecode.py` mislabeling attack on Witness A's leaf, negative duals, missing permutations, tiling gaps, witness constraint violations, unlifted inertia sabotage, and tampered $N_p$ cuts; passes `7/7` independent unblocked Fock ED checks.

## Deliverables

- `src/`: Complete standalone solver package (`__init__.py`, `model.py`, `exact_linalg.py`, `lp_dual.py`, `poly_cell.py`, `optimize_witnesses.py`, `prover.py`).
- `submission/cover_cert.json.gz` (`16,156` bytes / `15.8 KiB`): Complete Stage-1 (`219` leaves) + Stage-2 (`145` leaves) certificate bundle (`364` leaves total) and vertex lifts.
- `submission/witnesses.json`: Exact $10^{-28}$ Class A and Class B witnesses.
- `verify.py`: Zero-float per-leaf verifier (`125.72 s` on 4 workers, `--workers 1` supported) plus `11` adversarial controls.
- `independent_check.py`: Independent unblocked Fock-space ED, `S^2`, sampled leaf, and 2nd-order CG perturbation cross-checks.
- `check_output.txt`: Verbatim stdout of `verify.py` and `independent_check.py`.
- `proof.md`, `log.md`, `issue_draft.md`, `recheck_comment.md`, `review_reply.md`, `LICENSE`. *(Redacted `trace/trace.jsonl` and `trace/README.md` are exported for publication.)*

## Reproduction

```bash
# Re-run complete zero-float verification (defaults to min(4, cpu_count) workers; pass --workers 1 for single-CPU)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B verify.py

# Re-run independent unblocked Fock exact-diagonalization cross-checks
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py

# Optional: regenerate submission/cover_cert.json.gz from src/
python3 -I -B -m src.prover --workers 64 --delta-lo 0.00499300
```

## Sources Used

- Physics Commons problem **PC-90233**: https://openrsi.foundation/openrsi-physics/#commons/p/PC-90233
- Background references listed in PC-90233: `doi:10.1103/PhysRevLett.86.5377` and `arXiv:0902.0535`
- Prior Physics Commons submissions and reviews on PC-90233: **#2466**, **#2474**, and **#3322**
