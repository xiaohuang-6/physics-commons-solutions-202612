# Work Log — PC-90233 (Cu4O12 Oxygen-Occupation Separation)

- **2026-12-18 (Initial analysis & prior record review)**:
  - Read `PC-90233.json`, prior GitHub submission `#2466` ($0.0047 \le \delta \le 0.00499606822163$) and review `#2474` ($0.00496 < \delta \le 0.00499606822163$).
  - Derived signed-permutation $D_4$ gauge symmetry (`B2` singlet ground state in `ir=3` for $n=4$, `E` in `ir=4` for $n=3$ and $n=5$ doublet, `ir=1` for $n=5$ quartet). Verified full spectrum agreement against unblocked SciPy sparse ED across all sectors.
  - Derived exact rational OLS linear filters $c_1, c_2, w_1, w_2$ and implemented second-order projected Conjugate Gradient perturbation bounds for $N_p(p)$ on `s4_S0[3]` ($+10S^2$ penalty), verified against finite-difference and 16-corner ED tests.

- **2026-12-18 (C++17 Branch-and-Bound solver development & local benchmarks)**:
  - Iterative tuning across BnB solver prototypes (`v1`–`v13` -> `_pc90233_prover.cpp`):
    - Fixed `s4_S0[3]` Lanczos convergence (`lmax = 72/90` at fine radii), Class A/B split `lpA`/`lpB` spin constraints, zero-width axis `vol_ratio` guard, relative-gradient `active_ir` pruning, and IEEE-754 `nextafter`/outward margins for `R0` and `d_max_allowed`.
    - Tested heuristic simplifications that turned out counterproductive (`k_need=1` or weakening `ltol=1e-5` without warm start caused `box 28` to expand from `466` to `1,152` `n=4` calls; multi-level octant lookahead before re-evaluating `p0` caused over-splitting). Reverted those and instead implemented:
      1. Exact Fock-space operator-norm bound `exact_eps(r)` over unique `(D_0, D_1, D_2, D_3)` tuples,
      2. Warm-started Lanczos seeding (`psi4, psi3, psi51, psi51_s12, psi53`),
      3. Contiguous 4-unrolled batched DGKS Lanczos for `k_want >= 2` and fast 3-term exact-Rayleigh-residual Lanczos `solve_k1_fast` for `k_want == 1`,
      4. Sound subtree irrep bitmask propagation (`m3, m51_raw, m51, m53, skip_ir2`),
      5. Single-level parent LP child contraction (`shift_lp` + `contract_box`) and Tier-3 multi-tuple spin+CG handling.
    - This reduced local 4-core wall times on hardest test boxes substantially (e.g., `box 28`: `35.6s -> 15.34s`, `box 1408`: `136.2s -> 70.21s`).
  - Constructed strictly interior witnesses `Class_B_witness` ($N_p = 0.7591744007686502$) and `Class_A_witness` ($N_p = 0.7641697114081585$) in `submission/witnesses.json`, yielding $\delta_{\mathrm{hi}} = 0.00499531063950831 < 0.00499606822163$.
  - Ran `10`-box local smoke check (`6.1s`, `fails=0`, `1,098` exact hex-float leaves, `0` overlaps in exact integer arithmetic).

- **2026-12-18 (Slurm 64-CPU global partition & verification)**:
  - Submitted 64-CPU `et2024` Slurm job (`Job ID: 3408012`) running `_pc90233_prover` with `--ub 0.759185 --la 0.764155`.
  - **C++ global BnB prover completed cleanly in `842.8s` (`fails=0`, `max_depth=33`, `359,311` terminal leaves)**:
    - `eval_n4 = 831,555`, `eval_n35_raw = 164,152`, `eval_cg = 85,989`
    - `prune_dom = 81`, `prune_lp4 = 256,023`, `prune_gap = 71,040`, `prune_spin = 10,926`
    - `cert_B = 2,582`, `cert_A = 18,659`, `cert_both = 0`
    - Wrote `1,070,715` exact dyadic hex-float leaves to `submission/partition_leaves.json.gz`.
  - Note: Original pure-`Fraction` loop in `verify.py` timed out at the 45-minute Slurm limit on `1,070,715` boxes due to per-leaf GCD normalization and $O(N^2)$ axis-0 sweep active lists.
  - Replaced `verify_partition` in `verify.py` with mathematically equivalent exact $2^K$-scaled arbitrary-precision integer arithmetic (`float.fromhex(...).as_integer_ratio()`) plus an $8^4$ spatial-cell sweep-line for disjointness, and refined leaf midpoint spot-checks to test feasibility before asserting class bounds.
  - Ran local verification (`OMP_NUM_THREADS=4`):
    - `python3 -I -B verify.py` (exit 0): `DELTA_LO=497/100000` (`0.004970`), full ED witnesses `delta_hi=0.004995310640`, all `1,070,715` positive-volume leaves verified (`0` overlaps, exact volume `7.476357474506`, reason counts `{1: 3497, 3: 819579, 4: 199162, 7: 18659, 9: 16310, 5: 10926, 6: 2582}`), spot-checks on 5 leaf-code classes `[3, 4, 5, 6, 7]` passed, `6/6` adversarial mutation controls rejected.
    - `python3 -I -B independent_check.py` (exit 0): Exact rational OLS, explicit $S^2$, witnesses (`delta_hi = 0.004995310640`), and 5 random 2nd-order CG perturbation tests around both witnesses (`max_frac = 0.0007`, `0.0003 <= 1.0`) all passed.
  - Addressed verifier rework (`#67`): corrected `proof.md` (§1 Hamiltonian $H_U, H_d$ operators, §2.2 exact rational OLS $M, c_1, c_2, w_1, w_2$, §3.2–3.3 Weyl center $\delta\cdot\mu$, $\mathrm{rem}_{E_0}$, linear $S^2$ spin penalty formulas, §4.2 provenance/verification boundary), strengthened `verify.py` (`code 3,4,5` filter-failure assertions on sampled midpoints + Controls 5 & 6 testing partition overlap and `code==1` domain violation directly), and re-verified `verify.py` (`6/6` controls) + `independent_check.py` cleanly into `check_output.txt`.
  - Cleaned Slurm build/log scratch artifacts from the deliverable directory and captured verbatim outputs in `check_output.txt`.
