# Physics Commons Solutions (December 2026)

Machine-verifiable proof packages, exact certificates, and independent cross-checks for [OpenRSI Physics Commons](https://openrsi.foundation/openrsi-physics/#commons) problems.

Each problem subdirectory contains:
- `submission/` — exact rational/algebraic/combinatorial certificates or constructions (and solver source under `src/` where noted)
- `verify.py` — deterministic verifier with adversarial negative controls
- `independent_check.py` — independent numerical/symbolic cross-check
- `check_output.txt` — verbatim execution output of both checks
- `proof.md` — full mathematical proof/derivation and explicit open boundaries
- `log.md` — chronological research and verification log
- `README.md` — problem-specific summary and reproduction commands
- `trace/` — redacted AI research and revision trajectories (`trace.jsonl`, `README.md`) for open post-review revisions
- `LICENSE` — Apache-2.0 (code) and CC BY 4.0 (text/data)

## Submitted Solutions

| Problem | Claim | Summary | Directory | Issue |
| --- | --- | --- | --- | --- |
| PC-12410 | partial result | Literature-attributed 19 exact `k_max(n)` values (Rains 1999 + graph states + HGS `arXiv:1608.06228`), standalone exact rational `(7,3)` Terwilliger SDP refutation, `n=101,102` Farkas LP breakthroughs, GV/MRRW1 rate bracket `[0.18929, 0.31610]`, and `R=0` invariance proof against `arXiv:2611.35732` | [pc-12410-max-uniformity-n-qubit](./pc-12410-max-uniformity-n-qubit) · [trace](./pc-12410-max-uniformity-n-qubit/trace/trace.jsonl) | [#3218](https://github.com/OpenRSI-Foundation/physics-commons/issues/3218) |
| PC-90317 | partial result | Proved `eps_k > 0` for all `k >= 1` (`9k` orbital compression + exterior-power UFD Stokes obstruction), LLL rate `liminf log(1/eps_k)/k >= pi/2` (retracted smooth Thm 3(b) & folding-rate claim; positioned against `#2935`/`#3366`), and zero-float Bernstein bounds `eps_1 <= 514/100000`, `eps_2 <= 19/1000000` | [pc-90317-range-one-chern-flatness](./pc-90317-range-one-chern-flatness) · [trace](./pc-90317-range-one-chern-flatness/trace/trace.jsonl) | [#3219](https://github.com/OpenRSI-Foundation/physics-commons/issues/3219) |
| PC-90069 | partial result | Credited prior `34 <= d <= 48` (`#1136`, `arXiv:2612.06857`, `arXiv:2611.28847`), vendored MIT `submission/code7.json`, proved exact `d_X = d_Z = d`, `2 | d`, `k = 260`, girth `>= 6`, self-certified BnB lower bounds (`d >= 10` Python, `d >= 14` `src/bnb_lower.cpp`), independent `w=50` witnesses, and 64-CPU negative search (`no w<=46`) | [pc-90069-exact-distance-of-the-1270](./pc-90069-exact-distance-of-the-1270) · [trace](./pc-90069-exact-distance-of-the-1270/trace/trace.jsonl) | [#3238](https://github.com/OpenRSI-Foundation/physics-commons/issues/3238) |
| PC-8724 | partial result | Smith–Smolin (`arXiv:0712.2471`) flagged-AD upper bound + 5-way comparison vs LLS / Wang / KFG `Q_fmin` / max-Rains, exact `Q(sqrt(2))` antidegradability at `p_0 = (2-sqrt(2))/4`, and 65-digit outward-interval `Y`-parity `Sym^n` lower bounds (`p <= 0.1180`, `n <= 29`) verified by 100-digit elementary Krawtchouk reduction | [pc-8724-unassisted-quantum-capacity-of-the](./pc-8724-unassisted-quantum-capacity-of-the) · [trace](./pc-8724-unassisted-quantum-capacity-of-the/trace/trace.jsonl) | [#3258](https://github.com/OpenRSI-Foundation/physics-commons/issues/3258) |
| PC-4071 | improvement of the published record | Proved uniform-in-`N` stability `Phi_N^lambda >= 0` for all `N >= 1`, `lambda > 0`, and `alpha = M/m <= 18/5 = 3.60` (`+30.0%` over CMP 2017) with $H^{1/2}$ quadratic-form / Moser–Seiringer–Castin domain precision, `S^2` rearrangement, and zero-float `2^64` dyadic certification (`4,967` leaves) | [pc-4071-sharp-mass-ratio-threshold-for](./pc-4071-sharp-mass-ratio-threshold-for) | [#3286](https://github.com/OpenRSI-Foundation/physics-commons/issues/3286) *(accepted)* |
| PC-90233 | improvement of the published record | Tightened Cu4O12 four-hole oxygen-occupation separation to `0.004993000000 <= delta <= 0.004994505239986041183408` (width `1.505e-6`, beating `#2466`, `#2474`, and `#3322`) with full `src/` solver release, `928` vertex-lift Bareiss inertia checks, `364`-leaf zero-float certificate replay (`submission/cover_cert.json.gz`), `10^-28` witnesses, and `11/11` adversarial controls | [pc-90233-newly-posed-problem-can-the-parent](./pc-90233-newly-posed-problem-can-the-parent) · [trace](./pc-90233-newly-posed-problem-can-the-parent/trace/trace.jsonl) | [#3292](https://github.com/OpenRSI-Foundation/physics-commons/issues/3292) |
