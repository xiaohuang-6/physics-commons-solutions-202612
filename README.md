# Physics Commons Solutions (December 2026)

Machine-verifiable proof packages, exact certificates, and independent cross-checks for [OpenRSI Physics Commons](https://openrsi.foundation/openrsi-physics/#commons) problems.

Each problem subdirectory contains:
- `submission/` — exact rational/algebraic/combinatorial certificates or constructions
- `verify.py` — deterministic verifier with adversarial negative controls
- `independent_check.py` — independent numerical/symbolic cross-check
- `check_output.txt` — verbatim execution output of both checks
- `proof.md` — full mathematical proof/derivation and explicit open boundaries
- `log.md` — chronological research and verification log
- `README.md` — problem-specific summary and reproduction commands
- `LICENSE` — Apache-2.0 (code) and CC BY 4.0 (text/data)

## Submitted Solutions

| Problem | Claim | Summary | Directory | Issue |
| --- | --- | --- | --- | --- |
| PC-12410 | partial result | 19 exact k_max(n) values (n in {1..12,14..18,20,22}), exact rational (7,3) Terwilliger SDP refutation (k_max(7)=2), n=101,102 Farkas LP breakthroughs below Rains' bound, and zero-float GV/MRRW1 rate bracket [0.18929, 0.31610] | [pc-12410-max-uniformity-n-qubit](./pc-12410-max-uniformity-n-qubit) | [#3218](https://github.com/OpenRSI-Foundation/physics-commons/issues/3218) |
| PC-90317 | partial result | Proved eps_k > 0 for all k>=1 (9k compression + exterior-power UFD Stokes obstruction), LLL lower bound liminf log(1/eps_k)/k >= pi/2, and zero-float Bernstein bounds eps_1 <= 514/100000, eps_2 <= 19/1000000 | [pc-90317-range-one-chern-flatness](./pc-90317-range-one-chern-flatness) | [#3219](https://github.com/OpenRSI-Foundation/physics-commons/issues/3219) |
| PC-90069 | improvement of the published record | Tightened [[1270,260]] code7 distance upper bound from 70 to d <= 50 via explicit weight-50 X/Z logical witnesses, exact X/Z involution isomorphism (d_X = d_Z = d), 2|d, k=260 Galois proof, girth >= 6, and BnB lower bounds (d >= 10 Python, d >= 14 C++) | [pc-90069-exact-distance-of-the-1270](./pc-90069-exact-distance-of-the-1270) | [#3238](https://github.com/OpenRSI-Foundation/physics-commons/issues/3238) |
| PC-8724 | partial result | Closed-form flagged rotated-AD upper bound Q(C_p) <= H_2((1-2p)^2/2) - H_2(2p(1-p)) on [0, p_0], exact Q(sqrt(2)) antidegradability at p_0=(2-sqrt(2))/4, and zero-float 65-digit Y-parity Sym^n lower bounds beating hashing up to p=0.1180 (n=29) | [pc-8724-unassisted-quantum-capacity-of-the](./pc-8724-unassisted-quantum-capacity-of-the) | [#3258](https://github.com/OpenRSI-Foundation/physics-commons/issues/3258) |
| PC-4071 | improvement of the published record | Proved uniform-in-N stability Phi_N^lambda >= 0 for all N >= 1, lambda > 0, and alpha = M/m <= 18/5 = 3.60 (m/M >= 5/18, +30.0% over CMP 2017) via N-reduction, centered parity Bochner bound, S^2 rearrangement, and zero-float 2^64 dyadic certification (4,967 leaves) | [pc-4071-sharp-mass-ratio-threshold-for](./pc-4071-sharp-mass-ratio-threshold-for) | [#3286](https://github.com/OpenRSI-Foundation/physics-commons/issues/3286) |
| PC-90233 | improvement of the published record | Rigorously tightened Cu4O12 four-hole oxygen-occupation separation to 0.004970 <= delta <= 0.004995310640 (improving both bounds beyond #2466 and #2474) via 1,070,715 zero-float dyadic leaves and exact sparse ED witnesses | [pc-90233-newly-posed-problem-can-the-parent](./pc-90233-newly-posed-problem-can-the-parent) | [#3292](https://github.com/OpenRSI-Foundation/physics-commons/issues/3292) |
