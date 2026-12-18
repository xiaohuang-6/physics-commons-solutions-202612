# PC-90233: Certified Separation Bounds on $\mathrm{Cu}_4\mathrm{O}_{12}$ Four-Hole Oxygen Occupation

## Summary

We strictly tighten both the lower and upper bounds on the minimum oxygen-occupation separation $\delta = \inf_{A \in \mathcal{A},\, B \in \mathcal{B}} |N_p(A) - N_p(B)|$ across the 4D feasible domain $D_0$ of the 16-site $\mathrm{Cu}_4\mathrm{O}_{12}$ cluster:

$$\mathbf{0.004970 \le \delta \le 0.004995310640}$$

| Source | Lower Bound $\delta_{\mathrm{lo}}$ | Upper Bound $\delta_{\mathrm{hi}}$ | Open Width |
| :--- | :---: | :---: | :---: |
| Prior Issue `#2466` | `0.0047` | `0.00499606822163` | `0.00029607` |
| Prior Review `#2474` | `> 0.00496` | `0.00499606822163` | `< 0.00003607` |
| **This Solution** | **`0.004970`** | **`0.004995310640`** | **`0.00002531`** |

## Method

1. **Exact $D_4$ Symmetry & Self-Adjoint Spin Projections**: Block-diagonalized $n=3,4,5$ exact Hamiltonians across the five $D_4$ irreps and decoupled $n=4$ $S=0$ vs $S=2$ (`+10 S^2` on `B2`, exact $S_z=2$ sector) and $n=5$ ($S_z=1/2$, `+10(S^2 - 3/4)`).
2. **Exact Rational OLS & Perturbation Bounds**: Reduced the 6-level 4-parameter Heisenberg OLS filter to exact rational linear functionals ($c_1, c_2, w_2$), combined with Fock-space exact operator-norm bounds $\varepsilon(r)$, Davis–Kahan $\sin\Theta$ energy enclosures, second-order projected Conjugate Gradient enclosures for $N_p(p)$, and dual-verified scaled 4D Simplex certificates (`CleanLP4`).
3. **Exhaustive Certified Branch-and-Bound**: Partitioned an exact outward box $R_0 \supset D_0$ into `1,070,715` disjoint dyadic hex-float boxes (`fails=0`, `max_depth=33`), proving every point $B \in \mathcal{B}$ satisfies $N_p(B) \le 0.759185$ and every point $A \in \mathcal{A}$ satisfies $N_p(A) \ge 0.764155$, giving $\delta \ge 0.004970$.
4. **Strictly Interior Witnesses**: Verified explicit Class A and Class B witnesses via full unblocked SciPy sparse ED (`submission/witnesses.json`), giving $\delta \le 0.00499531063950831$.

## Partition Certificate Summary (`submission/partition_leaves.json.gz`)

- Total leaves: `1,070,715` (all positive volume, `0` interior overlaps, exact dyadic sum = `7.476357474506`).
- Reason counts:
  - `1` (Domain $d > 2.579 - 0.39U$): `3,497`
  - `3` ($n=4$ OLS filters `o1, o2, w2`): `819,579`
  - `4` (Charge gap $\notin [2390, 2410]$): `199,162`
  - `5` ($n=5$ spin-split LP infeasible): `10,926`
  - `6` (Class A excluded & Class B $N_p \le 0.759185$): `2,582`
  - `7` (Class B excluded & Class A $N_p \ge 0.764155$): `18,659`
  - `9` (Tier-3 CG/spin LP contractions): `16,310`

## Verification & Reproduction

Run exact verification and independent cross-checks:

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B verify.py
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 python3 -I -B independent_check.py
```

Both commands exit `0`; verbatim output is recorded in `check_output.txt`.

## Sources

- Physics Commons Problem `PC-90233` (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-90233`)
- Prior submission `#2466` and review `#2474` on `PC-90233`
