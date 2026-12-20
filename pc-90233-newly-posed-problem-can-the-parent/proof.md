# Rigorous Proof of Certified Separation Bounds $0.004993000000 \le \delta \le 0.004994505239986041183408$ for PC-90233

## 1. Problem Statement and Normalization

Consider the 16-site $\mathrm{Cu}_4\mathrm{O}_{12}$ three-band Hubbard / Emery cluster with four Cu sites at $\{0,2\}^2$ and twelve distinct O sites at $\{(cx+\delta x, cy+\delta y)\}$ ($c \in \mathrm{Cu}$, $(\delta x,\delta y) \in \{(\pm 1,0),(0,\pm 1)\}$). Using the prescribed gauge sign $s(\delta x,\delta y) = -\delta x - \delta y \in \{\pm 1\}$ (`src/model.py`):
- Cu–O hopping: $t_{ci,oj} = 1.335\,s(\delta x,\delta y)\,\mathrm{eV}$ (`1335` in $\mathrm{meV}$ integer units in $T_{\mathrm{op}}$),
- $90^\circ$ O–O hopping around each Cu: $t_{oj,ok} = -0.680\,s_j s_k\,\mathrm{eV}$ (`-680`),
- $180^\circ$ O–O hopping across Cu: $t_{oj,ok} = +0.126\,s_j s_k\,\mathrm{eV}$ (`+126`).

Over the 4D physical parameter trapezoid
$$D_0 = \Big\{ (U, d, U_p, V) \in \mathbb{R}^4 : 5.63099 \le U \le 6.70993,\; -0.541 \le d \le 2.579 - 0.39\,U,\; 0 \le U_p \le 5,\; 0 \le V \le 1.5 \Big\},$$
the Hamiltonian is affine in $p = (d, U, U_p, V)$:
$$H(p) = T_{\mathrm{hop}} + d\,H_d + U\,H_U + U_p\,H_{U_p} + V\,H_V,$$
with exact integer diagonal operators $di[0..3] = (H_d, H_U, H_{U_p}, H_V)$:
$$H_d = -n_{\mathrm{Cu}} = n_{\mathrm{O}} - n, \qquad H_U = -n_{\mathrm{Cu}} + \sum_{c\in\mathrm{Cu}} n_{c\uparrow}n_{c\downarrow}, \qquad H_{U_p} = \sum_{o\in\mathrm{O}} n_{o\uparrow}n_{o\downarrow}, \qquad H_V = \sum_{\langle c,o\rangle} n_c n_o.$$
At $n = 4$ holes, the parent oxygen hole occupation operator is $O := N_p = 4 - n_{\mathrm{Cu}} = 4 I + H_d \in [0, 4]$.

Let $E_n(p)$ denote the ground energy in the $n$-hole sector ($n = 3, 4, 5$), and in the four-hole $S_z = 0$ sector let $0 = e_0 \le e_1 \le \dots \le e_5$ be the lowest six excitation energies $e_k = E_{4,k}(p) - E_{4,0}(p)$ counting multiplicity. Feasible models satisfy:
1. Charge gap: $\mathrm{gap}(p) = 1000\big(E_5(p) + E_3(p) - 2E_4(p)\big) \in [2390, 2410]\,\mathrm{meV}$;
2. Four-hole singlet ground state & spectral separation: $\Delta E_4 = E_{4,1} - E_{4,0} \ge 0.05\,\mathrm{eV}$ with $S_0 = 0$;
3. Six-level four-spin Heisenberg-ring OLS filter (`S=(0,1,0,1,1,2)`, `z=(1/2,1/2,-3/2,-1/2,-1/2,1/2)`, `q=(2,-2,-2,0,0,2)`): $\mathrm{RMS}_{\mathrm{OLS}} \le 0.0005\,\mathrm{eV}$, $o_1(p) = 2360(J - 3J' - K/4) \in [291.99, 292.01]\,\mathrm{meV}$, and $o_2(p) = 2360(J - 2J') \in [313.99, 314.01]\,\mathrm{meV}$;
4. Five-hole ground-state spin splitting:
   - **Class $\mathcal{A}$ (doublet)**: $E_5(1/2) \le \min(E_5(3/2), E_5(5/2)) - 0.0055\,\mathrm{eV}$;
   - **Class $\mathcal{B}$ (quartet)**: $E_5(3/2) \le \min(E_5(1/2), E_5(5/2)) - 0.0055\,\mathrm{eV}$.

We establish rigorous two-sided bounds on $\delta = \inf_{A\in\mathcal{A},\, B\in\mathcal{B}} |N_p(A) - N_p(B)|$:
$$0.004993000000 \;\le\; \delta \;\le\; 0.004994505239986041183408 \qquad (\text{interval width } 1.505\times 10^{-6} \le 0.001).$$

*(Note: All v1 C++17 `partition_leaves.json.gz` files from the initial submission are completely retired and replaced by the standalone Python prover in `src/` and full per-leaf certificate bundle `submission/cover_cert.json.gz`, resolving both `#3292` intake requests and the `#3322` uncertified-replay gap.)*

---

## 2. Exact $D_4 \times \mathbb{Z}_2^{\mathrm{SF}}$ Symmetry Blocking and Rational OLS Filters

### 2.1 Integer Symmetry-Orbit Representation (`src/model.py`, `verify.py [1/6]`)

Spatial reflections `GX` ($x \mapsto 2 - x$), `GY` ($y \mapsto 2 - y$), optional diagonal reflection `GD` ($(x,y) \mapsto (y,x)$), and (when $n_\uparrow = n_\downarrow$) spin-flip conjugation generate an exact group $G$ commuting with $T_{\mathrm{hop}}$, all $di[0..3]$, and $R_{\mathrm{op}} := S_- S_+$. In `build_orbit_block`, each character-projected orbit yields an orthogonal basis vector of integer components $\pm 1$ and exact squared norm $m_i \in \{1, \dots, |G|\}$, giving integer symmetric operators
$$T_{\mathrm{sym}} = \mathrm{diag}(m)\,T_{\mathrm{op}}, \qquad R_{\mathrm{sym}} = \mathrm{diag}(m)\,R_{\mathrm{op}}, \qquad S^2 = R_{\mathrm{op}} + S_z(S_z + 1)I.$$
Direct combinatorial accounting in `verify_model_and_ols` (`COMPLETE_SPECTRUM_SECTORS`) proves that the symmetry blocks partition the full Fock sectors with zero omitted states:
- **$n = 4$ ($S_z = 0$, $n_\uparrow = n_\downarrow = 2$, 10 disjoint blocks excluding duplicate `n4_B2_noR`)**: total Hilbert dimension $\binom{16}{2}^2 = 14{,}400$.
  Active low-lying blocks in `ACTIVE_STATES`: `n4_S0_B2` (dim $920$, spin penalty $\mathrm{pen} = 10$ on $R_{\mathrm{op}}$), `n4_S1_A2` (dim $911$), `n4_S0_A1` (dim $957$), `n4_S1_E` (dim $1{,}792$, multiplicity $2$), and the highest-weight spin-$2$ block `n4_S2_B2` ($4\uparrow, 0\downarrow$, $S_z = 2$, $R_{\mathrm{op}} = 0 \implies S^2 = 6$). (Notice that inside `n4_B2_sf+` in `COMPLETE_SPECTRUM_SECTORS`, `pen = 2` raises $S = 2$ by $+2\cdot 6 = +12\,\mathrm{eV}$, while `n4_B2_noR` is the unshifted `B2_sf+` block carrying both $S=0$ and $S=2$ levels.)
- **$n = 3$ ($S_z = 1/2$, $2\uparrow, 1\downarrow$, 5 blocks)**: total dimension $\binom{16}{2}\cdot 16 = 1{,}920$; active ground block `n3_S12_E` (dim $480$, mult $2$).
- **$n = 5$ ($S_z = 1/2$, $3\uparrow, 2\downarrow$, 5 blocks)**: total dimension $\binom{16}{3}\binom{16}{2} = 67{,}200$; active blocks `n5_S12_E` (dim $16{,}800$, mult $2$, $\mathrm{pen} = 10$ on $R_{\mathrm{op}}$ lifting $S \ge 3/2$ states by $\ge +30\,\mathrm{eV}$) and `n5_S32_A2` (highest-weight $4\uparrow, 1\downarrow$, $S_z = 3/2$, dim $8{,}400$, mult $1$, $R_{\mathrm{op}} = 0 \implies S^2 = 15/4$).
- **$n = 5$ pure quartet ($5\uparrow, 0\downarrow$, $S_z = 5/2$, 5 blocks)**: total dimension $\binom{16}{5} = 4{,}368$.

### 2.2 Exact Rational OLS Filters (`exact_ols_weights`, `src/lp_dual.py`)

In exact rational arithmetic (`Fraction`), the $6\times 4$ design matrix $M$ with $a_k = (S_k(S_k+1)-3)/2$ has exact rational normal equations $\theta = (M^T M)^{-1} M^T e$ satisfying $(M^T M)^{-1} M^T M = I_4$:
$$M = \begin{pmatrix}
1 & -2 & 1/2 & 13/16 \\
1 & -1 & 1/2 & -7/16 \\
1 & 0 & -3/2 & -3/16 \\
1 & 0 & -1/2 & 1/16 \\
1 & 0 & -1/2 & 1/16 \\
1 & 1 & 1/2 & 1/16
\end{pmatrix},$$
yielding exact filter functionals and pairwise orthogonal residual basis vectors in $\ker(M^T)$:
- $2 c_1 = [-2065,\, -3540,\, 5605,\, 1475,\, 1475,\, -2950]^T$ ($o_1 = c_1 \cdot e$),
- $c_2 = [-590,\, -1770,\, 1770,\, 590,\, 590,\, -590]^T$ ($o_2 = c_2 \cdot e$),
- $w_1 = [0,\, 0,\, 0,\, 1,\, -1,\, 0]^T$ ($\|w_1\|^2 = 2$), $\quad w_2 = [1,\, 0,\, 3,\, -3,\, -3,\, 2]^T$ ($\|w_2\|^2 = 32$).

Since $c_1, c_2, w_1, w_2$ annihilate constant vectors $[1,1,1,1,1,1]^T$, absolute energy levels $E_k$ can be substituted directly into $o_1, o_2, w_1, w_2$ without subtracting $E_0$. By Cauchy–Schwarz, $\mathrm{RMS}_{\mathrm{OLS}} \le 0.0005$ forces $|w_1 \cdot E| \le 0.0005\sqrt{12}$ (`W1_MAX_F`) and $|w_2 \cdot E| \le 0.0005\sqrt{192}$ (`W2_MAX_F`), which are enforced as exact integer inequalities at $F_{\mathrm{SCALE}} = 10^{14}$ (`src/lp_dual.py`).

---

## 3. Auxiliary Coordinates, Outer Containment, and Zero-Float Vertex-Lift Inertia

### 3.1 Auxiliary Affine Transform and Exact Tiling ($D_0 \subset \hat{D}_0 \subset O_{\mathrm{aux}}$)

Following Bo Chen's auxiliary coordinates from `#2466`, define the exact affine bijection `phys_from_aux` (`src/model.py`):
$$U = 6 + u, \qquad U_p = w, \qquad d = 0.08 - 0.96u - 0.20w + h, \qquad V = 0.18 - 0.33u + 0.13w + j,$$
(with $a := U + d = 6.08 + 0.04u - 0.20w + h$). Two exact rational enclosing boxes cover $D_0$:
1. **Stage-1 outer polytope $\hat{D}_0 \supset D_0$**: four `10^-4` $(U, d)$ trapezoid corners `(5.6309, -0.5410)`, `(5.6309, 0.3830)`, `(6.7100, -0.5410)`, `(6.7100, -0.0378)` crossed with $U_p \in [0, 5]$, $V \in [0, 3/2]$ ($16$ exact rational vertices), carrying the global linear spectral cuts $C_{N, D_0}(p)$ (`D0_CUT_COEFFS`).
2. **Partitioned auxiliary box $O_{\mathrm{aux}} \supset D_0$**: $u \in [-0.37, 0.71]$, $w \in [0, 5.0]$, $h \in [-1.05, 1.65]$, $j \in [-1.05, 1.65]$ (`10^-4` integer grid center $[1700, 25000, 3000, 3000]$ and half-radii $[5400, 25000, 13500, 13500]$). It decomposes into five interior-disjoint boxes of matching exact integer volume:
   - **Stage 2 box $B_{\mathrm{aux}}$**: $|h| \le 0.09$, $|j| \le 0.09$ (`c = [1700, 25000, 0, 0], r = [5400, 25000, 900, 900]`, $16$ vertices), using sharper linear cuts $C_N(p)$ (`uniform_cut`).
   - **Four Stage-1 slabs (`STAGE1_SLABS`)**: partitioning $O_{\mathrm{aux}} \setminus B_{\mathrm{aux}}$ cleanly ($h \in [-1.05, -0.09]$, $h \in [0.09, 1.65]$, and $|h| \le 0.09$ with $j \in [-1.05, -0.09]$ or $[0.09, 1.65]$).

Step `[2/6]` of `verify.py` verifies exact rational containment $D_0 \subset \hat{D}_0$, $D_0 \subset O_{\mathrm{aux}}$, pairwise interior disjointness and volume conservation of the 5 slabs, and complete bijective binary trees (`219` Stage-1 leaves across 4 slab trees and `145` Stage-2 leaves across the $B_{\mathrm{aux}}$ tree).

### 3.2 Zero-Float Vertex-Lift Bareiss Inertia ($928$ Checks, Eliminating Missed Levels)

Addressing `#3322`'s missing spectral-index step directly: because $H(p) - C_N(p)I$ is affine in the four coordinates $p$, convex combinations across the $16$ vertices of a polytope ($\hat{D}_0$ or $B_{\mathrm{aux}}$) guarantee that any eigenvalue count upper bound holding simultaneously at all $16$ vertices holds uniformly everywhere inside the polytope. If a rank-$\mathrm{mn}$ integer subspace matrix $V_s$ with positive weight $\mu_P > 0$ satisfies
$$\lambda_{\min}\big(H(p_{\mathrm{vert}}) - C_N(p_{\mathrm{vert}}) I + \mu_P V_s V_s^T\big) \;\ge\; 0 \qquad (\text{inertia } \mathrm{neg} = 0),$$
then by Courant–Fischer / Weyl monotonicity, **at most $\mathrm{mn}$ eigenvalues** of $H(p)$ lie strictly below $C_N(p)$ across the entire polytope (`mn` = maximal allowed negative eigenvalues).

In `src/exact_linalg.py` (`exact_inertia_upper_bound`), zero-float verification runs on scaled integer matrix $A = 1000\,T_{\mathrm{sym}} + \mathrm{pen}\,P\,R_{\mathrm{sym}} + \mathrm{diag}(m \cdot (p_P \cdot di - C_P))$ ($P = 10^6$):
1. Weighted Gershgorin diagonal peeling excludes strongly diagonally dominant rows $E$ (margin $> P/4$, never touching $\mathrm{supp}(V_s)$).
2. A float64 iterative solve only proposes an integer Schur multiplier matrix $K_{\mathrm{sp}}$ ($S = 1024$); `exact_inertia_upper_bound` forms the exact integer residual $R_{\mathrm{sp}} = S A_{EC} - A_{EE} K_{\mathrm{sp}}$, evaluates the exact symmetric congruence identity $B^T A_{EE}^{-1} B - R^T A_{EE}^{-1} R = K^T B + R^T K$, and upper-bounds $R^T \mathrm{diag}(w_E/g_E) R$ rigorously via `sparse_RT_Q_R_div32` using exact signed `Base-2^16` integer limbs (with `np.rint` strictly inside exact integer-representable DGEMM bounds $< 2^{52}$) plus exact integer Gershgorin rounding remainder `err_diag`.
3. On the reduced core $Z_{CC}$ plus $\mu_P V_C V_C^T$, float64 `ldl` only proposes an integer unit upper-triangular factor $U_{\mathrm{int}}$ (`S_c = 4096`), `exact_congruence_Z2` computes $Z_2 = U_{\mathrm{int}}^T Z_{\mathrm{perm}} U_{\mathrm{int}}$ in exact `Base-2^{14}` integer limbs, peels positive rows `E2`, and executes exact rational Bunch–Kaufman/Bareiss inertia `bareiss_neg_count` on the remaining submatrix.

**Zero-float result (`verify.py [4/6]`, `33.51s`, `928` checks)**:
- All $16 \times 28 = 448$ checks on $\hat{D}_0$ and $448$ checks on $B_{\mathrm{aux}}$ pass with `neg == 0`, proving:
  - At $n=4$ ($S_z = 0$), across all 10 disjoint blocks (`14,400` states), at most $1 + 1 + 1 + 2\cdot 1 = 5$ states lie below $C_4$ (`B2_sf+` ($\le 1$, `pen=2`), `A2_sf-` ($\le 1$), `A1_sf+` ($\le 1$), `E_sf-` (mult 2, $\le 1$ each), and $0$ in all other blocks), plus at most $1$ state in highest-weight $(4,0)$ `n4_40_B2`. Adding the $32$ explicit `S=2` separation checks (`_check_b40_task`) proving $E_{4, S=2} \ge C_4 - 12\,\mathrm{eV}$ on both $\hat{D}_0$ and $B_{\mathrm{aux}}$ certifies that inside `n4_B2_sf+` (`pen = 2`, $+12\,\mathrm{eV}$ on $S=2$) **every $S=2$ level lies $\ge C_4$**, isolating the pure $S=0$ state strictly below $C_4$ and guaranteeing all 6 lowest $n=4$ energies sit inside the 5 active blocks (`(S_0, S_1, S_0, S_1, S_1, S_2)` counting `E` twice)!
  - At $n=3$ (`1,920` states), only `n3_E` (mult 2) has `mn = 1`; the remaining four irreps have `neg = 0` ($\ge C_3$).
  - At $n=5$ ($67{,}200 + 4{,}368$ states), only `n5_E` (mult 2, $S=1/2$ ground state, `pen` unshifted or $+10(S^2-3/4)$ in `ACTIVE_STATES` lifting $S=3/2, 5/2$ by $\ge +30\,\mathrm{eV}$) and `n5_A2` (`S=3/2`, `n5_41_A2` also $\le 1$) have `mn = 1`, while all other $(3,2)$ blocks and all pure $S=5/2$ $(5,0)$ blocks have `neg = 0` ($\ge C_5$).

Thus, on every cell where a candidate active block's upper Rayleigh–Ritz energy lies strictly below $C_N(p)$, it is **provably the exact global ground state in its symmetry/spin block**, with zero possibility of missed lower states or eigenvalue misindexing!

---

## 4. Degree-6 Taylor Polynomial Enclosures, Centered Observable Bounds, and Replay

### 4.1 Zero-Float Per-Cell Polynomial & Temple Certification (`src/poly_cell.py`)

For each 4D dyadic box `(c_int, r_int)` parameterized on $z \in [-1, 1]^4$ at exact `P_SCALE = 10^6`:
- `build_taylor_trial` uses float64 `eigsh` and batched preconditioned CG strictly as a *candidate proposal heuristic* generating integer trial polynomial coefficients $W_{\mathrm{int}} \in \mathbb{Z}^{\mathrm{dim} \times |K_d|}$ (`deg_W` $\in \{1, 2, 3\}$).
- `certify_poly_block` verifies every inequality **strictly from scratch in pure integers** (`F_SCALE = 10^{14}`):
  1. Computes exact Gram polynomial $G(z) = W(z)^T \mathrm{diag}(m) W(z)$ (`J7_POLY`) and exact numerator polynomial $N(z) = W(z)^T \mathrm{diag}(m) H_P(z) W(z)$, checking uniform norm positivity $g_{\min} = g_0 - \sum_{|\alpha|\ge 1}|g_\alpha| > 0$.
  2. Performs exact integer polynomial Taylor division (`poly_divide_j10`) tracking all terms up to degree $10$ with even-monomial midpoint tightening (`EVEN_GE2_J10`), emitting degree-$\le 3$ energy polynomial $\tilde{e}(z)$ and exact remainder $|\mathcal{R}(z) - \tilde{e}(z)| \le \mathrm{rem}_{\mathrm{rq}}$.
  3. Forms the exact degree-$\le 12$ squared residual polynomial $R_2(z) = \|(P r_{\mathrm{mult}} H(z) - \tilde{e}_{\mathrm{int}}(z)) W(z)\|_M^2$ (`r_mult = 1` or $10^4$), extracting exact uniform upper bound $b_{F2} \ge \|(H(z) - \mathcal{R}(z)) W(z)\|_M^2 / \|W(z)\|_M^2 \cdot F_{\mathrm{SCALE}}^2$.
  4. Checks affine spectral gap lower bound $\min_{z\in[-1,1]^4}(C_N(z) - \tilde{e}_{\mathrm{hi}}(z)) = \mathrm{min\_gap} > 0$, proving by Temple's inequality using the vertex-certified spectral cut $C_N(z)$:
     $$\tilde{e}(z) - \mathrm{rem}_{\mathrm{rq}} - \Big\lceil \frac{b^2_{\max}}{\mathrm{min\_gap}} \Big\rceil \;\le\; E(z) \;\le\; \tilde{e}(z) + \mathrm{rem}_{\mathrm{rq}}.$$
  5. When `compute_obs = True` (`all_obs` leaves on `n4_S0_B2`), following `#2474` and `#3322`, `certify_poly_block` verifies the centered variance bound $100\,\|\langle W, (O - I)^2 W\rangle_m\|_{\mathrm{coeff}, 1} \le 81\, g_{\min}$ ($\|(O-I)v\|_M \le 0.9\,\|v\|_M$) and $400\, b_{\max}^2 \le \mathrm{min\_gap}^2$ ($\sin\theta \le b/\mathrm{min\_gap} \le 0.05$). By the centered projection error estimate $1.8\,\eta + 4\eta^2 \le (1.8 + 4\cdot 0.05)\eta = 2\eta \le 2b/\mathrm{min\_gap}$, `poly_divide_j10` bounds $N_p(z) = O_{\mathrm{poly}}(z) \pm (\mathrm{rem}_{po} + \lceil 2b_{\max} F_{\mathrm{SCALE}}/\mathrm{min\_gap}\rceil)$.

### 4.2 Full Dual Verification Over `submission/cover_cert.json.gz` (`verify.py [5/6]`)

Linear constraint combinations (`domain_rows`, ordered `n4_ols_rows` across every non-excluded $n=4$ permutation `valid_n4_orderings`, and `n35_rows` for Class A / Class B) are summed *before* degree-2/3 truncation (`combine_poly_bounds`), and every leaf's stored nonnegative integer Farkas dual vector $\lambda \in \mathbb{Z}_{\ge 0}^m$ is verified directly via `check_exact_dual_cert` ($\min_{z\in[-1,1]^4} (\lambda^T A(z)) > 0$).

Generated by 64-CPU Slurm job `3409050` (`et2024`, `297.70s` total; `submission/cover_cert.json.gz`, `16,156` bytes) for rational targets $\delta_{\mathrm{lo}} = 4993/1000000 = 0.004993000000$ ($N_{p,B,\max} = 37958773/50000000 = 0.75917546$, $N_{p,A,\min} = 38208423/50000000 = 0.76416846$), every single leaf is re-verified zero-float in `verify.py [5/6]`:
- **Stage 1 (`D_0 \setminus B_{\mathrm{aux}}`, `219` leaves, `37.77s`)**: `n4_only: 131`, `all_feas: 70`, `code0_empty: 18`.
- **Stage 2 (`B_{\mathrm{aux}} \cap D_0`, `145` leaves, `41.05s`)**: `all_feas: 39`, `n4_only: 49`, `all_obs: 57`.

Hence every feasible $A \in \mathcal{A}$ satisfies $N_p(A) > 0.76416846$ and every feasible $B \in \mathcal{B}$ satisfies $N_p(B) < 0.75917546$, proving the global lower bound
$$\delta \;\ge\; 0.76416846 - 0.75917546 \;=\; 0.004993000000.$$

Additionally, `verify.py [6/6]` passes all `11/11` adversarial controls (`falsecode.py`-style mislabeling of Witness A's leaf as `code1_67` or `code3`/`n4_only` rejected, dropped permutation rejected, negative Farkas multiplier rejected, dropped leaf / tiling split tamper rejected, $\pm 10^{-11}\,\mathrm{eV}$ infeasible witness perturbations rejected, unlifted `n4_B2_noR` inertia sabotage rejected, and inflated $N_p$ cut rejected).

---

## 5. Exact $10^{-28}$ Rational Witnesses (Certified Upper Bound)

In `verify.py [3/6]`, the two strictly interior $10^{-28}$ rational parameter tuples in `submission/witnesses.json` are evaluated zero-float via exact integer matrix-vector products (`exact_matvec_csr` at scale $P_W = 10^{28}$, $v_{\mathrm{scale}} = 2^{100}$) across all 8 active blocks (with float64 CG used strictly to refine the trial vectors before discarding floats), certifying squared residuals $\max b^2 \le 8.28 \times 10^{-54} < 10^{-50}$ and exact spin residuals $\max s_{2,\mathrm{res}} \le 2.64 \times 10^{-56} < 10^{-50}$, strict Temple energy intervals, interval OLS feasibility, and Temple observable enclosures $N_p \pm 2b/\mathrm{gap}$:

- **Class A witness (`A_in`)**:
  $(U, d, U_p, V) = (5.8885494597118221192293083641,\, -0.0404472587587614980803016886,\, 1.0881514430540439435011755148,\, 0.3502711234694274102313609769)$,
  $\mathrm{gap} = 2390.0000\ldots\,\mathrm{meV}$, $o_1 = 292.009999999999999999999900$, $o_2 = 313.990000000000000000000100$, $\Delta_{31} = +0.0055\ldots\,\mathrm{eV}$, $\mathrm{RMS} = 0.00019213$,
  $N_p(A_{\mathrm{in}}) = 0.76416922232763669350449751\ldots$ (margin $+7.623\times 10^{-7}$ above $N_{p,A,\min}$).
- **Class B witness (`B_in`)**:
  $(U, d, U_p, V) = (6.5373777730387754040185394205,\, -0.5409999999999999999999000000,\, 0.4575194348875990651958890440,\, 0.0639245544364282430241365160)$,
  $\mathrm{gap} = 2406.031600828205\ldots\,\mathrm{meV}$, $o_1 = 291.990000000000000000000100$, $o_2 = 314.009999999999999999999900$, $\Delta_{31} = -0.0055\ldots\,\mathrm{eV}$, $\mathrm{RMS} = 0.00014604$,
  $N_p(B_{\mathrm{in}}) = 0.75917471708765065232109085\ldots$ (margin $+7.429\times 10^{-7}$ below $N_{p,B,\max}$).

Outwardly bounding $N_p(A_{\mathrm{in}})_{\mathrm{hi}} - N_p(B_{\mathrm{in}})_{\mathrm{lo}}$ yields the rigorous certified upper bound:
$$\delta \;\le\; 0.004994505239986041183408.$$
Notice that this strictly improves `#3322`'s upper bound `0.004994505240007` (refining the boundary-adjacent interior point by $\sim 2\times 10^{-14}$ holes while maintaining $\sim 10^{-22}$ strict interior slack). Combining both bounds gives total interval width `1.505e-06 <= 0.001`, so every symmetric measurement radius $r \le 0.0024965$ separates Classes $\mathcal{A}$ and $\mathcal{B}$ cleanly, whereas $r \ge 0.002497252619993021$ fails.

---

## 6. Comparison and Open Boundary

| Submission / Review | Method | Lower Bound $\delta_{\mathrm{lo}}$ | Upper Bound $\delta_{\mathrm{hi}}$ | Open Width |
| :--- | :--- | :---: | :---: | :---: |
| Issue `#2466` | Exact `96+16` cells + Lean4 + integer witnesses | `0.0047` | `0.00499606822163` | `0.00029607` |
| Review `#2474` | Centered $(O-I)^2$ bound + `46` refined cells | `> 0.00496` | `0.00499606822163` | `< 0.00003607` |
| Retired v1 (`#3292` pin) | Uncertified C++ leaves (gap identified in `#3322`) | `0.004970` *(retired)* | `0.004995310640` *(retired)* | *(retired)* |
| Review `#3322` | Independent `#2466/#2474` `91`-box repair + refined witnesses | `> 0.004985` | `< 0.004994505240007` | `< 9.505e-6` |
| **This Revised Submission** | **`928` Bareiss vertex lifts + `364` full zero-float polynomial/dual leaves + $10^{-28}$ witnesses** | **`0.004993000000`** | **`0.004994505239986041183408`** | **`1.505e-6`** |

**What IS proved**: Rigorous separation bounds $0.004993000000 \le \delta \le 0.004994505239986041183408$ across all of $D_0$, with full source, certificate data, zero-float per-leaf replay, and independent Fock ED verification.
**What remains open**: Determining the exact minimum $\delta$ inside $[0.004993000000,\, 0.004994505239986041183408]$ (width $1.505\times 10^{-6}$ holes per cluster).
