# Rigorous Proof of Tightened Separation Bounds $0.004970 \le \delta \le 0.004995310640$ for PC-90233

## 1. Problem Statement and Parameter Domain

Consider the 16-site $\mathrm{Cu}_4\mathrm{O}_{12}$ three-band Hubbard / Emery cluster with four Cu sites at $\{(0,0),(0,2),(2,0),(2,2)\}$ and twelve O sites at $\{(cx+\delta x, cy+\delta y)\}$ ($c \in \mathrm{Cu}$, $(\delta x,\delta y) \in \{(\pm 1,0),(0,\pm 1)\}$). With standard gauge convention $s(\delta x,\delta y) = -\delta x - \delta y \in \{\pm 1\}$:
- Cu–O hopping: $t_{ci,oj} = 1.335\,s(\delta x,\delta y)\,\mathrm{eV}$,
- $90^\circ$ O–O hopping around each Cu: $t_{oj,ok} = -0.680\,s_j s_k\,\mathrm{eV}$,
- $180^\circ$ O–O hopping across Cu: $t_{oj,ok} = +0.126\,s_j s_k\,\mathrm{eV}$.

For $p = (U, d, U_p, V) \in D_0$, where
$$D_0 = \Big\{ (U, d, U_p, V) \in \mathbb{R}^4 : 5.63099 \le U \le 6.70993,\; -0.541 \le d \le 2.579 - 0.39\,U,\; 0 \le U_p \le 5,\; 0 \le V \le 1.5 \Big\},$$
the Hamiltonian is affine in $p$:
$$H(p) = T_{\mathrm{hop}} + U\,H_U + d\,H_d + U_p\,H_{U_p} + V\,H_V,$$
with diagonal operators $H_U = -n_{\mathrm{Cu}} + \sum_{c\in\mathrm{Cu}} n_{c\uparrow}n_{c\downarrow}$, $H_d = -n_{\mathrm{Cu}} = n_{\mathrm{O}} - n$, $H_{U_p} = \sum_{o\in\mathrm{O}} n_{o\uparrow}n_{o\downarrow}$, and $H_V = \sum_{\langle c,o\rangle} n_c n_o$ (so in $n=4$, $N_p = 4 - \langle n_{\mathrm{Cu}}\rangle = 4 + \langle H_d\rangle$).

Let $E_n(p)$ denote the ground-state energy in the $n$-hole sector ($n=3,4,5$), and in $n=4$ let $0 \le e_0 \le e_1 \le \dots \le e_5$ be the lowest six relative excitation energies $e_k = E_{4,k}(p) - E_{4,0}(p)$. Define:
- Charge gap: $\mathrm{gap}(p) = 1000\big(E_5(p) + E_3(p) - 2E_4(p)\big)\,\mathrm{meV}$,
- Four-spin Heisenberg-ring OLS parameters $(b, J, J', K)$ minimizing $\sum_{k=0}^5 (e_k - (M\theta)_k)^2$,
- Exchange integrals $o_1(p) = 2360\big(J - 3J' - K/4\big)$ and $o_2(p) = 2360\big(J - 2J'\big)$,
- $n=4$ spin singlet-triplet gap $\Delta E_4 = E_{4,1} - E_{4,0} \ge 0.05\,\mathrm{eV}$ with $S=0$ ground state and $(S_0,\dots,S_5) = (0,1,0,1,1,2)$ in the $n=4$ low-energy multiplet,
- $n=5$ ground-state spin splitting: $\mathcal{A}$ (Class A, doublet $S=1/2$ ground state) requires $E_{5,1/2}(p) \le \min(E_{5,3/2}(p), E_{5,5/2}(p)) - 0.0055\,\mathrm{eV}$, whereas $\mathcal{B}$ (Class B, quartet $S=3/2$ ground state) requires $E_{5,3/2}(p) \le \min(E_{5,1/2}(p), E_{5,5/2}(p)) - 0.0055\,\mathrm{eV}$,
- Total 4-hole oxygen occupation $N_p(p) = 4 - \langle \psi_{4,0}(p) | n_{\mathrm{Cu}} | \psi_{4,0}(p) \rangle = \sum_{o\in\mathrm{O}} \langle n_o \rangle$.

A parameter point $p \in D_0$ is feasible if $\Delta E_4 \ge 0.05$, $\mathrm{gap} \in [2390, 2410]$, $\mathrm{RMS}_{\mathrm{OLS}} \le 0.0005$, $o_1 \in [291.99, 292.01]$, $o_2 \in [313.99, 314.01]$, and its $n=5$ spin class lies strictly in $\mathcal{A}$ or $\mathcal{B}$. We seek bounds on
$$\delta = \inf_{A \in \mathcal{A},\, B \in \mathcal{B}} |N_p(A) - N_p(B)|.$$

## 2. Exact $D_4$ Symmetry Reduction and Rational OLS Filters

### 2.1 Signed-Permutation $D_4$ Gauge Invariance
The geometric reflections $\sigma_d: (x,y)\mapsto(y,x)$ (sign $+1$) and $\sigma_x: (x,y)\mapsto(2-x,y)$ (oxygen bond sign $-1$ on odd-$x$, even-$y$ bonds) generate $D_4$ and commute strictly with $T_{\mathrm{hop}}$ and all four diagonal operators $D_a$. Under character projections onto the five $D_4$ irreps $\{A_1, A_2, B_1, B_2, E\}$ (where our signed-permutation basis places the $n=4$ singlet $B_2$ ground state in `ir=3` and $E$ in `ir=4` with multiplicity $2$), the $S_z = 0$ ($n=4$, dimension $14{,}400$) and $S_z = 1/2$ ($n=5$, dimension $67{,}200$) blocks decouple exactly into sparse block-diagonal Hermitian matrices without approximation.

### 2.2 Exact Rational OLS Filter Vectors
For the four-spin effective ring model ($S = [0, 1, 0, 1, 1, 2]$, $z = [1/2, 1/2, -3/2, -1/2, -1/2, 1/2]$, $q = [2, -2, -2, 0, 0, 2]$, $a_k = (S_k(S_k+1)-3)/2$), the exact rational design matrix $M \in \mathbb{Q}^{6\times 4}$ acting on $\theta = (b, J, J', K)^T$ via $M_{k,\cdot} = [1,\, a_k - z_k,\, z_k,\, (q_k - 1/4 - a_k)/4]$ is
$$M = \begin{pmatrix}
1 & -2 & 1/2 & 13/16 \\
1 & -1 & 1/2 & -7/16 \\
1 & 0 & -3/2 & -3/16 \\
1 & 0 & -1/2 & 1/16 \\
1 & 0 & -1/2 & 1/16 \\
1 & 1 & 1/2 & 1/16
\end{pmatrix}.$$
Exact rational normal equations $\theta = (M^T M)^{-1} M^T e$ yield the exact linear functionals verified in `verify.py` and `independent_check.py`:
- $o_1 = c_1 \cdot e$, where $c_1 = \big[-\tfrac{2065}{2},\, -1770,\, \tfrac{5605}{2},\, \tfrac{1475}{2},\, \tfrac{1475}{2},\, -1475\big]^T$,
- $o_2 = c_2 \cdot e$, where $c_2 = [-590,\, -1770,\, 1770,\, 590,\, 590,\, -590]^T$,
- Orthogonal complement $\ker(M^T)$ has exact pairwise orthogonal integer basis $w_1 = [0,\, 0,\, 0,\, 1,\, -1,\, 0]^T$ ($\|w_1\|^2 = 2$) and $w_2 = [1,\, 0,\, 3,\, -3,\, -3,\, 2]^T$ ($\|w_2\|^2 = 32$). Thus any 6-tuple satisfying $\mathrm{RMS}_{\mathrm{OLS}} \le 0.0005$ must satisfy
$$\left|\frac{w_1 \cdot e}{\sqrt{2}}\right| \le 0.0005\sqrt{6}, \qquad |w_2 \cdot e| \le 0.0005\sqrt{192},$$
with the $w_2$ filter (orthogonal to constant shifts and exact on every level tuple) incorporated directly as a linear inequality in our 4D LP polytopes.

## 3. Analytic Perturbation & Self-Adjoint Operator Enclosures

Let $B = \prod_{a=0}^3 [\mathrm{lo}_a, \mathrm{hi}_a] \subset \mathbb{R}^4$ be any box with midpoint $p_0$ and covering half-radii $r_a = \max(p_{0,a}-\mathrm{lo}_a, \mathrm{hi}_a - p_{0,a}) + 10^{-15}\max(1, |p_{0,a}|)$.

### 3.1 Exact Fock-Space Operator-Norm Bound
For any sector with diagonal basis entries $D_{i,a}$ and midpoint shift $\mu_a = \frac{1}{2}(\min_i D_{i,a} + \max_i D_{i,a})$, the operator perturbation $\Delta H(\delta) = H(p_0+\delta) - H(p_0) - (\delta \cdot \mu)I$ satisfies on all of $B$:
$$\|\Delta H(\delta)\|_{\mathrm{op}} = \max_{i} \left|\sum_{a=0}^3 \delta_a (D_{i,a} - \mu_a)\right| \le (1 + 10^{-14}) \max_{u \in \mathcal{U}} \sum_{a=0}^3 r_a |u_a - \mu_a| =: \varepsilon(r),$$
where $\mathcal{U}$ is the finite set of unique diagonal 4-tuples in that sector. Because Fock occupancies satisfy physical coupling constraints (e.g., $n_{\mathrm{Cu}} + n_{\mathrm{O}} = n$, $n_{nn} \le 4 n_{\mathrm{Cu}}$), $\varepsilon(r)$ is strictly tighter than the naive separable bound $\sum_a r_a\,\mathrm{half\_span}_a$ while remaining $100\%$ exact.

### 3.2 Ritz Residual, Weyl, and Davis–Kahan Bounds
Given an approximate eigenpair $(\theta_k, \psi_k)$ at $p_0$ with $\|\psi_k\|_2 = 1$ and rigorous residual bound $\mathrm{err}_k \ge \|H(p_0)\psi_k - \theta_k \psi_k\|_2$ (either from exact symmetric tridiagonal Lanczos tail $|\beta_m e_{m,k}| + 10^{-11}$ or explicit Rayleigh–Ritz $\|H\psi_0 - \theta_0\psi_0\|_2 + 10^{-12}$), the true eigenvalue $E_k(p_0)$ satisfies $|E_k(p_0) - \theta_k| \le \mathrm{err}_k$ and $\langle \psi_k | D_a | \psi_k \rangle = g_{k,a}$ with variance $\sigma_{k,a} = \sqrt{\langle D_a^2\rangle - \langle D_a\rangle^2}$. By Weyl's inequality applied to $H(p_0+\delta) - (\delta\cdot\mu)I = H(p_0) + \Delta H(\delta)$, $|E_k(p_0+\delta) - (\theta_k + \delta\cdot\mu)| \le \mathrm{err}_k + \varepsilon(r)$.

When the isolated block gap satisfies $\gamma_k := \min(\theta_k - \mathrm{err}_k - \theta_{k-1} - \mathrm{err}_{k-1},\; \theta_{k+1} - \mathrm{err}_{k+1} - \theta_k - \mathrm{err}_k) > 2\varepsilon(r) + \mathrm{err}_k$, the exact Davis–Kahan $\sin\Theta$ bound gives the rotation angle $\sin\theta_k \le \min\big(1, \frac{\sigma_k(r) + \mathrm{err}_k}{\gamma_k - \mathrm{err}_k - 2\varepsilon(r)}\big)$, where $\sigma_k(r) = \sum_a r_a \sigma_{k,a}$, yielding the sharp affine-plus-quadratic remainder enclosure bounding $|E_k(p_0+\delta) - (\theta_k + \delta \cdot g_k)|$:
$$\big|E_k(p_0+\delta) - (\theta_k + \delta \cdot g_k)\big| \le \mathrm{rem}_k(r),$$
with $\mathrm{rem}_k(r) = \mathrm{err}_k + \sigma_k(r)\sin\theta_k\big(1 + \frac{2\varepsilon(r)}{3(\gamma_k - \mathrm{err}_k - 2\varepsilon(r))}\big) + \sum_a r_a \frac{4\,\mathrm{half\_span}_a\,\mathrm{err}_k}{\gamma_k}$. In particular, $\mathrm{rem}_{E_0}$ denotes this affine-remainder bound for $|E_0(p_0+\delta) - (\theta_0 + \delta \cdot g_0)|$ in `s4_S0[3]`.

### 3.3 Self-Adjoint Spin-Penalty and $S_z$-Sector Projections
In $n=4$ ($B_2$, `ir=3`), $S=0$ and $S=2$ coexist in $S_z=0$, and in $n=5$ (`S_z=1/2`), $S=1/2$ and $S=3/2$ coexist. To isolate pure spin sectors without losing exact sparsity or Lanczos bounds, we form the self-adjoint shifted operators
$$H_{S=0}^{(4)} = H^{(4)}\big|_{S_z=0} + 10 S^2, \qquad H_{S=2}^{(4)} = H^{(4)}\big|_{S_z=2}, \qquad H_{S=1/2}^{(5)} = H^{(5)}\big|_{S_z=1/2} + 10\left(S^2 - \tfrac{3}{4}\right).$$
Specifically, in $n=4$ `ir=3`, adding $+10 S^2$ shifts all $S \ge 1$ eigenstates up by at least $+20\,\mathrm{eV}$ ($+60\,\mathrm{eV}$ for $S=2$) while leaving $S=0$ identical, and the $S_z=2$ (`4 up, 0 dn`) sector isolates exact $S=2$ with zero spin contamination. Likewise in $n=5$ (`3 up, 2 dn`, $S_z=1/2$), adding $+10(S^2 - 3/4)$ lifts every $S \ge 3/2$ state by at least $+30\,\mathrm{eV}$ above its physical energy while preserving every $S=1/2$ eigenpair identically, eliminating $S=3/2$ crossings in `s5_S12`.

### 3.4 Second-Order Projected Conjugate Gradient Bound for $N_p(p)$
Whenever the $n=4$ ground state is certified to be the non-degenerate $B_2$ singlet (`ir=3`, $S=0$) with isolated gap $\gamma_{S0} > 2\varepsilon_4 + \mathrm{err}_0$ in `s4_S0[3]`, we differentiate $N_p(p) = 4 - \langle \psi_0(p)|n_{\mathrm{Cu}}|\psi_0(p)\rangle = 4 + \langle \psi_0(p)|D_1|\psi_0(p)\rangle$ using the projected linear response equation on $\psi_0^\perp$:
$$\big(H_{S=0}(p_0) - \theta_0\big)\chi_1 = P_{\psi_0^\perp}(D_1 - g_{0,1})\psi_0, \qquad \eta_{\mathrm{CG}} = \|(H_{S=0}(p_0)-\theta_0)\chi_1 - \mathrm{rhs}\|_2.$$
The first-order gradient is $\nabla N_p(p_0)_a = -2\langle \chi_1 | (D_a - g_{0,a}) | \psi_0\rangle$. Writing $\psi(p) = \cos\theta\,\psi_0 + \sin\theta\,\psi_\perp$ with $0 \le \sin\theta \le \frac{\sigma_0(r)+\mathrm{err}_0}{\gamma_{S0}-\mathrm{err}_0-2\varepsilon_4}$ and using $0 \le N_p \le 4$ on $\psi_\perp$, Cauchy–Schwarz and projection residuals yield the rigorous certified remainder bounds:
$$N_p(p_0+\delta) \le N_{p,0} + \delta\cdot \nabla N_p + \mathrm{rem}_{\mathrm{hi}}, \qquad N_p(p_0+\delta) \ge N_{p,0} + \delta\cdot \nabla N_p - \mathrm{rem}_{\mathrm{lo}},$$
where
$$\mathrm{rem}_{\mathrm{shared}} = \sin^2\theta \sum_a r_a |\nabla N_{p,a}| + 2\|\chi_1\|\mathrm{err}_0 + 2\sin\theta\,\eta_{\mathrm{CG}} + 2\sin\theta\,\|\chi_1\|\mathrm{rem}_{E_0} + 2\sin\theta\sum_a r_a \|(D_a-g_{0,a})\chi_1\|,$$
$$\mathrm{rem}_{\mathrm{hi}} = \mathrm{rem}_{\mathrm{shared}} + \sin^2\theta\,(4 - N_{p,0}), \qquad \mathrm{rem}_{\mathrm{lo}} = \mathrm{rem}_{\mathrm{shared}} + \sin^2\theta\,N_{p,0}.$$
This bound is directly verified against full ED on 5 random perturbations around both witnesses in `independent_check.py` (worst-case perturbation discrepancy fractions $0.0007 \le 1$ and $0.0003 \le 1$).

## 4. Dual-Verified 4D Linear Programming and Global Branch-and-Bound

### 4.1 Scaled Simplex with Explicit Dual Certificates (`CleanLP4`)
On normalized box variables $z_a = (\delta_a / r_a) + 1 \in [0, 2]^4$, every constraint $A_i \cdot \delta \le b_i$ is solved via row-normalized two-phase Simplex (`CleanLP4`). Crucially, floating-point Simplex outcomes are never trusted alone:
- **Dual infeasibility**: Phase I returns Farkas multipliers $y \ge 0$, $u,v \ge 0$, and the solver certifies infeasibility only if $y \cdot b + \sum_a (u_a + v_a + |u_a - v_a - \sum_i y_i A_{i,a} r_a|) < -10^{-11}\max(1, \text{fp\_scale})$.
- **Dual maximization**: Phase II extracts dual multipliers $y \ge 0$ and checks exact primal-dual feasibility gap and conservative fallback whenever tolerance fails.

### 4.2 Global Exhaustive Partition over $R_0 \supset D_0$
The global C++17/OpenMP certified Branch-and-Bound prover covers $D_0$ by an exact IEEE-754 outer box $R_0$ partitioned into an initial $8^4$ grid ($4{,}096$ boxes: $576$ strictly outside $d \le 2.579 - 0.39\,U$, leaving $3{,}520$ active boxes). Executed with targets `UB_B = 0.759185` and `LA_A = 0.764155` (separation target $\delta_{\mathrm{lo}} = 0.004970$) in Slurm Job `3408012` (`et2024`, 64 OpenMP CPUs), the BnB prover finished in $842.8\,\mathrm{s}$ with `fails = 0`, `max_depth = 33`, and `359,311` terminal recursive evaluations (`eval_n4 = 831,555`, `eval_n35_raw = 164,152`, `eval_cg = 85,989`), emitting **`1,070,715` exact dyadic hex-float boxes** into `submission/partition_leaves.json.gz`.

Note the clear verification boundary: the spectral/LP certification across all interior sub-boxes was computed by the compiled C++17 BnB prover during Slurm Job `3408012`, while `verify.py` and `independent_check.py` deterministically verify (1) exact rational OLS filters $M, c_1, c_2, w_1, w_2$, (2) full unblocked SciPy sparse ED of both explicit witnesses, (3) exact $2^K$-scaled arbitrary-precision integer (zero-float) partition completeness, $D_0 \subset R_0$ containment, `code==1` domain exclusions, and $0$ pairwise overlaps over all $1{,}070{,}715$ leaves in `submission/partition_leaves.json.gz`, (4) independent SciPy ED midpoint spot-checks across leaf-code classes `[3, 4, 5, 6, 7]`, (5) random-direction 2nd-order CG enclosure verification, and (6) `6/6` adversarial witness and partition negative controls.

Exact arbitrary-precision integer (`2^K`-scaled dyadic rational, zero-float) verification in `verify.py` passes on all $1{,}070{,}715$ leaves:
- Exact domain containment $D_0 \subset R_0$, exact volume sum $= 7.476357474506$, and $0$ interior pairwise overlaps via exact $8^4$ spatial-cell sweep-line.
- Reason-code breakdown across the `1,070,715` leaves:
  - Code `1` (`3,497` leaves): Domain-pruned ($d_{\mathrm{lo}} > 2.579 - 0.39\,U_{\mathrm{lo}}$ strictly in exact integer arithmetic).
  - Code `3` (`819,579` leaves): $n=4$ OLS filter (`o1`, `o2`, `w2`) infeasible (`256,023` terminal + complement contractions).
  - Code `4` (`199,162` leaves): Charge gap $[2390, 2410]\,\mathrm{meV}$ infeasible (`71,040` terminal + complement contractions).
  - Code `5` (`10,926` leaves): $n=5$ spin-split LP (`lpA` and `lpB` both dual-infeasible).
  - Code `6` (`2,582` leaves): Class A infeasible AND all Class B points certified $N_p \le 0.759185$.
  - Code `7` (`18,659` leaves): Class B infeasible AND all Class A points certified $N_p \ge 0.764155$.
  - Code `9` (`16,310` leaves): Complement slices removed during Tier-3 `lpA`/`lpB` CG box contractions.

Hence for every $B \in \mathcal{B}$ and $A \in \mathcal{A}$, $N_p(B) \le 0.759185$ and $N_p(A) \ge 0.764155$, proving rigorously:
$$\delta \ge 0.764155 - 0.759185 = 0.004970.$$

## 5. Strictly Interior Explicit Witnesses (Upper Bound)

Using full unblocked sparse exact diagonalization (`scipy.sparse.linalg.eigsh` + explicit $S^2 = S_- S_+ + S_z(S_z+1)$ spin evaluation) in `verify.py` and `independent_check.py`, we verify two strictly interior points stored in `submission/witnesses.json`:

- **Class B witness (`B_in`)**:
  $p_B = (6.5373810900283615,\,-0.5409999,\,0.45750092190670255,\,0.06392185532636499) \in \mathrm{int}(D_0)$,
  with $d + 0.39U - 2.579 = -0.57042\,\mathrm{eV} < 0$, $\Delta E_4 = 0.104278\,\mathrm{eV}$, $\mathrm{gap} = 2406.031518\,\mathrm{meV}$, $\mathrm{RMS}_{\mathrm{OLS}} = 0.00014604$, $o_1 = 291.990001$, $o_2 = 314.009999$, $E_{5,3/2} - E_{5,1/2} = -0.0055001\,\mathrm{eV}$, $E_{5,5/2} = -28.778442\,\mathrm{eV}$, and $N_p(p_B) = 0.7591744007686502$.

- **Class A witness (`A_in`)**:
  $p_A = (5.888547565557044,\,-0.04045001626193639,\,1.0881754279848086,\,0.35027442299803924) \in \mathrm{int}(D_0)$,
  with $d + 0.39U - 2.579 = -0.32292\,\mathrm{eV} < 0$, $\Delta E_4 = 0.103308\,\mathrm{eV}$, $\mathrm{gap} = 2390.000100\,\mathrm{meV}$, $\mathrm{RMS}_{\mathrm{OLS}} = 0.00019213$, $o_1 = 292.009999$, $o_2 = 313.990001$, $E_{5,3/2} - E_{5,1/2} = +0.0055001\,\mathrm{eV}$, $E_{5,5/2} = -27.896929\,\mathrm{eV}$, and $N_p(p_A) = 0.7641697114081585$.

Direct subtraction yields the certified upper bound:
$$\delta \le N_p(p_A) - N_p(p_B) = 0.00499531063950831 < 0.00499606822163.$$
(Pushing $d \to -0.541$ and margins to the boundary limit approaches $\approx 0.004994505239$, while we formally assert the strictly interior certified witness pair above.)

## 6. Comparison with Prior Submissions and Remaining Open Interval

| Record | Lower Bound $\delta_{\mathrm{lo}}$ | Upper Bound $\delta_{\mathrm{hi}}$ | Interval Width |
| :--- | :---: | :---: | :---: |
| Issue `#2466` | $0.0047$ | $0.00499606822163$ | $0.00029607$ |
| Review `#2474` | $> 0.00496$ | $0.00499606822163$ | $< 0.00003607$ |
| **This Solution** | **$0.004970$** | **$0.004995310640$** | **$0.00002531$** |

**What IS proved**: Every pair $(A,B) \in \mathcal{A}\times\mathcal{B}$ over $D_0$ satisfies $|N_p(A)-N_p(B)| \ge 0.004970$, and explicit strictly interior witnesses achieve $0.00499531063950831$.  
**What remains open**: Determining the exact infimum $\delta$ inside $[0.004970,\, 0.004995310640]$ (width $2.531\times 10^{-5}$).
