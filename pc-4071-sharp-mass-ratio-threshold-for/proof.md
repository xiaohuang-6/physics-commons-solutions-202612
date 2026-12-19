# Rigorous Uniform-in-$N$ Stability Threshold $\alpha = M/m \le 18/5$ for One Point-Interacting Impurity Among Polarized Fermions (PC-4071)

## 1. Problem Formulation and Normalization

Consider $N$ identical spin-polarized fermions of mass $M$ in $\mathbb{R}^3$ interacting with one distinguishable impurity of mass $m$ via zero-range $s$-wave Bethe–Peierls contact interactions at infinite scattering length ($a_s^{-1} = 0$), with mass ratio $\alpha := M/m \ge 0$. In momentum space in the center-of-mass frame (eliminating the impurity momentum $k_0 = -\sum_{j=1}^N k_j$ and rescaling energies by $2M$, leaving the stability mass-ratio threshold invariant), the free kinetic energy symbol plus spectral shift $\lambda > 0$ is
$$
H_N(k_1, \dots, k_N) := \sum_{j=1}^N k_j^2 + \alpha \Bigl(\sum_{j=1}^N k_j\Bigr)^2 + \lambda.
$$

For $N = 1$ (one fermion plus one impurity at unitarity), there is no particle-exchange interaction term and the diagonal form is nonnegative for all $\alpha \ge 0$. Assume $N \ge 2$. Notice consistency with Moser–Seiringer (2017, Eqs. (2.2)–(2.7)): setting their impurity-to-fermion mass parameter $m = 1/\alpha$, contact parameter $0$, and spectral shift $\mu = \lambda/(1+\alpha)$ gives diagonal multiplier $2\pi^2 \sqrt{H_{\mathrm{diag}}/(1+\alpha)}$ and exchange propagator $(1+\alpha)/D$, so dividing through matches the relative normalization below identically. On antisymmetric contact charges $\xi$ initially in the smooth compactly supported core $C_c^\infty(\mathbb{R}^{3(N-1)}) \cap L^2_{\mathrm{as}}$ (passing to the full form domain $H^{1/2}_{\mathrm{as}}(\mathbb{R}^{3(N-1)})$ by density using the fixed-$N$ charge form bounds of Moser–Seiringer 2017, §§2–3), the regularized Bethe–Peierls quadratic form is
$$
\Phi_N^\lambda[\xi] = N \frac{2\pi^2}{(1+\alpha)^{3/2}} \left[ \int_{\mathbb{R}^{3(N-1)}} |\xi(k_2, \dots, k_N)|^2 \sqrt{H_{\mathrm{diag}}(k_2, \dots, k_N)}\, d^3k_2\cdots d^3k_N \;+\; (N-1)\, c_0(\alpha) \int_{\mathbb{R}^{3N}} \frac{\overline{\xi(k_2, K)}\, \xi(k_1, K)}{k_1^2 + k_2^2 + E_K + \alpha (k_1 + k_2 + P_K)^2}\, d^3k_1\, d^3k_2\, dK \right],
$$
where $K = (k_3, \dots, k_N) \in \mathbb{R}^{3(N-2)}$ denotes the spectator momenta (empty when $N = 2$),
$$
E_K := \sum_{j=3}^N k_j^2 + \lambda > 0, \qquad
P_K := \sum_{j=3}^N k_j \in \mathbb{R}^3, \qquad
c_0(\alpha) := \frac{(1+\alpha)^{3/2}}{2\pi^2},
$$
and the diagonal dispersion weight is
$$
H_{\mathrm{diag}}(k_2, K) = H_{E_K, P_K}(k_2) := k_2^2 + E_K + \frac{\alpha}{1+\alpha}(k_2 + P_K)^2.
$$
(Notice that the $+ (N-1)$ sign in the off-diagonal term reflects fermionic antisymmetry $\xi \in L^2_{\mathrm{as}}$, while the fixed-spectator estimate below acts on arbitrary spectator slices without assuming oddness of a single slice after shifting; our independent cross-check verifies directly that at $\lambda \to 0^+$, $N = 2$, $p = 1$, this normalization reproduces the known three-body Efimov collapse threshold $\alpha_{\mathrm{Efimov}} \approx 13.6069657$.)

---

## 2. Theorem 1 — Main Certified Stability Result

**Theorem 1.** *For every mass ratio $\alpha = M/m \in [0, 18/5]$ (equivalently $m/M \ge 5/18 \approx 0.27778$), every fermion count $N \ge 1$, and every $\lambda > 0$, there exists a uniform coercivity constant $\rho \le 0.991997 < 1$ (with $\rho = 0$ at $\alpha = 0$) such that the Bethe–Peierls quadratic form satisfies*
$$
\Phi_N^\lambda[\xi] \;\ge\; (1 - \rho)\, D_0[\xi] \;\ge\; 0 \qquad \forall\, \xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^{3(N-1)}),
$$
*where $D_0[\xi] := N\frac{2\pi^2}{(1+\alpha)^{3/2}}\int |\xi|^2 \sqrt{H_{\mathrm{diag}}}\,dk_2\cdots dk_N$ is the full diagonal form. At each fixed $N \ge 2$ and $\lambda > 0$ ($\mu = \lambda/(1+\alpha) > 0$), strict coercivity $(1 - \rho) > 0$ together with the regular/charge splitting (Moser–Seiringer 2017, §§2–3, Eqs. (2.3)–(2.5)) establishes equivalence of the shifted contact form norm with the product $H^1 \times H^{1/2}$ norm and hence closedness; by shift invariance and taking $\mu \downarrow 0$ ($\lambda \downarrow 0$), the contact Hamiltonian is semibounded with lower bound $0$ uniformly in $N$ (with zero $N$-body collapse for all $\alpha \le 3.60$).*

This rigorously improves the Moser–Seiringer (2017) uniform-stability bound ($m/M > m^* \approx 0.36$, i.e., $\alpha \lesssim 2.77$) by $+30.0\%$ in $\alpha$.

The proof combines three exact analytical reductions (Lemmas 1–3 below) with an exhaustive, pure-integer ($2^{64}$-scaled outward-rounded interval arithmetic + exact `Fraction` dyadic tree) verification in `verify.py` over the certificate `submission/certificate.json`.

---

## 3. Exact Analytical Reductions ($3N$-Dimensional Form $\to$ 2D Kernel Integral)

### Lemma 1 (Exact $N$-Reduction via Partition of Unity)

*For every $N \ge 2$, $\lambda > 0$, and smooth compactly supported $\xi \in C_c^\infty(\mathbb{R}^{3(N-1)}) \cap L^2_{\mathrm{as}}$ (extending to $H^{1/2}_{\mathrm{as}}$ by density using fixed-$N$ charge form bounds), letting $D_1[\xi]$ denote the partition-allocated diagonal integral ($0 \le D_1 \le D_0$),*
$$
\Phi_N^\lambda[\xi] \;=\; D_0[\xi] + T_{\mathrm{off}}[\xi] \;\ge\; D_1[\xi] + T_{\mathrm{off}}[\xi] \;=\; N(N-1)\frac{2\pi^2}{(1+\alpha)^{3/2}} \int_{\mathbb{R}^{3(N-2)}} dK \; \mathcal{Q}_{E_K, P_K}[\xi(\cdot, K)],
$$
*where for any $E > 0$, $P \in \mathbb{R}^3$, and $f \in C_c^\infty(\mathbb{R}^3)$,*
$$
\mathcal{Q}_{E, P}[f] := \int_{\mathbb{R}^3} |f(k)|^2 \frac{k^2}{k^2 + E} \sqrt{H_{E, P}(k)}\, d^3k \;+\; c_0(\alpha) \int_{\mathbb{R}^6} \frac{\overline{f(k_2)}\, f(k_1)}{k_1^2 + k_2^2 + E + \alpha(k_1 + k_2 + P)^2}\, d^3k_1\, d^3k_2.
$$
*(Restricting initially to $C_c^\infty$ is essential because an unrestricted $L^2(\mathbb{R}^3)$ function such as $f(k) = (1+|k|)^{-2}$ is not in the form domain: $|f(k)|^2 \sqrt{H_{E,P}(k)} \sim |k|^{-3}$ yields a logarithmically divergent diagonal integral.)*

*Proof.* Because $\sum_{j=2}^N k_j^2 + \lambda > 0$, we have the pointwise inequality
$$
1 \;\ge\; \frac{\sum_{j=2}^N k_j^2}{\sum_{m=2}^N k_m^2 + \lambda} \;=\; \sum_{j=2}^N \frac{k_j^2}{\sum_{m=2}^N k_m^2 + \lambda}.
$$
Multiplying the integrand $|\xi(k_2, \dots, k_N)|^2 \sqrt{H_{\mathrm{diag}}(k_2, \dots, k_N)}$ by this sum, note that $|\xi|^2 \sqrt{H_{\mathrm{diag}}}$ is invariant under all $(N-1)!$ permutations of $(k_2, \dots, k_N)$. Hence all $(N-1)$ summands integrate to the same value, yielding $(N-1)$ times the $j = 2$ integral. Since $\sum_{m=2}^N k_m^2 + \lambda = k_2^2 + E_K$, factoring out $N(N-1)\frac{2\pi^2}{(1+\alpha)^{3/2}}$ gives the bound cleanly with zero loss in $(N-1)$. $\square$

---

### Lemma 2 (Centered Shift, Exact Radial $H$-Identity, and $K_{\mathrm{even}} \succeq 0$)

*Fix $E > 0$ and $P \in \mathbb{R}^3$. On the isolated case $\alpha = 0$, $B \equiv 0$, $q_0 = 0$, $K_{\mathrm{odd}} \equiv 0$, so $\mathcal{Q}_{E,P}[f] \ge \langle f, W_{E,P} f\rangle$ holds identically with $\rho = 0$. For $\alpha > 0$ and $f \in C_c^\infty(\mathbb{R}^3)$, define*
$$
q_0 := -\frac{\alpha}{1+2\alpha} P, \qquad \widetilde{E} := E + \frac{\alpha}{1+2\alpha} P^2 > 0, \qquad \mathrm{hc}(\alpha) := \frac{1+2\alpha}{1+\alpha}.
$$
*Under the shifted coordinates $t = k - q_0$ ($t_1 = k_1 - q_0$, $t_2 = k_2 - q_0$), the following exact identities hold identically:*
1. $H_{E,P}(t + q_0) = \mathrm{hc}(\alpha)\, |t|^2 + \widetilde{E}$.
2. $D(t_1 + q_0, t_2 + q_0) = A(t_1, t_2) + B(t_1, t_2)$, *where*
   $$
   A(t_1, t_2) := (1+\alpha)(t_1^2 + t_2^2) + \widetilde{E}, \qquad B(t_1, t_2) := 2\alpha\, t_1 \cdot t_2.
   $$
3. *Defining $f_o(t) := \frac{1}{2}(\tilde{f}(t) - \tilde{f}(-t))$ for $\tilde{f}(t) := f(t+q_0)$ and $K_{\mathrm{odd}}(t_1, t_2) := -\frac{B(t_1, t_2)}{A(t_1, t_2)^2 - B(t_1, t_2)^2}$,*
   $$
   \mathcal{Q}_{E, P}[f] \;\ge\; \langle f, W_{E, P} f \rangle_{L^2} + c_0(\alpha) \langle \tilde{f}, K_{\mathrm{odd}} \tilde{f} \rangle_{L^2},
   \qquad W_{E, P}(k) := \frac{k^2}{k^2 + E}\sqrt{H_{E, P}(k)}.
   $$

*Proof.*
1. Expanding $H_{E,P}(t + q_0)$ with $q_0 = -\frac{\alpha}{1+2\alpha} P$ and $q_0 + P = \frac{1+\alpha}{1+2\alpha} P$:
   $$
   |t + q_0|^2 + E + \frac{\alpha}{1+\alpha}\Bigl|t + \frac{1+\alpha}{1+2\alpha} P\Bigr|^2
   = \Bigl(1 + \frac{\alpha}{1+\alpha}\Bigr) t^2 + 2 t \cdot \Bigl(q_0 + \frac{\alpha}{1+2\alpha} P\Bigr) + q_0^2 + E + \frac{\alpha(1+\alpha)}{(1+2\alpha)^2} P^2
   = \frac{1+2\alpha}{1+\alpha} t^2 + E + \frac{\alpha}{1+2\alpha} P^2.
   $$
2. Expanding $D = (1+\alpha)(t_1 + q_0)^2 + (1+\alpha)(t_2 + q_0)^2 + 2\alpha (t_1+q_0)\cdot(t_2+q_0) + 2\alpha(t_1+t_2+2q_0)\cdot P + \alpha P^2 + E$, the linear terms in $t_1, t_2$ multiply $2(1+2\alpha)q_0 + 2\alpha P = 0$, and the constant terms simplify to $2q_0^2 + \alpha(2q_0+P)^2 + E = \frac{2\alpha^2 + \alpha}{(1+2\alpha)^2} P^2 + E = \widetilde{E}$.
3. Split $\tilde{f} = f_e + f_o$ with $f_e(-t) = f_e(t)$ and $f_o(-t) = -f_o(t)$. Because $(A+B)^{-1}$ is invariant under $(t_1, t_2) \mapsto (-t_1, -t_2)$, cross terms $\langle f_e, K f_o \rangle = \langle f_o, K f_e \rangle = 0$ vanish. For $f_e$, substituting $t_2 \mapsto -t_2$ gives
   $$
   \langle f_e, (A+B)^{-1} f_e \rangle = \langle f_e, (A-B)^{-1} f_e \rangle = \int_0^\infty ds\, e^{-s\widetilde{E}} \int_{\mathbb{R}^6} \overline{f_e(t_2)} f_e(t_1)\, e^{-s(t_1^2 + t_2^2)}\, e^{-\alpha s |t_1 - t_2|^2}\, dt_1\, dt_2 \;\ge\; 0
   $$
   by Bochner positivity of the Gaussian convolution kernel $e^{-\alpha s |t_1 - t_2|^2}$. For $f_o$, antisymmetry yields $\langle f_o, (A+B)^{-1} f_o \rangle = \langle f_o, K_{\mathrm{odd}} f_o \rangle$. Since $A^2 - B^2$ is even in each variable and $B$ is odd in each variable, $P_o K_{\mathrm{odd}} P_o = K_{\mathrm{odd}}$ on $C_c^\infty(\mathbb{R}^3)$ (and $W_{E,P}^{-1/2} K_{\mathrm{odd}} W_{E,P}^{-1/2}$ extends continuously to $L^2(\mathbb{R}^3)$ via Lemma 3), so $\langle \tilde{f}, K \tilde{f}\rangle \ge \langle f_o, K_{\mathrm{odd}} f_o\rangle = \langle \tilde{f}, K_{\mathrm{odd}} \tilde{f}\rangle$ for all $f \in C_c^\infty(\mathbb{R}^3)$. $\square$

*(The polynomial identities in Lemma 2 are proved by the direct expansions above and additionally spot-checked in exact `Fraction` arithmetic in `verify.py` Step 1.)*

---

### Lemma 3 (Schur Reduction, Scale Normalization, and $S^2$ Antipodal Rearrangement)

*For $\alpha \in (0, 18/5]$, rescale momenta by $\sqrt{\widetilde{E}}$ ($\tilde{k} = k/\sqrt{\widetilde{E}}$, $\tilde{t} = t/\sqrt{\widetilde{E}}$), choose axes so that $q_0 = -|q_0| \hat{e}_z$ (or arbitrary unit $\hat{e}_z$ if $q_0 = 0$), and define*
$$
\hat{q} := \frac{|q_0|}{\sqrt{\widetilde{E}}} \in \Bigl[0, \sqrt{\frac{\alpha}{1+2\alpha}}\Bigr), \qquad \frac{E}{\widetilde{E}} = 1 - \frac{1+2\alpha}{\alpha}\hat{q}^2 \in (0, 1], \qquad \tau := |\tilde{t}_2| \ge 0.
$$
*So $\tilde{t}_1 = \tilde{k}_1 + \hat{q}\hat{e}_z$ and $\tilde{k}_1 = \tilde{t}_1 - \hat{q}\hat{e}_z$. Define the two-dimensional reduced Schur functional ($r_1 := |\tilde{k}_1| \ge 0$, $u_1 := \hat{k}_1 \cdot \hat{e}_z \in [-1, 1]$):*
$$
\mathcal{R}^\star(\alpha, \hat{q}, \tau) := c_0(\alpha)\, 2\pi \sqrt{\mathrm{hc}(\alpha)\,\tau^2 + 1} \int_0^\infty dr_1 \int_{-1}^1 du_1 \; \frac{2\alpha\tau\, |r_1 u_1 + \hat{q}|}{A_1^2 - B_1^2}\, w_{t1}(r_1, u_1),
$$
*where $t_1^2 = r_1^2 + 2 r_1 \hat{q} u_1 + \hat{q}^2$, $A_1 = (1+\alpha)(t_1^2 + \tau^2) + 1$, $B_1 = 2\alpha\tau (r_1 u_1 + \hat{q})$, and*
$$
w_{t1}(r_1, u_1) := \frac{r_1^2 + E/\widetilde{E}}{\mathrm{hc}(\alpha)\, t_1^2 + 1} \;=\; \frac{1}{\mathrm{hc}(\alpha)} + \frac{E/\widetilde{E} - \frac{1}{\mathrm{hc}(\alpha)} - \hat{q}^2 - 2\hat{q} r_1 u_1}{\mathrm{hc}(\alpha)\, t_1^2 + 1} \;\in\; (0, 1].
$$
*If $\sup_{\alpha \in (0, 18/5],\, \hat{q},\, \tau} \mathcal{R}^\star(\alpha, \hat{q}, \tau) \le \rho < 1$, then $\mathcal{Q}_{E, P}[f] \ge (1 - \rho)\langle f, W_{E,P} f\rangle$ for all $(E, P)$ and $f \in C_c^\infty(\mathbb{R}^3)$ (and hence for all $\xi \in H^{1/2}_{\mathrm{as}}(\mathbb{R}^{3(N-1)})$ by density, yielding $\Phi_N^\lambda[\xi] \ge (1 - \rho) D_1[\xi]$ and, since $\Phi_N^\lambda \ge D_0 - \rho D_1 \ge (1-\rho) D_0$, strict coercivity $1-\rho > 0$).*

*Proof.* Substituting $g = W_{E, P}^{1/2} f$ and applying Schur's test to the symmetric operator $T = c_0(\alpha) W_{E, P}^{-1/2} K_{\mathrm{odd}} W_{E, P}^{-1/2}$ with the a.e. finite and strictly positive test function $\psi(k) = (W_{E,P}(k) H_{E,P}(k))^{-1/2}$ (on $\mathbb{R}^3 \setminus \{0\}$) yields
$$
\|T\| \;\le\; \sup_{\tilde{t}_2 \in \mathbb{R}^3} c_0(\alpha) \sqrt{\mathrm{hc}\, |\tilde{t}_2|^2 + 1} \int_{\mathbb{R}^3} \frac{\tilde{k}_1^2 + E/\widetilde{E}}{\tilde{k}_1^2\, (\mathrm{hc}\, |\tilde{t}_1|^2 + 1)}\, \frac{2\alpha |\tilde{t}_1 \cdot \tilde{t}_2|}{A^2 - B^2}\, d^3\tilde{t}_1,
\qquad \tilde{k}_1 = \tilde{t}_1 - \hat{q}\hat{e}_z.
$$
Fix $s = |\tilde{t}_1| > 0$ and write $\tilde{t}_1 = s\omega$ ($\omega \in S^2$), $\tilde{t}_2 = \tau\hat{t}_2$ ($\hat{t}_2 \in S^2$). Then $A = (1+\alpha)(s^2 + \tau^2) + 1$ and $\mathrm{hc}\, s^2 + 1$ depend only on $s$, while $G(\omega \cdot \hat{t}_2) := \frac{|B|}{A^2 - B^2}$ is antipodal-even ($\omega \mapsto -\omega$) and strictly increasing in $|\omega \cdot \hat{t}_2|$. Because the $|\tilde{k}_1|^{-2}$ singularity at $\tilde{k}_1 = 0$ is locally integrable in 3D, monotone truncation validates symmetrizing the remaining angular factor over $\omega \leftrightarrow -\omega$ (even at $s = \hat{q}$), replacing $1/\tilde{k}_1^2 = (s^2 + \hat{q}^2 - 2 s \hat{q} (\omega\cdot\hat{e}_z))^{-1}$ by
$$
\frac{1}{2}\Bigl(\frac{1}{s^2 + \hat{q}^2 - 2 s \hat{q} (\omega\cdot\hat{e}_z)} + \frac{1}{s^2 + \hat{q}^2 + 2 s \hat{q} (\omega\cdot\hat{e}_z)}\Bigr)
= \frac{s^2 + \hat{q}^2}{(s^2 + \hat{q}^2)^2 - 4 s^2 \hat{q}^2 (\omega \cdot \hat{e}_z)^2},
$$
which is likewise antipodal-even and nondecreasing in $|\omega \cdot \hat{e}_z|$. By layer-cake decomposition into symmetric antipodal spherical caps $C_a(u) = \{\omega \in S^2 : |\omega \cdot u| \ge a\}$, for any $a, b \in [0, 1]$ we have $\mathrm{Area}(C_a(\hat{e}_z) \cap C_b(\hat{t}_2)) \le \min(\mathrm{Area}(C_a(\hat{e}_z)), \mathrm{Area}(C_b(\hat{t}_2))) = \mathrm{Area}(C_a(\hat{e}_z) \cap C_b(\hat{e}_z))$. Integrating over layers proves that $\int_{S^2} F(|\omega\cdot\hat{e}_z|) G(|\omega\cdot\hat{t}_2|)\, d\omega$ attains its global maximum over $\hat{t}_2 \in S^2$ at $\hat{t}_2 = \hat{e}_z$. Restoring the coordinates centered at $\tilde{k}_1 = \tilde{t}_1 - \hat{q}\hat{e}_z$ ($\tilde{k}_1 = r_1(\sin\theta\cos\phi, \sin\theta\sin\phi, u_1)$, $u_1 = \hat{k}_1\cdot\hat{e}_z$, $\tilde{t}_1\cdot\hat{e}_z = r_1 u_1 + \hat{q}$, $d^3\tilde{k}_1/\tilde{k}_1^2 = dr_1\, du_1\, d\phi$) integrates $\phi \in [0, 2\pi)$ identically to $2\pi$, giving $\mathcal{R}^\star(\alpha, \hat{q}, \tau)$. $\square$

---

## 4. Rescaled $1/r_1$ Convex SOS Enclosure and Pure-Integer Interval Certification

To obtain rigorous, fast-converging upper bounds on $\mathcal{R}^\star(\alpha, \hat{q}, \tau)$ across boxes $[\alpha_0, \alpha_1] \times [\hat{q}_0, \hat{q}_1] \times [\tau_0, \tau_1]$:

1. **Two-regime $\tau$ coverage:**
   - **Standard regime ($\tau \in [0, 2]$):** $s = \ln r_1 \in [-5.8, 3.8]$, $dr_1 = r_1\, ds$.
   - **Inverse regime ($\tau \in [2, \infty)$):** substitute $\sigma := 1/\tau \in [0, 1/2]$ and rescale $r_1' = r_1 / \tau$ ($s = \ln r_1' \in [-5.8, 3.8]$). In these variables the radial Jacobian supplies a factor $\tau$, the resolvent $(A_1^2 - B_1^2)^{-1}$ carries $\tau^{-2}$ (since $A_1 \mp B_1$ scales as $\tau^2$ times the $\sigma$-rescaled quadratic), and the outer prefactor contributes $\tau\sqrt{\mathrm{hc} + \sigma^2}$, so the overall $\tau$-powers cancel cleanly into smooth functions of $(\sigma, \sigma\hat{q})$ (retaining the $\sigma^2$ terms in both scaled denominators to keep $A \mp B > 0$ uniformly down to $\sigma = 0$).

2. **$1/r_1$ Convex Sum-of-Squares (SOS) Denominator Bound:**
   Write $z = r_1 u_1 + \hat{q}$, $k_{1\perp}^2 = r_1^2(1 - u_1^2)$. Then
   $$
   A_1 \mp B_1 = (1+\alpha) k_{1\perp}^2 + z^2 + \tau^2 + 1 + \alpha(z \mp \tau)^2 \;>\; 0,
   $$
   and expanding via $k_{1\perp}^2 + (r_1 u_1)^2 = r_1^2$ gives the exact algebraic identity (matching `verify.py` Step 1):
   $$
   \frac{A_1 \mp B_1}{r_1} \;=\; (1+\alpha) r_1 + \frac{\hat{q}^2 + \tau^2 + \alpha(\hat{q} \mp \tau)^2 + 1}{r_1} + c_{1,\mp}(\alpha, \hat{q}, \tau)\, u_1,
   $$
   where $c_{1,\mp} = 2(1+\alpha)\hat{q} \mp 2\alpha\tau$. On each cell $[r_{\mathrm{lo}}, r_{\mathrm{hi}}] \times [u_{1,\min}, u_{1,\max}]$, bounding $c_{1,\mp} u_1$ from below by its minimum over $u_1$ and minimizing $c_2 r_1 + c_{0,\min}/r_1$ explicitly over $r_1 \in [r_{\mathrm{lo}}, r_{\mathrm{hi}}]$ via $\min(\dots) = c_2 r_* + c_{0,\min}/r_*$ (with $r_* = \operatorname{clip}(\sqrt{c_{0,\min}/c_2}, r_{\mathrm{lo}}, r_{\mathrm{hi}})$) and taking $\max$ with $\mathrm{SOS}_{\min} / r_{\mathrm{hi}}$ eliminates radial cell ratio bloat $(r_{\mathrm{hi}}/r_{\mathrm{lo}})^2$ completely. The same structure holds in the inverse regime after substituting $\hat{q} \mapsto \sigma\hat{q}$ and $\tau \mapsto 1$.

3. **Closed-Form Analytic Tails ($r_1 < e^{-5.8}$ and $r_1 > e^{3.8}$):**
   - **IR ($r_1 \in [0, r_{\min}]$):** using $z \in [\hat{q}_0 - r_{\min}, \hat{q}_1 + r_{\min}]$, positive SOS denominators $D_\pm^{\mathrm{IR}} \ge 1 + \tau_0^2 + z_{\min}^2 + \alpha_0 (z \mp \tau)_{\min}^2$ give an explicit elementary upper bound ($\lesssim 0.003$).
   - **UV ($r_1 \in [r_{\max}, \infty)$):** using $y = r_1 - \hat{q}_1 \ge y_0 := r_{\max} - \hat{q}_1 > 0$, $|t_1| \ge y$, and $|r_1 u_1 + \hat{q}| \le y(1 + 2\hat{q}_1/y_0)$, explicit bounding of $(A_1 - |B_1|)(A_1 + |B_1|) \ge k_- k_+ y^4$ integrates $\int_{y_0}^\infty y^{-3}\,dy = \frac{1}{2y_0^2}$ cleanly ($\lesssim 0.006$).

4. **Zero-Float Pure-Integer Verification (`verify.py`):**
   Using 64-bit scaled integers ($S = 2^{64}$, `HI_BITS = 96` for $\pi$ via Machin's formula and $\ln 2$ via $2\operatorname{atanh}(1/3)$) and Python `Fraction` + `math.isqrt` only (zero floating-point arithmetic, zero NumPy/SciPy):
   - Verifies exact rational algebraic identity spot-tests (`verify_exact_algebra`), backed by the direct polynomial derivations in §§3–4.
   - Audits complete binary dyadic tiling of $[0, 18/5] \times [0, \hat{q}_{\mathrm{top}}(\alpha)] \times ([0, 2] \cup [2, \infty))$ (`check_slab_tiling`), confirming $\alpha_{\mathrm{cert}} = 18/5$, $\hat{q}_{\mathrm{top}}^2 (1 + 2\alpha_1) \ge \alpha_1$ on every slab, exact rational volume conservation across 4,967 active leaves (`18,725,208` cells), and strict radial-edge monotonicity across all validated $(N_s, N_u)$ grids.
   - Evaluates every leaf with outward-rounded pure-integer interval arithmetic, proving global coercivity ceiling $\max \mathcal{R}^\star_{\mathrm{upper}} \le 0.991997 < 1$ across the entire domain.

---

## 5. Boundary Between Certified Proof and Open Regime

| Regime / Quantity | Value / Range | Status | Reference |
|---|---|---|---|
| One fermion ($N = 1$) | $\Phi_1^\lambda \ge 0$ for all $\alpha \ge 0$ | Exact trivial case | §1 |
| Moser–Seiringer (2017) uniform bound | $m/M > m^* \approx 0.36$ ($\alpha \lesssim 2.77$) | Prior published record | Problem source CMP 2017 |
| **Certified uniform stability (this work)** | **$\alpha \le 18/5 = 3.60$ ($m/M \ge 5/18 \approx 0.27778$)** | **Rigorous zero-float proof** | `verify.py`, `submission/certificate.json` |
| Pointwise reduced Schur test $\mathcal{R}^\star < 1$ | Holds numerically at $\alpha = 4.00$ ($0.8401$), fails before $\alpha = 4.86$ ($1.0535$) | Non-certified numerical indication | `independent_check.py` |
| $N = 2$ Efimov $p=1$ threshold | $\alpha_{\mathrm{Efimov}} \approx 13.6069657$ | Numerical consistency check | `independent_check.py` |
| Exact sharp $N$-uniform threshold $\alpha_c$ | Open in $(3.60, \alpha_{\mathrm{Efimov}}]$ | Open | PC-4071 |

Because the Schur bound on $|K_{\mathrm{odd}}|$ discards phase cancellations inside $K_{\mathrm{odd}}$ and uses the global partition weight $\psi(k) = (W(k)H(k))^{-1/2}$, $\mathcal{R}^\star(\alpha)$ crosses $1$ well below $\alpha_{\mathrm{Efimov}}$; a large value of the absolute-kernel Schur bound above $\alpha = 4.86$ reflects only the looseness of this upper-bound sufficient condition and does not prove instability. Likewise, as noted by Castin (*Comptes Rendus Physique*, 2025, `doi:10.5802/crphys.244`, pp. 437–438), sufficient uniform-in-$N$ lower bounds ($m/M > 0.36$ in CMP 2017, improved here to $m/M \ge 5/18$) remain strictly weaker than critical few-body collapse thresholds (`(3+1)`/`(4+1)` transitions), and community review `#3325` along with follow-up `#3324` (`9/2`) further pushes sufficient bounds using this analytic reduction. Pinpointing the sharp uniform-in-$N$ threshold $\alpha_c$ above $18/5$ remains open.
