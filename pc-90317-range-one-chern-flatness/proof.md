# Rigorous Analysis and Constructive Bounds for PC-90317: Range-One Chern Spectrum Flatness

## 1. Problem Formulation and Summary of Results

We work on the two-torus $\mathbb{T}^2 = \mathbb{R}^2 / \mathbb{Z}^2$ with momenta $x = (x_1, x_2)$ measured in turns. A range-one Hermitian Bloch matrix of finite dimension $N > k$ has the form
$$
H(x) = \sum_{a,b \in \{-1, 0, 1\}} H_{ab} e^{2\pi i (a x_1 + b x_2)}, \qquad H_{-a,-b} = H_{ab}^* \in \mathbb{C}^{N \times N}.
$$
We call $(N, H, \varepsilon)$ admissible for band rank $k \ge 1$ and error $\varepsilon \in [0, 1/2)$ if at every $x \in \mathbb{T}^2$, $H(x)$ has $k$ eigenvalues in $[1 - \varepsilon, 1 + \varepsilon]$ and $N - k$ eigenvalues in $[-\varepsilon, \varepsilon]$ (counted with multiplicity), and the upper spectral projection $P(x) = 1_{(1/2,\infty)}(H(x))$ satisfies
$$
c(P) = \frac{1}{2\pi i} \int_{\mathbb{T}^2} \operatorname{tr}\!\big(P [\partial_1 P, \partial_2 P]\big)\, d^2x = 1.
$$
Let $\varepsilon_k$ be the infimum of admissible $\varepsilon$ over all $N > k$ and range-one Hermitian $H$.

### Proved Results vs. Open Boundary (Positioned Against Prior Literature)

Prior **Proposal #2935** (Zhang–Cui) established the first two-sided asymptotic rate bounds for PC-90317,
$$
\frac{8G}{\pi} \approx 2.332487\ldots \le \liminf_{k\to\infty}\frac{\log(1/\varepsilon_k)}{k} \le \limsup_{k\to\infty}\frac{\log(1/\varepsilon_k)}{k} \le \frac{\pi^3}{2G} \approx 16.925459\ldots,
$$
where $G = \sum_{j\ge 0}(-1)^j/(2j+1)^2$ is Catalan's constant (already excluding both $\pi/2$ and $+\infty$). Subsequently, accepted submission **#3366** (Zhang–Cui, using a gradient area obstruction) lowered the universal upper rate to $2\sqrt{2}\pi \approx 8.885765\ldots$ ($\varepsilon_k \ge e^{-2\sqrt{2}\pi k}/(4e)$ for all $k \ge 1$). Within this context, the distinctive, verified contributions of this submission are:

- **Proved (Theorem 1 — $9k$ Dimension Reduction):** For any admissible $(N, H, \varepsilon)$ with $\varepsilon < 1/10$, there exists an explicit subspace $W \subset \mathbb{C}^N$ of dimension $k < N' \le 9k$ such that the compressed range-one Hamiltonian $H_W(x) = \Pi_W H(x) \Pi_W$ satisfies $c(P_W) = 1$ and $\varepsilon_W \le \varepsilon + \left(\frac{34}{9}\varepsilon\right)^2$. *(Note: Community Review `#3361` introduced an alternative four-sample compression on $\{0,1/2\}^2$ yielding a sharper orbital bound $N' \le 4k$ with error $\varepsilon_W \le 5\varepsilon$.)*
- **Proved (Theorem 2 — Elementary Strict Positivity):** $\varepsilon_k > 0$ for every integer $k \ge 1$, proved self-containedly with $N$ unrestricted via $9k$ compression, compactness, $\Lambda^k P$, Gauss's Lemma in $\mathbb{C}[z_1, z_2]$, and Stokes' theorem. *(Positive explicit upper bounds in `#2935`/`#3366` also imply $\varepsilon_k > 0$.)*
- **Proved (Theorem 3 — Monotonicity):** $\varepsilon_{k+1} \le \varepsilon_k$ for all $k \ge 1$. *(Revision notice: Following Community Review `#3361`, our earlier smooth Theorem 3(b), reversed folding rate claim, and claim of needing $N/k \to \infty$ are retracted; see §4.)*
- **Proved (Theorem 4 — Independent LLL Constructive Bound):** Discretizing the continuum Lowest Landau Level (LLL) projection on $L\times L$ supercells with pixel mesh $M = \max(20, 2L)$ ($N = L^2 M^2$) and flat-band padding $L = \lfloor \sqrt{k}\rfloor$ yields
  $$
  \liminf_{k\to\infty} \frac{\log(1/\varepsilon_k)}{k} \ge \frac{\pi}{2} \approx 1.5707963267948966.
  $$
  This rate $\pi/2$ is weaker than `#2935`'s cosine-product lower rate $8G/\pi \approx 2.332487\ldots$, while providing an explicit magnetic-supercell construction with proved Poincaré pixel and Poisson-Schur constants.
- **Proved (Theorem 5 — Periodic Magnetic Action and Convex-Tile Bounds):** Constant magnetic field $B \equiv 2\pi k$ almost everywhere maximizes the essential horizontal/vertical Agmon crossing action across all periodic $B(x,y)\ge 0$ of flux $2\pi k$ per cell ($\le \frac{\pi}{2}k$; no general PC-90317 spectral ceiling follows from this functional). For any unit-area lattice and convex fundamental tile, Steiner + isoperimetric area bounds give $d_{\min}^2 \le 4/\pi < 1.274$, Voronoi search yields $1.000000$ at the square lattice, and `#3361` establishes the sharp bound $d_{\min} \le 1$ ($d_{\min}^2 \le 1$) with equality uniquely for the unit square aligned with the chosen unit lattice basis.
- **Proved & Zero-Float Certified (Theorem 6 — Small-$k$ Concrete Bounds):** Explicit rational range-1 witnesses certify $\varepsilon_1 \le \frac{514}{100000} = 0.00514$ ($N=2$, $\log(1/\varepsilon_1) \ge 5.2707$) and $\varepsilon_2 \le \frac{19}{1000000} = 1.9\times 10^{-5}$ ($N=4$, $\frac{1}{2}\log(1/\varepsilon_2) \ge 5.4355$), verified over all of $\mathbb{T}^2$ and $[0,1]\times\mathbb{T}^2$ via pure-integer 2D/3D Bernstein subdivision in [`verify.py`](file:./verify.py). Community Review `#3361` independently verified these matrices via `python-flint` and tightened their specific-witness error enclosures to $0.0051319010 < \delta_1 < 0.0051319011$ and $0.000018169243 < \delta_2 < 0.000018169244$ (only the right endpoints bound $\varepsilon_1, \varepsilon_2$ from above).
- **Open Part:** With `#2935` and `#3366`, the asymptotic rates are constrained to
  $$
  \frac{8G}{\pi} \approx 2.332487\ldots \le \liminf_{k\to\infty}\frac{\log(1/\varepsilon_k)}{k} \le \limsup_{k\to\infty}\frac{\log(1/\varepsilon_k)}{k} \le 2\sqrt{2}\pi \approx 8.885765\ldots,
  $$
  while determining the exact values of $\liminf$ and $\limsup$ and whether they coincide remains open.

---

## 2. Theorem 1: $9k$-Orbital Dimension Reduction

Let $D_3(t) = \frac{1}{3}(1 + e^{2\pi i t} + e^{-2\pi i t}) = \frac{1}{3}(1 + 2\cos(2\pi t))$ for $t \in \mathbb{R}/\mathbb{Z}$, and define the 2D interpolation kernel and $3\times 3$ sampling grid
$$
K_3(x_1, x_2) = D_3(x_1) D_3(x_2), \qquad G_3 = \{0, 1/3, 2/3\}^2.
$$

**Lemma 1.1 (Exact trigonometric interpolation and $\ell_1$-norm).**
For any range-1 trigonometric polynomial $f(x) = \sum_{a,b=-1}^1 c_{ab} e^{2\pi i(a x_1 + b x_2)}$, we have the exact identity $f(x) = \sum_{y \in G_3} K_3(x - y) f(y)$ for all $x \in \mathbb{T}^2$. Furthermore,
$$
\max_{x \in \mathbb{T}^2} \sum_{y \in G_3} |K_3(x - y)| = \left(\frac{5}{3}\right)^2 = \frac{25}{9}.
$$

*Proof.* For $m \in \{-2, -1, 0, 1, 2\}$, $\sum_{y \in \{0,1/3,2/3\}} e^{2\pi i m y} = 3 \delta_{m,0}$. Expanding $D_3(t - y) = \frac{1}{3}\sum_{r=-1}^1 e^{2\pi i r(t-y)}$, for $s \in \{-1, 0, 1\}$ we obtain
$$
\sum_{y \in \{0, 1/3, 2/3\}} D_3(t - y) e^{2\pi i s y} = \frac{1}{3} \sum_{r=-1}^1 e^{2\pi i r t} \sum_{y \in \{0,1/3,2/3\}} e^{2\pi i(s - r) y} = e^{2\pi i s t},
$$
because $|s - r| \le 2$. Taking products over $x_1, x_2$ proves exact reproduction on $G_3$.

For the $\ell_1$-norm, $D_3$ is $1/3$-periodic up to shifts and $D_3(t) + D_3(t-1/3) + D_3(t-2/3) \equiv 1$ (take $s=0$). On $t \in [0, 1/3]$, $D_3(t) \ge 0$, $D_3(t-1/3) \ge 0$, and $D_3(t-2/3) = \frac{1 + 2\cos(2\pi(t-2/3))}{3} \le 0$ (since $2\pi(t-2/3) \in [-4\pi/3, -2\pi/3]$). Hence on $t \in [0, 1/3]$,
$$
\sum_{y \in \{0,1/3,2/3\}} |D_3(t - y)| = 1 - 2 D_3(t - 2/3) = \frac{1}{3} - \frac{4}{3}\cos\!\big(2\pi(t - 2/3)\big) \le \frac{5}{3},
$$
with equality at $t = 1/6$ ($D_3(1/6)=D_3(-1/6)=2/3$, $D_3(-1/2)=-1/3$). Squaring for 2D yields $\frac{25}{9}$. $\square$

**Theorem 1 ($9k$ Compression).** *Let $(N, H, \varepsilon)$ be admissible for rank $k$ with $c(P) = 1$ and $\varepsilon < 1/10$. Define*
$$
W = \sum_{y \in G_3} \operatorname{ran} P(y) \subset \mathbb{C}^N,
$$
*with orthogonal projection $\Pi_W$. Then $k < N' := \dim W \le 9k$, the range-one compressed Hamiltonian $H_W(x) = \Pi_W H(x) \Pi_W \in \mathcal{L}(W)$ has upper projection $P_W = 1_{(1/2,\infty)}(H_W)$ satisfying $c(P_W) = 1$, and its spectral error satisfies $\varepsilon_W \le \varepsilon + \left(\frac{34}{9}\varepsilon\right)^2$.*

*Proof.* Write $H(x) = P(x) + \Delta(x)$ with $\|\Delta(x)\|_{\mathrm{op}} \le \varepsilon$ at every $x \in \mathbb{T}^2$. Clearly $\dim W \le \sum_{y \in G_3} \operatorname{rank} P(y) = 9k$. At each $y \in G_3$, $(I - \Pi_W) P(y) = 0$, so $\|(I - \Pi_W) H(y)\|_{\mathrm{op}} = \|(I - \Pi_W)\Delta(y)\|_{\mathrm{op}} \le \varepsilon$. By Lemma 1.1,
$$
\|(I - \Pi_W) H(x)\|_{\mathrm{op}} = \left\|\sum_{y \in G_3} K_3(x - y) (I - \Pi_W) H(y)\right\|_{\mathrm{op}} \le \frac{25}{9}\varepsilon \qquad \forall x \in \mathbb{T}^2,
$$
and therefore
$$
\|(I - \Pi_W) P(x)\|_{\mathrm{op}} \le \|(I - \Pi_W) H(x)\|_{\mathrm{op}} + \|(I - \Pi_W) \Delta(x)\|_{\mathrm{op}} \le \frac{34}{9}\varepsilon =: \eta.
$$
For $\varepsilon < 1/10$, we have $\eta < \frac{34}{90} < 0.378$ and $\varepsilon + \eta^2 < 0.243 < 1/2$.

Consider $\Pi_W P(x) \Pi_W$ restricted to $W$. Its nonzero eigenvalues coincide with those of $P(x) \Pi_W P(x)$. For any unit vector $v \in \operatorname{ran} P(x)$, $\langle v, \Pi_W v\rangle = 1 - \|(I-\Pi_W)v\|^2 \ge 1 - \eta^2$, so $P(x) \Pi_W P(x)$ has $k$ eigenvalues in $[1 - \eta^2, 1]$ and $N - k$ eigenvalues equal to $0$. Thus $\Pi_W P(x) \Pi_W$ on $W$ has $k$ eigenvalues in $[1 - \eta^2, 1]$ and $N' - k$ eigenvalues equal to $0$. By Weyl's inequality, adding $\Pi_W \Delta(x) \Pi_W$ (of norm $\le \varepsilon$) shows $H_W(x)$ has $N' - k$ eigenvalues in $[-\varepsilon, \varepsilon]$ and $k$ eigenvalues in $[1 - \eta^2 - \varepsilon, 1 + \varepsilon]$, establishing $\varepsilon_W \le \varepsilon + \eta^2 < 1/4$. Note this also forces $N' > k$: if $N' = k$, then $P_W(x) = \Pi_W$ would be constant with $c(P_W) = 0$, contradicting the next paragraph.

Finally, to show $c(P_W) = 1$, consider the linear homotopy $A_\tau(x) = (1 - \tau) P(x) + \tau \Pi_W P(x) \Pi_W$ on $\mathbb{C}^N$ for $\tau \in [0, 1]$. Taking the singular value decomposition of $\Pi_W P(x) : \operatorname{ran} P(x) \to \operatorname{ran} \Pi_W$ (with singular values $c_j = \cos\theta_j \in [0,1]$, $s_j = \sin\theta_j \le \eta$) splits $\mathbb{C}^N$ into $1\times 1$ common eigenspaces (where $P \in \{0,1\}$, $\Pi_W \in \{0,1\}$, excluding $(P=1,\Pi_W=0)$ since $\eta < 1$) and $2\times 2$ blocks spanned by right/left singular pair components where
$$
P = \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix}, \qquad \Pi_W = \begin{pmatrix} c^2 & c s \\ c s & s^2 \end{pmatrix}, \qquad s = \sin\theta \le \eta.
$$
On each $2\times 2$ block, $M(\tau) := (1-\tau) P + \tau \Pi_W P \Pi_W = \begin{pmatrix} 1-\tau+\tau c^4 & \tau c^3 s \\ \tau c^3 s & \tau c^2 s^2 \end{pmatrix}$ has $\operatorname{tr} M(\tau) = 1 - \tau s^2$, $\det M(\tau) = \tau(1-\tau) c^2 s^2 \ge 0$, and Rayleigh quotient $\langle u, M(\tau) u\rangle = c^2$ at $u = (c, s)^T$. Hence its larger eigenvalue satisfies $\lambda_+(\tau) \ge c^2 = 1 - s^2 \ge 1 - \eta^2$, while $\lambda_-(\tau) = \det M(\tau)/\lambda_+(\tau) \le \tau(1-\tau)s^2 \le \frac{1}{4}\eta^2$. Perturbing $A_\tau(x)$ by $\Delta_\tau(x) = (1-\tau)\Delta(x) + \tau \Pi_W \Delta(x) \Pi_W$ ($\|\Delta_\tau\|_{\mathrm{op}} \le \varepsilon$) places the spectrum of $H_\tau(x) = (1-\tau)H(x) + \tau (H_W(x) \oplus 0_{W^\perp})$ inside
$$
[-\varepsilon,\; \varepsilon + \tfrac{1}{4}\eta^2] \cup [1 - \eta^2 - \varepsilon,\; 1 + \varepsilon].
$$
For $\varepsilon < 1/10$, $\varepsilon + \frac{1}{4}\eta^2 < \frac{1099}{8100} < \frac{1}{2} < \frac{3067}{4050} < 1 - \eta^2 - \varepsilon$, so the spectral gap around $1/2$ remains open along $\tau \in [0, 1]$, implying $c(P_W) = c(P_W \oplus 0_{W^\perp}) = c(P) = 1$. $\square$

*(Remark on orbital compression, `#3361`:)* Taking the four-sample grid $\{0, 1/2\}^2$ instead of $G_3$ yields $N' \le 4k$ with $\|(I-\Pi)P(x)\|_{\mathrm{op}}^2 \le 8\varepsilon$ and error $\le 5\varepsilon$ after adding a shift $4\varepsilon I_W$ (`#3361`), trading Theorem 1's near-unit $\varepsilon + O(\varepsilon^2)$ bound for the sharper $4k$ dimension bound.

---

## 3. Theorem 2: Strict Positivity ($\varepsilon_k > 0$ for all $k \ge 1$)

*(Background context: Ref. [1] and [2] establish algebraic/analytic obstructions to exactly flat compactly supported Chern bands; we give a completely self-contained elementary proof valid for unrestricted orbital rank $N > k$.)*

**Theorem 2.** *For every integer $k \ge 1$, $\varepsilon_k > 0$.*

*Proof.* Suppose toward a contradiction that $\varepsilon_k = 0$ for some $k \ge 1$. Then there exists a sequence of admissible triples $(N_m, H^{(m)}, \varepsilon^{(m)})$ with $c(P^{(m)}) = 1$ and $\varepsilon^{(m)} \to 0$. For all sufficiently large $m$ with $\varepsilon^{(m)} < 1/10$, Theorem 1 yields compressed range-one Hamiltonians $H_W^{(m)}$ of size $N'_m \in \{k+1, \dots, 9k\}$ with $c(P_W^{(m)}) = 1$ and error $\tilde{\varepsilon}^{(m)} \le \varepsilon^{(m)} + (34\varepsilon^{(m)}/9)^2 \to 0$.

By the pigeonhole principle, some fixed $N' \in \{k+1, \dots, 9k\}$ occurs infinitely often; pass to that subsequence. For each Fourier mode $(a,b) \in \{-1,0,1\}^2$, Parseval's identity gives $\sum_{a,b} \|(H_W^{(m)})_{ab}\|_F^2 = \int_{\mathbb{T}^2} \|H_W^{(m)}(x)\|_F^2 d^2x \le N' (1 + \tilde{\varepsilon}^{(m)})^2 \le 4 N'$. Passing to a convergent subsequence in the finite-dimensional coefficient space $\mathbb{C}^{9\times (N')^2}$, $H_W^{(m)}$ converges uniformly on $\mathbb{T}^2$ to a range-one Hermitian Bloch matrix $H^\star(x) \in M_{N'}(\mathbb{C})$. By continuity of eigenvalues, $\operatorname{spec}(H^\star(x)) \subset \{0, 1\}$ with multiplicity $(N'-k, k)$ everywhere on $\mathbb{T}^2$, so $P^\star(x) := H^\star(x)$ is an everywhere rank-$k$ orthogonal projection, and by norm continuity of the Riesz projection around $1/2$, $c(P^\star) = \lim_{m\to\infty} c(P_W^{(m)}) = 1$.

Substitute $z_1 = e^{2\pi i x_1}, z_2 = e^{2\pi i x_2}$, writing $P^\star(x) = Q(z_1, z_2) \in M_{N'}(\mathbb{C}[z_1^{\pm 1}, z_2^{\pm 1}])$. Since $Q(z_1,z_2)^2 = Q(z_1,z_2)$ holds on all of $\mathbb{T}^2$, uniqueness of Fourier expansions implies $Q^2 = Q$ identically as a Laurent polynomial matrix, with $\operatorname{tr} Q = k$.

Consider the $k$-th exterior power $\tilde{Q} = \Lambda^k Q \in M_M(\mathbb{C}[z_1^{\pm 1}, z_2^{\pm 1}])$, where $M = \binom{N'}{k}$. Each entry of $\tilde{Q}$ is a $k\times k$ minor of $Q$, hence a Laurent polynomial. At every $x \in \mathbb{T}^2$, $\tilde{Q}(x) = \Lambda^k P^\star(x)$ is the rank-one orthogonal projection onto $\det(\operatorname{ran} P^\star(x))$. Using any local smooth orthonormal frame $U(x) = [u_1(x), \dots, u_k(x)]$ ($P^\star = U U^*$, $U^* U = I_k$), direct differentiation gives
$$
\operatorname{tr}\!\big(P^\star [\partial_1 P^\star, \partial_2 P^\star]\big) = \partial_1 \operatorname{tr}(U^* \partial_2 U) - \partial_2 \operatorname{tr}(U^* \partial_1 U).
$$
Meanwhile $w(x) = u_1(x) \wedge \cdots \wedge u_k(x)$ is a local unit vector spanning $\operatorname{ran}\tilde{Q}(x)$, satisfying $\langle w, \partial_a w\rangle = \sum_{j=1}^k \langle u_j, \partial_a u_j\rangle = \operatorname{tr}(U^* \partial_a U)$ by orthonormality. Thus the Berry curvature 2-forms of $P^\star$ and $\tilde{Q}$ coincide pointwise on $\mathbb{T}^2$, giving $c(\tilde{Q}) = c(P^\star) = 1$.

Now view $\tilde{Q}$ over the fraction field $\mathbb{C}(z_1, z_2)$. Since $\tilde{Q}^2 = \tilde{Q}$ and $\operatorname{tr}\tilde{Q} = 1$ in characteristic $0$, $\tilde{Q}$ has rank $1$ over $\mathbb{C}(z_1, z_2)$. Pick any nonzero column $v$ of $\tilde{Q}$, multiply by $z_1^r z_2^r$ ($r$ sufficiently large) to obtain a nonzero vector in $\mathbb{C}[z_1, z_2]^M$, and divide out $g = \gcd(v_1, \dots, v_M)$ in the unique factorization domain $\mathbb{C}[z_1, z_2]$ (Gauss's Lemma) to obtain a primitive polynomial vector $u \in \mathbb{C}[z_1, z_2]^M$ with $\gcd(u_1,\dots,u_M) = 1$. Because $\operatorname{rank}\tilde{Q} = 1$ over $\mathbb{C}(z_1, z_2)$, we can write $\tilde{Q} = u \tilde{w}^T$ for some $\tilde{w} \in \mathbb{C}(z_1, z_2)^M$. Choosing $K \ge 0$ so that $z_1^K z_2^K \tilde{Q}_{ij} \in \mathbb{C}[z_1, z_2]$ for all $i,j$, and writing $z_1^K z_2^K \tilde{w}_j = a_j / b_j$ in lowest terms in $\mathbb{C}[z_1, z_2]$, the relation $u_i a_j / b_j = z_1^K z_2^K \tilde{Q}_{ij} \in \mathbb{C}[z_1, z_2]$ implies $b_j \mid u_i$ for every $i$. Since $\gcd(u_1, \dots, u_M) = 1$, each $b_j \in \mathbb{C}^\times$, so $\tilde{w} \in \mathbb{C}[z_1^{\pm 1}, z_2^{\pm 1}]^M$.

Finally, $1 = \operatorname{tr}\tilde{Q} = \tilde{w}^T u = \sum_{i=1}^M \tilde{w}_i(z) u_i(z)$ identically in $\mathbb{C}[z_1^{\pm 1}, z_2^{\pm 1}]$. Consequently, $u(x)$ never vanishes on $\mathbb{T}^2$, so $\hat{u}(x) := u(e^{2\pi i x_1}, e^{2\pi i x_2}) / \|u(e^{2\pi i x_1}, e^{2\pi i x_2})\|_2$ is a globally smooth periodic unit vector spanning $\operatorname{ran}\tilde{Q}(x)$ over $\mathbb{T}^2$. By Stokes' theorem,
$$
c(\tilde{Q}) = \frac{1}{2\pi i}\int_{\mathbb{T}^2} \big(\partial_1\langle \hat{u}, \partial_2\hat{u}\rangle - \partial_2\langle \hat{u}, \partial_1\hat{u}\rangle\big)\, d^2x = 0,
$$
contradicting $c(\tilde{Q}) = 1$. Hence $\varepsilon_k > 0$. $\square$

---

## 4. Theorem 3: Monotonicity and Remarks on Supercell Folding

**Theorem 3.** *For every $k \ge 1$, $\varepsilon_{k+1} \le \varepsilon_k$.*

*Proof.* Given any admissible $(N, H, \varepsilon)$ for rank $k$, form $\tilde{H}(x) = H(x) \oplus (1) \in \mathbb{C}^{(N+1)\times(N+1)}$ by adding a constant orbital in $H_{00}$ of eigenvalue $1$. Clearly $\tilde{H}$ is range-1, $\tilde{N} = N+1 > k+1$, it has $k+1$ eigenvalues in $[1-\varepsilon, 1+\varepsilon]$ and $N-k$ in $[-\varepsilon, \varepsilon]$, and $\tilde{P}(x) = P(x) \oplus (1)$. Since $\partial_j (1) = 0$, $c(\tilde{P}) = c(P) = 1$. Taking the infimum over $(N, H)$ gives $\varepsilon_{k+1} \le \varepsilon_k$. $\square$

### Revision Notice: Retraction of Smooth Theorem 3(b) and Folding-Rate Claim

Following Community Review `#3361`, we explicitly **retract** our earlier Theorem 3(b) (both for smooth non-analytic projections and as a general folding rate limit) as well as the claim in §5 that growing $N/k \to \infty$ is needed for an exponential flattening rate:

1. **Direction of inequality & invariance under folding:** Let $\delta_R$ denote the actual worst spectral error of a range-$(R,R)$ model $H_R$ on $N_0$ orbitals, and let $\delta_{\mathrm{fold}}$ be the error of its $R\times R$ supercell folding ($k = R^2$, $N = N_0 R^2$). By direct sum over the $R^2$ inverse branches on $\mathbb{T}^2$, $\delta_{\mathrm{fold}} = \delta_R$. Moreover, an exponential *upper* bound $\delta_R \le C e^{-c_0 R}$ gives a *lower* bound $\frac{\log(1/\delta_R)}{k} \ge \frac{c_0 R - O(1)}{R^2} \to 0$, not an upper bound on $\log(1/\delta_R)/k$. Showing $\frac{\log(1/\delta_R)}{k} \to 0$ requires a *lower* bound on $\delta_R$ (such as $\delta_R \gtrsim e^{-c_1 R}$).
2. **Failure of exponential decay for smooth non-analytic projections (`#3361`):** For square Fourier truncations $H_R$ of a fixed smooth rank-1 Chern-1 projection $P_0$ on $N_0$ orbitals, Parseval's identity gives $\sum_{\|a\|_\infty > R} \|(\widehat{P}_0)_a\|_F^2 = 1 - \int_{\mathbb{T}^2} \operatorname{tr}(H_R^2)\, d^2x \le 2\delta_R$ for large $R$, so exponential decay of $\delta_R$ forces exponential decay of Fourier coefficients and hence **real-analyticity** of $P_0$. As `#3361` constructed explicitly, tensoring the normalized two-band QWZ projection with $v(x_1) v(x_1)^T$, where $v = (\cos f, \sin f)$ and $f(x_1)$ is a nonzero smooth periodic bump supported on a proper subinterval with $0 \le f < 1/4$, preserves rank $1$ and $c = 1$, yet partial trace recovers $vv^T$, which is non-analytic and therefore violates any $\delta_R \le C e^{-c_0 R}$ bound.
3. **Analytic case & QWZ benchmark:** When $P_0$ is real-analytic, Fourier truncation and $R\times R$ supercell folding do yield a range-1 model with $k = R^2$, $N = N_0 R^2$, $c = 1$, and upper bound $\delta_R \le C e^{-c_0 R}$ (one-sided only, giving $\liminf \ge 0$). For the specific QWZ projection truncated and folded numerically in [`independent_check.py`](file:./independent_check.py), `#3361` proved the missing lower bound: along $x_2 = 1/2$ with $z = e^{2\pi i x_1}$, $(\hat{d}_3 + i\hat{d}_1)^2 = (2 - z)/(2 - z^{-1})$ has $(-2R-1)$-th Laurent coefficient $\frac{3}{4} 2^{-2R-1}$, implying $\|P_0 - H_R\|_\infty \gtrsim 2^{-2R}$ and, via uniform Lipschitz continuity of the projection, a Parseval lower bound $\delta_R \gtrsim 2^{-8R}$. Thus that specific QWZ family satisfies $\frac{\log(1/\delta_R)}{k} = O(R^{-1}) \to 0$.
4. **Bounded $N/k$ sufficiency:** Combining Theorem 1 ($N/k \le 9$) with Theorem 4 (or `#3361`'s four-sample compression with $N/k \le 4$ and error $\le 5\varepsilon$, or `#2935`) already yields range-one families achieving exponential flattening $\varepsilon \le C e^{-c k}$ with bounded orbital-per-flux ratio $N/k \le 9$ (respectively $\le 4$). Hence $N/k \to \infty$ is not necessary for linear exponential flattening in $k$.

---

## 5. Theorem 4: Constructive LLL Supercell Bound ($\liminf_{k\to\infty}\frac{\log(1/\varepsilon_k)}{k} \ge \frac{\pi}{2}$)

To obtain an explicit constructive lower bound $\varepsilon_k \le e^{-\frac{\pi}{2}k + o(k)}$, we discretize the continuum Lowest Landau Level (LLL) projection on an $L\times L$ magnetic supercell with mesh resolution $h = 1/M$. *(As noted in §4, the LLL supercell construction naturally uses $N/k = M^2 \sim 4k$, though Theorem 1 or `#3361` can subsequently compress any such admissible model to bounded $N/k$ at the cost of a slightly weaker error bound.)*

### 5.1 Continuum LLL Kernel and Exact Chern Number $+1$

Define the symmetric-gauge continuum LLL projection kernel at magnetic flux $2\pi$ per unit area ($B = 2\pi$) on $L^2(\mathbb{R}^2)$:
$$
K(r, r') = \exp\!\left(-\frac{\pi}{2}|r - r'|^2 + i\pi(x' y - y' x)\right), \qquad r=(x,y),\; r'=(x',y'),
$$
and the corresponding integral operator $(P_{\mathrm{LLL}} f)(r) = \int_{\mathbb{R}^2} K(r, r') f(r')\, d^2r'$.

**Lemma 5.1 (Idempotency and magnetic translation symmetry).** *$P_{\mathrm{LLL}}^* = P_{\mathrm{LLL}} = P_{\mathrm{LLL}}^2$, and $P_{\mathrm{LLL}}$ commutes with the magnetic translations $(T_a f)(r) := e^{i\pi(a_x y - a_y x)} f(r - a)$ for every $a \in \mathbb{R}^2$. On integer shifts $a, b \in \mathbb{Z}^2$, $T_a T_b = (-1)^{a_x b_y - a_y b_x} T_{a+b}$; in particular, $T_{(L,0)}$ and $T_{(0,L)}$ commute for every integer $L \ge 1$, and $T_{(L,0)}^a T_{(0,L)}^b = (-1)^{a b L^2} T_{(aL, bL)}$.*

*Proof.* Hermiticity $K(r, r')^* = K(r', r)$ is immediate. Writing $r'' = \frac{r+r'}{2} + (s, t)$, the exponent of $K(r, r'') K(r'', r')$ simplifies identically to $-\frac{\pi}{4}|r-r'|^2 + i\pi(x' y - y' x) - \pi(s^2+t^2) + i\pi((y-y')s + (x'-x)t)$, whose Gaussian integral over $(s,t) \in \mathbb{R}^2$ evaluates to $K(r, r')$. For $T_a P_{\mathrm{LLL}} T_a^*$, the phase $a_x y - a_y x + (x'-a_x)(y-a_y) - (y'-a_y)(x-a_x) - (a_x y' - a_y x')$ cancels all $a$-terms identically to $x' y - y' x$. Finally,
$$
(T_a T_b f)(r) = e^{i\pi(a_x y - a_y x)} e^{i\pi(b_x(y-a_y) - b_y(x-a_x))} f(r-a-b) = e^{i\pi(a_x b_y - a_y b_x)} (T_{a+b} f)(r).
$$
For $a, b \in \mathbb{Z}^2$, $e^{i\pi(a_x b_y - a_y b_x)} = (-1)^{a_x b_y - a_y b_x} = e^{-i\pi(a_x b_y - a_y b_x)}$, so $T_a$ and $T_b$ commute, while $T_{(L,0)}^a T_{(0,L)}^b = (-1)^{a b L^2} T_{(aL, bL)}$. $\square$

**Lemma 5.2 (Continuum LLL Chern number $= +1$).** *Under the Bloch transform diagonalizing $U_1 = T_{(1,0)}$ and $U_2 = T_{(0,1)}$ with eigenvalues $e^{-2\pi i k_1}, e^{-2\pi i k_2}$ ($k \in \mathbb{T}^2$), $P_{\mathrm{LLL}}$ decomposes into rank-one fibers $P_{\mathrm{LLL}}(k)$ with $c(P_{\mathrm{LLL}}) = +1$.*

*Proof.* Passing to Landau gauge via the unitary multiplication $f_{\mathrm{Lan}}(x, y) = e^{i\pi x y} f(x, y)$, the translations become $(U_1^{\mathrm{Lan}} g)(x,y) = e^{2\pi i y} g(x-1, y)$ and $(U_2^{\mathrm{Lan}} g)(x,y) = g(x, y-1)$, while the kernel satisfies $(\partial_x + i\partial_y + 2\pi x) K_{\mathrm{Lan}}(\cdot, r') = 0$. For $k = (k_1, k_2) \in \mathbb{R}^2$, consider the Zak-Landau theta series
$$
\Psi_k(x, y) = \sum_{m \in \mathbb{Z}} e^{2\pi i k_1 m} e^{-\pi(x - k_2 - m)^2 + 2\pi i (k_2 + m) y}.
$$
Direct termwise verification gives $(\partial_x + i\partial_y + 2\pi x)\Psi_k = 0$ (so $\Psi_k$ lies in the LLL eigenspace), $U_1^{\mathrm{Lan}}\Psi_k = e^{-2\pi i k_1}\Psi_k$ (shifting $m \mapsto m-1$), and $U_2^{\mathrm{Lan}}\Psi_k = e^{-2\pi i k_2}\Psi_k$. By Parseval in $y$ over $[0,1]$,
$$
\|\Psi_k\|_{L^2([0,1]^2)}^2 = \sum_{m \in \mathbb{Z}} \int_0^1 e^{-2\pi(x - k_2 - m)^2}\, dx = \int_{-\infty}^\infty e^{-2\pi u^2}\, du = \frac{1}{\sqrt{2}} > 0
$$
is constant and never vanishes. Setting $\hat{\Psi}_k = 2^{1/4} \Psi_k$, we have the exact global transition identities $\hat{\Psi}_{(k_1+1, k_2)} = \hat{\Psi}_{(k_1, k_2)}$ and $\hat{\Psi}_{(k_1, k_2+1)} = e^{-2\pi i k_1} \hat{\Psi}_{(k_1, k_2)}$ (shifting $m \mapsto m-1$). Applying Stokes' theorem to $c(P_{\mathrm{LLL}}) = \frac{1}{2\pi i}\int_{[0,1]^2} (\partial_1 \langle \hat{\Psi}_k, \partial_2\hat{\Psi}_k\rangle - \partial_2 \langle \hat{\Psi}_k, \partial_1\hat{\Psi}_k\rangle) d^2k$ yields
$$
c(P_{\mathrm{LLL}}) = -\frac{1}{2\pi i} \int_0^1 \big[\langle \hat{\Psi}_k, \partial_1 \hat{\Psi}_k\rangle\big]_{k_2=0}^{k_2=1}\, dk_1 = -\frac{1}{2\pi i} (-2\pi i) = +1. \quad \square
$$

### 5.2 Discretization to $\frac{1}{M}\mathbb{Z}^2$ with $M_0 = 20$

Fix $M \in \mathbb{Z}_{\ge 1}$, $h = 1/M$, and define the shifted lattice $\Lambda_M = \{ r_\alpha = (\frac{j_x + 1/2}{M}, \frac{j_y + 1/2}{M}) : j \in \mathbb{Z}^2 \}$. Define the discrete midpoint operator $P_{1, M}$ on $\ell^2(\Lambda_M)$ by $(P_{1, M})_{\alpha\beta} = h^2 K(r_\alpha, r_\beta)$, and its $1\times 1$-cell Bloch transform $P_{1,M}(x)$ ($N_1 = M^2$).

**Lemma 5.3 (Poincaré pixel defect and midpoint quadrature bound for $M \ge 20$).**
*For every $M \ge 20$, $1_{(1/2,\infty)}(P_{1,M}(x))$ is a smooth rank-one projection on $\mathbb{T}^2$ with $c(1_{(1/2,\infty)}(P_{1,M})) = +1$.*

*Proof.* Define the pixel orthonormal system $\{\phi_\alpha\}_{\alpha \in \Lambda_M}$ in $L^2(\mathbb{R}^2)$ by $\phi_\alpha(r) = M e^{i\pi(x_\alpha y - y_\alpha x)} \mathbf{1}_{S_\alpha}(r)$, where $S_\alpha = r_\alpha + [-h/2, h/2]^2$, and let $\Pi_M = \sum_{\alpha \in \Lambda_M} |\phi_\alpha\rangle\langle \phi_\alpha|$. Because $T_{(1,0)} \phi_\alpha = e^{i\pi y_\alpha}\phi_{\alpha+(1,0)}$ and $T_{(0,1)} \phi_\alpha = e^{-i\pi x_\alpha}\phi_{\alpha+(0,1)}$, $\Pi_M$ commutes with $(T_{(1,0)}, T_{(0,1)})$ and maps $\ell^2(\Lambda_M)$ unitarily onto $\mathcal{H}_M = \operatorname{ran}\Pi_M$ with identical Bloch decomposition.

1. *Poincaré bound on $\|(I - \Pi_M) P_{\mathrm{LLL}}\|_{\mathrm{op}}$.* For any $f \in \operatorname{ran} P_{\mathrm{LLL}}$, $(\Pi_x + i\Pi_y) f = 0$ where $\Pi_x = -i(\partial_x + i\pi y)$ and $\Pi_y = -i(\partial_y - i\pi x)$ satisfy $[\Pi_x, \Pi_y] = 2\pi i$, so $\|\Pi_x f\|^2 + \|\Pi_y f\|^2 = \langle f, (\Pi_x - i\Pi_y)(\Pi_x + i\Pi_y) f\rangle + 2\pi \|f\|^2 = 2\pi \|f\|^2$. On each pixel $S_\alpha$, setting $g_\alpha(r) = e^{-i\pi(x_\alpha y - y_\alpha x)} f(r)$ removes the pixel-averaged projection, and the Neumann Poincaré constant on a square $[-h/2,h/2]^2$ is $h^2/\pi^2$:
$$
\|(I - \Pi_M) f\|_{L^2(S_\alpha)}^2 \le \frac{h^2}{\pi^2} \int_{S_\alpha} \big(|i\Pi_x f - i\pi(y - y_\alpha)f|^2 + |i\Pi_y f + i\pi(x - x_\alpha)f|^2\big)\, d^2r.
$$
Since $(x - x_\alpha)^2 + (y - y_\alpha)^2 \le h^2/2$ on $S_\alpha$, summing over $\alpha$ and applying Minkowski's inequality gives
$$
\|(I - \Pi_M) P_{\mathrm{LLL}}\|_{\mathrm{op}}^2 \le \frac{1}{M^2 \pi^2}\left(\sqrt{2\pi} + \frac{\pi}{\sqrt{2} M}\right)^2 =: \eta_M^2.
$$
At $M \ge 20$, using exact Machin/Pell rational bounds ($\frac{333}{106} < \pi < \frac{355}{113}$, $\frac{1393}{985} < \sqrt{2} < \frac{577}{408}$), verified in [`verify.py`](file:./verify.py), we obtain $\eta_M^2 < \frac{1}{500} = 0.002$. Just as in Theorem 1 (on each rank-1 Bloch fiber $P_{\mathrm{LLL}}(k) = |v\rangle\langle v|$), the linear homotopy $(1-\tau) P_{\mathrm{LLL}}(k) + \tau (\Pi_M P_{\mathrm{LLL}} \Pi_M)(k)$ has largest eigenvalue $\ge 1 - \eta_M^2 > 0.998$ and second eigenvalue $\le \frac{1}{4}\eta_M^2 < 0.0005$ for all $\tau \in [0, 1]$. Hence $P_M^{\mathrm{pix}} := \Pi_M P_{\mathrm{LLL}} \Pi_M|_{\mathcal{H}_M}$ has spectrum in $[0, 0.0005] \cup [0.998, 1]$ and $c(1_{(1/2,\infty)}(P_M^{\mathrm{pix}})) = c(P_{\mathrm{LLL}}) = +1$.

2. *Quadrature Schur bound on $\|P_M^{\mathrm{pix}} - P_{1, M}\|_{\mathrm{op}}$.* Writing $r = r_\alpha + u$, $r' = r_\beta + v$ ($u, v \in [-h/2, h/2]^2$), $d = r_\alpha - r_\beta$, and $p \wedge q := p_x q_y - p_y q_x$, we have (using $h = 1/M$, so $M^2 = h^2 M^4$)
$$
(P_M^{\mathrm{pix}} - P_{1, M})_{\alpha\beta} = M^2 \int_{[-h/2,h/2]^4} e^{i\phi_0(\alpha,\beta)} \big(f_d(u, v) - 1\big) e^{-\frac{\pi}{2}|d|^2}\, du\, dv,
$$
where $e^{-i\pi(r_\alpha \wedge u - r_\beta \wedge v)} K(r_\alpha+u, r_\beta+v) = e^{i\phi_0} e^{-\frac{\pi}{2}|d|^2} f_d(u,v)$ with $\phi_0 = \pi(r_\beta \wedge r_\alpha)$ and exact linear phase $-i\pi\, d \wedge (u+v)$. Setting $F(s) = \exp(g(s))$ with $g(s) = -\frac{\pi}{2}|d + s(u-v)|^2 - i\pi s (d_x(u_y+v_y) - d_y(u_x+v_x)) + i\pi s^2 (v_x u_y - v_y u_x)$, symmetry of $[-h/2,h/2]^4$ under $(u,v) \mapsto (-u,-v)$ cancels odd terms, leaving $|\frac{1}{2}(F(1)+F(-1)) - F(0)| \le \frac{1}{2}\sup_{s\in[-1,1]} |F''(s)|$. On $[-1,1]$, $|u-v|\le \sqrt{2}h$, $|g'(s)| \le 2\sqrt{2}\pi h|d| + 3\pi h^2$, $|g''(s)| \le 3\pi h^2$, and $|e^{g(s)}| \le e^{-\frac{\pi}{2}\max(0, |d|-\sqrt{2}h)^2}$. Splitting the Schur sum $h^2 \sum_{d\in h\mathbb{Z}^2}$ into the $\le 25$ lattice sites with $|d| \le 2\sqrt{2}h$ and the outer region $|r| \ge \frac{3}{\sqrt{2}}h$ ($\rho = |r| - \frac{3}{\sqrt{2}}h \ge 0$) gives a closed-form polar integral in Gaussian moments $I_n = \int_0^\infty \rho^n e^{-\frac{\pi}{2}\rho^2} d\rho$, verified in pure rational arithmetic in [`verify.py`](file:./verify.py) to satisfy
$$
\|P_M^{\mathrm{pix}} - P_{1, M}\|_{\mathrm{op}} \le 0.24221 < \frac{1}{4} \qquad (\forall M \ge 20).
$$
Since $0.0005 + 0.243 < \frac{1}{2} < 0.998 - 0.243$, linear interpolation between $P_M^{\mathrm{pix}}$ and $P_{1,M}$ keeps the spectral gap around $1/2$ open, proving $c(1_{(1/2,\infty)}(P_{1,M})) = +1$ for all $M \ge 20$. $\square$

**Lemma 5.4 (Poisson-Schur idempotency bound).**
*For every $M \ge 2$,*
$$
\|P_{1, M}^2 - P_{1, M}\|_{\mathrm{op}} \le 2 \left(1 + 2\sum_{\ell=1}^\infty e^{-2\pi M^2 \ell^2}\right)^2 \sum_{n \in \mathbb{Z}^2 \setminus \{(0,0)\}} e^{-\frac{\pi}{2} M^2 |n|^2} \le 9 e^{-\frac{\pi}{2} M^2}.
$$
*Consequently, $\operatorname{dist}(\operatorname{spec}(P_{1,M}), \{0,1\}) \le 18 e^{-\frac{\pi}{2} M^2}$.*

*Proof.* Write $d = r_\beta - r_\alpha$, $m = \frac{r_\alpha+r_\beta}{2}$, $\omega = (-d_y/2, d_x/2)$, and $s = (\frac{1}{2M}, \frac{1}{2M})$. From Lemma 5.1, the $\gamma$-summand in $(P_{1,M}^2)_{\alpha\beta} = h^4 \sum_{\gamma \in s + h\mathbb{Z}^2} K(r_\alpha,\gamma) K(\gamma, r_\beta)$ equals $h^2 e^{-\frac{\pi}{4}|d|^2 + i\pi(x_\beta y_\alpha - y_\beta x_\alpha)} f(\gamma)$, where $f(\gamma) = h^2 e^{-\pi|\gamma - m|^2 + 2\pi i \langle \omega, \gamma - m\rangle}$. Applying 2D Poisson summation over $\gamma \in s + h\mathbb{Z}^2$ cancels $K(r_\alpha, r_\beta)$ at the $n = (0,0)$ frequency, leaving
$$
|(P_{1, M}^2 - P_{1, M})_{\alpha\beta}| \le h^2 \sum_{n \in \mathbb{Z}^2 \setminus \{(0,0)\}} e^{-\frac{\pi}{4}|d|^2 - \pi |\omega - n M|^2}.
$$
With $w = d/2$ and rotated $\tilde{n} = (n_y, -n_x)$, completing the square gives $\frac{\pi}{4}|d|^2 + \pi|\omega - nM|^2 = \frac{\pi}{2}|n|^2 M^2 + 2\pi|w - \frac{\tilde{n}M}{2}|^2$. Summing over $\beta \in s + h\mathbb{Z}^2$ (so $w$ has lattice step $h/2$ and $h^2 = 4(h/2)^2$) and applying 1D Poisson summation on $e^{-2\pi u^2}$ yields the stated Schur bound (numeric prefactor $\le 2 \cdot 1.001 \cdot 4.01 < 9$ for $M \ge 2$). By the quadratic spectral mapping $\lambda \mapsto \lambda^2 - \lambda$, $|\lambda^2 - \lambda| \le \delta < 1/4$ implies $\operatorname{dist}(\lambda, \{0,1\}) \le 2\delta \le 18 e^{-\frac{\pi}{2} M^2}$. $\square$

### 5.3 Supercell Folding, Range-1 Truncation, and Padding

Now fix any integer $L \ge 1$ and choose $M = \max(20, 2L)$. Regroup $\Lambda_M$ into $L\times L$ supercells of $N_0 = L^2 M^2$ sites each, using the commuting magnetic translations $U_1^{(L)} = T_{(L,0)} = U_1^L$ and $U_2^{(L)} = T_{(0,L)} = U_2^L$ (Lemma 5.1). The resulting supercell Bloch matrix $P_{L, M}(x)$ ($x \in \mathbb{T}^2$) has Fourier matrices
$$
(P_{L, M})_{ab} = h^2 (-1)^{a b L^2} \Big[e^{-\frac{\pi}{2}|r_\alpha - (r_\beta + R_{ab})|^2 + i\pi(y_\alpha (x_\beta + L a) - x_\alpha(y_\beta + L b) + L a y_\beta - L b x_\beta)}\Big]_{\alpha,\beta \in \{0,\dots,LM-1\}^2},
$$
where $R_{ab} = (L a, L b)$.

**Lemma 5.5 (Supercell invariance and Schur truncation).**
*(a) $\operatorname{spec}(P_{L,M}) = \operatorname{spec}(P_{1,M})$ (with upper multiplicity $k_0 = L^2$), and $c(1_{(1/2,\infty)}(P_{L,M})) = c(1_{(1/2,\infty)}(P_{1,M})) = +1$.*
*(b) Let $P^{\mathrm{trunc}}_{L,M}(x) = \sum_{a,b \in \{-1,0,1\}} (P_{L,M})_{ab} e^{2\pi i(a x_1 + b x_2)}$ be the range-one truncation. Then for all $L \ge 1$ and $M \ge 20$,*
$$
\|P_{L,M} - P^{\mathrm{trunc}}_{L,M}\|_{\mathrm{op}} \le \frac{4\sqrt{2}\cdot 1.001}{\pi L} e^{-\frac{\pi}{2} L^2} < \frac{1.81}{L} e^{-\frac{\pi}{2} L^2} < 0.377.
$$

*Proof.* (a) Because $P_{1,M}$ is the same operator on $\ell^2(\Lambda_M)$ whether Bloch-diagonalized over $(U_1, U_2)$ or over $(U_1^L, U_2^L)$, the supercell Bloch fiber $P_{L,M}(x)$ is the **direct image** (pushforward) under the $L^2$-to-$1$ cover $u \mapsto L u \bmod \mathbb{Z}^2$: it is unitarily equivalent to $W(x)\big(\bigoplus_{j,\ell=0}^{L-1} P_{1, M}\big(\frac{x_1+j}{L}, \frac{x_2+\ell}{L}\big)\big)W(x)^*$, where the momentum-dependent $L\times L$ Fourier/cell-offset unitary $W(x)$ leaves the spectrum unchanged and multiplies the rank by $L^2$. By averaging the $L$ cell offsets in the trace connection, each diagonal block of $W^*\partial_j W$ is a constant scalar multiple of the identity (specifically $\pm\frac{2\pi i(L-1)}{2L} I_{M^2}$ depending on Fourier exponent convention; see `#3361`), whose curl vanishes identically. Summing the pulled-back Berry curvature 2-forms $\Omega(u)\,d^2u$ over all $L^2$ tiles $[j/L,(j+1)/L]\times[\ell/L,(\ell+1)/L]$ (each scaling by $L^{-2}$) reproduces $\int_{\mathbb{T}^2} \Omega(u) d^2u = +1$.

(b) For every $\alpha, \beta \in \{0, \dots, LM-1\}^2$ we have $r_\alpha, r_\beta \in (0, L)^2$. Any omitted mode $(a,b) \notin \{-1,0,1\}^2$ satisfies either $|a| \ge 2$ or $|b| \ge 2$. In the $|a|\ge 2$ case, $|x_\alpha - (x_\beta + aL)| \ge L + h = L + \frac{1}{M}$ for every $x_\alpha, x_\beta \in \{ \frac{0.5}{M}, \dots, L - \frac{0.5}{M}\}$. Because $u \mapsto e^{-\frac{\pi}{2} u^2}$ is strictly decreasing on $[L, \infty)$, the step-$h$ Riemann tail sum starting at $L + 1/M$ ($m=0$) satisfies
$$
h \sum_{m=0}^\infty e^{-\frac{\pi}{2}(L + (m+1)h)^2} < \int_L^\infty e^{-\frac{\pi}{2} u^2}\, du \le \frac{1}{\pi L} e^{-\frac{\pi}{2} L^2}.
$$
Adding both signs ($a \ge 2$ and $a \le -2$) gives 1D tail $\le \frac{2}{\pi L} e^{-\frac{\pi}{2} L^2}$. Meanwhile the full 1D sum along the complementary coordinate equals $h \sum_{m \in \mathbb{Z}} e^{-\frac{\pi}{2}(y_\alpha - s_y - m h)^2} \le \sqrt{2}\big(1 + 2\sum_{\ell=1}^\infty e^{-2\pi M^2 \ell^2}\big) < 1.001\sqrt{2}$ by 1D Poisson summation. Summing the two union-bound events $|a| \ge 2$ and $|b| \ge 2$ gives $\|P_{L,M} - P^{\mathrm{trunc}}_{L,M}\|_{\mathrm{op}} \le 2 (1.001\sqrt{2}) \frac{2}{\pi L} e^{-\frac{\pi}{2}L^2} < \frac{1.81}{L} e^{-\frac{\pi}{2}L^2} < 0.377$ (even at $L=1$, $1.81 e^{-\pi/2} \approx 0.3763$). $\square$

**Proof of Theorem 4.** For arbitrary $k \ge 1$, set $L = \lfloor \sqrt{k}\rfloor \ge 1$ and $M = \max(20, 2L)$. By Lemmas 5.3–5.5, linear homotopy between $P_{L,M}$ and $P^{\mathrm{trunc}}_{L,M}$ keeps the spectral gap around $1/2$ open ($18 e^{-\frac{\pi}{2} M^2} + 0.377 < 0.38 < 1/2$), so $P^{\mathrm{trunc}}_{L,M}$ has range $1$, rank $k_0 = L^2$, $c = +1$, and spectral error
$$
\varepsilon_{L^2} \le 18 e^{-\frac{\pi}{2} M^2} + \frac{1.81}{L} e^{-\frac{\pi}{2} L^2} \le \frac{2}{L} e^{-\frac{\pi}{2} L^2}.
$$
By Theorem 3(a) (padding $k - L^2$ flat eigenvalues equal to $1$), for $k \ge 4$ ($L > \sqrt{k} - 1$),
$$
\varepsilon_k \le \varepsilon_{L^2} \le \frac{2}{\sqrt{k}-1} \exp\!\left(-\frac{\pi}{2}\big(k - 2\sqrt{k} + 1\big)\right) \implies \liminf_{k\to\infty} \frac{\log(1/\varepsilon_k)}{k} \ge \frac{\pi}{2}. \quad \square
$$

---

## 6. Theorem 5: Optimality Within Periodic Magnetic and Convex-Tile Classes

**Theorem 5.** *(a) Let $B(x,y) \ge 0$ be any periodic measurable magnetic field on $[0, 1]^2$ with total flux $\iint_{[0,1]^2} B(x,y)\,dx\,dy = 2\pi k$. Then the essential minimum horizontal/vertical Agmon crossing action satisfies*
$$
\frac{1}{4}\min\!\left(\operatorname*{ess\,inf}_{y \in [0,1]} \left(\int_0^1 \sqrt{B(x,y)}\, dx\right)^2,\; \operatorname*{ess\,inf}_{x \in [0,1]} \left(\int_0^1 \sqrt{B(x,y)}\, dy\right)^2\right) \le \frac{\pi}{2} k,
$$
*with equality if and only if $B(x, y) \equiv 2\pi k$ almost everywhere (or pointwise everywhere if $B$ is continuous; setting $B = 0$ on a single measure-zero line leaves the flux unchanged while making the literal pointwise infimum zero). No general PC-90317 spectral ceiling follows from this functional.*
*(b) Let $\Lambda = \mathbb{Z}v_1 + \mathbb{Z}v_2 \subset \mathbb{R}^2$ be any unit-area lattice ($|\det(v_1, v_2)| = 1$) and $\Omega \subset \mathbb{R}^2$ any convex fundamental tile ($\operatorname{Area}(\Omega) = 1$). Let $d_{\min} := \inf_{(m_1,m_2) \notin \{-1,0,1\}^2} \operatorname{dist}(\Omega, \Omega + m_1 v_1 + m_2 v_2)$. Steiner + isoperimetric area bounds immediately restrict $d_{\min}^2 \le \frac{4}{\pi} < 1.274$, Voronoi search in [`independent_check.py`](file:./independent_check.py) achieves $1.000000$ at the square lattice (vs. $\frac{2}{3\sqrt{3}} \approx 0.384900$ for hexagonal), and Community Review `#3361` proves the sharp bound $d_{\min} \le 1$ ($d_{\min}^2 \le 1$) for every convex fundamental tile, with equality uniquely for a unit square aligned with the chosen unit lattice basis.*

*Proof.* (a) By Cauchy-Schwarz, $\big(\int_0^1 \sqrt{B(x,y)}\,dx\big)^2 \le \int_0^1 B(x,y)\,dx$ for a.e. $y \in [0,1]$. Integrating over $y \in [0,1]$ yields $\operatorname*{ess\,inf}_{y\in[0,1]} \big(\int_0^1 \sqrt{B(x,y)}\,dx\big)^2 \le \int_0^1\!\int_0^1 B(x,y)\,dx\,dy = 2\pi k$ (and identically for vertical crossings). Multiplying by $1/4$ gives $\frac{\pi}{2}k$, with equality only when $B(x,y)$ is simultaneously constant along $x$, constant along $y$, and equals $2\pi k$ almost everywhere.

(b) The nine range-1 neighbor tiles $U_9 = \bigcup_{|m_1|,|m_2|\le 1} (\Omega + m_1 v_1 + m_2 v_2)$ have total area $9$, yielding Steiner's bound $(1 + \sqrt{\pi}d_{\min})^2 \le \operatorname{Area}(\Omega + B(0,d_{\min})) \le 9$, hence $d_{\min}^2 \le 4/\pi$. For the hexagonal lattice ($v_1 = (a,0)$, $v_2 = (a/2, \sqrt{3}a/2)$, $a^2 = 2/\sqrt{3}$), $(m_1, m_2) = (2,-1)$ gives separation $a/\sqrt{3}$ and $d_{\min}^2 = \frac{2}{3\sqrt{3}} \approx 0.384900$. To obtain the sharp bound $d_{\min} \le 1$ (`#3361`), set $K = \overline{\Omega}$ and $\Delta = K - K$; then $\Delta/2$ packs by $\Lambda$ with $\operatorname{Area}(\Delta/2) \ge 1$, so $\Delta/2$ tiles $\mathbb{R}^2$ and $\Delta$ meets every coset $\bmod\, 2\Lambda$. If $d_{\min} > 0$, lattice points in $\Delta$ have coordinates in $\{-1,0,1\}^2$, so up to basis swap/sign changes $p, q, p-q \in \Delta$ with $|p| \le |q|$ and $h := (p\cdot q)/|q|^2 \in [-1,1]$; comparing excluded vectors $2p$ or $2p-q$ to $[p-q, p] \subset \Delta$ gives $d_{\min} \le \min(|p|, 1/|q|) \le 1$, forcing an orthonormal basis and unit widths along $p, q$ (a unit square) at equality. $\square$

---

## 7. Theorem 6: Zero-Float Certified Small-$k$ Bounds and Non-LLL Comparison

For small band ranks $k=1$ and $k=2$, optimal non-LLL range-one models achieve much smaller errors than the $L=1$ LLL truncation ($\varepsilon_{\mathrm{LLL}}(L=1,M=4) \approx 5.317\times 10^{-2}$):

1. **$k = 1, N = 2$ rational witness:** Defined in [`submission/certificate.json`](file:./submission/certificate.json) via $H(x) = \frac{1}{2} I_2 + \vec{d}(x)\cdot\vec{\sigma}$ with denominator $10^5$. Over the 4 Weierstrass rational charts $t_j \in [-1, 1]$ covering 100% of $\mathbb{T}^2$ ($\cos 2\pi x_j = s_j\frac{1-t_j^2}{1+t_j^2}$, $\sin 2\pi x_j = s_j\frac{2t_j}{1+t_j^2}$), pure-integer 2D De Casteljau Bernstein subdivision certifies $\big|\|\vec{d}(x)\|_2 - \frac{1}{2}\big| \le \frac{514}{100000}$ everywhere on $\mathbb{T}^2$. Exact TRIM/Jacobian degree analysis verifies $c(P_{\mathrm{QWZ}}) = +1$, and 3D integer Bernstein subdivision certifies $\|\vec{d}_\tau(x)\|_2^2 > 0$ on all of $[0,1]\times\mathbb{T}^2$ along linear homotopy to QWZ, giving $c = +1$. Thus $\varepsilon_1 \le \frac{514}{100000}$ ($\log(1/\varepsilon_1) \ge 5.2707$). Community Review `#3361` further verified this witness independently and enclosed its specific matrix error in $0.0051319010 < \delta_1 < 0.0051319011$.

2. **$k = 2, N = 4$ particle-hole symmetric witness:** Defined via $H(x) = \frac{1}{2}I_4 + K(x)$ with $K(x) = \begin{pmatrix} A(x) & B(x) \\ B(x)^* & -A(x)^T \end{pmatrix}$ ($A^*=A$, $B^T=B$ so $B^* = \overline{B}$, integer numerators over $10^6$). Using **entrywise complex conjugation**, $J \overline{K(x)} J^T = -K(x)$ with $J = \begin{pmatrix} 0 & -I_2 \\ I_2 & 0 \end{pmatrix}$ (note `verify.py` implements entrywise conjugation `c_conj_f`, rather than the matrix adjoint $K^*$), so the eigenvalues pair as $\pm\lambda_1(x), \pm\lambda_2(x)$ with characteristic quadratic $\mu^2 - s_1(x)\mu + s_2(x) = 0$ where $s_1 = \|A\|_F^2 + \|B\|_F^2$ and $s_2 = \det K(x)$. Integer 2D Bernstein subdivision certifies $2a < s_1 < 2b$ and $s_2 - a s_1 + a^2 > 0$, $s_2 - b s_1 + b^2 > 0$ for $a = (\frac{1}{2} - \frac{19}{10^6})^2$, $b = (\frac{1}{2} + \frac{19}{10^6})^2$, proving $\varepsilon \le \frac{19}{1000000}$ everywhere on $\mathbb{T}^2$, while 3D Bernstein certifies $\det\big((1-\tau)K_{\mathrm{ref}}(x) + \tau K(x)\big) > 0$ over $[0,1]\times\mathbb{T}^2$ to the canonical $c=+1$ reference $\frac{7}{20}\mathrm{QWZ} \oplus \operatorname{diag}(+\frac{1}{2}, -\frac{1}{2})$. Thus $\varepsilon_2 \le \frac{19}{1000000}$ ($\frac{1}{2}\log(1/\varepsilon_2) \ge 5.4355$), with `#3361` enclosing its specific error in $0.000018169243 < \delta_2 < 0.000018169244$.

These exact certificates demonstrate that small-$k$ non-LLL coupling achieves spectral flatness substantially tighter than single-flux LLL truncation (and well above `#2935`'s asymptotic lower rate $\frac{8G}{\pi} \approx 2.3325$). Together with `#2935` and `#3366`, determining the exact values of $\liminf_{k\to\infty}\frac{\log(1/\varepsilon_k)}{k}$ and $\limsup_{k\to\infty}\frac{\log(1/\varepsilon_k)}{k}$ within $[\frac{8G}{\pi}, 2\sqrt{2}\pi]$ and whether they coincide remains open.

---

## 8. Sources

1. **Proposal #2935** (Xinglang Zhang & Zhiqing Cui, PC-90317 proposal, $\frac{8G}{\pi}$ to $\frac{\pi^3}{2G}$ two-sided bounds) — [Physics Commons #2935](https://github.com/OpenRSI-Foundation/physics-commons/issues/2935), with [cosine product proof](https://github.com/DelicateNorman/chern-flatness-rate/blob/6586ae98a08d26022b16b94c369c04852578feeb/cosine/proof.pdf) and [Catalan height proof](https://github.com/DelicateNorman/chern-flatness-rate/blob/93acdb6aad850f8345a3b6499a8c55c3aa4833b0/catalan/proof.pdf)
2. **Accepted Submission #3366** (Xinglang Zhang & Zhiqing Cui, $2\sqrt{2}\pi$ gradient area upper rate bound) — [Physics Commons #3366](https://github.com/OpenRSI-Foundation/physics-commons/issues/3366)
3. **Community Review #3361** (Xinglang Zhang & Zhiqing Cui, review of #3219) — [Physics Commons #3361](https://github.com/OpenRSI-Foundation/physics-commons/issues/3361)
4. **Intake & Revision Thread #3219** — [Physics Commons #3219](https://github.com/OpenRSI-Foundation/physics-commons/issues/3219)
5. *The impossibility of exactly flat non-trivial Chern bands in strictly local periodic tight binding models* — [arXiv:1311.4956](https://arxiv.org/abs/1311.4956)
6. *Compactly-supported Wannier functions and algebraic K-theory* — [arXiv:1608.04696](https://arxiv.org/abs/1608.04696)
7. *Band flatness optimization through complex analysis* — [arXiv:1511.03295](https://arxiv.org/abs/1511.03295)
8. *Correlations and entanglement in flat band models with variable Chern numbers* — [arXiv:1407.0329](https://arxiv.org/abs/1407.0329)
