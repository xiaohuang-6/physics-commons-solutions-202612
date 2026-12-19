# Rigorous Analysis and Partial Resolution of PC-12410: Maximum Uniformity of Pure $n$-Qubit States

## 1. Problem Formulation and Open-Part Boundaries

Let $|\psi\rangle \in (\mathbb{C}^2)^{\otimes n}$ be a normalized pure state ($\|\psi\|_2 = 1$). We say $|\psi\rangle$ is **$k$-uniform** if every $k$-qubit reduced density matrix satisfies
$$\rho_S = \operatorname{Tr}_{S^c}(|\psi\rangle\langle\psi|) = \frac{I_{2^k}}{2^k} \qquad \forall\, S \subseteq \{1,\dots,n\},\; |S| = k.$$
Define $k_{\max}(n)$ as the maximum integer $k \ge 0$ for which a $k$-uniform pure $n$-qubit state exists (over **all** pure states, not only stabilizer states), and consider both exact values $k_{\max}(n)$ and the asymptotic rate $\limsup_{n\to\infty} k_{\max}(n)/n$.

### Clear Separation of Proved vs. Open Results

- **Attribution of Existing Literature Results:**
  - The 19 finite exact values $k_{\max}(n)$ at $n \in \{1,2,3,4,5,6,7,8,9,10,11,12,14,15,16,17,18,20,22\}$ already follow from Rains' quantum shadow bound (**Rains 1999**, `quant-ph/9611001`) combined with known stabilizer/graph-state constructions (cf. **Bengtsson–Życzkowski 2016**, `arXiv:1612.07747`; **Huber–Eltschka–Siewert–Gühne 2018**, `arXiv:1708.06298`), and specifically for $n=7$ ($k_{\max}(7)=2$, refuting `((7,1,4))_2`) from **Huber, Gühne, and Siewert** (*Phys. Rev. Lett.* 118, 200502 (2017), `arXiv:1608.06228`). SDP / rational-certificate frameworks for quantum codes were also studied in **Munné–Nemec–Huber** (`arXiv:2408.10323`) and **Munné–Huber** (`arXiv:2603.19901`).

- **What Is New / Independently Certified in This Submission:**
  1. **Exact rational Farkas LP certificates strictly beating Rains' analytic bound at $n=101$ and $n=102$:** Above $n \gtrsim 29$ standard double-precision LP solvers suffer conditioning loss from $3^n$ scaling; using exact rational simplex (`gmpy2.mpq`), we prove $k_{\max}(101) \le 33 < 34 = k_{\mathrm{Rains}}(101)$ and $k_{\max}(102) \le 34 < 35 = k_{\mathrm{Rains}}(102)$, stored as zero-float `Fraction` Farkas vectors (alongside rational Farkas vectors for $n=1..30$).
  2. **Standalone exact rational $LDL^T$-verified 20-block $(7,3)$ Terwilliger SDP certificate:** In the $S_7 \ltimes S_3^7$ and $(b,c,d)$-symmetrized degree-3 Pauli moment algebra, we construct explicit strictly positive-definite rational dual blocks $Y = \{Y_b\}_{b=1}^{20} \succ 0$ ($\min LDL^T\text{ pivot} = 53/50000000$, exact zero trace on all 14 purity null-space basis matrices, and objective $-0.997375 < 0$), giving a completely self-contained zero-float certificate for $k_{\max}(7) \le 2$ (complementing [Huber–Gühne–Siewert 2017]).
  3. **Self-contained contour proof of Rains' bound, finite-$n$ GV/MRRW1 certificates, and exhaustive small-$n$ witnesses:** A short Lagrange–Bürmann / Cauchy contour sign proof of $k_{\max}(n) \le k_{\mathrm{Rains}}(n)$ ($n \ge 2$), verified graph-state witnesses for $n=2..24$ yielding machine-checked tight brackets at $n \in \{13, 19, 21, 23, 24\}$, zero-float rational asymptotic brackets $\frac{205}{1083} < \delta_{\mathrm{GV}} < \frac{152}{803}$ and $\frac{31609}{100000} < \delta_{\mathrm{MRRW1}} < \frac{31611}{100000}$, and finite-$n$ certificates $k_{\max}(1000) \ge 190$ and $k_{\max}(2000) \le 651$:
     $$\delta_{\mathrm{GV}} \le \liminf_{n\to\infty}\frac{k_{\max}(n)}{n} \le \limsup_{n\to\infty}\frac{k_{\max}(n)}{n} \le \delta_{\mathrm{MRRW1}} < \frac{1}{3}.$$
  4. **Rigorous $R=0$ positioning against Zhang & Chen (`arXiv:2611.35732` v2, Dec 2026):** We prove and verify both in zero-float rational arithmetic and 100-digit `mpmath`/SciPy numerics that the strict spectral and second-bound improvements of `arXiv:2611.35732` tighten positive-rate quantum-code bounds on $R_2(\delta) > 0$, while leaving the zero-rate ($R=0$) single-state asymptotic threshold unchanged at $\delta_{\mathrm{MRRW1}} \approx 0.316099683370$.

- **What Remains Open:**
  - Determining the exact limit $\limsup_{n\to\infty} k_{\max}(n)/n$ (closing the asymptotic gap $(\delta_{\mathrm{GV}}, \delta_{\mathrm{MRRW1}}) \approx (0.18929, 0.31610)$).
  - Resolving unrestricted (possibly non-stabilizer) existence in the remaining small-$n$ gaps $k_{\max}(13) \in \{4,5\}$, $k_{\max}(19) \in \{6,7\}$, $k_{\max}(21) \in \{6,7\}$, $k_{\max}(23) \in \{7,8\}$, and $k_{\max}(24) \in \{7,8,9\}$. (Our degree-3 moment SDP remains feasible at $(13,5)$ and $(17,6)$, consistent with `[[17,0,7]]` existing and `(13,5)` requiring either higher-level state-polynomial constraints or non-stabilizer constructions.)

---

## 2. Pauli Weight Distribution, Quantum MacWilliams, and Shadow Identity

Let $\mathcal{P}_n = \{I, X, Y, Z\}^{\otimes n}$ be the set of $4^n$ Hermitian $n$-qubit Pauli operators. Expanding $\rho = |\psi\rangle\langle\psi| = 2^{-n}\sum_{P\in\mathcal{P}_n} c_P P$ with $c_P = \langle \psi | P | \psi \rangle \in \mathbb{R}$, define the **Pauli weight enumerator**:
$$A_j(\psi) := \sum_{\mathrm{wt}(P)=j} |\langle \psi | P | \psi \rangle|^2, \qquad A(x, y) := \sum_{j=0}^n A_j(\psi)\, x^{n-j} y^j.$$

**Lemma 2.1 (Characterization of $k$-uniformity).** A pure state $|\psi\rangle$ is $k$-uniform if and only if $A_1(\psi) = \cdots = A_k(\psi) = 0$ (and $A_0(\psi) = 1$).
*Proof.* For any subset $S$ with $|S|=m$, $\operatorname{Tr}(\rho_S^2) = \frac{1}{2^m}\sum_{\operatorname{supp}(P)\subseteq S} |\langle \psi | P | \psi \rangle|^2$. Averaging or summing over $S$, $\rho_S = I/2^m$ iff $\operatorname{Tr}(\rho_S^2) = 2^{-m}$ iff $c_P = 0$ for all $1 \le \mathrm{wt}(P) \le k$ supported in $S$. Since every Pauli of weight $1 \le w \le k$ is supported in some $k$-qubit subset $S$, the equivalence follows. $\square$

**Lemma 2.2 (Shadow Nonnegativity and Parity Vanishing).** Define the shadow weights
$$S_j(\psi) := \sum_{\mathrm{wt}(P)=j} \big|\langle \psi^* | Y^{\otimes n} P | \psi \rangle\big|^2 \ge 0.$$
Then:
1. $S_j(\psi) = 0$ whenever $n - j$ is odd.
2. Letting $s_r := 2^{-n} S_{n-2r}(\psi) \ge 0$ ($0 \le r \le \lfloor n/2 \rfloor$), we have $\sum_{r=0}^{\lfloor n/2 \rfloor} s_r = 1$ and the exact polynomial identity
   $$A(1, y) = \sum_{r=0}^{\lfloor n/2 \rfloor} s_r (1+y)^{n-2r} (1-3y)^{2r}.$$
3. Equivalently, $B_w(\psi) := 2^{-n}\sum_{j=0}^n K_w^{(n)}(j) A_j(\psi) = A_w(\psi)$ for every $w \in \{0,\dots,n\}$, where $K_w^{(n)}(j) = \sum_{t=0}^w (-1)^t 3^{w-t}\binom{j}{t}\binom{n-j}{w-t}$ is the quaternary Krawtchouk polynomial.

*Proof sketch.* First, for any single-qubit Pauli $P_i \in \{I,X,Y,Z\}$, $(Y P_i)^T = P_i^T Y^T = -P_i^T Y$: this gives $-(Y I)$ for $P_i=I$ and $+(Y P_i)$ for $P_i \in \{X,Y,Z\}$. Taking the $n$-fold tensor product, $(Y^{\otimes n} P)^T = (-1)^{n-\mathrm{wt}(P)} (Y^{\otimes n} P)$. When $n - j$ is odd, $Y^{\otimes n} P$ is antisymmetric, so $\psi^T Y^{\otimes n} P \psi = 0$ identically. Second, expanding $M = |\psi\rangle\langle\psi^*| Y^{\otimes n}$ in $\mathcal{P}_n$ and using single-qubit Pauli trace identities yields Rains' shadow transform $S(1,z) = 2^{-n} A(1+3z, z-1)$ and its exact inverse $A(1,y) = 2^{-n} S(1-3y, 1+y)$ (both verified symbolically on explicit $n=1,2,3$ states in `independent_check.py`). Setting $y=0$ gives $\sum_r s_r = A_0 = 1$. Finally, under the MacWilliams substitution $y \mapsto \frac{1-y}{1+3y}$ scaled by $2^{-n}(1+3y)^n$, the factors map as $\frac{(1+3y)+(1-y)}{2} = 1+y$ and $\frac{(1+3y)-3(1-y)}{2} = -(1-3y)$, so $(1+y)^{n-2r}(1-3y)^{2r}$ is self-dual since $2r$ is even. $\square$

For $n = 1$, Lemma 2.2 gives $A(1, y) = s_0(1+y) = 1+y$, hence $A_1 = 1 \ne 0$, proving $k_{\max}(1) = 0$.

---

## 3. Self-Contained Analytic Proof of Rains' Upper Bound ($n \ge 2$)

**Theorem 3.1 (Rains' Bound, cf. [Rains99]).** For every $n \ge 2$,
$$k_{\max}(n) \le k_{\mathrm{Rains}}(n) := 2\lfloor n/6 \rfloor + 1 + \mathbf{1}_{n \equiv 5 \pmod 6}.$$

*Proof.* Suppose $|\psi\rangle$ is a $k$-uniform pure state on $n \ge 2$ qubits. Change variables via
$$\phi(u) := \frac{3+\sqrt{1-u}}{4}, \qquad 1 + y(u) = \frac{1}{\phi(u)}, \qquad \frac{1-3y(u)}{1+y(u)} = \sqrt{1-u}.$$
Note that $y(u) = \frac{1-\sqrt{1-u}}{3+\sqrt{1-u}} = \frac{u}{8} + O(u^2)$ has zero constant term and vanishes at $u=0$. Multiplying Lemma 2.2(2) by $\phi(u)^n$ yields the formal power series identity
$$\phi(u)^n A(1, y(u)) = \sum_{r=0}^{\lfloor n/2 \rfloor} s_r (1 - u)^r.$$
Because $|\psi\rangle$ is $k$-uniform, $A_1 = \cdots = A_k = 0$, so $A(1, y(u)) = 1 + \sum_{j=k+1}^n A_j y(u)^j = 1 + O(u^{k+1})$. Thus, for every integer $m \in \{0, 1, \dots, k\}$, the coefficient $c_m(n) := [u^m] \phi(u)^n$ satisfies
$$(-1)^m c_m(n) = \sum_{r=m}^{\lfloor n/2 \rfloor} s_r \binom{r}{m} \ge 0. \tag{1}$$
To compute $c_m(n)$ explicitly, let $v = 1 - \phi(u) = (1 - \sqrt{1-u})/4$, so $u = 8v(1-2v)$ and $\phi(u)^n = (1-v)^n$. By Lagrange–Bürmann inversion ($m \ge 1$),
$$c_m(n) = \frac{1}{m}[v^{m-1}] \left( \frac{d}{dv}(1-v)^n \cdot \frac{1}{8^m (1-2v)^m} \right) = -\frac{n}{m \cdot 8^m} \cdot \frac{1}{2\pi i} \oint_{|v|=\varepsilon} \frac{(1-v)^{n-1}}{v^m (1-2v)^m}\, dv.$$
Now apply the conformal substitution $v = \frac{s}{1+s}$ (preserving the origin $s=0$, with $1-v = \frac{1}{1+s}$, $1-2v = \frac{1-s}{1+s}$, $dv = \frac{ds}{(1+s)^2}$):
$$\frac{(1-v)^{n-1}}{v^m (1-2v)^m}\, dv = \frac{(1+s)^{2m-n-1}}{s^m (1-s)^m}\, ds = \frac{(1+s)^{3m-1-n}}{s^m (1-s^2)^m}\, ds.$$
Hence, for every $m \ge 1$,
$$c_m(n) = -\frac{n}{m \cdot 8^m} [s^{m-1}] \left( (1 - s^2)^{-m} (1+s)^{3m - 1 - n} \right). \tag{2}$$
Observe that $(1 - s^2)^{-m} = \sum_{j=0}^\infty \binom{m+j-1}{j} s^{2j}$ has **strictly positive** coefficients on every even power $s^{2j}$.

- **Case 1: $n \not\equiv 5 \pmod 6$.** Let $k = 2\lfloor n/6 \rfloor + 2$. Then $k$ is **even** ($m-1$ is odd), and writing $n = 6q + r$ with $r \in \{0,1,2,3,4\}$ gives $k = 2q+2$, so $3k - 1 - n = 6q + 5 - (6q+r) = 5 - r \ge 1$. Therefore $(1+s)^{3k-1-n}$ is a polynomial of degree $\ge 1$ with strictly positive coefficients on $s^0$ and $s^1$. Picking the $s^{k-2}$ term from $(1-s^2)^{-k}$ and the $s^1$ term from $(1+s)^{3k-1-n}$ makes $[s^{k-1}]((1-s^2)^{-k}(1+s)^{3k-1-n}) > 0$, so $c_k(n) < 0$. Since $k$ is even, $(-1)^k c_k(n) = c_k(n) < 0$, contradicting (1) if $k$-uniformity held. Thus $k_{\max}(n) \le k-1 = 2\lfloor n/6 \rfloor + 1$.

- **Case 2: $n \equiv 5 \pmod 6$.** Write $n = 6q + 5$ ($q \ge 0$), and test $k = 2q + 3$. Here $k-1 = 2q+2$ is even and satisfies $3(k-1) - 1 - n = (6q+5) - (6q+5) = 0$. From (2), $c_{k-1}(n) \propto [s^{2q+1}] (1-s^2)^{-(2q+2)} = 0$ (an odd power of an even function). Meanwhile $k = 2q+3$ is **odd** ($k-1$ is even) and $3k - 1 - n = 3 > 0$, so $(1-s^2)^{-k}(1+s)^3$ has strictly positive $s^{k-1}$ coefficient (`s^{k-1} * 1`), yielding $c_k(n) < 0$. Using (1) for $m = k-1$ and $m = k$, note the exact identity:
  $$0 \le \sum_{r=k-1}^{\lfloor n/2 \rfloor} s_r \binom{r}{k-1}(\lfloor n/2 \rfloor - r) = (\lfloor n/2 \rfloor - k + 1)(-1)^{k-1} c_{k-1}(n) - k (-1)^k c_k(n).$$
  Because $c_{k-1}(n) = 0$ and $(-1)^k = -1$, the right-hand side equals $k\, c_k(n) < 0$, a contradiction. Hence $k_{\max}(n) \le k-1 = 2\lfloor n/6 \rfloor + 2$. $\square$

---

## 4. LP Farkas Improvements Strictly Below Rains' Bound ($n = 101, 102$)

While Theorem 3.1 captures the shadow constraints $(M^T y)_r \ge 0$ alone, the full quantum shadow linear program imposes $s_r \ge 0$ ($0 \le r \le \lfloor n/2 \rfloor$) together with $A_0 = 1$, $A_1 = \cdots = A_k = 0$, and $A_w = \sum_r M_{w,r} s_r \ge 0$ for all $w \in \{k+1, \dots, n\}$, where $M_{w,r} = [y^w](1+y)^{n-2r}(1-3y)^{2r}$. Note that $B_w = A_w \ge 0$ is automatically guaranteed by the self-duality of Lemma 2.2.

If there exist exact rationals $y_0, \dots, y_n \in \mathbb{Q}$ satisfying
$$y_0 < 0, \qquad y_w \le 0 \quad (k+1 \le w \le n), \qquad (M^T y)_r = \sum_{w=0}^n y_w M_{w,r} \ge 0 \quad (0 \le r \le \lfloor n/2 \rfloor),$$
then any $k$-uniform pure state would yield the contradiction $0 \le \sum_r s_r (M^T y)_r = y_0 + \sum_{w=k+1}^n y_w A_w \le y_0 < 0$.

Using exact rational simplex (`gmpy2.mpq`) without floating-point conditioning loss (which breaks standard double-precision solvers around $n \gtrsim 29$ due to $3^n$ scaling), we verified feasibility around the threshold $n \in [96, 102]$:
- At $n=96, 97, 98, 99, 100$: $k_{\mathrm{Rains}}(n) = 33$ remains LP-feasible.
- **At $n = 101$ ($k_{\mathrm{Rains}}(101) = 34$):** LP is **infeasible** at $k=34$, strictly lowering the bound to $k_{\max}(101) \le 33$.
- **At $n = 102$ ($k_{\mathrm{Rains}}(102) = 35$):** LP is **infeasible** at $k=35$ (and feasible at $k=34$), strictly lowering the bound to $k_{\max}(102) \le 34$.

Exact Farkas dual vectors $y \in \mathbb{Q}^{n+1}$ for $n = 1,\dots,30$ (at $k_{\mathrm{Rains}}(n)+1$) and for $(101, 34)$ and $(102, 35)$ are stored in `submission/certificate.json` and independently verified both in exact `Fraction` arithmetic (`verify.py`) and 200-digit `mpmath` (`independent_check.py`).

---

## 5. Terwilliger Algebra SDP Refutation of $(n=7, k=3)$ (`((7,1,4))`)

For $n=7$, $k_{\mathrm{Rains}}(7) = 3$, and the shadow LP is feasible with the **unique** admissible weight enumerator obtained from solving $M_{0..3, 0..3} s = (1,0,0,0)^T$:
$$s = \left(\frac{113}{512},\; \frac{357}{512},\; \frac{35}{512},\; \frac{7}{512}\right), \qquad (A_0, \dots, A_7) = (1, 0, 0, 0, 35, 42, 28, 22).$$

To refute $(7, 3)$ over **all** (possibly non-stabilizer) pure states $|\psi\rangle \in (\mathbb{C}^2)^{\otimes 7}$, consider the degree-3 real Pauli moment matrix indexed by $P, Q \in \mathcal{P}_7$:
$$\Gamma_{P,Q}(\psi) := c_P c_Q \operatorname{Re}\langle \psi | P Q | \psi \rangle = \operatorname{Re}\langle v_P | v_Q \rangle \succeq 0, \qquad |v_P\rangle := c_P P |\psi\rangle.$$

### 5.1 Symmetry Reduction under $S_7 \ltimes C_1^{\otimes 7}$ and $(b, c, d)$-Invariance

Let $\pi = (\sigma, U_1 \otimes \cdots \otimes U_7) \in S_7 \ltimes C_1^{\otimes 7}$ act by qubit permutations and single-qubit Cliffords ($U_i^\dagger R_i U_i = \eta_R P_{\pi(R)}$, $\eta_R \in \{\pm 1\}$). Because $c'_R = \eta_R c_{\pi(R)}$ and $\langle \psi' | R S | \psi' \rangle = \eta_R \eta_S \langle \psi | P_{\pi(R)} P_{\pi(S)} | \psi \rangle$, all sign factors satisfy $\eta_R^2 \eta_S^2 = +1$ and cancel identically: $\Gamma(\pi \cdot \psi)$ is simply permutated by the unsigned action of $S_7 \ltimes S_3^7$ on $\mathcal{P}_7$. Averaging $\overline{\Gamma} := \mathbb{E}_{\pi \in S_7 \ltimes S_3^7}[\Gamma(\pi \cdot \psi)] \succeq 0$ places $\overline{\Gamma}$ inside the Terwilliger algebra of the quaternary Hamming scheme $H(7, 4)$.

Each pair $(P, Q) \in \mathcal{P}_n^2$ falls into an orbit indexed by $(a, b, c, d, e)$ counting sites of type $(I, I)$, $(I, R)$, $(R, I)$, $(R, R)$, and $(R, R')$ ($R \ne R'$ nonzero), respectively ($a+b+c+d+e=n$).
1. **Parity vanishing:** If $e$ is odd, $PQ = -QP$, so $PQ$ is anti-Hermitian and $\operatorname{Re}\langle \psi | PQ | \psi \rangle = 0$ identically.
2. **Uniformity zeroing:** For $k=3$, $w(P) = c+d+e$, $w(Q) = b+d+e$, and $w(PQ) = b+c+e$ cannot lie in $\{1, 2, 3\}$ (otherwise $c_P$, $c_Q$, or $c_{PQ}$ vanishes).
3. **Exact $(b, c, d)$-symmetry:** Writing $PQ = (-1)^{e_-} i^e \widehat{PQ}$ for the Hermitian Pauli $\widehat{PQ}$ with $e$ even, $c_P c_Q \langle \psi | \widehat{PQ} | \psi \rangle$ is manifestly invariant under permuting $\{P, Q, \widehat{PQ}\}$ (which permutes $(b, c, d)$), and swapping two elements multiplies each of the $e$ anticommuting sites by $-1$, giving $(-1)^e = +1$. Hence $\overline{\Gamma}_{(a,b,c,d,e)}$ depends only on $(a, \operatorname{sort}(b,c,d), e)$.

For $(n=7, k=3)$, exactly **$23$** canonical orbits $(a, b \le c \le d, e)$ survive.

### 5.2 Purity Linear Equations and Schur–Weyl Block Diagonalization

Any pure 3-uniform 7-qubit state satisfies **9 independent exact linear equations** on the 23 orbit variables $x \in \mathbb{R}^{23}$:
- **5 marginals:** $x_{7-w, 0, 0, w, 0} = A_w / (\binom{7}{w} 3^w)$ for $w \in \{0, 4, 5, 6, 7\}$.
- **4 purity row-sum equations:** Substituting $\rho = |\psi\rangle\langle\psi| = 2^{-7}\sum_Q c_Q Q$ into $\langle \psi | P \rho | \psi \rangle = c_P$ gives $\sum_{Q \in \mathcal{P}_7} \Gamma_{P,Q}(\psi) = 2^7 c_P^2 = 128\, \Gamma_{I, P}$ for every weight $w(P) \in \{4,5,6,7\}$.

This defines an affine subspace $x = g_0 + \sum_{r=1}^{14} \theta_r N_r$ ($A_{\mathrm{eq}} g_0 = b_{\mathrm{eq}}$, $A_{\mathrm{eq}} N_r = 0$, $\operatorname{rank} A_{\mathrm{eq}} = 9$).

Simultaneously, the Terwilliger algebra of $H(7, 4)$ decomposes via the 1-qubit $S_3$-splitting $\mathbb{C}^4 = V_0 \oplus V_1$, where $V_0 = \operatorname{span}\{e_I, \frac{1}{\sqrt{3}}(e_X+e_Y+e_Z)\}$ carries the trivial $S_3$ representation and $V_1$ carries the 2-dimensional standard irrep, on which all $I$-type operators vanish and $D_d - D_e$ acts as $I_{V_1}$. By Schur–Weyl duality on $V_0^{\otimes (7-m)}$, the generating function $\sum x_{a,b,c,d,e} D_{(a,b,c,d,e)}$ decomposes into **20 blocks** indexed by $0 \le m \le 7$, $0 \le p \le \lfloor (7-m)/2 \rfloor$, $q = 7-m-2p$, of dimension $(q+1) \times (q+1)$:
$$\mathcal{B}_{m,p}(z) = (z_d - z_e)^m (\det N_2(z))^p \left(D_q \operatorname{Sym}^q(N_2(z)) D_q\right), \qquad N_2(z) = \begin{pmatrix} z_a & \sqrt{3}\, z_b \\ \sqrt{3}\, z_c & z_d + 2 z_e \end{pmatrix}$$
after congruence by $D_q = \operatorname{diag}\!\left(\sqrt{\binom{q}{0}3^0},\dots,\sqrt{\binom{q}{q}3^q}\right)$, turning every block generator into an **exact symmetric integer matrix** (verified directly in `independent_check.py` against the full $256 \times 256$ $S_4 \ltimes S_3^4$-averaged Terwilliger matrix $\overline{\Gamma}_4$ at $n=4$ to $< 10^{-12}$). Note $\sum_{m,p} \binom{7}{m} 2^m \big(\binom{7-m}{p} - \binom{7-m}{p-1}\big)(q+1) = 4^7 = 16384$.

Solving the dual SDP and projecting exactly over $\mathbb{Q}$ produces 20 rational matrices $Y_b \in \mathbb{Q}^{(q+1)\times(q+1)}$ satisfying:
1. **Exact $LDL^T$ strict positive definiteness:** every pivot across all 20 blocks is strictly positive ($\min D_i = 53/50000000 > 0$).
2. **Exact orthogonality:** $\sum_{b=1}^{20} \langle Y_b, B_{N_r, b} \rangle = 0$ identically in $\mathbb{Q}$ for all $r = 1,\dots,14$.
3. **Strict infeasibility witness:** $\sum_{b=1}^{20} \langle Y_b, B_{g_0, b} \rangle \approx -0.997375 < 0$.

Therefore, if any 3-uniform 7-qubit pure state existed, $\sum_b \langle Y_b, \mathcal{B}_b(x) \rangle = \sum_b \langle Y_b, B_{g_0, b} \rangle < 0$ would contradict $Y_b \succ 0$ and $\mathcal{B}_b(x) \succeq 0$. Hence $k_{\max}(7) \le 2$, and combining with the $C_7$ graph state (`k=2`) proves **$k_{\max}(7) = 2$**.

---

## 6. Graph-State Constructions and Complete Small-$n$ Table ($1 \le n \le 24$)

*(Priority note: all 19 exact small-$n$ values in the table below were already established in the literature from Rains' shadow bound [Rains99] and stabilizer/graph-state constructions [BZ16, HESG18], and at $n=7$ by Huber, Gühne, and Siewert [HGS17]; here we supply machine-checked graph-state adjacency matrices, exact zero-float LP/SDP dual certificates, and new rational LP strict improvements over Rains at $n=101, 102$.)*

An $n$-qubit graph state $|G\rangle = 2^{-n/2}\sum_{x\in\{0,1\}^n} (-1)^{\frac{1}{2} x^T A_G x}|x\rangle$ is a stabilizer state (`[[n, 0, d]]`) whose nontrivial stabilizers $K_S = \prod_{i \in S} X_i Z_{N_G(i)}$ ($S \neq \emptyset$) have Pauli weight $\mathrm{wt}(K_S) = |S \cup (\bigoplus_{i\in S} N_G(i))| \ge |S|$. Its exact uniformity is $k = d(G) - 1$, verified exhaustively across all subsets $1 \le |S| \le d(G)$ in `verify.py` (and by direct $2^n$-dimensional partial trace for $n \le 10$ in `independent_check.py`).

| $n$ | Witness Type / Steps | Exact $d$ | Verified $k$ | Rains / SDP / LP UB | Status of $k_{\max}(n)$ |
|---:|:---|---:|---:|---:|:---|
| $1$ | Single qubit $|0\rangle$ | $1$ | $0$ | $0$ | **$0$ (exact)** |
| $2$ | Circulant `[1]` | $2$ | $1$ | $1$ | **$1$ (exact)** |
| $3$ | Circulant `[1]` | $2$ | $1$ | $1$ | **$1$ (exact)** |
| $4$ | Circulant `[1]` | $2$ | $1$ | $1$ | **$1$ (exact)** |
| $5$ | Circulant `[1]` | $3$ | $2$ | $2$ | **$2$ (exact)** |
| $6$ | Circulant `[2, 3]` | $4$ | $3$ | $3$ | **$3$ (exact)** |
| $7$ | Circulant `[1]` | $3$ | $2$ | $2$ (SDP) | **$2$ (exact; Rains$=3$)** |
| $8$ | Circulant `[1, 4]` | $4$ | $3$ | $3$ | **$3$ (exact)** |
| $9$ | Circulant `[1, 3]` | $4$ | $3$ | $3$ | **$3$ (exact)** |
| $10$ | Circulant `[1, 2]` | $4$ | $3$ | $3$ | **$3$ (exact)** |
| $11$ | Explicit 11-qubit graph | $5$ | $4$ | $4$ | **$4$ (exact)** |
| $12$ | Circulant `[1, 3, 6]` | $6$ | $5$ | $5$ | **$5$ (exact)** |
| $13$ | Circulant `[2, 3]` | $5$ | $4$ | $5$ | Bracket $\{4, 5\}$ |
| $14$ | Circulant `[1, 2, 7]` | $6$ | $5$ | $5$ | **$5$ (exact)** |
| $15$ | Circulant `[1, 2, 4, 6]` | $6$ | $5$ | $5$ | **$5$ (exact)** |
| $16$ | Circulant `[1, 2, 3, 5]` | $6$ | $5$ | $5$ | **$5$ (exact)** |
| $17$ | Circulant `[1, 3, 4, 5]` | $7$ | $6$ | $6$ | **$6$ (exact)** |
| $18$ | Bordered circulant `[1, 3, 4, 5]` | $8$ | $7$ | $7$ | **$7$ (exact)** |
| $19$ | Circulant `[2, 3, 5]` | $7$ | $6$ | $7$ | Bracket $\{6, 7\}$ |
| $20$ | Circulant `[3, 4, 5, 10]` | $8$ | $7$ | $7$ | **$7$ (exact)** |
| $21$ | Circulant `[1, 2, 6]` | $7$ | $6$ | $7$ | Bracket $\{6, 7\}$ |
| $22$ | Circulant `[2, 3, 6, 9, 11]` | $8$ | $7$ | $7$ | **$7$ (exact)** |
| $23$ | Circulant `[1, 2, 3, 8, 9]` | $8$ | $7$ | $8$ | Bracket $\{7, 8\}$ |
| $24$ | Circulant `[1, 2, 3, 4, 7, 9, 11, 12]` | $8$ | $7$ | $9$ | Bracket $\{7, 8, 9\}$ |

*(For $n=101$ and $n=102$, exact LP Farkas certificates prove $k_{\max}(101) \le 33 < 34$ and $k_{\max}(102) \le 34 < 35$.)*

---

## 7. Asymptotic Rate Bounds: Symplectic Gilbert–Varshamov and MRRW1

### 7.1 Lower Bound via Symplectic Gilbert–Varshamov Counting

**Theorem 7.1.** Let $\delta_{\mathrm{GV}} \approx 0.189289624915232$ be the unique solution in $(0, 3/4)$ of $H_2(\delta) + \delta \log_2 3 = 1$, where $H_2(\delta) = -\delta\log_2\delta - (1-\delta)\log_2(1-\delta)$. For every $n, k \ge 1$ satisfying
$$\sum_{w=1}^k \binom{n}{w} 3^w < 2^n + 1, \tag{3}$$
a $k$-uniform pure stabilizer state exists, so $k_{\max}(n) \ge k$. Consequently, $\liminf_{n\to\infty} k_{\max}(n)/n \ge \delta_{\mathrm{GV}}$.

*Proof.* Under the binary symplectic representation $\mathcal{P}_n/\{\pm 1, \pm i\} \cong \mathbb{F}_2^{2n}$, stabilizer states correspond bijectively to maximal isotropic subspaces $L \in \Lambda_n(\mathbb{F}_2)$ ($\dim L = n$). Fixing any nonzero Pauli vector $v \in \mathbb{F}_2^{2n} \setminus \{0\}$, $v^\perp/\langle v \rangle \cong \mathbb{F}_2^{2(n-1)}$, so the fraction of maximal isotropic subspaces containing $v$ is $|\Lambda_{n-1}(\mathbb{F}_2)| / |\Lambda_n(\mathbb{F}_2)| = 1 / (2^n + 1)$. Since there are $\sum_{w=1}^k \binom{n}{w} 3^w$ nonzero Paulis of weight $1 \le w \le k$, whenever (3) holds, at least one maximal isotropic $L$ avoids all Paulis of weight $1 \le w \le k$ and defines a $k$-uniform state. For $n=1000$, $k=190$ satisfies (3) directly ($k_{\max}(1000) \ge 190$), and asymptotically $\frac{1}{n}\log_2 \sum_{w=1}^{\lfloor \delta n \rfloor}\binom{n}{w}3^w \to H_2(\delta)+\delta\log_2 3$ for $\delta < 3/4$. $\square$

### 7.2 Upper Bound via Quaternary Krawtchouk MRRW1 Method

**Theorem 7.2.** Let $\delta_{\mathrm{MRRW1}} := \frac{3}{4} - \frac{1}{2}\delta_{\mathrm{GV}} - \frac{1}{2}\sqrt{3\delta_{\mathrm{GV}}(1-\delta_{\mathrm{GV}})} \approx 0.316099683370363 < \frac{1}{3}$. Then
$$\limsup_{n\to\infty} \frac{k_{\max}(n)}{n} \le \delta_{\mathrm{MRRW1}}.$$

*Proof.* For any $k$-uniform pure state $|\psi\rangle$, Lemma 2.2 gives $B_w = A_w$, $A_0=1$, $A_{1..k}=0$, $A_w \ge 0$. For any polynomial $f(x) = \sum_{j=0}^n f_j K_j^{(n)}(x)$ with $f_j \ge 0$ ($j=0..n$), $f_0 > 0$, and $f(w) \le 0$ for all integers $w \in \{k+1,\dots,n\}$,
$$2^n f_0 \le 2^n \sum_{j=0}^n f_j B_j = 2^n \sum_{j=0}^n f_j A_j = \sum_{w=0}^n A_w f(w) \le A_0 f(0) = f(0) \implies 2^n \le \frac{f(0)}{f_0}.$$
Fix $t \in \{0,\dots,n-1\}$ and let $x_1(r)$ denote the smallest root of $K_r^{(n)}(x)$ (interlacing: $0 < x_1(t+1) < x_1(t) < x_2(t+1)$). For any $a \in (x_1(t+1), x_1(t))$, set
$$f(x) := \frac{1}{a - x}\big(K_{t+1}^{(n)}(x) K_t^{(n)}(a) - K_t^{(n)}(x) K_{t+1}^{(n)}(a)\big)^2.$$
- **Nonpositivity for $w \ge a$:** Clearly $f(w) \le 0$ whenever $w \ge a$ (so for all $w \ge k+1$ provided $k+1 \ge a$).
- **Krein nonnegativity ($f_j \ge 0$):** By the Christoffel–Darboux identity for quaternary Krawtchouk polynomials,
  $$\frac{K_{t+1}(x)K_t(a) - K_t(x)K_{t+1}(a)}{a-x} = \frac{4}{t+1}\binom{n}{t} 3^t \sum_{r=0}^t \frac{K_r(a)}{\binom{n}{r} 3^r} K_r(x).$$
  Both factors $K_t(a) K_{t+1}(x) - K_{t+1}(a) K_t(x)$ and $\sum_{r=0}^t \frac{K_r(a)}{\binom{n}{r}3^r} K_r(x)$ have strictly positive Krawtchouk coefficients on $(x_1(t+1), x_1(t))$ (since $K_0(a),\dots,K_t(a) > 0$ and $K_{t+1}(a) < 0$). Because $K_r^{(n)}(x)$ is the character sum of weight-$r$ Paulis acting on weight-$x$ Paulis in $(\mathbb{Z}_2 \times \mathbb{Z}_2)^n$, pointwise products $K_r K_s = \sum_j c_{r,s}^j K_j$ satisfy $c_{r,s}^j \ge 0$, so $f_j \ge 0$ for all $j$.
- **Exact closed form for $f(0)/f_0$:** By Krawtchouk orthogonality $\sum_{x=0}^n \binom{n}{x}3^x K_r(x)K_s(x) = 4^n \binom{n}{r}3^r \delta_{rs}$, only the $r=t$ term pairs with $g(x)$ to contribute to $f_0$, giving
  $$f_0 = \frac{4}{t+1}\binom{n}{t} 3^t K_t(a)\big(-K_{t+1}(a)\big), \qquad \frac{f(0)}{f_0} = \frac{t+1}{4a}\binom{n}{t}3^t \frac{\big(\frac{3(n-t)}{t+1} K_t(a) - K_{t+1}(a)\big)^2}{K_t(a)\big(-K_{t+1}(a)\big)}.$$
  By the Intermediate Value Theorem, $-K_{t+1}(a)/K_t(a)$ ranges continuously from $0$ to $+\infty$ on $(x_1(t+1), x_1(t))$, so there exists $a^* \in (x_1(t+1), x_1(t))$ where $-K_{t+1}(a^*)/K_t(a^*) = \frac{3(n-t)}{t+1}$. At $a = a^*$,
  $$2^n \le \frac{f(0)}{f_0} = \frac{3(n-t)}{a^*}\binom{n}{t} 3^t < \frac{3(n-t)}{x_1(t+1)}\binom{n}{t} 3^t,$$
  whenever $k+1 \ge x_1(t) > a^*$. For $n=2000, t=377$, $a_{\mathrm{rat}} = 6516199/10000$ checks $K_0..K_{377} > 0 > K_{378}$ and $f(0)/f_0 < 2^{2000}$, giving $k_{\max}(2000) \le 651$ (`verify.py`).
- **Jacobi asymptotics:** From $(r+1)K_{r+1}(x) = (3n - 2r - 4x)K_r(x) - 3(n-r+1)K_{r-1}(x)$, the smallest root $x_1(t)$ is the smallest eigenvalue of the symmetric $t \times t$ tridiagonal Jacobi matrix $J_t$ ($0 \le m \le t-1$) with diagonal $d_m = (3n-2m)/4$ and positive off-diagonal $+e_m = \frac{1}{4}\sqrt{3(m+1)(n-m)}$. Testing $J_t$ with an **alternating** bump vector $v_m = (-1)^m \phi_m$ supported on $[t-\lfloor n^{2/3}\rfloor, t-1]$ (turning the off-diagonal terms negative: $-2\sum e_m \phi_m \phi_{m+1}$) gives $x_1(t)/n \le \frac{3}{4} - \frac{t}{2n} - \frac{1}{2}\sqrt{3\frac{t}{n}(1-\frac{t}{n})} + O(n^{-1/3})$. Meanwhile, by **Gershgorin's circle theorem** on $J_{t+1}$, every eigenvalue satisfies $\lambda \ge \min_{0 \le m \le t}(d_m - e_m - e_{m-1})$ ($e_{-1}=e_t=0$), which yields $x_1(t+1) \ge n(g_4(t/n) - o(1)) = \Omega(n)$ whenever $\tau = t/n < 3/4$. Choosing any $\tau < \delta_{\mathrm{GV}}$ gives $\frac{3(n-\lfloor \tau n \rfloor)}{x_1(\lfloor \tau n \rfloor+1)}\binom{n}{\lfloor \tau n \rfloor} 3^{\lfloor \tau n \rfloor} = 2^{n(H_2(\tau)+\tau\log_2 3 + o(1))} < 2^n$ for large $n$, forcing $k_{\max}(n) < x_1(\lfloor \tau n \rfloor)$. Letting $\tau \nearrow \delta_{\mathrm{GV}}$ proves $\limsup_{n\to\infty} k_{\max}(n)/n \le \delta_{\mathrm{MRRW1}} < 1/3$. $\square$

### 7.3 Positioning $\delta_{\mathrm{MRRW1}} \approx 0.31610$ Against Zhang & Chen (`arXiv:2611.35732`)

Zhang & Chen (*The first and second linear programming bounds for quantum codes and their spectral improvements*, `arXiv:2611.35732` v2, Dec 2026) strengthen both the Ashikhmin–Litsyn first LP bound and the second quantum LP bound over the full **positive-rate** regime $R_2(\delta) > 0$ using spectral projector fields on Hamming annuli and signed overlap matrices on constant-weight layers. Here we specialize their exact equations to qubits ($q=2$, $Q=q^2=4$, $A=3$, $B=2$, $\gamma=1$, $H(a)=h(a)+a\log_2 3$, $g_4(a)=(\sqrt{3(1-a)}-\sqrt{a})^2/4$) and prove that their improvements **leave the zero-rate ($R=0$) single-state asymptotic threshold unchanged at $\delta_{\mathrm{MRRW1}} \approx 0.316099683370$**:

1. **Zero-rate ($K=1$) identification:** A $k$-uniform pure $n$-qubit state $|\psi\rangle$ is an exact quantum code $((n, K=1, d=k+1))_2$ of rate $R = n^{-1}\log_2 K = 0$ and relative distance $\delta = (k+1)/n$. In Zhang & Chen's Eq. (2), $K=1$ implies $A_y = |\operatorname{Tr}(P W_y)|^2/K^2 = \operatorname{Tr}(P W_y P W_y^\dagger)/K = B_y$ for **every** Pauli word $y$ (i.e., there is no distinction between pure and general/degenerate codes at $K=1$). Consequently, the positive-weight $B_y \ge A_y$ slack that restricts positive-rate LP proofs to the first contact distance $\delta_c$ disappears at $K=1$ (as used in Theorem 7.2 via `f(w) <= 0` for all $w \ge a$).

2. **First bound & spectral improvements (`Theorem 1`, `Eqs. (23), (32)–(40)`):**
   - Ashikhmin & Litsyn (1999) originally proved $R_2(\delta) \le L_1(\delta) = H(g_4(\delta)) - 1$ (`Eq. (8)`) only up to the first positive-weight contact $\delta_c = g_4(a_c)$, where a positive displacement density $x_c \in (0, g_4(a_c))$ ties the origin exponent in `Gamma(a, x) = E_a(x) - C_a(x)` (`Eq. (22)`). From `Eq. (23)` and p. 13 (`t_c in (663084/10^5, 663085/10^5)`), verified in zero-float rational arithmetic in `verify.py` (`[5/7]`) and to 100 digits in `independent_check.py` (`[6/6]`):
     $$t_c \approx 6.63084358, \quad a_c \approx 0.18996565 > \delta_{\mathrm{GV}} \approx 0.18928962,$$
     $$\delta_c = g_4(a_c) \approx 0.31529814 < \delta_{\mathrm{MRRW1}} \approx 0.31609968, \quad L_1(\delta_c) = H(a_c) - 1 \approx 0.00248802 > 0.$$
   - `Theorem 1` (`Eqs. (1), (35)–(36)`) proves strict improvement $R_2(\delta) \le L_1^{\mathrm{sp}}(\delta) < L_1(\delta)$ on $(0, \delta_c]$ plus a perturbative $o(1)$ neighborhood $\delta_b = \delta_c + \sigma h(b)$ ($b \to 0^+$) with retained gain $\kappa_c = 1 - H'(a_c)/G_c \approx 0.334439 > 1/3$ ($H'(a_c) \approx 3.677207 < 92/25$, $G_c \approx 5.524974 > 138/25$). Crucially, $\delta_c + o(1) < 0.31530$ stays strictly below $\delta_{\mathrm{MRRW1}}$, where $L_1(\delta_c) > 0$.
   - For fixed spectral density $b > 0$, optimizing `U_{1,+}(delta)` via `Eqs. (39)–(40)` (`Delta_*(a, b; delta)`), `independent_check.py` (`[6/6]`) verifies that `U_{1,+}(0.3150) < L_1(0.3150)` with $b > 0$, whereas by $\delta = 0.3155$ (and at $\delta = \delta_{\mathrm{MRRW1}}$) the optimizer collapses to $b = 0$ with $U_{1,+}(\delta) = L_1(\delta)$. Above $\delta_c$, positive-weight intersection/exchange terms in `Eq. (40)` cancel the $-h(b) - b$ origin gain, while at $b = 0$ the spectral threshold $\Lambda_H(a, 0) > 1 - 4\delta/3$ forces $a \ge g_4(\delta) > \delta_{\mathrm{GV}}$ for all $\delta < \delta_{\mathrm{MRRW1}}$, so `L_1^{sp}` and `U_{1,+}` remain strictly positive on $(0, \delta_{\mathrm{MRRW1}})$.

3. **Second bound, signed layers (`L_2^{sp} = U_{2,J}`), channel optimization (`V_2`), and the zero-rate endpoint (`Eqs. (6)–(7), (10), (12), (18), (59), (62), (66)`):**
   - Both the second bound `U_{2,0}(delta)` (`Eqs. (6), (12)`), its signed spectral strengthening `U_{2,J}(delta)` (`Theorem 2`, `Eq. (59)`, strictly beating `U_{2,0}` on $0 < \delta < \delta_*$), and the binary channel transfer `V_2(delta, b)` (`Proposition 1`, `Eq. (66)`) bound the rate via the layer supremum
     $$G_{a,\delta}(\ell) = 1 + \sup_{0 \le x \le \delta} \big\{ C_a(x) - [Z_a(x) - \ell]_+ \big\} \qquad (\text{Eq. }(10)).$$
   - First, Zhang & Chen's explicit zero-rate endpoint construction (`Eq. (7)` & `Eq. (62)`, p. 19) gives $R_2(\delta) = 0$ for $\delta \ge \delta_* = D_{\mathrm{sh}}(a_*) = g_4(a_*)$ ($D_{\mathrm{sh}}(a) = 2a - \frac{4}{3}a^2$), where `verify.py` (`[5/7]`, zero floats) and `independent_check.py` (`[6/6]`, 100 digits) establish:
     $$a_* \approx 0.18384175 < \delta_{\mathrm{GV}}, \qquad H(a_*) \approx 0.97979191 < 1,$$
     $$\delta_c < \delta_{\mathrm{MRRW1}} \approx 0.31609968 < \frac{3 - \sqrt{3}}{4} \approx 0.31698730 < \delta_* \approx 0.32261978.$$
     Thus the explicit `Eq. (62)` endpoint $\delta_* \approx 0.322620$ sits strictly **above** both Rains' asymptotic limit $(3-\sqrt{3})/4$ and $\delta_{\mathrm{MRRW1}}$.
   - Second, because $G_{a,\delta}(\ell)$ in `Eq. (10)` is monotonically non-decreasing in the local layer cost $\ell \ge 0$, even replacing any layer cost $L_0$, $L_J$, or $a\log_2 3 + b$ by the impossible floor $\ell = 0$ satisfies:
     - For $a \le a_*$, `Lemma 1` (`Eq. (18)`) gives exact equality $G_{a,\delta_{\mathrm{MRRW1}}}(0) = 1 - H(a) \ge 1 - H(a_*) \approx 0.020208 > 0$.
     - Across all radii $0 < a < 1$, `independent_check.py` (`[6/6]`) verifies $\inf_{0 < a < 1} G_{a,\delta_{\mathrm{MRRW1}}}(0) \approx 0.001569 > 0$.
     Hence none of `U_{2,0}`, `U_{2,J}`, or `V_2` can vanish at or below $\delta_{\mathrm{MRRW1}}$.
   - Third, enlarging local matrices to all signed layer duals (`U_{2,+}`) is shown via `Eq. (64)` to have the same exponential optimum as the full quantum two-point LP (`Eq. (3)`), which at $K=1$ ($A_y = B_y$ for every $y$) coincides with the one-point LP whose zero-rate threshold is $\delta_{\mathrm{MRRW1}}$.

**Conclusion:** The breakthroughs in `arXiv:2611.35732` sharpen positive-rate upper bounds across $R_2(\delta) > 0$, whereas the best known asymptotic zero-rate single-state upper bound for $k$-uniform pure $n$-qubit states remains $\delta_{\mathrm{MRRW1}} \approx 0.316099683370$. Accordingly, the open asymptotic interval $[\delta_{\mathrm{GV}}, \delta_{\mathrm{MRRW1}}] \approx [0.18929, 0.31610]$ is unchanged. $\square$

---

## 8. Verification Summary

- `verify.py` (stdlib-only, zero floats): checks graph-state stabilizer weights ($n=2..24$), all 32 exact rational Farkas LP duals ($n=1..30$ plus $n=101, 102$), exact rational $(7,3)$ Terwilliger SDP dual matrices via exact $LDL^T$ pivots, zero-float rational GV/MRRW1 brackets and finite-$n$ certificates ($n=1000, 2000$), zero-float rational inequalities for the Zhang & Chen (`arXiv:2611.35732`) contact $\delta_c < \delta_{\mathrm{MRRW1}}$ and second-bound zero-rate crossing $(3-\sqrt{3})/4 < \delta_*$ with $H(a_*) < 1$, and 8 adversarial negative controls (`check_output.txt`).
- `independent_check.py`: constructs explicit $2^n$-dimensional graph statevectors ($n=2..10$) and traces all $\binom{n}{k}$ marginals to $\le 10^{-12}$, verifies shadow transforms ($n=1,2,3$), MacWilliams self-duality, contour formula, and Christoffel–Darboux algebra symbolically in SymPy, cross-checks all 32 LP duals at 200-digit `mpmath` precision, validates the full $256 \times 256$ $n=4$ Terwilliger block diagonalization plus $(7,3)$ Schur–Weyl dimensions ($16384$) and NumPy eigenvalues, verifies $\delta_{\mathrm{GV}}, \delta_{\mathrm{MRRW1}}$ to 100 digits and $n=2000$ Jacobi roots, and independently checks $\delta_c, \kappa_c, \delta_*$, $U_{1,+}(\delta)$ (`Eqs. (39)–(40)`), and the layer-cost floor $\inf_a G_{a,\delta_{\mathrm{MRRW1}}}(0) > 0.0015 > 0$ from `arXiv:2611.35732` (`check_output.txt`).

---

## References

- E. M. Rains, *Quantum shadow enumerators*, IEEE Trans. Inf. Theory 45(7), 2361–2366 (1999), arXiv:quant-ph/9611001.
- A. Ashikhmin and S. Litsyn, *Upper bounds on the size of quantum codes*, IEEE Trans. Inf. Theory 45(4), 1206–1215 (1999), arXiv:quant-ph/9709049.
- I. Bengtsson and K. Życzkowski, *A brief introduction to multipartite entanglement*, arXiv:1612.07747 (2016).
- F. Huber, O. Gühne, and J. Siewert, *Absolutely maximally entangled states of seven qubits do not exist*, Phys. Rev. Lett. 118, 200502 (2017), arXiv:1608.06228.
- F. Huber, C. Eltschka, J. Siewert, and O. Gühne, *Bounds on absolutely maximally entangled states from shadow inequalities, and the quantum MacWilliams identity*, J. Phys. A 51, 175301 (2018), arXiv:1708.06298.
- G. A. Munné, A. Nemec, and F. Huber, *SDP bounds on quantum codes*, arXiv:2408.10323 (2024).
- G. A. Munné and F. Huber, *SDP bounds on quantum codes: rational certificates*, arXiv:2603.19901 (2026).
- Y.-X. Zhang and J.-L. Chen, *The first and second linear programming bounds for quantum codes and their spectral improvements*, arXiv:2611.35732v2 (2026).
