# Rigorous Derivation and Bounds for the Unassisted Quantum Capacity of the Equal-Rate XZ Pauli Channel (PC-8724)

## 1. Channel Definition and Exact Representations

The equal-rate independent $XZ$ (BB84) qubit Pauli channel $\mathcal{C}_p : \mathcal{B}(\mathbb{C}^2) \to \mathcal{B}(\mathbb{C}^2)$ for error parameter $p \in (0, 1/2)$ acts by independent bit-flip and phase-flip channels:
$$\mathcal{C}_p = \mathcal{N}_p^X \circ \mathcal{N}_p^Z = \mathcal{N}_p^Z \circ \mathcal{N}_p^X, \qquad \mathcal{N}_p^P(\rho) = (1-p)\rho + p P \rho P \quad (P \in \{X, Z\}).$$
In the Pauli basis $\{I, X, Y, Z\}$, its Kraus probability vector is
$$q_I = (1-p)^2, \qquad q_X = q_Z = p(1-p), \qquad q_Y = p^2.$$

### Lemma 1 ($Y$-Basis Real Diagonal Form)
Let $U_Y = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 & 1 \\ i & -i \end{pmatrix}$ map the computational basis $\{|0\rangle, |1\rangle\}$ to the $Y$-eigenbasis $\{|{+}i\rangle, |{-}i\rangle\}$, where $Y|{+}i\rangle = |{+}i\rangle$ and $Y|{-}i\rangle = -|{-}i\rangle$. Because $X$ and $Z$ swap $|{+}i\rangle \leftrightarrow |{-}i\rangle$ while $I$ and $Y$ preserve them, $\mathcal{C}_p$ takes the real diagonal-transfer form in the $Y$-basis:
$$\mathcal{C}_p(|0\rangle\langle 0|_Y) = (1-f)|0\rangle\langle 0|_Y + f|1\rangle\langle 1|_Y, \qquad \mathcal{C}_p(|1\rangle\langle 1|_Y) = f|0\rangle\langle 0|_Y + (1-f)|1\rangle\langle 1|_Y,$$
$$\mathcal{C}_p(|0\rangle\langle 1|_Y) = (1 - 2p)|0\rangle\langle 1|_Y, \qquad \mathcal{C}_p(|1\rangle\langle 0|_Y) = (1 - 2p)|1\rangle\langle 0|_Y,$$
where $f := 2p(1-p)$. Moreover, because its Pauli eigenvalues $(1, 1-2p, (1-2p)^2, 1-2p)$ are isotropic in the $XZ$-plane, $\mathcal{C}_p$ commutes with all $Y$-axis rotations $e^{i\phi Y}$.

---

## 2. Exact Zero-Capacity Boundary ($p \ge p_0$) and Flagged-AD Upper Bound ($0 < p < p_0$)

### Theorem 1 (Exact Rotated Amplitude-Damping Decomposition)
Let $\mathcal{A}_\gamma$ denote the qubit amplitude-damping channel with Kraus operators $K_0 = |0\rangle\langle 0| + \sqrt{1-\gamma}\,|1\rangle\langle 1|$ and $K_1 = \sqrt{\gamma}\,|0\rangle\langle 1|$, and let $V = \frac{I + iX}{\sqrt{2}}$ (satisfying $V Z V^\dagger = +Y$, $V X V^\dagger = X$, $V Y V^\dagger = -Z$). Set $\gamma(p) := 4p(1-p) \in (0, 1)$, so that $\sqrt{1-\gamma} = 1 - 2p$ for $p \in [0, 1/2]$, and define the two unitarily conjugate rotated amplitude-damping channels:
$$\mathcal{D}_+(\rho) := V \mathcal{A}_\gamma(V^\dagger \rho V) V^\dagger, \qquad \mathcal{D}_-(\rho) := X \mathcal{D}_+(X\rho X) X = (XV) \mathcal{A}_\gamma((XV)^\dagger \rho (XV)) (XV)^\dagger.$$
Then for every $p \in [0, 1/2]$,
$$\mathcal{C}_p = \frac{1}{2}\mathcal{D}_+ + \frac{1}{2}\mathcal{D}_-$$
holds identically as CPTP maps.

*Proof.* Computing the Pauli-twirl / Bell-Choi weights of $\frac{1}{2}(\mathcal{D}_+ + \mathcal{D}_-)$: the off-diagonal Choi coherence terms cancel under $X$-conjugation, leaving a Pauli channel with Bell probabilities
$$w_I = \frac{1}{2}\!\left(1 - \frac{\gamma}{2} + \sqrt{1-\gamma}\right) = \frac{1}{2}\big(1 - 2p(1-p) + 1 - 2p\big) = (1-p)^2 = q_I,$$
$$w_X = w_Z = \frac{\gamma}{4} = p(1-p) = q_X = q_Z, \qquad w_Y = \frac{1}{2}\!\left(1 - \frac{\gamma}{2} - \sqrt{1-\gamma}\right) = p^2 = q_Y.$$
Since all matrix elements on the canonical matrix basis $E_{ab} = |a\rangle\langle b|$ agree identically (verified symbolically in $\mathbb{Q}$ and numerically to $< 10^{-15}$), the channel identity holds for all $p \in [0, 1/2]$. $\square$

### Corollary 1 (Exact Antidegradability Certificate at $p_0 = (2 - \sqrt{2})/4$)
At $p_0 = \frac{2 - \sqrt{2}}{4} \approx 0.1464466094$, we have $\gamma(p_0) = 4p_0(1-p_0) = \frac{1}{2}$ in $\mathbb{Q}(\sqrt{2})$. For $\mathcal{A}_\gamma$, its complementary channel satisfies $\mathcal{A}_\gamma^c = \mathcal{A}_{1-\gamma}$ identically in the $\{K_0, K_1\}$ basis, so at $\gamma = 1/2$, $\mathcal{A}_{1/2}^c = \mathcal{A}_{1/2}$. Using the 4-Kraus decomposition $\{\frac{1}{\sqrt{2}} V K_0 V^\dagger, \frac{1}{\sqrt{2}} V K_1 V^\dagger, \frac{1}{\sqrt{2}} XV K_0 (XV)^\dagger, \frac{1}{\sqrt{2}} XV K_1 (XV)^\dagger\}$ of $\mathcal{C}_{p_0}$, the environment output $\mathcal{C}_{p_0}^c(\rho)$ contains orthogonal $2\times 2$ diagonal blocks $E_{00} = \frac{1}{2}\mathcal{A}_{1/2}(V^\dagger \rho V)$ and $E_{11} = \frac{1}{2}\mathcal{A}_{1/2}((XV)^\dagger \rho (XV))$. Defining the CPTP antidegrading map $\Phi : \mathcal{B}(\mathbb{C}^4) \to \mathcal{B}(\mathbb{C}^2)$ by
$$\Phi(E) := V E_{00} V^\dagger + (XV) E_{11} (XV)^\dagger,$$
we obtain $\Phi \circ \mathcal{C}_{p_0}^c = \mathcal{C}_{p_0}$ identically (verified algebraically in $\mathbb{Q}(\sqrt{2})$ in `verify.py` and numerically to $4.44\times 10^{-16}$ in `independent_check.py`). Because $\mathcal{C}_p$ for $p \in (p_0, 1/2]$ satisfies $\mathcal{C}_p = \mathcal{C}_{\tilde{p}} \circ \mathcal{C}_{p_0}$ with $\tilde{p} = (p - p_0)/(1 - 2p_0) \in (0, 1/2]$, $\mathcal{C}_p$ is antidegradable and hence $Q(\mathcal{C}_p) = 0$ for all $p \in [p_0, 1/2]$.

### Theorem 2 (Smith–Smolin Flagged-AD Upper Bound and Proof Against Max-Rains)
**Prior Literature Attribution:** The flagged amplitude-damping upper bound below was originally established by **Smith and Smolin** (*Additive extensions of a quantum channel*, arXiv:0712.2471, §IV.B, Lemmas 10–11, Eqs. (42)–(45)) for both the quantum capacity $Q(\mathcal{C}_p)$ and the private capacity $P(\mathcal{C}_p)$ (using the equivalent $Y$-conjugated flagged extension $T_p^{\mathrm{BB84}}(\rho) = \frac{1}{2}\mathcal{N}^{\mathrm{ad}}_{\gamma}(\rho)\otimes|0\rangle\langle 0| + \frac{1}{2}Y\mathcal{N}^{\mathrm{ad}}_{\gamma}(Y\rho Y)Y\otimes|1\rangle\langle 1|$ after Clifford conjugation). Here we provide an independent derivation via Theorem 1 and the flagged-extension framework of Kianvash–Fanizza–Giovannetti (`arXiv:2008.02461`), together with exact rational verification and $\mathbb{Q}(\sqrt{2})$ endpoint certification.

For every $p \in [0, p_0)$, we have $\gamma = 4p(1-p) < 1/2$. Define the classical-flagged extension $\hat{\mathcal{C}}_p : \mathcal{B}(\mathbb{C}^2) \to \mathcal{B}(\mathbb{C}^2 \otimes \mathbb{C}^2)$ by
$$\hat{\mathcal{C}}_p(\rho) := \frac{1}{2} \mathcal{D}_+(\rho) \otimes |0\rangle\langle 0|_F + \frac{1}{2} \mathcal{D}_-(\rho) \otimes |1\rangle\langle 1|_F.$$
1. **Degradability**: Since $\mathcal{A}_\lambda \circ \mathcal{A}_\gamma = \mathcal{A}_{1-\gamma} = \mathcal{A}_\gamma^c$ holds identically for $\lambda := \frac{1-2\gamma}{1-\gamma} \in (0, 1)$ when $\gamma < 1/2$, both $\mathcal{D}_+$ and $\mathcal{D}_-$ are degradable with explicit CPTP degrading maps $\mathcal{W}_+(\sigma) = \mathcal{A}_\lambda(V^\dagger \sigma V)$ and $\mathcal{W}_-(\sigma) = \mathcal{A}_\lambda((XV)^\dagger \sigma (XV))$. Measuring the classical flag $F$ and conditionally applying $\mathcal{W}_+$ or $\mathcal{W}_-$ degrades $\hat{\mathcal{C}}_p$ to $\hat{\mathcal{C}}_p^c$.
2. **Capacity Evaluation**: Since $\mathcal{C}_p = \mathrm{Tr}_F \circ \hat{\mathcal{C}}_p$ and $\hat{\mathcal{C}}_p$ is degradable, data processing and additivity of coherent/private information for degradable channels give $Q(\mathcal{C}_p) \le P(\mathcal{C}_p) \le Q(\hat{\mathcal{C}}_p) = \max_{\rho} I_c(\rho, \hat{\mathcal{C}}_p)$.
3. **Symmetry Reduction**: By concavity of $I_c(\rho, \hat{\mathcal{C}}_p)$ in $\rho$ for degradable channels together with Pauli covariance of $\hat{\mathcal{C}}_p$ ($I, Y$ preserve the flag while $X, Z$ swap $|0\rangle_F \leftrightarrow |1\rangle_F$), the global maximizer is $\rho = I/2$. Evaluating $S(\mathcal{A}_\gamma(I/2)) - S(\mathcal{A}_{1-\gamma}(I/2))$ gives the Smith–Smolin bound:
$$Q(\mathcal{C}_p) \le P(\mathcal{C}_p) \le Q_{\mathrm{UB}}^{\mathrm{SS}}(p) := H_2\!\left(\frac{(1-2p)^2}{2}\right) - H_2\big(2p(1-p)\big) \qquad \forall p \in [0, p_0].$$

**Comparison with Bell-Diagonal Max-Rains Bound ($\Upsilon(\mathcal{C}_p) = 1 + 2\log_2(1-p)$):**
We prove analytically that $Q_{\mathrm{UB}}^{\mathrm{SS}}(p) < 1 + 2\log_2(1-p)$ for all $p \in (0, 1 - 1/\sqrt{2})$ (including $(0, p_0]$):
- For $p \in (0, p_0]$, set $f := 2p(1-p) \in (0, 1/4]$. By concavity of $H_2$ on $[0, 1/4]$, $H_2(f) \ge 4H_2(1/4)f > 3f = 6p(1-p)$ since $4H_2(1/4) = 8 - 3\log_2 3 \approx 3.2451 > 3$. Meanwhile, $\ln(1-p) \le -p - p^2/2$ implies $-2\log_2(1-p) \le \frac{2}{\ln 2}(p + p^2/2) \approx 2.8854p(1 + p/2) < 6p(1-p)$ on $(0, p_0]$. Using $H_2((1-2p)^2/2) \le 1$,
  $$Q_{\mathrm{UB}}^{\mathrm{SS}}(p) \le 1 - H_2\big(2p(1-p)\big) < 1 + 2\log_2(1-p).$$
- For $p \in (p_0, 1 - 1/\sqrt{2})$, $Q_{\mathrm{UB}}^{\mathrm{SS}}(p) < 0 < 1 + 2\log_2(1-p)$.

**Low-Noise Behavior Relative to $1 - 2H_2(p)$:**
While $Q_{\mathrm{UB}}^{\mathrm{SS}}(0) = 1$ and matches the leading $-2p\log_2(1/p)$ term, it does **not** vanish to $o(p)$ relative to single-letter hashing $1 - 2H_2(p)$. Expanding $2H_2(p) - H_2(2p(1-p)) = 2p\log_2(2p) - 2p\log_2 p + O(p^2\log(1/p)) = 2p + O(p^2\log(1/p))$ and $1 - H_2((1-2p)^2/2) = O(p^2)$ yields an explicit $+2p$ linear excess at small noise:
$$Q_{\mathrm{UB}}^{\mathrm{SS}}(p) - \big(1 - 2H_2(p)\big) = 2p + O\!\left(p^2\log\frac{1}{p}\right),$$
verified numerically as $+0.020139$ at $p=0.01$ and $+0.039831$ at $p=0.02$.

### 2.1 Quantitative Upper-Bound Comparison Across $p \in [0.005, 0.14]$

Because Smith–Smolin carries this $+2p$ low-noise gap, later bounds strictly outperform it at small and moderate $p$, whereas Smith–Smolin becomes strictly tightest in the high-noise superadditivity regime near $p_0$:

1. **Leditzky–Leung–Smith (`arXiv:1705.04335`, Thm. 6, Eq. (9) & Thm. 17)**: Using approximate degradability with $\mathcal{C}_s^c$ ($|E|=4$, continuity remainder $f_1(\eta) = \frac{\eta}{2}\log_2 3 + 2\eta + H_2(\eta/2) + (1+\eta/2)H_2(\eta/(2+\eta))$, where $\eta = \min_s \frac{1}{2}\|J(\mathcal{C}_p^c - \mathcal{C}_s^c\circ \mathcal{C}_p)\|_1 \le 16p^2 + O(p^{5/2})$), LLS achieves $Q(\mathcal{C}_p) \le 1 - 2H_2(p) + O(p^2 \log(1/p))$ asymptotically and beats Smith–Smolin on **$p \in (0, 0.008234)$** (crossover $p^* \approx 0.008234$; at $p=0.005$, LLS gives $0.915843 < Q_{\mathrm{UB}}^{\mathrm{SS}} = 0.919253$). However, $f_1(\eta)$ loses tightness by $p=0.01$ ($0.862048 > 0.858552$) and exceeds $1$ for $p \ge 0.07$.
2. **Wang (`[Wan21]`, reproduced as $a=b=1, c=0$ in KFG Eq. (54))**: This 2-flag degradable extension strictly improves over LLS across all of $[0.001, 0.14]$ and beats Smith–Smolin on **$p \in (0, 0.063763)$** (crossover $p^* \approx 0.063763$; e.g. $0.449770$ vs $0.454665$ at $p=0.06$).
3. **Kianvash–Fanizza–Giovannetti $Q_{f\min}$ (`arXiv:2008.02461`, Prop. 5.1 Eq. (39) & Sec. 5.5 Eq. (54))**: Optimizing the 3-parameter 4-flag degradable ansatz $(a, b, c)$ with $\alpha = a\sqrt{p/(1-p)}$, $\beta = bp/(1-p)$, $\gamma = c\sqrt{p/(1-p)}$ strictly beats Wang across all $p \in (0, 0.14]$ and is the **tightest upper bound on $p \in (0, 0.099592)$** (e.g. $0.263817$ vs $0.277813$ at $p=0.09$).
4. **Smith–Smolin (`arXiv:0712.2471`, §IV.B)**: Crosses below $Q_{f\min}$ at $p^* \approx 0.099592$ and is **strictly the tightest upper bound among all five bounds across $p \in [0.0996, p_0 \approx 0.14645]$** — covering the entire superadditivity & high-noise regime $p \in [0.1095, 0.1180]$ — and closes cleanly to $0$ at $p_0$.

All five upper bounds are evaluated and cross-checked in 100-digit `mpmath` in `independent_check.py` Section 4:

| $p$ | $Q^{(1)}$ | LLS (`opt_s`) | Wang (`1,1,0`) | KFG $Q_{f\min}$ | Smith–Smolin | Max-Rains $\Upsilon$ | Tightest UB |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 0.005 | 0.909171 | 0.915843 | 0.910637 | **0.910007** | 0.919253 | 0.985537 | KFG $Q_{f\min}$ |
| 0.010 | 0.838414 | 0.862048 | 0.843462 | **0.841360** | 0.858552 | 0.971001 | KFG $Q_{f\min}$ |
| 0.020 | 0.717119 | 0.799788 | 0.734013 | **0.727307** | 0.756950 | 0.941707 | KFG $Q_{f\min}$ |
| 0.040 | 0.515416 | 0.798640 | 0.569689 | **0.549797** | 0.592112 | 0.882213 | KFG $Q_{f\min}$ |
| 0.060 | 0.345110 | 0.915205 | 0.449770 | **0.414139** | 0.454665 | 0.821465 | KFG $Q_{f\min}$ |
| 0.080 | 0.195642 | 1.113841 | 0.359935 | **0.307935** | 0.333755 | 0.759412 | KFG $Q_{f\min}$ |
| 0.090 | 0.127060 | 1.234965 | 0.323846 | **0.263817** | 0.277813 | 0.727877 | KFG $Q_{f\min}$ |
| 0.100 | 0.062009 | 1.366558 | 0.292750 | 0.224947 | **0.224304** | 0.695994 | Smith–Smolin |
| 0.110 | 0.000168 | 1.506026 | 0.266131 | 0.190899 | **0.172916** | 0.663754 | Smith–Smolin |
| 0.118 | 0.000000 | 1.668931 | 0.247766 | 0.166893 | **0.133161** | 0.637701 | Smith–Smolin |
| 0.120 | 0.000000 | 1.709865 | 0.243556 | 0.161319 | **0.123396** | 0.631151 | Smith–Smolin |
| 0.130 | 0.000000 | 1.914907 | 0.224661 | 0.135907 | **0.075537** | 0.598175 | Smith–Smolin |
| 0.140 | 0.000000 | 2.119607 | 0.209132 | 0.114404 | **0.029169** | 0.564817 | Smith–Smolin |

*(Verification scope note: `verify.py`'s `verify_bounds_table` checks the 16 `certificates.json` rows containing `q1_hashing`, `ub_ad_flagged` = Smith–Smolin, and `ub_upsilon_rains` = Max-Rains in 65-digit zero-float intervals, while all five bounds including LLS, Wang, and KFG $Q_{f\min}$ are verified independently in `independent_check.py` Section 4.)*

---

## 3. Finite-Blocklength Constructive Lower Bounds

### 3.1 Single-Use Quantum Capacity $Q^{(1)}(\mathcal{C}_p) = \max\{0, 1 - 2H_2(p)\}$ and Stabilizer Baselines

Unlike degradable channels, $\mathcal{C}_p$ is not degradable for $0 < p < p_0$, so maximizing $I_c(\mathcal{C}_p, \rho)$ over arbitrary mixed single-qubit states $\rho \in \mathcal{D}(\mathbb{C}^2)$ is nontrivial (when $1 - 2H_2(p) < 0$, pure inputs give $I_c = 0 > 1 - 2H_2(p)$). The exact identity
$$Q^{(1)}(\mathcal{C}_p) = \max\{0, 1 - 2H_2(p)\}, \qquad p \in [0, 1/2],$$
holds rigorously (as proved in Community Review `#3299`, and verified numerically over general single-qubit Bloch inputs to $< 10^{-9}$ in `independent_check.py` Section 4):

*Proof of $Q^{(1)}(\mathcal{C}_p) = \max\{0, 1 - 2H_2(p)\}$.* By antidegradability it suffices to treat $0 < p \le p_0$. By $XZ$-plane unitary covariance (`Lemma 1`), any input state can be taken with Bloch vector $(x, y, 0)$. Set $t := (1-2p)^2 \in [1/2, 1)$, $u := 1 - x^2 - y^2 \in [0, 1]$, and $w := 1 - t x^2 - t^2 y^2$. Define $h(v) := H_2\!\left(\frac{1 + \sqrt{1-v}}{2}\right)$ and $F := 1/h'$ on $(0, 1]$; since $2(\ln 2)h'(v) = \int_0^1 (1 - z^2 + v z^2)^{-1}\,dz$ has positive second derivative by Cauchy–Schwarz, $F$ is strictly increasing and concave on $(0, 1]$. Next, the $4\times 4$ environment exchange matrix $(\mathcal{C}_p^c(\rho))_{kl} = \sqrt{q_k q_l}\operatorname{Tr}(P_l P_k \rho)$ has characteristic polynomial
$$\lambda^4 - \lambda^3 + \left(\frac{s}{4} - \frac{d}{8}\right)\lambda^2 - \frac{d}{16}\lambda + \left(\frac{d}{16}\right)^2, \qquad d := (1-t)^2 u, \quad s := w - (2t-1)u,$$
whose roots equal $\frac{1}{4}(1 \pm \sqrt{1-a})(1 \pm \sqrt{1-b})$ where $a \le b$ solve $z^2 - s z + d = 0$ with $1 - t \le b \le 1 - t^2$ and $(1-a)(1-b) = t^2 + t(1-t)x^2$. Hence $I_c(\mathcal{C}_p, \rho) = h(w) - h(a) - h(b)$ with $w = a + b + \lambda a b$ and $\lambda := (2t-1)/(1-t)^2$.
1. At fixed $b$, $0 \le a \le 1 - t^2/(1-b)$ and $\partial_a[h(w) - h(a) - h(b)]$ has the sign of $(1 + \lambda b)F(a) - F(w)$, whose $a$-derivative $(1 + \lambda b)(F'(a) - F'(w)) \ge 0$ by concavity of $F$ and $w \ge a$. Thus any maximizer lies at an endpoint: $a = 0$ (pure state, $I_c = 0$) or $x = 0$ ($Y$-axis).
2. On the $Y$-axis ($x = 0$, $y^2 = 1-u$), $I_c = h(1 - t^2 + t^2 u) - H_2(f) - m_1 h(c_1 u) - m_2 h(c_2 u)$ where $f = 2p(1-p)$, $m_1 = 1-f$, $m_2 = f$, $c_1 = (f/(1-f))^2$, and $c_2 = 1$. Setting $r_i := c_i h'(c_i u)$ and $G := (\sum_i m_i r_i)^{-1}$, the $u$-derivative has the sign of $t^2 G - F(w)$, which is again nondecreasing in $u$ since $G' = (\sum_i m_i r_i^2 F'(c_i u))/(\sum_i m_i r_i)^2 \ge F'(w)$ by $c_i u \le w$, concavity/monotonicity of $F$, and weighted Cauchy–Schwarz. Hence the maximum on $u \in [0, 1]$ occurs at an endpoint: $u = 0$ ($I_c = 0$) or $u = 1$ ($\rho = I/2$, giving $I_c = 1 - 2H_2(p)$). $\square$

Accordingly, $Q^{(1)}(\mathcal{C}_p) > 0$ for $p < p_{\mathrm{hash}} \approx 0.11002786$ and $Q^{(1)}(\mathcal{C}_p) = 0$ for $p \ge p_{\mathrm{hash}}$. For reference stabilizer baselines (`I_c = k - H(L_X | S_Z) - H(L_Z | S_X)` for CSS codes):
- Standard $[[5,1,3]]$ and Steane $[[7,1,3]]$ codes fail below $p = 0.110$ (`-0.001119` and `-0.000822` at $p = 0.110$).
- $m$-qubit repetition codes (`[[m, 1]]`) peak near $p = 0.112$ (`m=5` gives $+5.88\times 10^{-5}$ at $p=0.112$, negative at $p=0.1125$).
- 2-level concatenated Shor codes `[[m_1 m_2, 1]]` (`m1 <= 7, m2 <= 150`) reach $+9.64\times 10^{-6}$ at `(5, 39)`, $p=0.1125$, and vanish before $p=0.1128$ (`(5, 39)` gives $-2.38\times 10^{-5}$ at $p=0.113$).

### 3.2 $Y$-Parity Permutation-Invariant Codes in $\mathrm{Sym}^n(\mathbb{C}^2)$

For an odd-$n$ bipartite state $|\Psi^{(n)}\rangle_{R A^n} = |0\rangle_R |\phi_0\rangle_{A^n} + |1\rangle_R |\phi_1\rangle_{A^n}$ with $|\phi_0\rangle, |\phi_1\rangle \in \mathrm{Sym}^n(\mathbb{C}^2)$, we place $|\phi_0\rangle$ on even $Y$-basis Dicke states $|D_w^n\rangle_Y$ ($w \in \{0,2,\dots\}$) and $|\phi_1\rangle$ on odd $Y$-basis Dicke states ($w \in \{1,3,\dots\}$):
$$|\Psi^{(n)}\rangle_{R A^n} = \frac{1}{\|x\|_2}\left(|0\rangle_R \sum_{w\text{ even}} x_w |D_w^n\rangle_Y + |1\rangle_R \sum_{w\text{ odd}} x_w |D_w^n\rangle_Y\right), \qquad x \in \mathbb{Q}^{n+1}.$$

Because $\mathcal{C}_p^{\otimes n}$ commutes with $S_n$, Schur–Weyl duality $(\mathbb{C}^2)^{\otimes n} \cong \bigoplus_{k=0}^{\lfloor n/2 \rfloor} \mathcal{Q}_{k} \otimes \mathcal{P}_{k}$ (with $\dim \mathcal{Q}_k = n - 2k + 1$ and $S_n$-irrep multiplicity $d_k = \binom{n}{k} - \binom{n}{k-1}$) block-diagonalizes both $\rho_{B^n}$ and $\rho_{RB^n}$ simultaneously:
$$\rho_{B^n} \cong \bigoplus_{k=0}^{\lfloor n/2 \rfloor} B_k \otimes I_{\mathcal{P}_k}, \qquad \rho_{RB^n} \cong \bigoplus_{k=0}^{\lfloor n/2 \rfloor} RB_k \otimes I_{\mathcal{P}_k},$$
where $B_k$ and $RB_k$ are the unnormalized single-copy blocks satisfying $\sum_k d_k \operatorname{Tr}(B_k) = \sum_k d_k \operatorname{Tr}(RB_k) = 1$, so $S(\rho_{B^n}) = \sum_k d_k S(B_k)$ and $S(\rho_{RB^n}) = \sum_k d_k S(RB_k)$ (if written instead with normalized factor $I_{\mathcal{P}_k}/d_k$, the first factor scales as $d_k B_k$).

In `verify.py`, expanding $|D_w^n\rangle_Y$ via exact rational Vandermonde inversion at nodes $t_j = -1 + \frac{2j}{n} \in \mathbb{Q}$ for $|u_t\rangle = |0\rangle_Y + t|1\rangle_Y$ reduces each channel image via $\mathrm{GL}(2)$ covariance to $(\det M_{t,s})^k \mathrm{Sym}^{n-2k}(M_{t,s})$. Next, $Z_Y$-parity decouples each $B_k$ and $RB_k$ into two checkerboard parity sub-blocks, and exact Pythagorean Givens rotations ($c = \frac{1-u^2}{1+u^2}$, $s = \frac{2u}{1+u^2}$ satisfying $c^2 + s^2 \equiv 1$ in $\mathbb{Q}$) reduce off-diagonal weights below $10^{-25}$. Finally, `pythagorean_jacobi_gershgorin` forms Gershgorin eigenvalue intervals $[l_{ii} - \bar{r}_i,\, u_{ii} + \bar{r}_i]$ and returns **independently sorted** lower and upper endpoints $\big[(\mathrm{sort}(l_{ii}-\bar{r}_i))_j,\, (\mathrm{sort}(u_{ii}+\bar{r}_i))_j\big]$:
- *Rigorous soundness under overlapping Gershgorin disks (Loewner + Weyl min-max)*: Writing any exact post-rotation symmetric sub-block as $M = D + E$ ($D_{ii} = M_{ii}$, $E_{ii} = 0$, $R_{ii} = \sum_{j\ne i}|E_{ij}|$), both $E + R$ and $R - E$ are diagonally dominant Hermitian matrices with nonnegative diagonal, hence positive semidefinite in the Loewner order: $D - R \preceq M \preceq D + R$. Replacing interval diagonals and off-diagonal radii by their sound enclosures gives diagonal matrices $L = \mathrm{diag}(l_{ii} - \bar{r}_i) \preceq M \preceq \mathrm{diag}(u_{ii} + \bar{r}_i) = U$. By **Weyl's monotonicity (min-max) theorem**, the $j$-th nondecreasing eigenvalue of $M$ satisfies $\lambda_j^{\uparrow}(L) \le \lambda_j^{\uparrow}(M) \le \lambda_j^{\uparrow}(U)$ for every $j$, regardless of Gershgorin disk overlap.
- In `_ln_simple_frac`, the arctanh series remainder carries a signed $\pm 2\text{ ulp}$ outward enclosure `(res[0] - 2, res[1] + 2)`, and all reported decimals use strict floor/ceil outward rounding (`iv_format_bound`).

**Verified Certified Milestones (`verify.py` exact 65-digit rational intervals, outward-rounded to $10^{-13}$):**
- **Low-noise superadditivity ($p < p_{\mathrm{hash}}$)**:
  - $n=3, p=219/2000=0.1095$: $I_c^{(3)}/3 \in [+0.0037717580028, +0.0037717580029] > Q^{(1)}(0.1095) \le +0.003189$.
  - $n=3, p=11/100=0.1100$: $I_c^{(3)}/3 \in [+0.0028428388096, +0.0028428388097] > Q^{(1)}(0.1100) \le +0.000169$ (and above bit-flip repetition $m=3$ at $+0.00279313$).
- **Extension beyond concatenated Shor up to $p = 0.1180$**:
  - $n=5, p=14/125=0.1120$: $I_c^{(5)}/5 \in [+0.0006179699841, +0.0006179699842]$
  - $n=7, p=113/1000=0.1130$: $I_c^{(7)}/7 \in [+0.0002269912474, +0.0002269912475]$
  - $n=11, p=57/500=0.1140$: $I_c^{(11)}/11 \in [+0.0001255081667, +0.0001255081668]$
  - $n=15, p=23/200=0.1150$: $I_c^{(15)}/15 \in [+0.0001032960660, +0.0001032960661]$
  - $n=19, p=29/250=0.1160$: $I_c^{(19)}/19 \in [+0.0000672990154, +0.0000672990155]$
  - $n=25, p=117/1000=0.1170$: $I_c^{(25)}/25 \in [+0.0000631821436, +0.0000631821467]$
  - $n=27, p=47/400=0.1175$: $I_c^{(27)}/27 \in [+0.0000397924760, +0.0000397924903]$
  - $n=29, p=59/500=0.1180$: $I_c^{(29)}/29 \in [+0.0000197571658, +0.0000197572264]$

#### 3.2.1 Relation to Bhalerao–Leditzky (`arXiv:2508.09978`, Sec. 5.1.2, Table 4, Sec. 6.2.1)
Bhalerao and Leditzky (`arXiv:2508.09978`) studied permutation-invariant BB84 codes within the ansatz of classical convex mixtures of i.i.d. pure qubit states, $\rho_{(n)} = \frac{1}{2}(\psi_1^{\otimes n} + \psi_2^{\otimes n})$ (Eq. (4.7) / Sec. 5.1.2). In their Sec. 5.1.2 & Table 4 (e.g., $n = 9$ copies at $p = 0.112105$ achieving $I_c/9 = 4.9724\times 10^{-4}$ using Bloch vectors $\vec{r}_{1,2} = (\pm 0.0383, -0.6934, \mp 0.7196)$, with finite-$n$ optimization in Sec. 5.1.2 / Fig. 4 peaking around $n = 18$), both states share the same $Y$-polarization while having opposite $XZ$-plane components. Symmetrizing $|\psi_1\rangle^{\otimes n} \pm |\psi_2\rangle^{\otimes n}$ confines the channel input to a **two-parameter binomial curve** of Dicke amplitudes inside $\mathrm{Sym}^n(\mathbb{C}^2)$ and, as Bhalerao–Leditzky explicitly remark in Section 6.2.1 ("Generalization to arbitrary permutation-invariant states"), restricts the code state to be *fully separable across channel input systems*.

Our $Y$-parity $\mathrm{Sym}^n(\mathbb{C}^2)$ ansatz directly lifts this restriction:
1. By `Lemma 1`, $\mathcal{C}_p$ preserves $Y$-diagonal weights as a classical binary symmetric channel ($f = 2p(1-p)$) while contracting $Y$-off-diagonals by $1-2p$ without mixing indices.
2. Allowing all $n+1$ rational amplitudes $x_0, \dots, x_n$ across even and odd $Y$-Dicke sectors $|D_w^n\rangle_Y$ optimizes a genuinely entangled permutation-invariant superposition inside $\mathrm{Sym}^n(\mathbb{C}^2)$ coupled coherently to $R$, precisely realizing the entangled $\mathrm{Sym}^n$ generalization proposed in Bhalerao–Leditzky Sec. 6.2.1.
3. Freed from the two-state i.i.d. curve constraint, the optimization reshapes the weight distribution across $(n-k, k)$ sectors to cancel destructive $Z_Y$-parity off-diagonal interference, avoiding the plateau near $n=18$ and pushing certified positive quantum capacity monotonically through $n=25$ ($p=0.1170$), $n=27$ ($p=0.1175$), and $n=29$ ($p=0.1180$).

#### 3.2.2 Independent Non-Schur–Weyl Verification for $n = 3..29$ (`independent_check.py`)
To verify the $n = 15..29$ witnesses completely independently of `verify.py`'s Schur–Weyl Vandermonde polynomial reduction and `schur_ic_fourier`, `independent_check.py` runs two independent cross-checks:
1. **Direct $2^{n+1}$-Dimensional Full Kraus Density-Matrix Simulation (`n in {3, 5, 7, 9}`)**: Directly constructs the full $(2\cdot 2^n)\times(2\cdot 2^n)$ state $\rho_{RB^n}$ sequentially qubit-by-qubit in computational basis, agreeing with both Schur–Weyl and elementary formulas to $< 7\times 10^{-16}$.
2. **100-Digit Elementary $Y$-Eigenbasis Krawtchouk–Singlet Gram Reduction (`n = 3..29`)**: Using zero Vandermonde interpolation or Fourier Schur–Weyl code, we work directly in the orthonormal coupled spin-singlet basis
   $$|e_{k,r}\rangle := |\Psi^-\rangle_Y^{\otimes k} \otimes |D_r^{\,n-2k}\rangle_Y, \qquad k \in \{0,\dots,\lfloor n/2\rfloor\},\; r \in \{0,\dots,n-2k\},$$
   where $|\Psi^-\rangle_Y = \frac{1}{\sqrt{2}}(|01\rangle_Y - |10\rangle_Y)$ is an $\mathrm{SU}(2)$ singlet. Since $|e_{k,r}\rangle$ lies in a single fixed $S_n$-multiplicity slot of the $(n-k,k)$ isotypic component, $(B_k)_{r,r'} = \langle e_{k,r}|\rho_{B^n}|e_{k,r'}\rangle$ and similarly for $RB_k$. Evaluating $\mathcal{C}_p^{\otimes 2}$ on each singlet pair yields strictly positive-coefficient generating weights $T_k(t) = [z^t]\big(f(1-f) + 2f^2 z + f(1-f)z^2\big)^k$, and evaluating the remaining symmetric $m = n - 2k$ qubits in the $Y$-eigenbasis reduces every block matrix entry $(r, r')$ with $\delta = r - r' = u - u'$ to a finite positive-integer multinomial / Krawtchouk sum over $(a,b,c,d)$ bitstring overlaps ($a+b+c+d=m$, $d=r-b$, $c=r'-b$, $q=u-d$):
   $$\langle D_r^m|\mathcal{C}_p^{\otimes m}(|D_u^m\rangle\langle D_{u'}^m|)|D_{r'}^m\rangle = \frac{(1-2p)^{c+d}}{\sqrt{\binom{m}{r}\binom{m}{r'}\binom{m}{u}\binom{m}{u'}}} \sum_{b, s} \binom{m}{a,b,c,d}\binom{b}{s}\binom{a}{q-s} (1-f)^{a-q+2s} f^{q+b-2s}.$$
   Evaluated in 100-digit `mpmath`, this elementary computation eliminates all `float64` Vandermonde cancellation (`3.24e-8` at $n=29$ in `schur_ic_fourier`) and lands inside **all 10** `verify.py` outward $10^{-13}$ brackets (matching `n=29` JSON float to $3.39\times 10^{-21}$ and `n=27` rounded JSON float to $1.53\times 10^{-13}$).

### 3.3 Semigroup Monotonicity Across $[0, 0.1180]$
Because $\mathcal{C}_p = \mathcal{N}_p^X \circ \mathcal{N}_p^Z$ and the bit/phase-flip families satisfy $\mathcal{N}_{\tilde{p}}^P \circ \mathcal{N}_{p'}^P = \mathcal{N}_p^P$ whenever $1 - 2p = (1 - 2\tilde{p})(1 - 2p')$, every pair $0 \le p' \le p < 1/2$ obeys $\mathcal{C}_p = \mathcal{C}_{\tilde{p}} \circ \mathcal{C}_{p'}$ with $\tilde{p} = \frac{p - p'}{1 - 2p'} \in [0, 1/2)$. By data processing under $\mathcal{C}_{\tilde{p}}$, $Q(\mathcal{C}_p)$ is monotonically non-increasing on $[0, 1/2]$, so the certified lower bound at $p = 0.1180$ establishes $Q(\mathcal{C}_p) \ge +0.0000197571658 > 0$ for **all** $p \in [0, 0.1180]$.

---

## 4. Open-Part Boundaries

What is **proved**:
1. Exact zero capacity $Q(\mathcal{C}_p) = 0$ for all $p \ge p_0 = (2-\sqrt{2})/4$.
2. Exact verification and quantitative regime comparison of the Smith–Smolin (`arXiv:0712.2471`) bound $Q(\mathcal{C}_p) \le P(\mathcal{C}_p) \le H_2((1-2p)^2/2) - H_2(2p(1-p))$ across $[0, p_0]$, proving it beats Bell-diagonal max-Rains on $(0, 1-1/\sqrt{2})$ and is the tightest known upper bound across $[0.0996, p_0]$ while KFG $Q_{f\min}$ (`arXiv:2008.02461`) is tighter on $(0, 0.09959)$ and LLS (`arXiv:1705.04335`) / Wang (`[Wan21]`) beat Smith–Smolin below $0.008234$ / $0.063763$.
3. Exact single-use formula $Q^{(1)}(\mathcal{C}_p) = \max\{0, 1 - 2H_2(p)\}$ over all mixed inputs and certified finite-blocklength constructive lower bounds establishing superadditivity from $p = 0.1095$ and $Q(\mathcal{C}_p) \ge +0.0000197571658 > 0$ across all $p \in [0, 0.1180]$.

What remains **open**:
1. Determining the exact value of $Q(\mathcal{C}_p)$ for $p \in (0, p_0)$ (e.g. $[0.06200881, 0.22430441]$ at $p=0.10$ and $[+0.0000197571658, 0.13316101]$ at $p=0.1180$).
2. Pinpointing the exact capacity-vanishing threshold $p_{\mathrm{th}} \in [0.1180, (2-\sqrt{2})/4]$.
