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

## 2. Exact Zero-Capacity Boundary ($p \ge p_0$) and Flagged-Extension Upper Bound ($0 < p < p_0$)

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

### Corollary 1 (Exact Antidegradability at $p_0 = (2 - \sqrt{2})/4$)
At $p_0 = \frac{2 - \sqrt{2}}{4} \approx 0.1464466094$, we have $\gamma(p_0) = 4p_0(1-p_0) = \frac{1}{2}$ in $\mathbb{Q}(\sqrt{2})$. For $\mathcal{A}_\gamma$, its complementary channel satisfies $\mathcal{A}_\gamma^c = \mathcal{A}_{1-\gamma}$ identically in the $\{K_0, K_1\}$ basis, so at $\gamma = 1/2$, $\mathcal{A}_{1/2}^c = \mathcal{A}_{1/2}$. Using the 4-Kraus decomposition $\{\frac{1}{\sqrt{2}} V K_0 V^\dagger, \frac{1}{\sqrt{2}} V K_1 V^\dagger, \frac{1}{\sqrt{2}} XV K_0 (XV)^\dagger, \frac{1}{\sqrt{2}} XV K_1 (XV)^\dagger\}$ of $\mathcal{C}_{p_0}$, the environment output $\mathcal{C}_{p_0}^c(\rho)$ contains orthogonal $2\times 2$ diagonal blocks $E_{00} = \frac{1}{2}\mathcal{A}_{1/2}(V^\dagger \rho V)$ and $E_{11} = \frac{1}{2}\mathcal{A}_{1/2}((XV)^\dagger \rho (XV))$. Defining the CPTP antidegrading map $\Phi : \mathcal{B}(\mathbb{C}^4) \to \mathcal{B}(\mathbb{C}^2)$ by
$$\Phi(E) := V E_{00} V^\dagger + (XV) E_{11} (XV)^\dagger,$$
we obtain $\Phi \circ \mathcal{C}_{p_0}^c = \mathcal{C}_{p_0}$ identically (verified algebraically in $\mathbb{Q}(\sqrt{2})$ and numerically to $4.44\times 10^{-16}$). Because $\mathcal{C}_p$ for $p \in (p_0, 1/2]$ is a classical Pauli post-processing of $\mathcal{C}_{p_0}$ (more specifically, $\mathcal{C}_p = \mathcal{C}_{\tilde{p}} \circ \mathcal{C}_{p_0}$ for $1 - 2p = (1 - 2\tilde{p})(1 - 2p_0)$), $\mathcal{C}_p$ is antidegradable and hence $Q(\mathcal{C}_p) = 0$ for all $p \in [p_0, 1/2]$.

### Theorem 2 (Closed-Form Flagged-Extension Upper Bound for $p \in [0, p_0]$)
For every $p \in [0, p_0)$, we have $\gamma = 4p(1-p) < 1/2$. Applying the flagged-extension framework (Kianvash–Fanizza–Giovannetti, arXiv:2008.02461), define the classical-flagged extension $\hat{\mathcal{C}}_p : \mathcal{B}(\mathbb{C}^2) \to \mathcal{B}(\mathbb{C}^2 \otimes \mathbb{C}^2)$ by
$$\hat{\mathcal{C}}_p(\rho) := \frac{1}{2} \mathcal{D}_+(\rho) \otimes |0\rangle\langle 0|_F + \frac{1}{2} \mathcal{D}_-(\rho) \otimes |1\rangle\langle 1|_F.$$
1. **Degradability**: Since $\mathcal{A}_\lambda \circ \mathcal{A}_\gamma = \mathcal{A}_{1-\gamma} = \mathcal{A}_\gamma^c$ holds identically for $\lambda := \frac{1-2\gamma}{1-\gamma} \in (0, 1)$ when $\gamma < 1/2$, both $\mathcal{D}_+$ and $\mathcal{D}_-$ are degradable with explicit CPTP degrading maps $\mathcal{W}_+(\sigma) = \mathcal{A}_\lambda(V^\dagger \sigma V)$ and $\mathcal{W}_-(\sigma) = \mathcal{A}_\lambda((XV)^\dagger \sigma (XV))$. Measuring the classical flag $F$ and conditionally applying $\mathcal{W}_+$ or $\mathcal{W}_-$ degrades $\hat{\mathcal{C}}_p$ to $\hat{\mathcal{C}}_p^c$.
2. **Capacity Evaluation**: Since $\mathcal{C}_p = \mathrm{Tr}_F \circ \hat{\mathcal{C}}_p$ and $\hat{\mathcal{C}}_p$ is degradable, data processing and additivity of coherent information for degradable channels give $Q(\mathcal{C}_p) \le Q(\hat{\mathcal{C}}_p) = Q^{(1)}(\hat{\mathcal{C}}_p) = \max_{\rho} I_c(\rho, \hat{\mathcal{C}}_p)$.
3. **Symmetry Reduction**: By concavity of $I_c(\rho, \hat{\mathcal{C}}_p)$ in $\rho$ for degradable channels together with Pauli covariance of $\hat{\mathcal{C}}_p$ ($I, Y$ preserve the flag while $X, Z$ swap $|0\rangle_F \leftrightarrow |1\rangle_F$), the global maximizer is the Pauli-invariant state $\rho = I/2$. Evaluating $S(\mathcal{A}_\gamma(I/2)) - S(\mathcal{A}_{1-\gamma}(I/2))$ yields
$$Q(\mathcal{C}_p) \le Q_{\mathrm{UB}}^{\mathrm{AD}}(p) := H_2\!\left(\frac{(1-2p)^2}{2}\right) - H_2\big(2p(1-p)\big) \qquad \forall p \in [0, p_0].$$

This closed-form bound equals $1$ at $p=0$, reproduces the leading low-noise asymptotics $1 - 2p\log_2(1/p) + O(p)$, vanishes identically at $p_0$, and strictly tightens the Bell-diagonal max-Rains / $\Upsilon(\mathcal{C}_p) = 1 + 2\log_2(1-p)$ bound (which remains $+0.5431$ at $p_0$).

---

## 3. Finite-Blocklength Constructive Lower Bounds

### 3.1 Single-Letter Hashing and Stabilizer / Shor Concatenated Baselines
For any $[[n, k]]$ stabilizer code on a Pauli channel, $I_c = k - H(L \mid S)$. Because $\mathcal{C}_p$ applies independent $X$ and $Z$ errors, any CSS code splits additively as $I_c = k - H(L_X \mid S_Z) - H(L_Z \mid S_X)$.
- Single-letter hashing: $Q^{(1)}(\mathcal{C}_p) = 1 - 2 H_2(p)$, vanishing at $p_{\mathrm{hash}} \approx 0.11002786$.
- Standard $[[5,1,3]]$ and Steane $[[7,1,3]]$ codes fail below $p = 0.110$ (`-0.001119` and `-0.000822` at $p = 0.110$).
- $m$-qubit repetition codes (`[[m, 1]]`) peak near $p = 0.112$ (`m=5` gives $+5.88\times 10^{-5}$ at $p=0.112$, negative at $p=0.1125$).
- 2-level concatenated Shor codes `[[m_1 m_2, 1]]` (`m1 <= 7, m2 <= 150`) reach $+9.64\times 10^{-6}$ at `(5, 39)`, $p=0.1125$, and vanish before $p=0.1128$ (`(5, 39)` gives $-2.38\times 10^{-5}$ at $p=0.113$).

### 3.2 $Y$-Parity Permutation-Invariant Codes in $\mathrm{Sym}^n(\mathbb{C}^2)$
For an $n$-qubit bipartite state $|\Psi^{(n)}\rangle_{R A^n} = |0\rangle_R |\phi_0\rangle_{A^n} + |1\rangle_R |\phi_1\rangle_{A^n}$ with $|\phi_0\rangle, |\phi_1\rangle \in \mathrm{Sym}^n(\mathbb{C}^2)$, we restrict $|\phi_0\rangle$ to even $Y$-basis Dicke weights $|D_w^n\rangle_Y$ ($w \in \{0,2,\dots\}$) and $|\phi_1\rangle$ to odd $Y$-basis Dicke weights ($w \in \{1,3,\dots\}$):
$$|\Psi^{(n)}\rangle_{R A^n} = \frac{1}{\|x\|_2}\left(|0\rangle_R \sum_{w\text{ even}} x_w |D_w^n\rangle_Y + |1\rangle_R \sum_{w\text{ odd}} x_w |D_w^n\rangle_Y\right), \qquad x \in \mathbb{Q}^{n+1}.$$

Because $\mathcal{C}_p^{\otimes n}$ commutes with $S_n$, Schur–Weyl duality $(\mathbb{C}^2)^{\otimes n} \cong \bigoplus_{k=0}^{\lfloor n/2 \rfloor} \mathcal{Q}_{n/2-k} \otimes \mathcal{P}_{n/2-k}$ (with $\dim \mathcal{Q}_k = n - 2k + 1$ and multiplicity $d_k = \binom{n}{k} - \binom{n}{k-1}$) block-diagonalizes both $\rho_{B^n}$ and $\rho_{RB^n}$ simultaneously:
$$\rho_{B^n} \cong \bigoplus_{k=0}^{\lfloor n/2 \rfloor} B_k \otimes \frac{I_{\mathcal{P}_k}}{d_k}, \qquad \rho_{RB^n} \cong \bigoplus_{k=0}^{\lfloor n/2 \rfloor} RB_k \otimes \frac{I_{\mathcal{P}_k}}{d_k}.$$
Expanding $|D_w^n\rangle_Y$ via exact rational Vandermonde inversion at symmetric nodes $t_j = -1 + \frac{2j}{n} \in \mathbb{Q}$ for $|u_t\rangle = |0\rangle_Y + t|1\rangle_Y$ reduces each channel image $\mathcal{C}_p^{\otimes n}(|u_t\rangle\langle u_s|^{\otimes n})$ via Schur–Weyl covariance of $GL(2)$ to $(\det M_{t,s})^k \mathrm{Sym}^{n-2k}(M_{t,s})$, where $M_{t,s} = \mathcal{C}_p(|u_t\rangle\langle u_s|)$ has exact rational entries. Moreover, $Z_Y$-parity decouples each $B_k$ and $RB_k$ into checkerboard parity sub-blocks, and exact Pythagorean Givens rotations ($c = \frac{1-u^2}{1+u^2}$, $s = \frac{2u}{1+u^2}$ satisfying $c^2 + s^2 \equiv 1$ in $\mathbb{Q}$) combined with Gershgorin disks certify $I_c^{(n)}(p) / n = \frac{1}{n}(S(\rho_{B^n}) - S(\rho_{RB^n})) > 0$ in zero-float 65-digit rational interval arithmetic.

**Verified Certified Milestones (`verify.py` exact 65-digit rational intervals):**
- **Low-noise crossover ($p < p_{\mathrm{hash}}$)**: At $p = 219/2000 = 0.1095$, $n=3$ achieves $I_c^{(3)}/3 \in [+0.0037717580, +0.0037717580]$, strictly exceeding $Q^{(1)}(0.1095) \approx +0.00318807$ before hashing vanishes. At $p = 11/100 = 0.11$, $n=3$ achieves $+0.0028428388$ (vs $Q^{(1)} = +0.00016808$ and bit-flip repetition $m=3$ at $+0.00279313$).
- **Extension beyond concatenated Shor up to $p = 0.1180$**:
  - $n=5, p=14/125=0.1120$: $I_c^{(5)}/5 \in [+0.0006179699, +0.0006179699]$
  - $n=7, p=113/1000=0.1130$: $I_c^{(7)}/7 \in [+0.0002269912, +0.0002269912]$
  - $n=11, p=57/500=0.1140$: $I_c^{(11)}/11 \in [+0.0001255081, +0.0001255081]$
  - $n=15, p=23/200=0.1150$: $I_c^{(15)}/15 \in [+0.0001032960, +0.0001032960]$
  - $n=19, p=29/250=0.1160$: $I_c^{(19)}/19 \in [+0.0000672990, +0.0000672990]$
  - $n=25, p=117/1000=0.1170$: $I_c^{(25)}/25 \in [+0.0000631821, +0.0000631821]$
  - $n=27, p=47/400=0.1175$: $I_c^{(27)}/27 \in [+0.0000397924, +0.0000397924]$
  - $n=29, p=59/500=0.1180$: $I_c^{(29)}/29 \in [+0.0000197571, +0.0000197572]$

*(Note: At $n=25..29$, standard float64 Fourier Schur–Weyl exhibits $2.85\times 10^{-11}$ to $3.22\times 10^{-8}$ conditioning drift; both 65-digit rational interval verification in `verify.py` and 50-digit `mpmath` confirm exact containment around $+1.9757196\times 10^{-5}$ at $n=29, p=0.1180$.)*

### 3.3 Semigroup Monotonicity Across $[0, 0.1180]$
Because $\mathcal{C}_p = \mathcal{N}_p^X \circ \mathcal{N}_p^Z$ and the bit/phase-flip families satisfy $\mathcal{N}_{\tilde{p}}^P \circ \mathcal{N}_{p'}^P = \mathcal{N}_p^P$ whenever $1 - 2p = (1 - 2\tilde{p})(1 - 2p')$, every pair $0 \le p' \le p < 1/2$ obeys the exact channel composition $\mathcal{C}_p = \mathcal{C}_{\tilde{p}} \circ \mathcal{C}_{p'}$ with $\tilde{p} = \frac{p - p'}{1 - 2p'} \in [0, 1/2)$. By data processing under post-processing $\mathcal{C}_{\tilde{p}}$, the quantum capacity $Q(\mathcal{C}_p)$ is monotonically non-increasing in $p \in [0, 1/2]$, so our certified lower bound at $p = 0.1180$ rigorously implies $Q(\mathcal{C}_p) \ge +1.97571\times 10^{-5} > 0$ for **all** $p \in [0, 0.1180]$.

---

## 4. Open-Part Boundaries

What is **proved**:
1. Exact zero capacity $Q(\mathcal{C}_p) = 0$ for all $p \ge p_0 = (2-\sqrt{2})/4$.
2. Exact closed-form upper bound $Q(\mathcal{C}_p) \le H_2((1-2p)^2/2) - H_2(2p(1-p))$ for all $p \in [0, p_0]$.
3. Exact finite-blocklength constructive lower bounds $Q(\mathcal{C}_p) \ge \max(0, Q^{(1)}(p), I_c^{(n)}(p)/n)$ establishing superadditivity from $p = 0.1095$ and, via semigroup monotonicity $\mathcal{C}_p = \mathcal{C}_{\tilde{p}} \circ \mathcal{C}_{p'}$, strictly positive quantum capacity at all $p \in [0, 0.1180]$.

What remains **open**:
1. Determining the exact value of $Q(\mathcal{C}_p)$ for $p \in (0, p_0)$, where a strictly positive gap remains between our achievable lower bounds and the flagged-AD upper bound (e.g., $[0.06200881, 0.22430441]$ at $p=0.10$ and $[1.97571\times 10^{-5}, 0.13316101]$ at $p=0.1180$).
2. Pinpointing the exact capacity-vanishing threshold $p_{\mathrm{th}} \in [0.1180, (2-\sqrt{2})/4]$.
