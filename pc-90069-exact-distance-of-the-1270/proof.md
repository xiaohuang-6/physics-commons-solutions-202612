# Independent Structural Derivations, Self-Certified Lower Bounds, and Independent Weight-50 Witnesses for PC-90069 (`[[1270, 260]]` Kasai Extension `code7`)

## 1. Problem Definition, Prior Record, and Open-Part Boundaries

Let $H_X, H_Z \in \mathbb{F}_2^{508 \times 1270}$ be the frozen CSS parity-check matrices of the `[[1270, 260]]` Kasai pair-partition extension (`code7`, circulant size $P = 127$). Define
$$d_X = \min_{v \in \ker H_Z \setminus \operatorname{row}(H_X)} |v|, \qquad d_Z = \min_{v \in \ker H_X \setminus \operatorname{row}(H_Z)} |v|, \qquad d = \min(d_X, d_Z).$$

**Prior Literature State of the Art ($34 \le d \le 48$ and Known Structural Properties):**
- **Kenta Kasai (`arXiv:2611.28847v1`, November 21, 2026)** established for the `CPM--PP (extension)` code at $P = 127$ (`anc/j4__campaign_input_P127.json`, matching `code7.json` entrywise):
  - parameters `[[1270, 260, >= 34]]`, column weight $J = 4$, check weight $L = 10$, and **Tanner graph girth $g = 6$** (**Table 1**, `\label{tab:codes}`);
  - **even-weight kernels ($2 \mid d$)** via the all-ones sum of any single block row (Section 2.1, citing Okada & Kasai `arXiv:2607.14091v4`, Sec. V-A), also checked in `anc/j4__lower34_independent_review.json` (`"physical_even_kernels_verified": true`);
  - **explicit X/Z exchange involution (`sector_exchange`)** published as a $1270$-element permutation array in `anc/j4__campaign_input_P127.json` (SHA-256 `20d438ee...`; array canonical JSON SHA-256 `04e3856a...`), verified in `anc/j4__lower34_independent_review.json` (`"physical_sector_exchange_verified": true`, `"physical_k": 260`, `"distance_lower": 34`, `"distance_upper": 70`) and `anc/j4__certificate_w32.json` (`"sector_exchange_verified": true`);
  - distance interval $34 \le d \le 70$ (with machine-checked cutoff $32$ in the earlier code-data release and a weight-$70$ X-logical witness).
- **Hu and Zhang (`arXiv:2612.06857` v1/v2, Table I, p. 4, and `AgentQED/results/code7.json`, commit `9b904f7cbbcc7733502c8e97a350c23fd4544800`)** and problem proposal `#1136` established **$32 \le d \le 48$** (combined **$34 \le d \le 48$**) via an explicit weight-**48** Z-logical witness $w_Z$ (`results/code7.json`) and Level-1 certified lower bound $d \ge 32$. Note that `AgentQED/codes/open/code7.json` (which only stores the input parity checks and stale benchmark metadata) still carried the older $70$ tag, and community review `#3295` rightly noted that our original submission (`#3238`) overlooked the published weight-48 witness.

### Clear Separation of Independent Derivations, New Checks, and Open Results

- **Independent Derivations & Self-Contained Checks of Known Structural Properties (NOT claimed as novel):**
  1. **Compact Formula for the Known X/Z Involution ($d_X = d_Z = d$):** Our explicit affine-block formula $(\pi_r, \pi_q) \in S_{508} \times S_{1270}$ satisfying $\pi_q^2 = \mathrm{id}$ and $H_X[\pi_r, \pi_q] = H_Z$ is **not a new symmetry**: as verified entrywise across all $1270$ qubits and $508$ checks in Section 3, it equals Kasai's published `sector_exchange` (`arXiv:2611.28847v1`, `anc/j4__campaign_input_P127.json`) **followed by a simultaneous intra-block cyclic shift of $+82 \bmod 127$** (equivalently preceded by $+45 \equiv -82 \bmod 127$). It provides a compact closed-form parametrization of the known exchange; applying either `sector_exchange` or $\pi_q$ to `AgentQED`'s published weight-48 Z-logical $w_Z$ maps it directly to an explicit weight-48 X-logical ($d_X = d_Z \le 48$).
  2. **Even-Weight Proof ($2 \mid d$):** Independent check reproducing the known result (Kasai `arXiv:2611.28847v1`, Sec. 2.1; `anc/j4__lower34_independent_review.json`) that $\mathbf{1}_{1270} \in \operatorname{row}(H_X) \cap \operatorname{row}(H_Z)$, so every vector in $\ker H_X \cup \ker H_Z$ has even weight.
  3. **Galois Decomposition ($k = 260$):** Independent algebraic derivation of the known code dimension (`arXiv:2611.28847v1`, Table 1; `anc/j4__lower34_independent_review.json`) via $\mathbb{F}_2[x]/(x^{127}-1) \cong \mathbb{F}_2 \oplus \mathbb{F}_{2^7}^{18}$, yielding $\operatorname{rank}(H_X) = \operatorname{rank}(H_Z) = 1 + 18 \cdot 4 \cdot 7 = 505$ and $k = 8 + 18 \cdot 14 = 260$.
  4. **Tanner Girth $6$:** Independent check confirming zero $4$-cycles ($\max$ row overlap $= 1$, $\max$ column overlap $= 1$) and an explicit $6$-cycle from row $0$ in both $H_X$ and $H_Z$, verifying the prior girth **$g = 6$** already reported in Table 1 of `arXiv:2611.28847v1`.

- **Additional Self-Contained Verification Artifacts in This Submission (`partial result`):**
  5. **Reproducible Self-Certified Lower Bounds ($d \ge 10$ / $d \ge 14$, weaker than published $32$ / $34$):** Exact $\mathbb{Z}_{127}$-reduced parity-check branch-and-bound certifies $d \ge 10$ inside `verify.py` (pure Python, $132{,}080$ nodes, $W \le 8$) and $d \ge 14$ in our included C++ prover `src/bnb_lower.cpp` ($8{,}984 / 132{,}080 / 1{,}876{,}805 / 30{,}695{,}444$ nodes for $W \le 6, 8, 10, 12$, hitting $20$ distinct trivial $H_X$-row leaves at $W = 10, 12$, in $6.54\text{ s}$).
  6. **Independent Weight-50 Upper-Bound Witnesses ($d \le 50$, weaker than published $48$):** Using multi-mode Min-Sum Belief Propagation + Order-1 Ordered Statistics Decoding (`BP-OSD-1`), we construct independent explicit nontrivial logicals at weight **50** on both sides ($v_X \in \ker H_Z \setminus \operatorname{row}(H_X)$ and $v_Z = \pi_q(v_X) \in \ker H_X \setminus \operatorname{row}(H_Z)$) plus an alternative weight-**52** X-logical $v_X'$. These establish $d \le 50$ independently of `results/code7.json`, but are **strictly weaker than the known published bound $d \le 48$**.
  7. **Time-Boxed 64-CPU Search Below Weight 48:** A 355-second 64-CPU search (`35,654,498,000` stabilizer-coset SA steps, `3,011,319` multi-mode BP+OSD-2 trials, and `1,078,113` Stern `p=2+2` RREFs) seeded from `results/code7.json`'s weight-48 Z-logical, all 127 cyclic shifts, and our weight-50/52 witnesses found no logical operator of weight $\le 46$.

- **What Remains Open:**
  - Determining the exact integer distance $d$ inside $[34, 48]$ (or $[14, 48]$ using only self-certified bounds verified here without relying on external $32$ / $34$ runs).

---

## 2. Algebraic Structure and Circulant Representation

Each matrix $H_X, H_Z \in \mathbb{F}_2^{508 \times 1270}$ is a $4 \times 10$ block array of $127 \times 127$ weight-$1$ cyclic permutation matrices $C(x^{e_{r,c}})$, where row $u \in \mathbb{Z}_{127}$ of block $(r, c)$ has its unique $1$ at column $c \cdot 127 + ((u + e_{r,c}) \bmod 127)$:

$$E_X = \begin{pmatrix}
0 & 0 & 0 & 0 & 0 & 0 & 0 & 0 & 0 & 0 \\
0 & 15 & 96 & 30 & 126 & 93 & 97 & 10 & 112 & 113 \\
0 & 97 & 123 & 98 & 108 & 67 & 113 & 126 & 82 & 16 \\
0 & 108 & 63 & 12 & 124 & 49 & 93 & 11 & 67 & 94
\end{pmatrix}, \qquad
E_Z = \begin{pmatrix}
0 & 108 & 62 & 0 & 10 & 62 & 108 & 10 & 82 & 82 \\
0 & 0 & 122 & 12 & 108 & 108 & 112 & 122 & 112 & 12 \\
0 & 25 & 123 & 26 & 26 & 93 & 93 & 25 & 0 & 123 \\
0 & 81 & 96 & 96 & 81 & 67 & 111 & 111 & 67 & 0
\end{pmatrix}.$$

(Note that Kasai's `anc/j4__code_P127.json` records the equivalent negated shift convention $(127 - e_{r,c}) \bmod 127$ for $A(1, b)_{v,u} = \mathbf{1}\{v \equiv u + b \pmod{127}\}$, while `anc/j4__campaign_input_P127.json` lists the identical sparse rows `hx`, `hz` as `code7.json`.) Direct entrywise comparison and SHA-256 verification (`verify.py`, `independent_check.py`) confirm that rebuilding $H_X, H_Z$ from $(E_X, E_Z)$ matches both the frozen public `code7.json` (raw file SHA-256 `4b2165611b7dbd049880c12cfea8dc6622e4179a0fedd2d9f777569ab8b3a4a2`, canonical `(hx, hz)` SHA-256 `704e0604304a228f094e4881c16c3303ffa275f77415e6c0a5045543457b3bc5`) and `anc/j4__campaign_input_P127.json` (file SHA-256 `20d438ee2fdfb8fc0090adeaaba5321657386fae4f96ee54f08690451d3f3d79`, identical canonical `(hx, hz)` SHA-256) across all $508 \times 10$ entries.

### 2.1 Independent Check of Pair-Partition Commutativity and Even Weight ($2 \mid d$)

For all $16$ pairs $(r_X, r_Z) \in \{0..3\}^2$, direct inspection confirms the $10$ differences $(E_X[r_X, c] - E_Z[r_Z, c]) \bmod 127$ occur with even multiplicity (`5` pairs of matched shifts), reproducing the pair-partition commutativity $H_X H_Z^T = 0 \pmod 2$ of Okada & Kasai (`arXiv:2607.14091v4`). Moreover, as shown in `arXiv:2611.28847v1` (Sec. 2.1, citing `arXiv:2607.14091v4` Sec. V-A) and verified in `anc/j4__lower34_independent_review.json`, summing rows $u = 0, \dots, 126$ of block $0$ of $H_X$ yields $\mathbf{1}_{1270} \in \operatorname{row}(H_X)$ and symmetrically $\mathbf{1}_{1270} \in \operatorname{row}(H_Z)$, so every $v \in \ker H_X \cup \ker H_Z$ satisfies $|v| \bmod 2 = \langle \mathbf{1}_{1270}, v \rangle = 0$ (**$2 \mid d$**).

### 2.2 Independent Galois Derivation of $k = 260$ Over $\mathbb{F}_2[x]/(x^{127}-1)$

As an independent derivation of the known code dimension $k = 260$ (`arXiv:2611.28847v1`, Table 1; `anc/j4__lower34_independent_review.json`), note that $127 = 2^7 - 1$ is a Mersenne prime, so the multiplicative order of $2 \pmod{127}$ is $7$ and over $\mathbb{F}_2$,
$$x^{127} - 1 = (x - 1) \prod_{j=1}^{18} f_j(x), \qquad \deg f_j = 7.$$
By the Chinese Remainder Theorem, $\mathbb{F}_2[x]/(x^{127}-1) \cong \mathbb{F}_2 \oplus \bigoplus_{j=1}^{18} \mathbb{F}_{2^7}$:
1. Modulo $x - 1$, both $E_X$ and $E_Z$ reduce to the $4 \times 10$ all-ones matrix of rank **$1$** over $\mathbb{F}_2$ (accounting for $3$ redundant rows in $H_X$, $3$ in $H_Z$, and $10 - 1 - 1 = 8$ logical qubits).
2. Modulo each irreducible degree-$7$ factor $f_j(x)$, exact $\mathbb{F}_{2^7}$ Gaussian elimination (`independent_check.py`) confirms that both $E_X(x)$ and $E_Z(x)$ have full rank **$4$**, leaving $(10 - 4 - 4) \cdot 7 = 14$ logical qubits per factor.

Hence $\operatorname{rank}_{\mathbb{F}_2}(H_X) = \operatorname{rank}_{\mathbb{F}_2}(H_Z) = 1 + 18 \cdot 4 \cdot 7 = 505$, and $k = 1270 - 505 - 505 = 8 + 18 \cdot 14 = 260$.

---

## 3. Compact Formula for the Published X/Z Involution (`sector_exchange`)

The X/Z exchange symmetry proving $d_X = d_Z = d$ is **already published** by Kasai (`arXiv:2611.28847v1`) as the explicit $1270$-element involution array `sector_exchange` in ancillary file `anc/j4__campaign_input_P127.json` (canonical JSON SHA-256 `04e3856a94d88f510c0909c3914f14d8d29504ea44e6d2b9019216c0b2cb09d6`), with verification recorded in `anc/j4__lower34_independent_review.json` (`"physical_sector_exchange_verified": true`, SHA-256 `c1a0272e...`) and `anc/j4__certificate_w32.json` (`"sector_exchange_verified": true`).

**Proposition 3.1 (Compact Formula and Shift Relation to Kasai's `sector_exchange`).** Let $\sigma_K \in S_{1270}$ denote the published `sector_exchange` permutation, and let $T_a \in S_{1270}$ and $T_a^{\mathrm{row}} \in S_{508}$ denote the simultaneous intra-block cyclic shifts
$$T_a(c \cdot 127 + i) = c \cdot 127 + ((i + a) \bmod 127), \qquad T_a^{\mathrm{row}}(r \cdot 127 + u) = r \cdot 127 + ((u + a) \bmod 127).$$
Then:
1. The published involution $\sigma_K$ and its induced check-row permutation $\tau_K \in S_{508}$ ($H_X[\tau_K, \sigma_K] = H_Z$) admit the compact affine-block form
   $$\sigma_K(c \cdot 127 + i) = \sigma_{\mathrm{col}}[c] \cdot 127 + (126 i + s_c^K) \bmod 127, \qquad \tau_K(r \cdot 127 + u) = \sigma_{\mathrm{row}}[r] \cdot 127 + (126 u - t_r^K) \bmod 127,$$
   with $\sigma_{\mathrm{row}} = (2, 1, 0, 3)$, $\sigma_{\mathrm{col}} = [8, 7, 9, 4, 3, 6, 5, 1, 0, 2]$, $t^K = [82, 112, 0, 67]$, and $s^K = [0, 25, 123, 26, 26, 93, 93, 25, 0, 123]$ (row $2$ of $E_Z$).
2. Our involution pair $(\pi_r, \pi_q)$ stored in `submission/certificate.json`—with the same $\sigma_{\mathrm{row}}, \sigma_{\mathrm{col}}$ and shifted offsets $t = (t^K - 82) \bmod 127 = [0, 30, 45, 112]$, $s = (s^K + 82) \bmod 127 = [82, 107, 78, 108, 108, 48, 48, 107, 82, 78]$—is **precisely the published `sector_exchange` followed by a simultaneous cyclic shift of $+82 \bmod 127$** (equivalently preceded by $-82 \equiv +45 \bmod 127$):
   $$\pi_q = T_{82} \circ \sigma_K = \sigma_K \circ T_{45}, \qquad \pi_r = T_{82}^{\mathrm{row}} \circ \tau_K = \tau_K \circ T_{45}^{\mathrm{row}}.$$

*Proof.* Since $126 \equiv -1 \pmod{127}$, $\sigma_{\mathrm{col}} = (0,8)(1,7)(2,9)(3,4)(5,6)$ is an involution, and $s_c^K = s_{\sigma_{\mathrm{col}}[c]}^K$, shifting every block uniformly by $+82 \bmod 127$ preserves both $s_c = s_{\sigma_{\mathrm{col}}[c]}$ and the matrix-automorphism property $H_X[\pi_r, \pi_q] = H_Z$ (since $T_{82}^{\mathrm{row}}, T_{82}$ is a cyclic automorphism of $H_X$). Moreover, $126(i + 45) + s_c^K \equiv 126 i - 45 + s_c^K \equiv 126 i + (s_c^K + 82) \pmod{127}$, and identically on rows. Direct verification across all $1270$ qubits, all $508$ checks, and the canonical SHA-256 of `sector_exchange` (`verify.py`, `independent_check.py`, including optional `--kasai-campaign-json` check) confirms exact equality. $\square$

*Corollary (Weight-48 Symmetry):* Applying either the published $\sigma_K$ or $\pi_q = T_{82} \circ \sigma_K$ to `AgentQED/results/code7.json`'s published weight-48 Z-logical $w_Z$ yields a valid weight-48 X-logical witness, confirming $d_X = d_Z \le 48$.

---

## 4. Independent Logical Witnesses ($d \le 50$) and Branch-and-Bound Lower Bounds ($d \ge 14$)

### 4.1 Independent Weight-50 Logical Witnesses

Normalized Min-Sum Belief Propagation (`alpha = 0.75`, `25` iterations on `H_Z` seeded with sparse pinned perturbations) followed by Order-1 Ordered Statistics Decoding on $[H_Z; L_Z] v = [\mathbf{s}; 1 \oplus \langle L_Z, e\rangle]$ and stabilizer coset minimization produced an independent cascade $70 \to 68 \to 56 \to 54 \to 52 \to 50$ within $1.18\text{ s}$:
- **Independent Weight-50 X-logical ($v_X \in \ker H_Z \setminus \operatorname{row}(H_X)$):** `x_logical_witness_50` in `submission/certificate.json` (`|v_X| = 50`).
- **Independent Weight-50 Z-logical ($v_Z = \pi_q(v_X) \in \ker H_X \setminus \operatorname{row}(H_Z)$):** `z_logical_witness_50` in `submission/certificate.json` (`|v_Z| = 50`), proving $d_X = d_Z = d \le 50$ independently of `results/code7.json` (while remaining weaker than the published $48$).
- **Alternative Weight-52 X-logical ($v_X' \in \ker H_Z \setminus \operatorname{row}(H_X)$):** `x_logical_witness_52_alt` in `submission/certificate.json`.

### 4.2 Independent Check of Prior Tanner Girth $6$ & Exact Branch-and-Bound Exclusion ($d \ge 10$ / $d \ge 14$)

Table 1 (`\label{tab:codes}`) of `arXiv:2611.28847v1` already reports common Tanner-graph girth **$g = 6$** for this $P = 127$ CPM--PP extension. As an independent check, direct matrix overlap computations give $\max_{i \ne j}(H_X H_X^T)_{ij} = \max_{i \ne j}(H_Z H_Z^T)_{ij} = 1$ (zero $4$-cycles), and breadth-first cycle search from row $0$ (`verify.py`) exhibits an explicit $6$-cycle in both $H_X$ and $H_Z$, confirming $g = 6$.

Using the $\mathbb{Z}_{127}$-reduced parity-check branch-and-bound (shifting any nonzero $v \in \ker H_Z$ so check $0$ of $H_Z$ is touched evenly at earliest position $a \in \{0,\dots,8\}$ in `rows_Z[0]`):
- **$d \ge 10$** in pure Python (`verify.py`): $0$ vectors in $\ker H_Z$ of weight $\le 8$ ($132{,}080$ nodes).
- **$d \ge 14$** in C++ (`src/bnb_lower.cpp`): $0$ nontrivial vectors in $\ker H_Z \setminus \operatorname{row}(H_X)$ of weight $\le 12$, reproducing exact node counts $8{,}984$ ($W \le 6$), $132{,}080$ ($W \le 8$), $1{,}876{,}805$ ($W \le 10$, hitting $20$ distinct trivial $H_X$-row leaves), and $30{,}695{,}444$ ($W \le 12$, still only those $20$ trivial leaves) in $6.54\text{ s}$.

Closing the remaining range $[34, 48]$ (or $[14, 48]$ self-certified) remains open.

---

## References

- K. Kasai, *Increasing Quantum LDPC Code Distance through Explicit Extensions*, `arXiv:2611.28847v1` (`quant-ph`, Institute of Science Tokyo, November 21, 2026): Table 1 (`\label{tab:codes}`, `g = 6`, `[[1270, 260, >= 34]]`), Sec. 2.1 (even-weight kernels), ancillary files `anc/j4__campaign_input_P127.json` (published `sector_exchange`, SHA-256 `20d438ee2fdfb8fc0090adeaaba5321657386fae4f96ee54f08690451d3f3d79`), `anc/j4__lower34_independent_review.json` (`physical_sector_exchange_verified: true`, `physical_even_kernels_verified: true`, `distance_lower: 34`, SHA-256 `c1a0272ed07a12a25dc823243ff511e62019217b8114b144113848fb7d26a1ad`), `anc/j4__certificate_w32.json` (`sector_exchange_verified: true`), and `anc/j4__code_P127.json`; plus frozen code data `cpm-P127.json` (`apm-pp-distance-extensions` commit `02401b91357392409ae32bcc660e325ea3876691`).
- Hu and Zhang, *Agent Is All You Need: An Adaptive Learner for Code Distance Certification at Scale*, `arXiv:2612.06857` (v1/v2, Table I, p. 4, 2026), and `AgentQED` `codes/open/code7.json` & `results/code7.json` (commit `9b904f7cbbcc7733502c8e97a350c23fd4544800`, MIT License).
- K. Okada and K. Kasai, *Pair-partition constructions for CPM-based quantum LDPC codes*, `arXiv:2607.14091v4` (2026).
- *QEDist: Practical Exact Distance Certification for Stabilizer Codes*, `arXiv:2611.21709` (2026).
- *Low-overhead quantum memories with higher-weight stabilizers*, `arXiv:2612.11714` (2026).
- Physics Commons Problem `#1136` (`https://github.com/OpenRSI-Foundation/physics-commons/issues/1136`) and Community Review `#3295` (`https://github.com/OpenRSI-Foundation/physics-commons/issues/3295`, Huai-Ming Yu, pinned materials at `https://github.com/hmyuuu/OP/tree/9c69c8f01b28638658f070b654c7fb2e237c950e/reviews/sol-3238-pc90069-distance`).
