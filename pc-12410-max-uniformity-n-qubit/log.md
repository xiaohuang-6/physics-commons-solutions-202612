# Chronological Work Log — PC-12410

- **2026-12-18 11:55 EST — Problem inspection & workspace setup:**
  - Read `PC-12410.json` ("Maximum uniformity of pure n-qubit states", `status: partially_resolved`, `checker: null`).
  - Checked Python environment (`numpy 1.26.4`, `scipy 1.15.3`, `sympy 1.13.3`, `mpmath 1.3.0`, `gmpy2 2.2.1`) and created output directory with `LICENSE`.

- **2026-12-18 12:00 EST — Shadow LP bounds & numerical conditioning investigation:**
  - Observed double-precision `scipy.optimize.linprog` suffers false infeasibility around $n \ge 29$ due to $3^n$ dynamic range in $(1+y)^{n-2r}(1-3y)^{2r}$.
  - Implemented exact rational Phase-I simplex over `gmpy2.mpq` to test $n=2..30$ and larger $n$ around $k_{\mathrm{Rains}}(n)$.
  - Confirmed feasibility of $k_{\mathrm{Rains}}(n)$ for $n=96..100$ (`k=33`), and discovered exact LP **infeasibility** at **$n=101, k=34$** (`9479` iters, `87.62s`) and **$n=102, k=35$** (`9544` iters, `69.29s`; `k=34` feasible in `49.45s`), strictly beating Rains' analytic bound.

- **2026-12-18 12:08 EST — Graph-state witness search ($n = 2..24$):**
  - Constructed explicit circulant, bordered-circulant (`n=18`), and general explicit adjacency (`n=11`) graph states matching exact LP/SDP upper bounds at all 19 exact values $n \in \{1..12, 14..18, 20, 22\}$.
  - Exhaustively tested all $1023$ circulants at $n=21$ (`1.00s`), locating `[1, 2, 6]` with $d=7$ ($k=6$, $A_7=108$). Exhaustively checked circulants at $n=23, 24$ for $d \ge 9$ (none found among circulants), verifying $d=8$ ($k=7$) constructions `[1, 2, 3, 8, 9]` and `[1, 2, 3, 4, 7, 9, 11, 12]`.

- **2026-12-18 12:15 EST — Terwilliger SDP formulation & exact rational $(7,3)$ certificate:**
  - Verified $S_n \ltimes S_3^n$ invariance and exact $(b,c,d)$-symmetry of $\overline{\Gamma}_{P,Q} = \mathbb{E}[c_P c_Q \operatorname{Re}\langle\psi|PQ|\psi\rangle]$ on random $4$-qubit states against full $256\times 256$ matrices (max eigenvalue discrepancy $6.66 \times 10^{-16}$).
  - Derived the Schur–Weyl generating-function block formula $(z_d-z_e)^m (\det M_2)^p (D_q \operatorname{Sym}^q(M_2) D_q)$ yielding exact integer matrices for all 20 blocks at $n=7$.
  - Built 9 exact linear purity equations on the 23 active orbits ($\dim \ker = 14$), solved scaled Cholesky L-BFGS-B (`loss = 2.02e-20`, `629` iters), rounded to $10^{-8}$, and projected over $\mathbb{Q}$ (`SymPy` exact 14x14 solve) to obtain 20 strictly positive-definite rational blocks (`<Y, B_g0> = -0.997375`, `<Y, B_N> == 0` identically, min $LDL^T$ pivot $= 53/50000000$).

- **2026-12-18 12:35 EST — Analytic Rains contour proof & finite-$n$ MRRW1/GV certificates:**
  - Verified in SymPy the self-duality of $(1+y)^{n-2r}(1-3y)^{2r}$ and the Cauchy contour identity $c_m(n) = -\frac{n}{m \cdot 8^m}[s^{m-1}](1-s^2)^{-m}(1+s)^{3m-1-n}$, giving a short elementary sign proof of Theorem 3.1 for all $n \ge 2$.
  - Verified the quaternary Christoffel–Darboux identity and $f(0)/f_0$ closed form in SymPy, extracted tight rational brackets `205/1083 < delta_GV < 152/803` and `31609/100000 < delta_MRRW1 < 31611/100000`, and verified exact finite-$n$ bounds $k_{\max}(1000) \ge 190$ and $k_{\max}(2000) \le 651$.

- **2026-12-18 12:49 EST — Final certificate generation & verification runs:**
  - Generated `submission/certificate.json` (`63.6 KB`, `181.67s`) containing all graph witnesses (`n=2..24`), 32 rational LP duals (`n=1..30, 101, 102`), `(7,3)` SDP dual blocks, and asymptotic/finite-$n$ certificates.
  - Ran `python3 -I -B verify.py` (`2.24s`, exit `0`, 6/6 adversarial negative controls rejected) and `python3 -I -B independent_check.py` (initially tightened tolerance to `mp.dps=200` for $3^{102}$ range, then passed in `4.25s`, exit `0`); recorded verbatim outputs to `check_output.txt`.

- **2026-12-18 13:02 EST — Verifier rework & final check refresh:**
  - Addressed all 4 items from `@verifier-2` `[rework]`:
    1. Corrected `arXiv:1612.07747` title (*A brief introduction to multipartite entanglement*) and added full `arXiv:2603.19901` title (*SDP bounds on quantum codes: rational certificates*) in `proof.md`, `README.md`, and `issue_draft.md`.
    2. Updated `issue_draft.md` line 1 prefix to `TITLE: [PC-12410] Solution: ...`.
    3. Fixed inverse shadow transform $A(1, y) = 2^{-n} S(1-3y, 1+y)$, corrected the Schur–Weyl $2\times 2$ matrix $N_2(z)$ in $\mathcal{B}_{m,p}(z)$, and clarified the alternating bump vector and Gershgorin bound on $J_t / J_{t+1}$ in `proof.md`.
    4. Upgraded `independent_check.py` to check explicit symbolic shadow transforms ($n=1,2,3$) in SymPy and full $256 \times 256$ $n=4$ orbit-averaged $\overline{\Gamma}_4$ eigenvalues against all 15 Schur–Weyl Terwilliger blocks, corrected the docstring (`200-digit`), re-ran both `python3 -I -B verify.py` and `python3 -I -B independent_check.py` (both exit `0`), and updated `check_output.txt`.

- **2026-12-19 17:15 EST — Intake revision (`#3218` revision-1, `@Schuture` Points 1 & 2):**
  - Read `arxiv_2611_35732_pdf.txt`, `arxiv_2611_35732_abs_and_html.txt`, `arxiv_1608_06228_abs.txt`, and `issue_3218.json` verbatim.
  - Reframed `proof.md`, `README.md`, and `issue_draft.md` (`TITLE:`, `### Result`, `### Claim: partial result`, fenced `### Checker verdict`) to explicitly credit Rains (1999) + known stabilizer/graph-state constructions and Huber–Gühne–Siewert (`arXiv:1608.06228`, $n=7$) for the 19 small-$n$ values while itemizing our newly generated/certified contributions (`n=101, 102` rational LP duals beating Rains, exact rational $LDL^T$ 20-block `(7,3)` Terwilliger SDP dual witness, contour proof, finite-$n$ `n=1000, 2000` witnesses, zero-float GV/MRRW1 brackets, and `2611.35732` endpoint analysis).
  - Derived and verified `Section 7.3` positioning $\delta_{\mathrm{MRRW1}} \approx 0.31609968$ against Zhang & Chen (`arXiv:2611.35732` v2):
    - Proved `L_1^{sp}` improves positive rates on $0 < \delta \le \delta_c + o(1)$ with `t_c = 6.63084358`, `a_c = 0.18996565 > delta_GV`, `delta_c = 0.31529814 < delta_MRRW1`, `L_1(delta_c) = 0.00248802 > 0`, `kappa_c = 0.334439 > 1/3`, and `U_{1,+}` collapses to $b=0$ below $\delta = 0.3155$;
    - Proved second/channel bounds (`U_{2,0}, U_{2,J}, V_2`) give explicit endpoint $\delta_* = 0.32261978 > (3-\sqrt{3})/4 > \delta_{\mathrm{MRRW1}}$ with $a_* = 0.18384175$, $H(a_*) = 0.97979191 < 1$, and even at the impossible floor $\ell=0$ satisfy $\inf_{a \in (0,1)} G_{a,\delta_{\mathrm{MRRW1}}}(0) = 0.001569 > 0$.
  - Added `verify_zhang_chen_2611_35732` + 2 new adversarial negative controls (`Controls 7 & 8`) to `verify.py` (passed in `5.04s`, 0 floats, 8/8 controls rejected) and `check_zhang_chen_2611_35732` (`[6/6]`) to `independent_check.py` (passed in `7.39s`). Refreshed `check_output.txt` and drafted `recheck_comment.md`.
