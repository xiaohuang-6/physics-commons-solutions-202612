#!/usr/bin/env python3
"""
Independent numerical and symbolic cross-check for PC-12410
("Maximum uniformity of pure n-qubit states").
Uses NumPy, SciPy, SymPy, and high-precision mpmath along independent code paths:
  1. Direct 2^n statevector construction & exact partial-trace verification of k-uniformity (n=2..10).
  2. Symbolic SymPy verification of shadow transforms, MacWilliams duality, Cauchy contour formula, and Christoffel-Darboux.
  3. 200-digit mpmath evaluation of all 32 Farkas LP duals (n=1..30, 101, 102).
  4. Independent NumPy eigenvalue, full 256x256 n=4 Terwilliger block-diagonalization, and Schur-Weyl checks of the (7, 3) SDP dual.
  5. 100-digit mpmath + tridiagonal Jacobi eigenvalue verification of GV & MRRW1 bounds.
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp


BASE_DIR = Path(__file__).resolve().parent
CERT_PATH = BASE_DIR / "submission" / "certificate.json"


def check_statevector_marginals(graphs: dict) -> None:
    """
    Construct the explicit 2^n pure statevector |psi_G> in C^{2^n} and compute ALL C(n, k)
    reduced density matrices rho_S directly by tensor partial trace!
    """
    for n in range(2, 11):
        g = graphs[str(n)]
        k = g["uniformity"]
        adj = g["adj_masks"]

        # Build |psi_G> = 2^{-n/2} sum_{x in {0,1}^n} (-1)^{x^T A x / 2} |x>
        xs = np.arange(1 << n, dtype=np.int64)
        phase_parity = np.zeros(1 << n, dtype=np.int64)
        for i in range(n):
            bit_i = (xs >> i) & 1
            for j in range(i + 1, n):
                if (adj[i] >> j) & 1:
                    bit_j = (xs >> j) & 1
                    phase_parity ^= bit_i & bit_j
        psi = np.where(phase_parity == 1, -1.0, 1.0) / math.sqrt(1 << n)
        psi_tensor = psi.reshape((2,) * n)

        # Verify norm == 1
        assert abs(float(np.linalg.norm(psi)) - 1.0) < 1e-13

        # Check ALL k-qubit marginals equal I / 2^k
        eye_k = np.eye(1 << k) / (1 << k)
        max_err = 0.0
        for keep in combinations(range(n), k):
            comp = [idx for idx in range(n) if idx not in keep]
            perm = list(keep) + comp
            mat = np.transpose(psi_tensor, perm).reshape(1 << k, 1 << (n - k))
            rho_S = mat @ mat.T
            err = float(np.linalg.norm(rho_S - eye_k, ord="fro"))
            if err > max_err:
                max_err = err
        assert max_err < 1e-12, f"Marginal mismatch at n={n}, k={k}: max_err={max_err}"

        # Confirm k+1 marginal is NOT maximally mixed
        if k + 1 <= n:
            kp1 = k + 1
            eye_kp1 = np.eye(1 << kp1) / (1 << kp1)
            max_dev = 0.0
            for keep in combinations(range(n), kp1):
                comp = [idx for idx in range(n) if idx not in keep]
                perm = list(keep) + comp
                mat = np.transpose(psi_tensor, perm).reshape(1 << kp1, 1 << (n - kp1))
                rho_S = mat @ mat.T
                dev = float(np.linalg.norm(rho_S - eye_kp1, ord="fro"))
                if dev > max_dev:
                    max_dev = dev
            assert max_dev > 1e-2, f"Unexpectedly (k+1)-uniform at n={n}, k={k}"


def check_sympy_identities() -> None:
    """Verify key algebraic identities symbolically with SymPy."""
    y, u, z = sp.symbols("y u z")

    # 0. Explicit shadow transform S(1,z) = 2^{-n} A(1+3z, z-1) and inverse A(1,y) = 2^{-n} S(1-3y, 1+y) on n=1,2,3 states
    I2 = sp.eye(2)
    X2 = sp.Matrix([[0, 1], [1, 0]])
    Y2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    Z2 = sp.Matrix([[1, 0], [0, -1]])
    P1_sp = [I2, X2, Y2, Z2]

    states = [
        (1, sp.Matrix([1, 0])),
        (2, sp.Matrix([1, 0, 0, 1]) / sp.sqrt(2)),
        (3, sp.Matrix([1, 0, 0, 0, 0, 0, 0, 1]) / sp.sqrt(2)),
    ]
    for n_st, psi in states:
        Yn = Y2
        for _ in range(n_st - 1):
            Yn = sp.kronecker_product(Yn, Y2)
        A_vec = [sp.Integer(0)] * (n_st + 1)
        S_vec = [sp.Integer(0)] * (n_st + 1)
        for tup in product(range(4), repeat=n_st):
            wt = sum(1 for t in tup if t != 0)
            P = P1_sp[tup[0]]
            for t in tup[1:]:
                P = sp.kronecker_product(P, P1_sp[t])
            A_vec[wt] += sp.simplify(sp.Abs((psi.H * P * psi)[0, 0]) ** 2)
            S_vec[wt] += sp.simplify(sp.Abs((psi.T * Yn * P * psi)[0, 0]) ** 2)
        # Odd n-wt parity vanishing
        for j in range(n_st + 1):
            if (n_st - j) % 2 == 1:
                assert S_vec[j] == 0
        A_poly = sum(A_vec[j] * y ** j for j in range(n_st + 1))
        S_poly_z = sum(S_vec[j] * z ** j for j in range(n_st + 1))
        S_from_A = sp.expand(sum(A_vec[j] * ((1 + 3 * z) ** (n_st - j)) * ((z - 1) ** j) for j in range(n_st + 1)) / (2 ** n_st))
        assert sp.expand(S_poly_z - S_from_A) == 0
        A_from_S = sp.expand(sum(S_vec[j] * ((1 - 3 * y) ** (n_st - j)) * ((1 + y) ** j) for j in range(n_st + 1)) / (2 ** n_st))
        assert sp.expand(A_poly - A_from_S) == 0
        A_from_sr = sp.expand(sum(sp.Rational(S_vec[n_st - 2 * r], 2 ** n_st) * ((1 + y) ** (n_st - 2 * r)) * ((1 - 3 * y) ** (2 * r)) for r in range(n_st // 2 + 1)))
        assert sp.expand(A_poly - A_from_sr) == 0

    # 1. Self-duality of Rains basis (1+y)^{n-2r}(1-3y)^{2r} under MacWilliams y -> (1-y)/(1+3y)
    for n in [5, 6, 7]:
        for r in range(n // 2 + 1):
            p = sp.expand(((1 + y) ** (n - 2 * r)) * ((1 - 3 * y) ** (2 * r)))
            p_dual = sp.simplify(sp.Rational(1, 2 ** n) * ((1 + 3 * y) ** n) * p.subs(y, (1 - y) / (1 + 3 * y)))
            assert sp.expand(p_dual - p) == 0

    # 2. Lagrange-Burmann + contour formula: [u^m]((3+sqrt(1-u))/4)^n == -(n/(m*8^m)) [s^{m-1}] (1-s^2)^{-m} (1+s)^{3m-1-n}
    s = sp.Symbol("s")
    for n in [5, 6, 7, 11, 12]:
        ser_alpha = sp.series(((3 + sp.sqrt(1 - u)) / 4) ** n, u, 0, 7)
        for m in range(1, 7):
            c_dir = sp.Rational(ser_alpha.coeff(u, m))
            ser_s = sp.series(((1 - s ** 2) ** (-m)) * ((1 + s) ** (3 * m - 1 - n)), s, 0, m)
            c_lag = -sp.Rational(n, m * (8 ** m)) * sp.Rational(ser_s.coeff(s, m - 1))
            assert c_dir == c_lag, f"Lagrange contour mismatch at n={n}, m={m}: {c_dir} vs {c_lag}"

    # 3. Christoffel-Darboux & MRRW1 f(0)/f_0 ratio identity for n=7, t=2
    x, a = sp.symbols("x a")
    def K_poly(nn, j, var):
        return sum(((-1) ** r) * (3 ** (j - r)) * sp.binomial(var, r) * sp.binomial(nn - var, j - r) for r in range(j + 1))

    n_val, t_val = 7, 2
    Kt, Ktp1 = K_poly(n_val, t_val, x), K_poly(n_val, t_val + 1, x)
    Kt_a, Ktp1_a = K_poly(n_val, t_val, a), K_poly(n_val, t_val + 1, a)
    cd_const = sp.Rational(4 * math.comb(n_val, t_val) * (3 ** t_val), t_val + 1)
    cd_sum = sum(K_poly(n_val, r, x) * K_poly(n_val, r, a) / (sp.binomial(n_val, r) * (3 ** r)) for r in range(t_val + 1))
    assert sp.simplify((Ktp1 * Kt_a - Kt * Ktp1_a) / (a - x) - cd_const * cd_sum) == 0

    f_poly = (Ktp1 * Kt_a - Kt * Ktp1_a) * cd_const * cd_sum
    f0 = sp.simplify(sum(sp.binomial(n_val, xv) * (3 ** xv) * f_poly.subs(x, xv) for xv in range(n_val + 1)) / (4 ** n_val))
    ratio_exact = sp.simplify(f_poly.subs(x, 0) / f0)
    U = sp.Rational(3 * (n_val - t_val), t_val + 1)
    ratio_closed = sp.simplify(sp.Rational(t_val + 1, 4) / a * sp.binomial(n_val, t_val) * (3 ** t_val) * ((U * Kt_a - Ktp1_a) ** 2) / ((-Ktp1_a) * Kt_a))
    assert sp.simplify(ratio_exact - ratio_closed) == 0


def check_lp_mpmath(lp_duals: list[dict]) -> None:
    """200-digit mpmath independent evaluation of every LP Farkas certificate."""
    mp.mp.dps = 200
    for entry in lp_duals:
        n = entry["n"]
        k = entry["k"]
        y = [mp.mpf(Fraction(s).numerator) / mp.mpf(Fraction(s).denominator) for s in entry["y_rat"]]
        assert y[0] < -mp.mpf("0.5")
        assert all(y[w] <= 0 for w in range(k + 1, n + 1))
        for r in range(n // 2 + 1):
            a = n - 2 * r
            b = 2 * r
            p1 = [mp.binomial(a, i) for i in range(a + 1)]
            p2 = [mp.binomial(b, j) * ((-3) ** j) for j in range(b + 1)]
            col = [mp.mpf(0)] * (n + 1)
            for i, c1 in enumerate(p1):
                for j, c2 in enumerate(p2):
                    col[i + j] += c1 * c2
            ip = mp.fsum(y[w] * col[w] for w in range(n + 1))
            assert ip >= -mp.mpf("1e-120"), f"mpmath LP dual failed at ({n},{k}), r={r}: {ip}"


def check_sdp_numpy(sdp: dict) -> float:
    """
    Independent NumPy eigenvalue and Schur-Weyl dimension check for (7, 3) SDP dual,
    plus full 256x256 (n=4) S_4 x S_3^4 orbit-averaged Terwilliger block verification.
    """
    blocks = sdp["Y_blocks_rat"]
    assert len(blocks) == 20
    total_dim = 0
    min_eig_raw = float("inf")
    min_eig_norm = float("inf")
    for b in blocks:
        m, p, q, mult = b["m"], b["p"], b["q"], b["mult"]
        total_dim += mult * (q + 1)
        Y = np.array([[float(Fraction(s)) for s in row] for row in b["Y"]], dtype=float)
        assert np.allclose(Y, Y.T, atol=1e-15)
        e_raw = float(np.min(np.linalg.eigvalsh(Y)))
        min_eig_raw = min(min_eig_raw, e_raw)
        D = np.diag([math.sqrt(math.comb(q, kk) * (3 ** kk)) for kk in range(q + 1)])
        e_norm = float(np.min(np.linalg.eigvalsh(D @ Y @ D)))
        min_eig_norm = min(min_eig_norm, e_norm)
    assert total_dim == 4 ** 7, f"Schur-Weyl dim {total_dim} != 4^7"
    assert min_eig_raw > 1e-8 and min_eig_norm > 1e-5, (min_eig_raw, min_eig_norm)

    # Full 256x256 random-state Terwilliger verification at n=4 (S_4 x S_3^4 orbit average vs Schur-Weyl blocks)
    I2 = np.eye(2, dtype=complex)
    X2 = np.array([[0, 1], [1, 0]], dtype=complex)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z2 = np.array([[1, 0], [0, -1]], dtype=complex)
    P1 = [I2, X2, Y2, Z2]
    rng = np.random.default_rng(2026)
    psi = rng.normal(size=16) + 1j * rng.normal(size=16)
    psi /= np.linalg.norm(psi)
    tuples4 = list(product(range(4), repeat=4))
    paulis4 = []
    for tup in tuples4:
        m_k = P1[tup[0]]
        for t in tup[1:]:
            m_k = np.kron(m_k, P1[t])
        paulis4.append(m_k)
    c4 = np.array([np.real(np.vdot(psi, P @ psi)) for P in paulis4])
    Ppsi4 = [P @ psi for P in paulis4]
    Gamma4 = np.zeros((256, 256))
    for i in range(256):
        for j in range(256):
            Gamma4[i, j] = c4[i] * c4[j] * np.real(np.vdot(Ppsi4[i], Ppsi4[j]))
    assert np.min(np.linalg.eigvalsh(Gamma4)) > -1e-13

    # Group all 256x256 entries by canonical (a, sorted(b,c,d), e) orbit (e odd vanishes in S_4 x S_3^4 twirl)
    orb_pairs: dict[tuple[int, int, int, int, int], list[tuple[int, int]]] = {}
    for i, t1 in enumerate(tuples4):
        for j, t2 in enumerate(tuples4):
            a = b = c_ = d = e = 0
            for x_t, y_t in zip(t1, t2):
                if x_t == 0 and y_t == 0:
                    a += 1
                elif x_t == 0 and y_t != 0:
                    b += 1
                elif x_t != 0 and y_t == 0:
                    c_ += 1
                elif x_t == y_t:
                    d += 1
                else:
                    e += 1
            if e % 2 == 0:
                bcd = tuple(sorted((b, c_, d)))
                orb_pairs.setdefault((a, bcd[0], bcd[1], bcd[2], e), []).append((i, j))

    # Reconstruct full 256x256 orbit-averaged matrix Gamma4_sym and extract x_orb
    Gamma4_sym = np.zeros((256, 256))
    x_orb4: dict[tuple[int, int, int, int, int], float] = {}
    for o, pairs in orb_pairs.items():
        avg_val = sum(Gamma4[i, j] for i, j in pairs) / len(pairs)
        x_orb4[o] = avg_val
        for i, j in pairs:
            Gamma4_sym[i, j] = avg_val
    eigs_full = np.sort(np.linalg.eigvalsh(Gamma4_sym))
    assert eigs_full[0] > -1e-13

    # Compute exact Schur-Weyl blocks directly from generating function (z_d-z_e)^m (det N_2)^p (D_q Sym^q(N_2) D_q)
    # summed over all permutations of (b,c,d) inside each canonical orbit, conjugated by D_q^{-1}
    from itertools import permutations as iter_perms
    eigs_blocks: list[float] = []
    for m in range(5):
        f1_terms = [(u_t, m - u_t, math.comb(m, u_t) * ((-1) ** (m - u_t))) for u_t in range(m + 1)]
        for p in range((4 - m) // 2 + 1):
            q = 4 - m - 2 * p
            mult = math.comb(4, m) * (2 ** m) * (math.comb(4 - m, p) - (math.comb(4 - m, p - 1) if p > 0 else 0))
            f2_terms = []
            for p1 in range(p + 1):
                for p2 in range(p + 1 - p1):
                    p3 = p - p1 - p2
                    cf2 = (math.factorial(p) // (math.factorial(p1) * math.factorial(p2) * math.factorial(p3))) * (2 ** p2) * ((-3) ** p3)
                    f2_terms.append((p1 + p2, p3, p3, p1, p2, cf2))
            poly12: dict[tuple[int, int, int, int, int], int] = {}
            for u_t, e1, cf1 in f1_terms:
                for a2, b2, c2, d2, e2, cf2 in f2_terms:
                    key = (a2, b2, c2, d2 + u_t, e2 + e1)
                    poly12[key] = poly12.get(key, 0) + cf1 * cf2
            poly12_list = [(k_t, v_t) for k_t, v_t in poly12.items() if v_t != 0]

            B_mat = np.zeros((q + 1, q + 1))
            for i in range(q + 1):
                for j in range(q + 1):
                    r_min = max(0, i - j)
                    r_max = min(i, q - j)
                    cj = math.comb(q, j)
                    for r in range(r_min, r_max + 1):
                        s = i - r
                        a3 = (q - j) - r
                        c3 = r
                        b3 = j - s
                        base_cf3 = cj * math.comb(q - j, r) * math.comb(j, s) * (3 ** (j + r))
                        for t in range(s + 1):
                            cf3 = base_cf3 * math.comb(s, t) * (2 ** (s - t))
                            d3 = t
                            e3 = s - t
                            for (a12, b12, c12, d12, e12), cf12 in poly12_list:
                                a = a12 + a3
                                b = b12 + b3
                                c = c12 + c3
                                d = d12 + d3
                                e = e12 + e3
                                if e % 2 == 0:
                                    bcd = tuple(sorted((b, c, d)))
                                    val_x = x_orb4[(a, bcd[0], bcd[1], bcd[2], e)]
                                    B_mat[i, j] += val_x * cf12 * cf3
            D_inv = np.diag([1.0 / math.sqrt(math.comb(q, kk) * (3 ** kk)) for kk in range(q + 1)])
            B_norm = D_inv @ B_mat @ D_inv
            for ev in np.linalg.eigvalsh(B_norm):
                eigs_blocks.extend([float(ev)] * mult)

    eigs_blocks_arr = np.sort(np.array(eigs_blocks))
    max_eig_diff = float(np.max(np.abs(eigs_full - eigs_blocks_arr)))
    assert max_eig_diff < 1e-12, f"n=4 Terwilliger eigenvalue mismatch: {max_eig_diff}"
    return max_eig_diff


def check_asymptotic_mpmath_and_jacobi(asym: dict) -> tuple[str, str, float, float]:
    """100-digit mpmath evaluation of delta_GV, delta_MRRW1, and tridiagonal Jacobi check at n=2000."""
    mp.mp.dps = 100
    f_gv = lambda d: -d * mp.log(d, 2) - (1 - d) * mp.log(1 - d, 2) + d * mp.log(3, 2) - 1
    d_gv = mp.findroot(f_gv, mp.mpf("0.1893"))
    d_mrrw = mp.mpf("0.75") - mp.mpf("0.5") * d_gv - mp.mpf("0.5") * mp.sqrt(3 * d_gv * (1 - d_gv))

    lo_gv = mp.mpf(Fraction(asym["gv_delta_lower_rat"]).numerator) / mp.mpf(Fraction(asym["gv_delta_lower_rat"]).denominator)
    hi_gv = mp.mpf(Fraction(asym["gv_delta_upper_rat"]).numerator) / mp.mpf(Fraction(asym["gv_delta_upper_rat"]).denominator)
    assert lo_gv < d_gv < hi_gv

    m_lo = mp.mpf(Fraction(asym["mrrw1_delta_lower_rat"]).numerator) / mp.mpf(Fraction(asym["mrrw1_delta_lower_rat"]).denominator)
    m_hi = mp.mpf(Fraction(asym["mrrw1_delta_upper_rat"]).numerator) / mp.mpf(Fraction(asym["mrrw1_delta_upper_rat"]).denominator)
    assert m_lo < d_mrrw < m_hi < mp.mpf(1) / 3

    # Tridiagonal Jacobi eigenvalue check at n=2000, t=377
    mr = asym["mrrw1_finite_n_certificate"]
    n_m, t_m = mr["n"], mr["t"]
    a_val = float(Fraction(mr["a_rat"]))

    def smallest_kraw_root(nn: int, deg: int) -> float:
        diag = [(3 * nn - 2 * r) / 4.0 for r in range(deg)]
        off = [math.sqrt(3 * (r + 1) * (nn - r)) / 4.0 for r in range(deg - 1)]
        J = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
        return float(np.linalg.eigvalsh(J)[0])

    x1_tp1 = smallest_kraw_root(n_m, t_m + 1)
    x1_t = smallest_kraw_root(n_m, t_m)
    assert x1_tp1 < a_val < x1_t, (x1_tp1, a_val, x1_t)

    return mp.nstr(d_gv, 15), mp.nstr(d_mrrw, 15), x1_tp1, x1_t


def main() -> int:
    t0 = time.time()
    cert = json.loads(CERT_PATH.read_text())

    print("[1/5] Checking 2^n statevector & exact partial-trace marginals (n=2..10)...")
    check_statevector_marginals(cert["graph_state_witnesses"])
    print("  OK: all C(n, k) reduced density matrices == I/2^k (<1e-12), while k+1 fails (>1e-2).")

    print("[2/5] Checking SymPy shadow transforms (n=1,2,3), MacWilliams duality, contour, and Christoffel-Darboux...")
    check_sympy_identities()
    print("  OK: all symbolic identities verified exactly.")

    print("[3/5] Checking all 32 Farkas LP duals at 200-digit mpmath precision...")
    check_lp_mpmath(cert["lp_duals_rational"])
    print("  OK: all 32 LP dual certificates verified at 200-digit precision.")

    print("[4/5] Checking n=4 (256x256) Terwilliger block reduction and (7, 3) SDP eigenvalues & dimensions...")
    max_eig_diff = check_sdp_numpy(cert["sdp_7_3_certificate"])
    print(f"  OK: n=4 256x256 vs Schur-Weyl max eig diff={max_eig_diff:.3e}; all 20 (7,3) blocks PD, dim=4^7=16384.")

    print("[5/5] Checking 100-digit mpmath asymptotic GV/MRRW1 and n=2000 Jacobi roots...")
    gv_str, mr_str, x1_tp1, x1_t = check_asymptotic_mpmath_and_jacobi(cert["asymptotic_bounds"])
    print(f"  OK: delta_GV={gv_str}, delta_MRRW1={mr_str}; n=2000 roots x1(378)={x1_tp1:.6f} < a < x1(377)={x1_t:.6f}.")

    print(f"INDEPENDENT CHECK PASSED in {time.time() - t0:.2f}s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
