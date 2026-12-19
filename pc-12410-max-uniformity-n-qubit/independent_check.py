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
  6. 100-digit mpmath + SciPy optimization verifying Zhang & Chen (arXiv:2611.35732) zero-rate (R=0) positioning.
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
from scipy import integrate, optimize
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


def check_zhang_chen_2611_35732(asym: dict) -> tuple[float, float, float, float, float]:
    """
    Independent 100-digit mpmath + SciPy verification of Zhang & Chen (arXiv:2611.35732, v2)
    zero-rate (R = 0) positioning for q = 2 (Q = 4, A = 3, B = 2, gamma = 1):
      1. Eq. (23) / Theorem 1 positive-weight contact delta_c < delta_MRRW1 with L_1(delta_c) > 0.
      2. Eq. (7) / Eq. (62) second-bound zero-rate endpoint delta_* > (3-sqrt(3))/4 > delta_MRRW1.
      3. Eqs. (39)-(40) fixed spectral density U_{1,+}(delta): improves L_1(delta) below ~0.31535,
         collapses to b=0 before delta_MRRW1.
      4. Eqs. (6), (10), (18), (59), (66): impossible layer-cost floor l=0 already satisfies
         inf_a G_{a, delta_MRRW1}(0) > 0.0015 > 0, blocking zero rate for U_{2,0}, U_{2,J}, V_2.
    """
    mp.mp.dps = 100
    Q, A, B = mp.mpf(4), mp.mpf(3), mp.mpf(2)

    def mp_h(x):
        return mp.mpf(0) if x <= 0 or x >= 1 else -x * mp.log(x, 2) - (1 - x) * mp.log(1 - x, 2)

    def mp_H(a):
        return mp_h(a) + a * mp.log(A, 2)

    def mp_g4(a):
        return (mp.sqrt(A * (1 - a)) - mp.sqrt(a)) ** 2 / Q

    def mp_Dsh(a):
        return 2 * a - Q * a * a / A

    # Independent high-precision roots: delta_GV, delta_MRRW1
    d_gv = mp.findroot(lambda d: mp_H(d) - 1, mp.mpf("0.1893"))
    d_mrrw1 = mp_g4(d_gv)

    # 1. Eq. (23) first-bound positive-weight contact t_c, a_c, delta_c
    def gamma_of_t(t):
        den = t * t + 6 * t + 3
        P = mp.mpf(2) / den
        S = (t * t - 2 * t - 3) / den
        a = A * (A + t * t - 2) / (t ** 3 + 3 * A * t * t + A * t + A * (A - 2))
        disc = mp.sqrt(S * S - 4 * P)
        y = (S - disc) / 2
        z = (S + disc) / 2
        return 2 * mp.log(1 + 3 * z, 2) - mp.log(1 + 3 * y * y, 2) + 2 * a * mp.log(y / z, 2) - mp_H(a)

    t_c = mp.findroot(gamma_of_t, mp.mpf("6.630843"))
    assert mp.mpf("6.63084") < t_c < mp.mpf("6.63085")
    den_c = t_c * t_c + 6 * t_c + 3
    P_c = mp.mpf(2) / den_c
    S_c = (t_c * t_c - 2 * t_c - 3) / den_c
    a_c = A * (A + t_c * t_c - 2) / (t_c ** 3 + 3 * A * t_c * t_c + A * t_c + A * (A - 2))
    disc_c = mp.sqrt(S_c * S_c - 4 * P_c)
    y_c = (S_c - disc_c) / 2
    z_c = (S_c + disc_c) / 2
    delta_c = mp_g4(a_c)
    L1_delta_c = mp_H(a_c) - 1
    H_prime_ac = mp.log((1 - a_c) / a_c, 2) + mp.log(3, 2)
    G_c = H_prime_ac + 2 * mp.log(z_c / y_c, 2)
    kappa_c = 1 - H_prime_ac / G_c
    gp_ac = abs(-mp.mpf(1) / 2 - 3 * (1 - 2 * a_c) / (4 * mp.sqrt(3 * a_c * (1 - a_c))))

    assert delta_c < d_mrrw1
    assert L1_delta_c > mp.mpf("0.00248")
    assert H_prime_ac < mp.mpf(92) / 25
    assert G_c > mp.mpf(138) / 25
    assert gp_ac > mp.mpf(59) / 50
    assert kappa_c > mp.mpf(1) / 3
    assert kappa_c - H_prime_ac * mp.mpf("0.1") / gp_ac > mp.mpf(1) / 50

    # 2. Eq. (7) & Eq. (62) second-bound zero-rate endpoint delta_* = D_sh(a_*) = g_4(a_*)
    a_star = mp.findroot(lambda a: mp_Dsh(a) - mp_g4(a), mp.mpf("0.18384"))
    delta_star = mp_g4(a_star)
    H_a_star = mp_H(a_star)
    rains_asymp = (3 - mp.sqrt(3)) / 4
    assert a_star < d_gv
    assert H_a_star < 1
    assert d_mrrw1 < rains_asymp < delta_star

    # 3. Fixed spectral density U_{1,+}(delta) via Eqs. (30), (33), (39)-(40)
    def h_f(x):
        if x <= 0.0 or x >= 1.0:
            return 0.0
        return -x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x)

    def H_f(a):
        return h_f(a) + a * math.log2(3.0)

    def d_f(u, v):
        if u <= 0.0 or v <= 0.0 or v >= u:
            return 0.0
        return u * h_f(v / u)

    def g4_f(a):
        return ((math.sqrt(3.0 * (1.0 - a)) - math.sqrt(a)) ** 2) / 4.0

    def Ea_f(a, x):
        if x <= 0.0:
            return 0.0
        # Smaller positive root of 3(1-a)z^2 - (3 - 2a - 4x)z + a = 0
        qa = 3.0 * (1.0 - a)
        qb = -(3.0 - 2.0 * a - 4.0 * x)
        qc = a
        disc = max(0.0, qb * qb - 4.0 * qa * qc)
        z = (-qb - math.sqrt(disc)) / (2.0 * qa)
        return 2.0 * ((1.0 - x) * math.log2(1.0 + 3.0 * z) + x * math.log2(1.0 - z) - a * math.log2(z) - H_f(a))

    def Ca_f(a, x):
        if x <= 0.0:
            return 0.0
        if abs(a - 0.75) < 1e-12:
            return 0.0
        if a >= 1.0 - 1e-12:
            return x * math.log2(2.0 / 3.0)
        lo_x = max(0.0, 2.0 * a - 2.0)
        hi_x = min(2.0 * a, 2.0 - 2.0 * a + x)  # upper cap 2a for support feasibility
        if x > min(2.0 * a, 2.0 * (1.0 - a)) + x:
            return -math.inf
        # Eq. (20): a = (1-x)*3y^2/(1+3y^2) + x*(1+2y)/(2+2y)
        def eq20(y):
            return (1.0 - x) * (3.0 * y * y) / (1.0 + 3.0 * y * y) + x * (1.0 + 2.0 * y) / (2.0 + 2.0 * y) - a

        try:
            y = optimize.brentq(eq20, 1e-12, 1e6, xtol=1e-12)
        except ValueError:
            return -math.inf
        return (1.0 - x) * math.log2(1.0 + 3.0 * y * y) + x * math.log2(2.0 * y + 2.0 * y * y) - 2.0 * a * math.log2(y) - H_f(a)

    def Lambda_H(a, b):
        if b < 0.0 or b > a:
            return -1.0
        rho0 = 2.0 * a + 2.0 * math.sqrt(3.0 * a * (1.0 - a))
        rhob = 2.0 * a - 3.0 * b + 2.0 * math.sqrt(3.0 * (a - b) * (1.0 - a))
        return (rhob * rhob) / (3.0 * rho0)

    def delta_star_eq40(a, b, x):
        if x <= 1e-12:
            return 0.0
        if b <= 1e-12:
            return (Ea_f(a, x) if x <= g4_f(a) else 2.0 - H_f(a) - H_f(x)) - Ca_f(a, x)

        # EQ(a, b, x): max over r, s
        r_lo = max(0.0, b + x - 1.0)
        r_hi = min(b, x)
        if r_lo > r_hi + 1e-12:
            return -math.inf
        EQ_best = -math.inf
        nr = 15
        for ir in range(nr + 1):
            r = r_lo + (r_hi - r_lo) * (ir / nr)
            s_hi = min(r, x - r, a - b)
            if s_hi < -1e-12:
                continue
            s_hi = max(0.0, s_hi)
            for is_ in range(11):
                s = s_hi * (is_ / 10.0)
                w = 1.0 - b - s
                if w <= 1e-12:
                    continue
                ap = (a - b - s) / w
                xp = (x - r - s) / w
                if ap < 0.0 or ap > 1.0 or xp < 0.0 or xp > 1.0:
                    continue
                U_val = min(0.0, 2.0 - H_f(ap) - H_f(xp))
                if 0.0 < ap < 0.75 and xp <= g4_f(ap):
                    U_val = min(U_val, Ea_f(ap, xp))
                val = (
                    d_f(x, r) + d_f(1.0 - x, b - r) - h_f(b) + d_f(r, s) + d_f(x - r, s)
                    + (r - s) * math.log2(5.0 / 9.0) + s * math.log2(32.0 / 81.0)
                    + 2.0 * d_f(w, a - b - s) - 2.0 * d_f(1.0 - b, a - b) + w * U_val
                )
                if val > EQ_best:
                    EQ_best = val

        def L_eta(eta):
            v = (x - eta) / 2.0
            c = a - (x + eta) / 2.0
            if v < 0.0 or eta < 0.0 or c < 0.0 or c > 1.0 - x:
                return -math.inf
            t1 = x * math.log2(x) if x > 0.0 else 0.0
            t2 = 2.0 * v * math.log2(v) if v > 0.0 else 0.0
            t3 = eta * math.log2(eta) if eta > 0.0 else 0.0
            return t1 - t2 - t3 + eta * 1.0 + c * math.log2(3.0) + d_f(1.0 - x, c)

        eta_lo = max(0.0, 2.0 * a + x - 2.0)
        eta_hi = min(x, 2.0 * a - x)
        Ha = H_f(a)
        dab = d_f(a, b)
        Csparse = -math.inf
        if eta_lo <= 1e-12 <= eta_hi and a - x / 2.0 >= b:
            Csparse = L_eta(0.0) - Ha + 2.0 * d_f(a - x / 2.0, b) - 2.0 * dab

        Cstable = -math.inf
        for k in range(1, 20):
            eta = eta_lo + (eta_hi - eta_lo) * (k / 20.0)
            c = a - (x + eta) / 2.0
            if 2.0 * c > eta + 1e-9:
                def f_y(y):
                    return (2.0 * c * y) / (1.0 + 2.0 * y) - (eta * y) / (1.0 - y) - b
                try:
                    if f_y(1e-9) < 0.0 < f_y(1.0 - 1e-9):
                        y = optimize.brentq(f_y, 1e-9, 1.0 - 1e-9, xtol=1e-10)
                        if (2.0 * c) / ((1.0 + 2.0 * y) ** 2) > eta / ((1.0 - y) ** 2):
                            st = L_eta(eta) - Ha + 2.0 * (c * math.log2(1.0 + 2.0 * y) + eta * math.log2(1.0 - y) - b * math.log2(y) - b - dab)
                            if st > Cstable:
                                Cstable = st
                except ValueError:
                    pass

        Cdiff = -math.inf
        if eta_hi - 2.0 * b >= eta_lo + 1e-9:
            min_inner = math.inf
            for k in range(13):
                eta = eta_lo + (eta_hi - 2.0 * b - eta_lo) * (k / 12.0)
                sup_t = -math.inf
                for it in range(11):
                    t = b * (it / 10.0)
                    v_t = 2.0 * d_f(b, t) - L_eta(eta + 2.0 * t)
                    if v_t > sup_t:
                        sup_t = v_t
                if sup_t < min_inner:
                    min_inner = sup_t
            Cdiff = 2.0 * b - 2.0 * dab - Ha - min_inner

        Cbest = max(Csparse, Cstable, Cdiff)
        return EQ_best - Cbest

    def eval_U1_plus(delta_val):
        # Scan (a, b) with Lambda_H(a,b) > 1 - 4*delta_val/3 and b < (2/3)(a - delta/2)
        L1_val = max(0.0, H_f(g4_f(delta_val)) - 1.0)
        best_val = L1_val
        best_b = 0.0
        req_lam = 1.0 - 4.0 * delta_val / 3.0
        a_base = g4_f(delta_val)
        b_grid = np.concatenate([
            np.geomspace(1e-5, 0.005, 35),
            np.linspace(0.005, 0.04, 15)[1:],
        ])
        for b in b_grid:
            b = float(b)
            # Find smallest a > b + 0.5*delta_val + 1.5*b satisfying Lambda_H(a,b) >= req_lam and a <= 0.5
            a_lo = max(b + 1e-6, 0.5 * delta_val + 1.5 * b + 1e-6)
            if a_lo >= 0.5 or Lambda_H(0.5, b) <= req_lam:
                continue
            if Lambda_H(a_lo, b) <= req_lam:
                try:
                    a_min = optimize.brentq(lambda av: Lambda_H(av, b) - req_lam, a_lo, 0.5, xtol=1e-10) + 1e-7
                except ValueError:
                    continue
            else:
                a_min = a_lo
            a_max = min(0.45, a_base + 0.05)
            if a_min >= a_max:
                continue
            for a in np.linspace(a_min, a_max, 25):
                a = float(a)
                Oab = H_f(a) - h_f(b) - b
                # Since Delta_*(a, b; delta) >= 0 (x=0 gives 0), Oab - 1 >= best_val cannot improve!
                if Oab - 1.0 >= best_val - 1e-9:
                    break
                sup_x = max(delta_star_eq40(a, b, float(x)) for x in np.linspace(0.0, delta_val, 32))
                cand = max(0.0, Oab + sup_x - 1.0)
                if cand < best_val - 1e-8:
                    best_val = cand
                    best_b = b
        return L1_val, best_val, best_b

    L1_315, U1_315, b_315 = eval_U1_plus(0.3150)
    L1_3155, U1_3155, b_3155 = eval_U1_plus(0.3155)
    L1_mr, U1_mr, b_mr = eval_U1_plus(float(d_mrrw1))
    assert U1_315 < L1_315 and b_315 > 0.0
    assert abs(U1_3155 - L1_3155) < 1e-12 and b_3155 == 0.0
    assert abs(U1_mr) < 1e-12 and b_mr == 0.0

    # 4. Second-bound / channel impossible floor l=0 at delta = delta_MRRW1:
    #    inf_{a in (0, 1)} G_{a, delta_MRRW1}(0) > 0.0015 > 0
    d_mr_f = float(d_mrrw1)

    def Za_f(a, x):
        if x <= 0.0:
            return H_f(a)
        if a < 0.75 and x <= g4_f(a):
            return H_f(a) + Ea_f(a, x)
        g_minus = g4_f(a)
        g_plus = ((math.sqrt(3.0 * (1.0 - a)) + math.sqrt(a)) ** 2) / 4.0
        if g_minus <= x <= g_plus:
            return 2.0 - H_f(x)
        # x > g_plus (only possible for a very close to 1)
        def ta(v):
            num = abs(3.0 - 4.0 * a - 2.0 * v)
            den = 2.0 * math.sqrt(max(1e-30, 3.0 * v * (1.0 - v)))
            r = num / den
            return math.acosh(max(1.0, r)) / math.log(2.0)

        if x < g_minus:
            integral, _ = integrate.quad(ta, x, g_minus, epsabs=1e-10, epsrel=1e-10)
            return 2.0 - H_f(x) - 2.0 * integral
        integral, _ = integrate.quad(ta, g_plus, x, epsabs=1e-10, epsrel=1e-10)
        return 2.0 - H_f(x) - 2.0 * integral

    x_grid = np.linspace(0.0, d_mr_f, 120)
    a_scan = np.unique(np.concatenate([np.linspace(0.02, 0.98, 97), np.linspace(0.184, 0.220, 73)]))
    min_G0 = math.inf
    a_at_min_G0 = 0.0
    for a in a_scan:
        if a <= float(a_star):
            # Lemma 1: G_{a, delta}(0) = 1 - H(a) for delta <= delta_*
            G0 = 1.0 - H_f(a)
        else:
            vals = [Ca_f(a, float(xv)) - Za_f(a, float(xv)) for xv in x_grid]
            G0 = 1.0 + max(vals)
        if G0 < min_G0:
            min_G0 = G0
            a_at_min_G0 = float(a)

    assert min_G0 > 0.0015, f"Expected G_{{a,delta_MRRW1}}(0) > 0.0015, got {min_G0} at a={a_at_min_G0}"

    return float(delta_c), float(d_mrrw1), float(delta_star), float(kappa_c), min_G0


def main() -> int:
    t0 = time.time()
    cert = json.loads(CERT_PATH.read_text())

    print("[1/6] Checking 2^n statevector & exact partial-trace marginals (n=2..10)...")
    check_statevector_marginals(cert["graph_state_witnesses"])
    print("  OK: all C(n, k) reduced density matrices == I/2^k (<1e-12), while k+1 fails (>1e-2).")

    print("[2/6] Checking SymPy shadow transforms (n=1,2,3), MacWilliams duality, contour, and Christoffel-Darboux...")
    check_sympy_identities()
    print("  OK: all symbolic identities verified exactly.")

    print("[3/6] Checking all 32 Farkas LP duals at 200-digit mpmath precision...")
    check_lp_mpmath(cert["lp_duals_rational"])
    print("  OK: all 32 LP dual certificates verified at 200-digit precision.")

    print("[4/6] Checking n=4 (256x256) Terwilliger block reduction and (7, 3) SDP eigenvalues & dimensions...")
    max_eig_diff = check_sdp_numpy(cert["sdp_7_3_certificate"])
    print(f"  OK: n=4 256x256 vs Schur-Weyl max eig diff={max_eig_diff:.3e}; all 20 (7,3) blocks PD, dim=4^7=16384.")

    print("[5/6] Checking 100-digit mpmath asymptotic GV/MRRW1 and n=2000 Jacobi roots...")
    gv_str, mr_str, x1_tp1, x1_t = check_asymptotic_mpmath_and_jacobi(cert["asymptotic_bounds"])
    print(f"  OK: delta_GV={gv_str}, delta_MRRW1={mr_str}; n=2000 roots x1(378)={x1_tp1:.6f} < a < x1(377)={x1_t:.6f}.")

    print("[6/6] Cross-checking Zhang-Chen (arXiv:2611.35732) R=0 endpoint positioning (100-digit + SciPy)...")
    dc_f, dmr_f, dstar_f, kc_f, min_g0 = check_zhang_chen_2611_35732(cert["asymptotic_bounds"])
    print(f"  OK: delta_c={dc_f:.6f} (kappa_c={kc_f:.4f}) < delta_MRRW1={dmr_f:.6f} < delta_*={dstar_f:.6f}; inf_a G(0)={min_g0:.6f} > 0.")

    print(f"INDEPENDENT CHECK PASSED in {time.time() - t0:.2f}s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
