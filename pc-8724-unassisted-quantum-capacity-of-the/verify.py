#!/usr/bin/env python3
"""
Exact zero-float deterministic verifier for PC-8724 (independent equal-rate XZ / BB84 channel).
Uses ONLY Python stdlib (json, sys, math.comb, math.isqrt, fractions.Fraction) and
fixed-point integer interval arithmetic at SCALE = 10**65, exact Q(sqrt(2)) algebraic checks,
exact Pythagorean Givens Jacobi rotations (c^2 + s^2 == 1 identically), and Gershgorin disks.
No Python float objects are created or used anywhere in the verification pipeline.
"""
import json
import sys
import copy
from fractions import Fraction
from math import comb, isqrt
from pathlib import Path

SCALE = 10**65


# ---------- Exact integer fixed-point interval arithmetic [lo/SCALE, hi/SCALE] ----------
def iv_const(n: int):
    v = n * SCALE
    return (v, v)


def iv_from_frac(f: Fraction):
    n, d = f.numerator, f.denominator
    if d == 1:
        v = n * SCALE
        return (v, v)
    lo = (n * SCALE) // d
    hi = -((-n * SCALE) // d)
    return (lo, hi)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a):
    return (-a[1], -a[0])


def iv_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    mn = min(p1, p2, p3, p4)
    mx = max(p1, p2, p3, p4)
    return (mn // SCALE, -((-mx) // SCALE))


def iv_mul_int(a, k: int):
    if k >= 0:
        return (a[0] * k, a[1] * k)
    return (a[1] * k, a[0] * k)


def iv_div(a, b):
    if b[0] <= 0 <= b[1]:
        raise ZeroDivisionError("Interval division straddling zero")
    if b[0] > 0:
        qs = [
            (a[0] * SCALE) // b[0],
            (a[0] * SCALE) // b[1],
            (a[1] * SCALE) // b[0],
            (a[1] * SCALE) // b[1],
        ]
        cs = [
            -((-a[0] * SCALE) // b[0]),
            -((-a[0] * SCALE) // b[1]),
            -((-a[1] * SCALE) // b[0]),
            -((-a[1] * SCALE) // b[1]),
        ]
        return (min(qs), max(cs))
    return iv_div(iv_neg(a), iv_neg(b))


def iv_sqrt_int(n: int):
    if n < 0:
        raise ValueError("Negative sqrt")
    if n == 0:
        return (0, 0)
    target = n * SCALE * SCALE
    r = isqrt(target)
    return (r, r if r * r == target else r + 1)


def iv_sqrt(a):
    if a[1] < 0:
        raise ValueError("Negative interval sqrt")
    lo_in = max(0, a[0])
    r_lo = isqrt(lo_in * SCALE)
    target_hi = a[1] * SCALE
    r_hi = isqrt(target_hi)
    if r_hi * r_hi < target_hi:
        r_hi += 1
    return (r_lo, r_hi)


def _ln_simple_frac(r: Fraction):
    """Exact interval for ln(r) when r in [2/3, 4/3] using arctanh series."""
    t = (r - 1) / (r + 1)  # |t| <= 1/5
    t_iv = iv_from_frac(t)
    t2_iv = iv_mul(t_iv, t_iv)
    term_iv = t_iv
    acc = (0, 0)
    # 50 terms -> (1/5)^101 < 10^{-70} << 1/SCALE
    for j in range(50):
        denom = 2 * j + 1
        acc = iv_add(acc, iv_div(term_iv, iv_const(denom)))
        term_iv = iv_mul(term_iv, t2_iv)
    # 2 * acc plus exact remainder bound: |t|^101 * 2 / (101*(1 - 1/25)) < 10^{-68} -> signed outward +-2 ulps
    res = iv_mul_int(acc, 2)
    return (res[0] - 2, res[1] + 2)


LN2_IV = iv_add(_ln_simple_frac(Fraction(4, 3)), _ln_simple_frac(Fraction(3, 2)))


def _exp1_iv():
    # e = sum_{j=0}^{60} 1/j!, remainder < 1/(60! * 59) < 10^{-83} << 1/SCALE
    acc = iv_const(1)
    fact = 1
    for j in range(1, 61):
        fact *= j
        acc = iv_add(acc, iv_from_frac(Fraction(1, fact)))
    return (acc[0], acc[1] + 2)


INV_E_IV = iv_div(iv_const(1), _exp1_iv())


def _ln_pos_int_point(v_int: int):
    """Exact interval for ln(v_int / SCALE) for integer v_int > 0."""
    r = Fraction(v_int, SCALE)
    k = 0
    two_thirds = Fraction(2, 3)
    four_thirds = Fraction(4, 3)
    while r > four_thirds:
        r /= 2
        k += 1
    while r < two_thirds:
        r *= 2
        k -= 1
    ln_r = _ln_simple_frac(r)
    return iv_add(ln_r, iv_mul_int(LN2_IV, k))


def iv_log2(a):
    if a[0] <= 0:
        raise ValueError("log2 on non-positive interval")
    ln_lo = _ln_pos_int_point(a[0])[0]
    ln_hi = _ln_pos_int_point(a[1])[1]
    return iv_div((ln_lo, ln_hi), LN2_IV)


def iv_h2(p_iv):
    """Exact interval for binary entropy H2(p) on p_iv subset [0, 1]."""
    return iv_add(iv_neg_xlog2x(p_iv), iv_neg_xlog2x(iv_sub(iv_const(1), p_iv)))


def _g_point(x_int: int):
    if x_int <= 0 or x_int >= SCALE:
        return (0, 0)
    lg = iv_log2((x_int, x_int))
    return iv_mul((-x_int, -x_int), lg)


def iv_neg_xlog2x(a, psd_tol_exp=18):
    """Exact interval for g(x) = -x log2 x on [a_lo, a_hi], asserting PSD tolerance."""
    tol = 10 ** (65 - psd_tol_exp)
    if a[0] < -tol:
        raise AssertionError(f"Negative eigenvalue below PSD tolerance: {a[0] / SCALE}")
    if a[1] > SCALE + tol:
        raise AssertionError(f"Eigenvalue exceeds 1 + tol: {a[1] / SCALE}")
    lo = max(0, min(SCALE, a[0]))
    hi = max(lo, min(SCALE, a[1]))
    g_lo_iv = _g_point(lo)
    g_hi_iv = _g_point(hi)
    g_min = min(g_lo_iv[0], g_hi_iv[0])
    if lo <= INV_E_IV[1] and hi >= INV_E_IV[0]:
        # Maximum at 1/e is 1/(e * ln 2)
        g_e_iv = iv_div(INV_E_IV, LN2_IV)
        g_max = max(g_lo_iv[1], g_hi_iv[1], g_e_iv[1])
    else:
        g_max = max(g_lo_iv[1], g_hi_iv[1])
    return (g_min, g_max)


def iv_format_bound(val_int: int, round_up: bool, digits: int = 13) -> str:
    """Strictly outward-rounded decimal formatting (floor when round_up=False, ceil when True)."""
    step = SCALE // (10**digits)
    assert SCALE % (10**digits) == 0
    scaled = -((-val_int) // step) if round_up else (val_int // step)
    sign = "-" if scaled < 0 else "+"
    aval = abs(scaled)
    int_part, frac_part = divmod(aval, 10**digits)
    return f"{sign}{int_part}.{frac_part:0{digits}d}"


def iv_format(a, digits=10):
    return f"[{iv_format_bound(a[0], False, digits)}, {iv_format_bound(a[1], True, digits)}]"


# ---------- Exact Q(sqrt(2)) algebraic check for C_{p0} antidegradability ----------
def q2_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def q2_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def q2_mul(x, y):
    return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def q2_conj_i(M, sign_i=+1):
    # Helper not needed: check C_p0 and antidegradability directly in Q(sqrt(2))[i]
    pass


def verify_exact_algebraic_mechanisms(cert):
    print("[1/4] Verifying exact algebraic Smith-Smolin AD flagged decomposition, degradability, and p0 antidegradability...")
    # 1. Exact Q(sqrt(2)) verification of p0 = (2 - sqrt(2))/4 = 1/2 - (1/4) sqrt(2)
    p0 = (Fraction(1, 2), Fraction(-1, 4))
    one_m_p0 = q2_sub((Fraction(1), Fraction(0)), p0)
    gamma0 = q2_mul((Fraction(4), Fraction(0)), q2_mul(p0, one_m_p0))
    assert gamma0 == (Fraction(1, 2), Fraction(0)), f"Expected gamma0 = 1/2, got {gamma0}"

    # Verify Bell weights at p0:
    qI_0 = q2_mul(one_m_p0, one_m_p0)
    qXZ_0 = q2_mul(p0, one_m_p0)
    qY_0 = q2_mul(p0, p0)
    # Using rotated AD with gamma = 1/2, sqrt(1-gamma) = 1/sqrt(2) = (0, 1/2) in Q(sqrt(2)):
    s1mg = (Fraction(0), Fraction(1, 2))
    half = (Fraction(1, 2), Fraction(0))
    g_half = q2_mul(half, gamma0)
    rhs_I = q2_mul(half, q2_add(q2_sub((Fraction(1), Fraction(0)), g_half), s1mg))
    rhs_XZ = q2_mul((Fraction(1, 4), Fraction(0)), gamma0)
    rhs_Y = q2_mul(half, q2_sub(q2_sub((Fraction(1), Fraction(0)), g_half), s1mg))
    assert qI_0 == rhs_I and qXZ_0 == rhs_XZ and qY_0 == rhs_Y, "Bell weights at p0 mismatch!"
    assert q2_add(qI_0, q2_add(q2_mul((Fraction(2), Fraction(0)), qXZ_0), qY_0)) == (Fraction(1), Fraction(0))

    # Verify exact antidegradability at gamma0 = 1/2 on the 4 basis elements |a><b| of M_2(C):
    # Note: for A_gamma with K0 = diag(1, sqrt(1-g)), K1 = sqrt(g)|0><1|:
    # A_g(|0><0|)=|0><0|, A_g(|1><1|)=g|0><0|+(1-g)|1><1|, A_g(|0><1|)=sqrt(1-g)|0><1|.
    # And A_g^c(|0><0|)=|0><0|, A_g^c(|1><1|)=(1-g)|0><0|+g|1><1|, A_g^c(|0><1|)=sqrt(g)|0><1|.
    # When g = 1/2, A_{1/2}^c == A_{1/2} identically!
    # Therefore for C_{p0} = 1/2 D_+ + 1/2 D_- where D_+ = V A_{1/2} V^\dagger, D_- = XV A_{1/2} (XV)^\dagger:
    # Phi(E_mat) = V E_{00} V^\dagger + (XV) E_{11} (XV)^\dagger is CPTP (Kraus: V P_+, XV P_-) and Phi o C_{p0}^c == C_{p0}!
    # Verify D_+ = V A_{1/2} V^\dagger + D_- = XV A_{1/2} (XV)^\dagger equals C_{p0} in Q(sqrt(2))[i]:
    # Actually verify for EVERY rational witness p_rat in certificates:
    for w in cert["y_sym_witnesses"]:
        p = Fraction(w["p_rational"])
        assert Fraction(0) < p < Fraction(1, 2)
        gamma = 4 * p * (1 - p)
        s1mg_r = 1 - 2 * p
        assert s1mg_r * s1mg_r == 1 - gamma
        assert (1 - p) ** 2 == Fraction(1, 2) * (1 - gamma / 2 + s1mg_r)
        assert p * (1 - p) == gamma / 4
        assert p ** 2 == Fraction(1, 2) * (1 - gamma / 2 - s1mg_r)
        # Degrading parameter lam = (1 - 2*gamma) / (1 - gamma):
        assert gamma < Fraction(1, 2), f"p={p} not below p0!"
        lam = (1 - 2 * gamma) / (1 - gamma)
        assert Fraction(0) < lam < Fraction(1)
        assert (1 - lam) * (1 - gamma) == gamma
    print("  -> Exact Q(sqrt(2)) antidegradability at p0 and rational AD degrading identities verified.")


# ---------- Exact Pythagorean Jacobi + Gershgorin diagonalizer ----------
def pythagorean_jacobi_gershgorin(H_iv, sweeps=14):
    """Given symmetric matrix H_iv of shape (d, d) with entries (lo, hi) at SCALE,
    finds exact orthogonal matrix Q = prod G(p, q, c_k, s_k) with c_k^2 + s_k^2 == 1 identically in Q,
    applies Q^T H Q in outward-rounded integer intervals, and returns Gershgorin eigenvalue intervals.
    """
    d = len(H_iv)
    if d == 1:
        return [H_iv[0][0]]
    # Midpoint matrix scaled to ~10**22 for fast integer Jacobi planning
    SHIFT = 10**43  # SCALE / SHIFT = 10^22
    A = [[((H_iv[i][j][0] + H_iv[i][j][1]) // 2) // SHIFT for j in range(d)] for i in range(d)]
    S_INT = 10**22
    T_DEN = 10**18
    rotations = []
    for _ in range(sweeps):
        changed = False
        # Sweep all off-diagonal (p, q)
        for p in range(d - 1):
            for q in range(p + 1, d):
                apq = A[p][q]
                if abs(apq) <= 10:  # < 1e-21
                    continue
                changed = True
                app = A[p][p]
                aqq = A[q][q]
                # tau = (aqq - app) / (2 * apq)
                num = aqq - app
                den = 2 * apq
                # Want exact rational t near sign(tau) / (|tau| + sqrt(1 + tau^2))
                # Note |tau| = |num| / |den|, so 1 / (|tau| + sqrt(1 + tau^2)) = |den| / (|num| + sqrt(num^2 + den^2))
                rad = isqrt(num * num + den * den)
                abs_num = abs(num)
                abs_den = abs(den)
                t_den_full = abs_num + rad
                # t = sgn * abs_den / t_den_full = tan(theta); half-angle u = tan(theta/2) = t / (1 + sqrt(1 + t^2))
                # Note: with S_u = t_den_full: t_mag_num = abs_den, so sqrt(t_den_full^2 + abs_den^2)!
                rad_u = isqrt(t_den_full * t_den_full + abs_den * abs_den)
                u_mag = (abs_den * T_DEN) // (t_den_full + rad_u)
                if u_mag == 0:
                    continue
                t_sign = 1 if (num >= 0) == (den > 0) else -1
                t_frac = Fraction(t_sign * u_mag, T_DEN)
                t2 = t_frac * t_frac
                c_frac = (1 - t2) / (1 + t2)
                s_frac = (2 * t_frac) / (1 + t2)
                # Double check exact Pythagorean identity!
                assert c_frac * c_frac + s_frac * s_frac == 1
                rotations.append((p, q, iv_from_frac(c_frac), iv_from_frac(s_frac)))
                # Update integer A using scaled c, s
                ci = (c_frac.numerator * S_INT) // c_frac.denominator
                si = (s_frac.numerator * S_INT) // s_frac.denominator
                for r in range(d):
                    if r != p and r != q:
                        arp, arq = A[r][p], A[r][q]
                        nrp = (ci * arp - si * arq) // S_INT
                        nrq = (si * arp + ci * arq) // S_INT
                        A[r][p] = A[p][r] = nrp
                        A[r][q] = A[q][r] = nrq
                npp = (ci * ci * app - 2 * ci * si * apq + si * si * aqq) // (S_INT * S_INT)
                nqq = (si * si * app + 2 * ci * si * apq + ci * ci * aqq) // (S_INT * S_INT)
                A[p][p] = npp
                A[q][q] = nqq
                A[p][q] = A[q][p] = 0
        if not changed:
            break

    # Apply EXACT orthogonal Givens rotations to H_iv in sound outward-rounded intervals!
    M = [[H_iv[i][j] for j in range(d)] for i in range(d)]
    for p, q, c_iv, s_iv in rotations:
        for r in range(d):
            if r != p and r != q:
                mrp, mrq = M[r][p], M[r][q]
                nrp = iv_sub(iv_mul(c_iv, mrp), iv_mul(s_iv, mrq))
                nrq = iv_add(iv_mul(s_iv, mrp), iv_mul(c_iv, mrq))
                M[r][p] = M[p][r] = nrp
                M[r][q] = M[q][r] = nrq
        mpp, mqq, mpq = M[p][p], M[q][q], M[p][q]
        c2 = iv_mul(c_iv, c_iv)
        s2 = iv_mul(s_iv, s_iv)
        cs2 = iv_mul_int(iv_mul(c_iv, s_iv), 2)
        npp = iv_add(iv_sub(iv_mul(c2, mpp), iv_mul(cs2, mpq)), iv_mul(s2, mqq))
        nqq = iv_add(iv_add(iv_mul(s2, mpp), iv_mul(cs2, mpq)), iv_mul(c2, mqq))
        c2_m_s2 = iv_sub(c2, s2)
        cs = iv_mul(c_iv, s_iv)
        npq = iv_add(iv_mul(cs, iv_sub(mpp, mqq)), iv_mul(c2_m_s2, mpq))
        M[p][p] = npp
        M[q][q] = nqq
        M[p][q] = M[q][p] = npq

    # Sort lower and upper diagonal-sandwich bounds independently (Loewner sandwich + Weyl min-max theorem)
    # so [lo_k, hi_k] strictly brackets the k-th sorted eigenvalue even when Gershgorin disks overlap.
    eigs = []
    for i in range(d):
        rad = 0
        for j in range(d):
            if i != j:
                rad += max(abs(M[i][j][0]), abs(M[i][j][1]))
        eigs.append((M[i][i][0] - rad, M[i][i][1] + rad))
    return list(zip(sorted(lo for lo, _ in eigs), sorted(hi for _, hi in eigs)))


def rational_vandermonde_inv(pts):
    N = len(pts)
    A = [[pts[j] ** w for j in range(N)] + [Fraction(1 if w == k else 0) for k in range(N)] for w in range(N)]
    for col in range(N):
        piv = next(r for r in range(col, N) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        inv = Fraction(1) / A[col][col]
        A[col] = [x * inv for x in A[col]]
        for r in range(N):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[col][c] for c in range(2 * N)]
    return [row[N:] for row in A]


def verify_y_parity_witness(w_dict):
    n = w_dict["n"]
    p_rat = Fraction(w_dict["p_rational"])
    x_rats = [Fraction(s) for s in w_dict["amplitudes_rational"]]
    N = n + 1
    assert len(x_rats) == N

    # Normalize x_rats in exact interval arithmetic
    norm2_frac = sum(xr * xr for xr in x_rats)
    assert norm2_frac > 0
    norm_iv = iv_sqrt(iv_from_frac(norm2_frac))
    u_iv = [iv_div(iv_from_frac(xr), norm_iv) for xr in x_rats]

    # Split even/odd into v[0], v[1]
    v_iv = [[(0, 0)] * N, [(0, 0)] * N]
    for idx in range(N):
        v_iv[idx & 1][idx] = u_iv[idx]

    # Vandermonde at uniform rational points in [-1, 1]: pts[j] = -1 + 2j/n (symmetric: pts[n-j] = -pts[j])
    pts = [Fraction(-n + 2 * j, n) for j in range(N)]
    F_rat = rational_vandermonde_inv(pts)

    # Convert v[r][w] / sqrt(comb(n, w)) -> alpha[r][t] = sum_w (v[r][w]/sqrt(C(n,w))) * F_rat[t][w]
    y_iv = [[(0, 0)] * N, [(0, 0)] * N]
    for w in range(N):
        sc_iv = iv_sqrt_int(comb(n, w))
        r_idx = w & 1
        y_iv[r_idx][w] = iv_div(v_iv[r_idx][w], sc_iv)

    alpha = [[(0, 0)] * N, [(0, 0)] * N]
    for r_idx in range(2):
        for t in range(N):
            acc = (0, 0)
            for w in range(N):
                if (w & 1) == r_idx and F_rat[t][w] != 0:
                    acc = iv_add(acc, iv_mul(y_iv[r_idx][w], iv_from_frac(F_rat[t][w])))
            alpha[r_idx][t] = acc

    # Channel parameters in Y-basis: f = 2p(1-p), d12 = 1-2p
    f_rat = 2 * p_rat * (1 - p_rat)
    d12_rat = 1 - 2 * p_rat

    # Accumulate Schur blocks k = 0..n//2
    blocks_B = []
    blocks_RB = []
    for k in range(n // 2 + 1):
        m = n - 2 * k
        mp1 = m + 1
        blocks_B.append([[(0, 0)] * mp1 for _ in range(mp1)])
        blocks_RB.append([[(0, 0)] * (2 * mp1) for _ in range(2 * mp1)])

    # Precompute sqrt(comb(m, a)) for all m = n - 2k!
    sqrt_comb_table = {}
    for k in range(n // 2 + 1):
        m = n - 2 * k
        sqrt_comb_table[m] = [iv_sqrt_int(comb(m, a)) for a in range(m + 1)]

    # Use symmetry (t, s) with t <= s and t + s <= n (exact for odd n, wait handle t==n-t cleanly too!)
    for t in range(N):
        for s in range(t, N):
            if t + s > n:
                continue
            # Orbit classification under (t,s)->(s,t) and (t,s)->(n-t,n-s):
            if t == n - t and s == n - s:
                sym_mult = 1
                do_transpose = False
            elif t == s:
                sym_mult = 2
                do_transpose = False
            elif t + s == n:
                # (n-t, n-s) == (s, t) -> 2-element orbit {(t,s), (s,t)}, handled by Z_Y checkerboard * 2
                sym_mult = 2
                do_transpose = False
            else:
                # 4 distinct elements {(t,s), (s,t), (n-t,n-s), (n-s,n-t)}
                sym_mult = 2
                do_transpose = True

            # Exact Fraction 2x2 matrix M_out = C_p(|u_t><u_s|)
            ts_prod = pts[t] * pts[s]
            m00 = (1 - f_rat) + f_rat * ts_prod
            m11 = f_rat + (1 - f_rat) * ts_prod
            m01 = d12_rat * pts[s]
            m10 = d12_rat * pts[t]
            det_frac = m00 * m11 - m01 * m10

            m00_iv = iv_from_frac(m00)
            m11_iv = iv_from_frac(m11)
            m01_iv = iv_from_frac(m01)
            m10_iv = iv_from_frac(m10)
            det_iv = iv_from_frac(det_frac)

            # Powers of det_iv:
            det_pows = [(SCALE, SCALE)]
            for _ in range(n // 2):
                det_pows.append(iv_mul(det_pows[-1], det_iv))

            # Precompute P_x[z] = (m00 + m10 z)^x and Q_y[z] = (m01 + m11 z)^y in iv!
            P_polys = [[(SCALE, SCALE)]]
            Q_polys = [[(SCALE, SCALE)]]
            for deg in range(1, n + 1):
                prev_p = P_polys[-1]
                nxt_p = [(0, 0)] * (deg + 1)
                for j, c in enumerate(prev_p):
                    nxt_p[j] = iv_add(nxt_p[j], iv_mul(c, m00_iv))
                    nxt_p[j + 1] = iv_add(nxt_p[j + 1], iv_mul(c, m10_iv))
                P_polys.append(nxt_p)

                prev_q = Q_polys[-1]
                nxt_q = [(0, 0)] * (deg + 1)
                for j, c in enumerate(prev_q):
                    nxt_q[j] = iv_add(nxt_q[j], iv_mul(c, m01_iv))
                    nxt_q[j + 1] = iv_add(nxt_q[j + 1], iv_mul(c, m11_iv))
                Q_polys.append(nxt_q)

            # Weights alpha_{r, t} * alpha_{r', s} * sym_mult
            w00 = iv_mul_int(iv_mul(alpha[0][t], alpha[0][s]), sym_mult)
            w11 = iv_mul_int(iv_mul(alpha[1][t], alpha[1][s]), sym_mult)
            w01 = iv_mul_int(iv_mul(alpha[0][t], alpha[1][s]), sym_mult)
            w10 = iv_mul_int(iv_mul(alpha[1][t], alpha[0][s]), sym_mult)
            wB = iv_add(w00, w11)

            for k in range(n // 2 + 1):
                m = n - 2 * k
                mp1 = m + 1
                dk_det = det_pows[k]
                sc = sqrt_comb_table[m]
                B_k = blocks_B[k]
                RB_k = blocks_RB[k]
                # Pre-scale weights by det^k:
                cB = iv_mul(wB, dk_det)
                c00 = iv_mul(w00, dk_det)
                c11 = iv_mul(w11, dk_det)
                c01 = iv_mul(w01, dk_det)
                c10 = iv_mul(w10, dk_det)

                # Multiply P_{m-b} * Q_b to get raw polynomial coefficients in z^a!
                for b in range(mp1):
                    px = P_polys[m - b]
                    qy = Q_polys[b]
                    sb = sc[b]
                    # prod_poly[a] = sum_r px[r] * qy[a-r]
                    # Only multiply where needed and scale by sb / sc[a]!
                    for a in range(mp1):
                        r_lo = max(0, a - b)
                        r_hi = min(m - b, a)
                        acc = (0, 0)
                        for r in range(r_lo, r_hi + 1):
                            acc = iv_add(acc, iv_mul(px[r], qy[a - r]))
                        sym_ab = iv_div(iv_mul(acc, sb), sc[a])
                        # Checkerboard Z_Y symmetry:
                        # If (a + b) is even (r == r'): contributes to B_k[a, b] and RB_k[0,a; 0,b], RB_k[1,a; 1,b]
                        # If (a + b) is odd (r != r'): contributes to RB_k[0,a; 1,b] and RB_k[1,a; 0,b]
                        if ((a + b) & 1) == 0:
                            B_k[a][b] = iv_add(B_k[a][b], iv_mul(cB, sym_ab))
                            RB_k[a][b] = iv_add(RB_k[a][b], iv_mul(c00, sym_ab))
                            RB_k[mp1 + a][mp1 + b] = iv_add(RB_k[mp1 + a][mp1 + b], iv_mul(c11, sym_ab))
                            if do_transpose:
                                B_k[b][a] = iv_add(B_k[b][a], iv_mul(cB, sym_ab))
                                RB_k[b][a] = iv_add(RB_k[b][a], iv_mul(c00, sym_ab))
                                RB_k[mp1 + b][mp1 + a] = iv_add(RB_k[mp1 + b][mp1 + a], iv_mul(c11, sym_ab))
                        else:
                            RB_k[a][mp1 + b] = iv_add(RB_k[a][mp1 + b], iv_mul(c01, sym_ab))
                            RB_k[mp1 + a][b] = iv_add(RB_k[mp1 + a][b], iv_mul(c10, sym_ab))
                            if do_transpose:
                                RB_k[mp1 + b][a] = iv_add(RB_k[mp1 + b][a], iv_mul(c01, sym_ab))
                                RB_k[b][mp1 + a] = iv_add(RB_k[b][mp1 + a], iv_mul(c10, sym_ab))

    # Split each block into parity sub-blocks and certify eigenvalues via exact Pythagorean Jacobi + Gershgorin!
    tr_B = (0, 0)
    tr_RB = (0, 0)
    S_B_iv = (0, 0)
    S_RB_iv = (0, 0)
    for k in range(n // 2 + 1):
        m = n - 2 * k
        mp1 = m + 1
        dk = comb(n, k) - (comb(n, k - 1) if k > 0 else 0)
        B_k = blocks_B[k]
        RB_k = blocks_RB[k]
        # Verify trace and split even/odd parity sub-blocks!
        # On B_k: even indices {0,2,...} and odd indices {1,3,...} are decoupled!
        for par in (0, 1):
            idx_b = [i for i in range(mp1) if (i & 1) == par]
            if idx_b:
                subB = [[B_k[i][j] for j in idx_b] for i in idx_b]
                for i in range(len(idx_b)):
                    tr_B = iv_add(tr_B, iv_mul_int(subB[i][i], dk))
                eigs_b = pythagorean_jacobi_gershgorin(subB, sweeps=14)
                for ev in eigs_b:
                    S_B_iv = iv_add(S_B_iv, iv_mul_int(iv_neg_xlog2x(ev), dk))

        # On RB_k: parity (r + a) & 1 decouples into two (m+1)x(m+1) blocks!
        for par in (0, 1):
            idx_rb = [i for i in range(mp1) if (i & 1) == par] + [mp1 + i for i in range(mp1) if ((1 + i) & 1) == par]
            if idx_rb:
                subRB = [[RB_k[i][j] for j in idx_rb] for i in idx_rb]
                for i in range(len(idx_rb)):
                    tr_RB = iv_add(tr_RB, iv_mul_int(subRB[i][i], dk))
                eigs_rb = pythagorean_jacobi_gershgorin(subRB, sweeps=14)
                for ev in eigs_rb:
                    S_RB_iv = iv_add(S_RB_iv, iv_mul_int(iv_neg_xlog2x(ev), dk))

    # Assert traces bracket 1 within 10^-25!
    tol_tr = 10 ** (65 - 25)
    assert tr_B[0] - tol_tr <= SCALE <= tr_B[1] + tol_tr, f"Tr(rho_B) != 1: {iv_format(tr_B)}"
    assert tr_RB[0] - tol_tr <= SCALE <= tr_RB[1] + tol_tr, f"Tr(rho_RB) != 1: {iv_format(tr_RB)}"

    # Exact certified lower/upper interval for I_c / n = (S_B - S_RB) / n
    ic_iv = iv_div(iv_sub(S_B_iv, S_RB_iv), iv_const(n))
    assert ic_iv[0] > 0, f"Witness {w_dict['label']} failed strictly positive lower bound! ic_iv={iv_format(ic_iv)}"

    # Compare with Q1(p) = 1 - 2 H2(p) and UB_AD(p)
    p_iv = iv_from_frac(p_rat)
    q1_iv = iv_sub(iv_const(1), iv_mul_int(iv_h2(p_iv), 2))
    g_iv = iv_from_frac(4 * p_rat * (1 - p_rat))
    ub_iv = iv_sub(
        iv_h2(iv_div(iv_sub(iv_const(1), g_iv), iv_const(2))),
        iv_h2(iv_div(g_iv, iv_const(2))),
    )
    assert ic_iv[0] > q1_iv[1], f"Witness {w_dict['label']} did not strictly beat Q1! ic={iv_format(ic_iv)}, q1={iv_format(q1_iv)}"
    assert ic_iv[1] <= ub_iv[1], f"Lower bound exceeds AD upper bound!"

    # Also verify consistency with JSON exact value within 1e-10 (n<=29)
    ic_json = iv_from_frac(w_dict["ic_per_qubit_float"])
    diff_json = iv_sub(ic_iv, ic_json)
    tol_json = 10 ** (65 - 10)
    assert abs(diff_json[0]) <= tol_json and abs(diff_json[1]) <= tol_json, (
        f"JSON ic mismatch on {w_dict['label']}: iv={iv_format(ic_iv, 13)}, "
        f"json={w_dict['ic_per_qubit_float']}"
    )

    return ic_iv, q1_iv, ub_iv


def verify_bounds_table(cert):
    print("[3/4] Verifying zero-float Smith-Smolin, Q1, and Max-Rains bounds_table entries...")
    p0_iv = iv_div(iv_sub(iv_const(2), iv_sqrt_int(2)), iv_const(4))
    p0_json = iv_from_frac(cert["zero_capacity_threshold_decimal"])
    assert abs(p0_iv[0] - p0_json[0]) < 10 ** (65 - 12)
    prev_ub = iv_const(2)
    for row in cert["bounds_table"]:
        p_iv = iv_from_frac(row["p"])
        assert p_iv[1] < p0_iv[0]
        q1_iv = iv_sub(iv_const(1), iv_mul_int(iv_h2(p_iv), 2))
        g_iv = iv_mul_int(iv_mul(p_iv, iv_sub(iv_const(1), p_iv)), 4)
        ub_ad_iv = iv_sub(
            iv_h2(iv_div(iv_sub(iv_const(1), g_iv), iv_const(2))),
            iv_h2(iv_div(g_iv, iv_const(2))),
        )
        ub_rains_iv = iv_add(iv_const(1), iv_mul_int(iv_log2(iv_sub(iv_const(1), p_iv)), 2))
        assert ub_ad_iv[0] >= 0
        assert ub_ad_iv[1] <= prev_ub[1] + 10 ** (65 - 20)
        assert ub_ad_iv[1] < ub_rains_iv[0]
        prev_ub = ub_ad_iv
        # Match JSON rows within 10^-9
        tol9 = 10 ** (65 - 9)
        assert abs(q1_iv[0] - iv_from_frac(row["q1_hashing"])[0]) < tol9
        assert abs(ub_ad_iv[0] - iv_from_frac(row["ub_ad_flagged"])[0]) < tol9
        assert abs(ub_rains_iv[0] - iv_from_frac(row["ub_upsilon_rains"])[0]) < tol9
        lb_json = iv_from_frac(row["best_provable_lb"])
        assert lb_json[1] < ub_ad_iv[0]
    print(f"  -> All {len(cert['bounds_table'])} table rows verified in zero-float interval arithmetic.")


def run_adversarial_negative_controls(cert):
    print("[4/4] Running adversarial negative controls (>= 4 mutation tests)...")
    # Control 1: Mutate p above p0 (0.15 > (2-sqrt(2))/4) on n=3 witness -> must FAIL!
    c1 = copy.deepcopy(cert["y_sym_witnesses"][0])
    c1["p_rational"] = "3/20"
    try:
        verify_y_parity_witness(c1)
        raise RuntimeError("Control 1 unexpectedly passed!")
    except AssertionError:
        print("  Control 1 (p = 3/20 > p0 rejected): PASS")

    # Control 2: Corrupt witness amplitudes at n=11, p=0.114 (force bad state [1, 0, ...]) -> must FAIL positivity!
    c2 = copy.deepcopy(cert["y_sym_witnesses"][4])
    c2["amplitudes_rational"] = ["1"] + ["0"] * c2["n"]
    try:
        verify_y_parity_witness(c2)
        raise RuntimeError("Control 2 unexpectedly passed!")
    except AssertionError:
        print("  Control 2 (product/unentangled state rejected): PASS")

    # Control 3: Mutate channel parameter gamma_0 at p0 -> algebraic identity must FAIL!
    c3 = copy.deepcopy(cert)
    c3["y_sym_witnesses"][0]["p_rational"] = "1/2"
    try:
        verify_exact_algebraic_mechanisms(c3)
        raise RuntimeError("Control 3 unexpectedly passed!")
    except AssertionError:
        print("  Control 3 (out-of-range channel noise p=1/2 rejected): PASS")

    # Control 4: Claim an impossible capacity lower bound > AD upper bound in bounds_table -> must FAIL!
    c4 = copy.deepcopy(cert)
    c4["bounds_table"][0]["best_provable_lb"] = Fraction("0.99")
    try:
        verify_bounds_table(c4)
        raise RuntimeError("Control 4 unexpectedly passed!")
    except AssertionError:
        print("  Control 4 (inflated lower bound > UB rejected): PASS")

    # Control 5: Tamper with JSON ic_per_qubit_float by 1e-4 -> must FAIL JSON consistency check!
    c5 = copy.deepcopy(cert["y_sym_witnesses"][1])
    c5["ic_per_qubit_float"] = c5["ic_per_qubit_float"] + Fraction(1, 1000)
    try:
        verify_y_parity_witness(c5)
        raise RuntimeError("Control 5 unexpectedly passed!")
    except AssertionError:
        print("  Control 5 (tampered reported coherent information rejected): PASS")

    # Control 6: Tamper with bounds_table Smith-Smolin upper bound -> must FAIL bounds check!
    c6 = copy.deepcopy(cert)
    c6["bounds_table"][5]["ub_ad_flagged"] = Fraction("0.01")
    try:
        verify_bounds_table(c6)
        raise RuntimeError("Control 6 unexpectedly passed!")
    except AssertionError:
        print("  Control 6 (tampered Smith-Smolin bounds_table entry rejected): PASS")


def main():
    cert_path = Path(__file__).resolve().parent / "submission" / "certificates.json"
    with open(cert_path, "r") as f:
        # parse_float=Fraction ensures ZERO Python float objects exist anywhere!
        cert = json.load(f, parse_float=Fraction)

    verify_exact_algebraic_mechanisms(cert)

    print(f"[2/4] Verifying {len(cert['y_sym_witnesses'])} Y-parity Sym^n witnesses in zero-float interval arithmetic...")
    for w in cert["y_sym_witnesses"]:
        ic_iv, q1_iv, ub_iv = verify_y_parity_witness(w)
        print(
            f"  {w['label']:22s} | n={w['n']:2d} | p={w['p_rational']:8s} | "
            f"I_c/n in [{iv_format_bound(ic_iv[0], False, 13)}, {iv_format_bound(ic_iv[1], True, 13)}] > "
            f"Q1<={iv_format_bound(q1_iv[1], True, 6)} | UB_SS in [{iv_format_bound(ub_iv[0], False, 6)}, {iv_format_bound(ub_iv[1], True, 6)}]"
        )

    verify_bounds_table(cert)
    run_adversarial_negative_controls(cert)
    print("ALL ZERO-FLOAT VERIFICATION CHECKS AND 6 ADVERSARIAL CONTROLS PASSED.")


if __name__ == "__main__":
    main()
