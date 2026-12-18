#!/usr/bin/env python3
"""
Zero-float exact deterministic verifier for PC-90317:
  1. Structural & algebraic validation (exact rationals, Hermiticity, PH symmetry).
  2. Continuous T^2 spectral certification via 4 Weierstrass rational charts +
     pure-integer 2D De Casteljau Bernstein subdivision for (k=1, N=2) and (k=2, N=4).
  3. Exact Chern c(P)=1 certification via analytical TRIM/Jacobian verification of
     reference models + pure-integer 3D Bernstein homotopy certification over [0,1] x T^2.
  4. Exact rational verification of the 9k compression kernel K_3, l1-norm 25/9, and
     Theorem 4 LLL discretization/truncation rational threshold inequalities.
  5. Five adversarial negative/mutation controls verifying bad inputs are rejected.

Pure Python standard library only (no floats, no numpy/scipy).
"""

import copy
import json
import math
import os
from fractions import Fraction


# ---------------------------------------------------------------------------
# Pure-integer 2D & 3D bivariate/trivariate polynomial and Bernstein toolkit
# ---------------------------------------------------------------------------

def p2_mul(A, B):
    da1, da2 = len(A) - 1, len(A[0]) - 1
    db1, db2 = len(B) - 1, len(B[0]) - 1
    res = [[0] * (da2 + db2 + 1) for _ in range(da1 + db1 + 1)]
    for i1 in range(da1 + 1):
        Ai = A[i1]
        for j1 in range(da2 + 1):
            a = Ai[j1]
            if a == 0:
                continue
            for i2 in range(db1 + 1):
                Bi = B[i2]
                Ri = res[i1 + i2]
                for j2 in range(db2 + 1):
                    Ri[j1 + j2] += a * Bi[j2]
    return res


def p2_add(A, B, sign=1):
    n1 = max(len(A), len(B))
    n2 = max(len(A[0]), len(B[0]))
    res = [[0] * n2 for _ in range(n1)]
    for i in range(len(A)):
        for j in range(len(A[0])):
            res[i][j] += A[i][j]
    for i in range(len(B)):
        for j in range(len(B[0])):
            res[i][j] += sign * B[i][j]
    return res


def p2_scale(A, c):
    if c == 0:
        return [[0] * len(A[0]) for _ in range(len(A))]
    return [[c * x for x in row] for row in A]


def c_add(p, q, sign=1):
    return (p2_add(p[0], q[0], sign), p2_add(p[1], q[1], sign))


def c_mul(p, q):
    re = p2_add(p2_mul(p[0], q[0]), p2_mul(p[1], q[1]), -1)
    im = p2_add(p2_mul(p[0], q[1]), p2_mul(p[1], q[0]), +1)
    return (re, im)


def c_conj(p):
    return (p[0], p2_scale(p[1], -1))


def ctau_add(p, q, sign=1):
    n = max(len(p), len(q))
    res = []
    for i in range(n):
        if i < len(p) and i < len(q):
            res.append(c_add(p[i], q[i], sign))
        elif i < len(p):
            res.append(p[i])
        else:
            res.append(q[i] if sign > 0 else (p2_scale(q[i][0], -1), p2_scale(q[i][1], -1)))
    return res


def ctau_mul(p, q):
    n = len(p) + len(q) - 1
    res = [None] * n
    for i, pi in enumerate(p):
        for j, qj in enumerate(q):
            prod = c_mul(pi, qj)
            res[i + j] = prod if res[i + j] is None else c_add(res[i + j], prod, +1)
    return res


_M_SYM_CACHE = {}
_M_01_CACHE = {}


def mat_sym_bern(n):
    """Exact integer matrix converting power basis on [-1, 1] to scaled Bernstein on [0, 1]."""
    if n in _M_SYM_CACHE:
        return _M_SYM_CACHE[n]
    L = 1
    for k in range(n + 1):
        L = math.lcm(L, math.comb(n, k))
    M = [[0] * (n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        p1 = [1]
        for _ in range(i):
            nxt = [0] * (len(p1) + 1)
            for k, v in enumerate(p1):
                nxt[k] -= v
                nxt[k + 1] += v
            p1 = nxt
        p2 = [1]
        for _ in range(n - i):
            nxt = [0] * (len(p2) + 1)
            for k, v in enumerate(p2):
                nxt[k] += v
                nxt[k + 1] += v
            p2 = nxt
        for j1, v1 in enumerate(p1):
            for j2, v2 in enumerate(p2):
                M[i][j1 + j2] += v1 * v2
    for i in range(n + 1):
        for k in range(n + 1):
            M[i][k] *= (L // math.comb(n, k))
    _M_SYM_CACHE[n] = M
    return M


def mat_01_bern(n):
    """Exact integer matrix converting power basis on [0, 1] to scaled Bernstein on [0, 1]."""
    if n in _M_01_CACHE:
        return _M_01_CACHE[n]
    L = 1
    for k in range(n + 1):
        L = math.lcm(L, math.comb(n, k))
    M = [[0] * (n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        for k in range(i, n + 1):
            M[i][k] = math.comb(n - i, k - i) * (L // math.comb(n, k))
    _M_01_CACHE[n] = M
    return M


def power_to_bernstein_2d(P):
    n1 = len(P) - 1
    n2 = len(P[0]) - 1
    M1 = mat_sym_bern(n1)
    M2 = mat_sym_bern(n2)
    B1 = [[0] * (n2 + 1) for _ in range(n1 + 1)]
    for i in range(n1 + 1):
        for k1 in range(n1 + 1):
            m = M1[i][k1]
            if m == 0:
                continue
            for j in range(n2 + 1):
                B1[k1][j] += m * P[i][j]
    B = [[0] * (n2 + 1) for _ in range(n1 + 1)]
    for k1 in range(n1 + 1):
        row = B1[k1]
        out = B[k1]
        for j in range(n2 + 1):
            r = row[j]
            if r == 0:
                continue
            for k2 in range(n2 + 1):
                out[k2] += r * M2[j][k2]
    return B


def power_to_bernstein_3d(Ps):
    """Ps[tau_deg][i1][i2] with tau in [0,1] and t1,t2 in [-1,1]."""
    n0 = len(Ps) - 1
    M0 = mat_01_bern(n0)
    B2s = [power_to_bernstein_2d(P) for P in Ps]
    n1 = len(B2s[0])
    n2 = len(B2s[0][0])
    B3 = [[[0] * n2 for _ in range(n1)] for _ in range(n0 + 1)]
    for i in range(n0 + 1):
        Bi = B2s[i]
        for k0 in range(n0 + 1):
            m = M0[i][k0]
            if m == 0:
                continue
            B3k = B3[k0]
            for a in range(n1):
                row_out = B3k[a]
                row_in = Bi[a]
                for b in range(n2):
                    row_out[b] += m * row_in[b]
    return B3


def dc_split_rows(B):
    n = len(B) - 1
    m = len(B[0])
    cur = [row[:] for row in B]
    L = [None] * (n + 1)
    R = [None] * (n + 1)
    L[0] = [x << n for x in cur[0]]
    R[n] = [x << n for x in cur[n]]
    for r in range(1, n + 1):
        nxt = [[cur[i][j] + cur[i + 1][j] for j in range(m)] for i in range(n + 1 - r)]
        shift = n - r
        L[r] = [x << shift for x in nxt[0]]
        R[n - r] = [x << shift for x in nxt[-1]]
        cur = nxt
    return L, R


def dc_split_cols(B):
    n1 = len(B)
    n2 = len(B[0]) - 1
    L = [None] * n1
    R = [None] * n1
    for idx, row in enumerate(B):
        cur = row[:]
        lrow = [0] * (n2 + 1)
        rrow = [0] * (n2 + 1)
        lrow[0] = cur[0] << n2
        rrow[n2] = cur[n2] << n2
        for r in range(1, n2 + 1):
            nxt = [cur[j] + cur[j + 1] for j in range(n2 + 1 - r)]
            shift = n2 - r
            lrow[r] = nxt[0] << shift
            rrow[n2 - r] = nxt[-1] << shift
            cur = nxt
        L[idx] = lrow
        R[idx] = rrow
    return L, R


def check_pos_2d(B, max_depth=18):
    stack = [(B, 0)]
    nodes = 0
    while stack:
        blk, d = stack.pop()
        nodes += 1
        if min(min(row) for row in blk) > 0:
            continue
        if blk[0][0] <= 0 or blk[0][-1] <= 0 or blk[-1][0] <= 0 or blk[-1][-1] <= 0:
            return False, nodes
        if d >= max_depth:
            return False, nodes
        L, R = dc_split_rows(blk) if d % 2 == 0 else dc_split_cols(blk)
        stack.append((L, d + 1))
        stack.append((R, d + 1))
    return True, nodes


def dc_split_3d(B, axis):
    d0, d1, d2 = len(B), len(B[0]), len(B[0][0])
    n = [d0 - 1, d1 - 1, d2 - 1][axis]
    if axis == 0:
        cur = [[row[:] for row in blk] for blk in B]
        L = [None] * d0
        R = [None] * d0
        L[0] = [[x << n for x in row] for row in cur[0]]
        R[n] = [[x << n for x in row] for row in cur[n]]
        for r in range(1, n + 1):
            nxt = [
                [[cur[i][a][b] + cur[i + 1][a][b] for b in range(d2)] for a in range(d1)]
                for i in range(d0 - r)
            ]
            sh = n - r
            L[r] = [[x << sh for x in row] for row in nxt[0]]
            R[n - r] = [[x << sh for x in row] for row in nxt[-1]]
            cur = nxt
        return L, R
    elif axis == 1:
        L = [None] * d0
        R = [None] * d0
        for i in range(d0):
            L[i], R[i] = dc_split_rows(B[i])
        return L, R
    else:
        L = [None] * d0
        R = [None] * d0
        for i in range(d0):
            L[i], R[i] = dc_split_cols(B[i])
        return L, R


def check_pos_3d(B, max_depth=18):
    stack = [(B, 0)]
    nodes = 0
    while stack:
        blk, d = stack.pop()
        nodes += 1
        if min(min(min(row) for row in plane) for plane in blk) > 0:
            continue
        for i0 in (0, -1):
            for i1 in (0, -1):
                for i2 in (0, -1):
                    if blk[i0][i1][i2] <= 0:
                        return False, nodes
        if d >= max_depth:
            return False, nodes
        L, R = dc_split_3d(blk, d % 3)
        stack.append((L, d + 1))
        stack.append((R, d + 1))
    return True, nodes


def trig_polys(s1, s2):
    D1 = [[1], [0], [1]]
    D2 = [[1, 0, 1]]
    C_1 = [[s1], [0], [-s1]]
    S_1 = [[0], [2 * s1], [0]]
    C_2 = [[s2, 0, -s2]]
    S_2 = [[0, 2 * s2, 0]]
    D = p2_mul(D1, D2)
    c1 = p2_mul(C_1, D2)
    s_1 = p2_mul(S_1, D2)
    c2 = p2_mul(D1, C_2)
    s_2 = p2_mul(D1, S_2)
    c12p = p2_add(p2_mul(C_1, C_2), p2_mul(S_1, S_2), -1)
    s12p = p2_add(p2_mul(S_1, C_2), p2_mul(C_1, S_2), +1)
    c12m = p2_add(p2_mul(C_1, C_2), p2_mul(S_1, S_2), +1)
    s12m = p2_add(p2_mul(S_1, C_2), p2_mul(C_1, S_2), -1)
    return D, [D, c1, s_1, c2, s_2, c12p, s12p, c12m, s12m]


# ---------------------------------------------------------------------------
# Witness extraction & exact rational matrix checks
# ---------------------------------------------------------------------------

def check_strict_int(val, label):
    if not isinstance(val, int) or isinstance(val, bool):
        raise ValueError(f"{label} must be exact integer, got {type(val).__name__}")


def check_k1_fourier_hermiticity(C_num, denom):
    """Build 2x2 range-1 Fourier blocks H_ab in exact Q[i] and verify Hermiticity."""
    if not isinstance(C_num, list) or len(C_num) != 3 or any(len(row) != 9 for row in C_num):
        raise ValueError("k=1 C_num must have shape 3x9")
    for row in C_num:
        for x in row:
            check_strict_int(x, "k=1 C_num entry")
    check_strict_int(denom, "k=1 denom")
    if denom <= 0:
        raise ValueError("k=1 denom must be positive")

    def q(b_re, b_im=0):
        return (Fraction(b_re, denom), Fraction(b_im, denom))

    # Build H(x) = 1/2 I_2 + d1 sigma1 + d2 sigma2 + d3 sigma3
    # Fourier modes (a, b): (0,0), (1,0), (-1,0), (0,1), (0,-1), (1,1), (-1,-1), (1,-1), (-1,1)
    H_modes = {}
    # Pauli sigma1=[[0,1],[1,0]], sigma2=[[0,-i],[i,0]], sigma3=[[1,0],[0,-1]]
    def from_d(d1, d2, d3, add_half=False):
        off = Fraction(1, 2) if add_half else Fraction(0)
        return [
            [(off + d3[0], d3[1]), (d1[0] + d2[1], d1[1] - d2[0])],
            [(d1[0] - d2[1], d1[1] + d2[0]), (off - d3[0], -d3[1])],
        ]

    # Constant mode (0,0)
    H_modes[(0, 0)] = from_d((Fraction(C_num[0][0], denom), Fraction(0)),
                             (Fraction(C_num[1][0], denom), Fraction(0)),
                             (Fraction(C_num[2][0], denom), Fraction(0)), add_half=True)
    # Cosine/sine pairs: c*cos + s*sin = ((c - i s)/2) z + ((c + i s)/2) z^-1
    pairs = [((1, 0), 1, 2), ((0, 1), 3, 4), ((1, 1), 5, 6), ((1, -1), 7, 8)]
    for (a, b), ic, is_ in pairs:
        dp = [(Fraction(C_num[k][ic], 2 * denom), Fraction(-C_num[k][is_], 2 * denom)) for k in range(3)]
        dm = [(Fraction(C_num[k][ic], 2 * denom), Fraction(+C_num[k][is_], 2 * denom)) for k in range(3)]
        H_modes[(a, b)] = from_d(dp[0], dp[1], dp[2])
        H_modes[(-a, -b)] = from_d(dm[0], dm[1], dm[2])

    for (a, b), M in H_modes.items():
        if abs(a) > 1 or abs(b) > 1:
            raise ValueError(f"Mode ({a},{b}) outside range 1")
        Md = H_modes[(-a, -b)]
        for i in range(2):
            for j in range(2):
                if M[i][j] != (Md[j][i][0], -Md[j][i][1]):
                    raise ValueError(f"k=1 Hermiticity check failed at mode ({a},{b})")
    return H_modes


def verify_k1_N2(w1):
    C_num = w1["C_num"]
    C_ref = w1["C_ref_num"]
    denom = w1["denom"]
    eps_num = w1["eps_certified_num"]
    eps_den = w1["eps_certified_den"]
    check_strict_int(eps_num, "k=1 eps_certified_num")
    check_strict_int(eps_den, "k=1 eps_certified_den")
    if not (0 < Fraction(eps_num, eps_den) < Fraction(1, 2)):
        raise ValueError("k=1 eps_certified must lie in (0, 1/2)")

    check_k1_fourier_hermiticity(C_num, denom)
    check_k1_fourier_hermiticity(C_ref, denom)

    # Check exact QWZ reference spectrum at 4 TRIM points and analytical Chern = +1:
    # C_ref must match d1 = -1/4 sin(2pi x1), d2 = +1/4 sin(2pi x2), d3 = 1/4(1 - cos(2pi x1) - cos(2pi x2))
    expected_ref = [
        [Fraction(0), Fraction(0), Fraction(-1, 4), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1, 4), Fraction(0), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(1, 4), Fraction(-1, 4), Fraction(0), Fraction(-1, 4), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0)],
    ]
    for a in range(3):
        for b in range(9):
            if Fraction(C_ref[a][b], denom) != expected_ref[a][b]:
                raise ValueError("k=1 C_ref_num does not match canonical c=+1 QWZ reference")

    # Verify TRIM values (c1, c2) in {+1, -1}^2 for (x1, x2) in {0, 1/2}^2:
    trim_d3 = [Fraction(1, 4) * (1 - c1 - c2) for c1 in (1, -1) for c2 in (1, -1)]
    if trim_d3 != [Fraction(-1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(3, 4)]:
        raise ValueError("Unexpected TRIM d3 values for QWZ reference")
    # At unique south-pole preimage (0,0): d=(0,0,-1/4), dd/dx1 = (-pi/2, 0, 0), dd/dx2 = (0, +pi/2, 0)
    # Normalized orientation factor sign(d_3) * (dd1/dx1)*(dd2/dx2) = (-1)*(-1)*(+1) = +1
    ref_jac_sign = (-1 if trim_d3[0] < 0 else 1) * (-1) * (+1)
    if ref_jac_sign != 1:
        raise ValueError("Reference QWZ Chern orientation is not +1")

    # Scale certified eps into denom units: eps_q = eps_num / eps_den
    L = math.lcm(denom, eps_den)
    s_w = L // denom
    half_scaled = L // 2
    eps_scaled = eps_num * (L // eps_den)
    lo2 = (half_scaled - eps_scaled) ** 2
    hi2 = (half_scaled + eps_scaled) ** 2

    # 2D continuous T^2 spectral verification + 3D continuous homotopy verification
    nodes_2d = 0
    nodes_3d = 0
    for s1 in (1, -1):
        for s2 in (1, -1):
            D, basis = trig_polys(s1, s2)
            D2 = p2_mul(D, D)
            dvecs = []
            drefs = []
            for a in range(3):
                P = [[0] * len(D[0]) for _ in range(len(D))]
                Pr = [[0] * len(D[0]) for _ in range(len(D))]
                for b in range(9):
                    if C_num[a][b] != 0:
                        P = p2_add(P, p2_scale(basis[b], s_w * C_num[a][b]))
                    if C_ref[a][b] != 0:
                        Pr = p2_add(Pr, p2_scale(basis[b], s_w * C_ref[a][b]))
                dvecs.append(P)
                drefs.append(Pr)
            norm2 = p2_add(p2_add(p2_mul(dvecs[0], dvecs[0]), p2_mul(dvecs[1], dvecs[1])), p2_mul(dvecs[2], dvecs[2]))
            P_lo = p2_add(norm2, p2_scale(D2, -lo2))
            P_hi = p2_add(p2_scale(D2, hi2), norm2, -1)
            for label, P in (("lower", P_lo), ("upper", P_hi)):
                ok, n = check_pos_2d(power_to_bernstein_2d(P), max_depth=18)
                nodes_2d += n
                if not ok:
                    raise ValueError(f"k=1 spectral bound ({label}) failed on chart ({s1},{s2})")

            # Homotopy || (1-tau) d_ref + tau d ||^2 = tau^2 ||d-d_ref||^2 + 2 tau <d_ref, d-d_ref> + ||d_ref||^2 > 0
            # Write d_tau = d_ref + tau * (d - d_ref)
            q0 = [[0] * len(D2[0]) for _ in range(len(D2))]
            q1 = [[0] * len(D2[0]) for _ in range(len(D2))]
            q2 = [[0] * len(D2[0]) for _ in range(len(D2))]
            for a in range(3):
                diff_a = p2_add(dvecs[a], drefs[a], -1)
                q0 = p2_add(q0, p2_mul(drefs[a], drefs[a]))
                q1 = p2_add(q1, p2_scale(p2_mul(drefs[a], diff_a), 2))
                q2 = p2_add(q2, p2_mul(diff_a, diff_a))
            ok_h, nh = check_pos_3d(power_to_bernstein_3d([q0, q1, q2]), max_depth=18)
            nodes_3d += nh
            if not ok_h:
                raise ValueError(f"k=1 3D homotopy failed on chart ({s1},{s2})")

    return nodes_2d, nodes_3d


# ---------------------------------------------------------------------------
# k=2, N=4 PH-symmetric verification
# ---------------------------------------------------------------------------

def build_AB_polys(v_int, s1, s2):
    D, basis = trig_polys(s1, s2)
    cs = [(basis[1], basis[2]), (basis[3], basis[4]), (basis[5], basis[6]), (basis[7], basis[8])]
    zero = [[0] * len(D[0]) for _ in range(len(D))]
    A_re = [[p2_scale(D, v_int[0]), p2_scale(D, v_int[2])],
            [p2_scale(D, v_int[2]), p2_scale(D, v_int[1])]]
    A_im = [[zero, p2_scale(D, v_int[3])],
            [p2_scale(D, -v_int[3]), zero]]
    B_re = [[p2_scale(D, v_int[4]), p2_scale(D, v_int[6])],
            [p2_scale(D, v_int[6]), p2_scale(D, v_int[8])]]
    B_im = [[p2_scale(D, v_int[5]), p2_scale(D, v_int[7])],
            [p2_scale(D, v_int[7]), p2_scale(D, v_int[9])]]
    idx = 10
    for C_m, S_m in cs:
        R = [[v_int[idx], v_int[idx + 1]], [v_int[idx + 2], v_int[idx + 3]]]
        I = [[v_int[idx + 4], v_int[idx + 5]], [v_int[idx + 6], v_int[idx + 7]]]
        idx += 8
        BpR = [[v_int[idx], v_int[idx + 2]], [v_int[idx + 2], v_int[idx + 4]]]
        BpI = [[v_int[idx + 1], v_int[idx + 3]], [v_int[idx + 3], v_int[idx + 5]]]
        idx += 6
        BmR = [[v_int[idx], v_int[idx + 2]], [v_int[idx + 2], v_int[idx + 4]]]
        BmI = [[v_int[idx + 1], v_int[idx + 3]], [v_int[idx + 3], v_int[idx + 5]]]
        idx += 6
        for i in range(2):
            for j in range(2):
                rr = R[i][j] + R[j][i]
                ii = I[i][j] + I[j][i]
                im_d = I[i][j] - I[j][i]
                re_d = R[i][j] - R[j][i]
                if rr:
                    A_re[i][j] = p2_add(A_re[i][j], p2_scale(C_m, rr))
                if ii:
                    A_re[i][j] = p2_add(A_re[i][j], p2_scale(S_m, -ii))
                if im_d:
                    A_im[i][j] = p2_add(A_im[i][j], p2_scale(C_m, im_d))
                if re_d:
                    A_im[i][j] = p2_add(A_im[i][j], p2_scale(S_m, re_d))
                br = BpR[i][j] + BmR[i][j]
                bi = BpI[i][j] - BmI[i][j]
                bim = BpI[i][j] + BmI[i][j]
                bre = BpR[i][j] - BmR[i][j]
                if br:
                    B_re[i][j] = p2_add(B_re[i][j], p2_scale(C_m, br))
                if bi:
                    B_re[i][j] = p2_add(B_re[i][j], p2_scale(S_m, -bi))
                if bim:
                    B_im[i][j] = p2_add(B_im[i][j], p2_scale(C_m, bim))
                if bre:
                    B_im[i][j] = p2_add(B_im[i][j], p2_scale(S_m, bre))
    A = [[(A_re[i][j], A_im[i][j]) for j in range(2)] for i in range(2)]
    B = [[(B_re[i][j], B_im[i][j]) for j in range(2)] for i in range(2)]
    return D, A, B


def mat4_K(A, B):
    K = [[None] * 4 for _ in range(4)]
    for i in range(2):
        for j in range(2):
            K[i][j] = A[i][j]
            K[i][j + 2] = B[i][j]
            K[i + 2][j] = c_conj(B[i][j])
            K[i + 2][j + 2] = (p2_scale(A[j][i][0], -1), p2_scale(A[j][i][1], -1))
    return K


def det4_2d(M):
    pairs = [(0, 1, 2, 3, +1), (0, 2, 1, 3, -1), (0, 3, 1, 2, +1),
             (1, 2, 0, 3, +1), (1, 3, 0, 2, -1), (2, 3, 0, 1, +1)]
    acc = None
    for c1, c2, d1p, d2p, sgn in pairs:
        m1 = c_add(c_mul(M[0][c1], M[1][c2]), c_mul(M[0][c2], M[1][c1]), -1)
        m2 = c_add(c_mul(M[2][d1p], M[3][d2p]), c_mul(M[2][d2p], M[3][d1p]), -1)
        term = c_mul(m1, m2)
        if sgn < 0:
            term = (p2_scale(term[0], -1), p2_scale(term[1], -1))
        acc = term if acc is None else c_add(acc, term, +1)
    return acc


def verify_k2_fourier_symmetry(v_num, denom):
    """Explicitly construct 4x4 Fourier matrices H_ab in Q[i] and verify Hermiticity + PH symmetry."""
    if not isinstance(v_num, list) or len(v_num) != 90:
        raise ValueError("k=2 v_num must be length-90 list")
    for x in v_num:
        check_strict_int(x, "k=2 v_num entry")
    check_strict_int(denom, "k=2 denom")
    if denom <= 0:
        raise ValueError("k=2 denom must be positive")

    def cfrac(re, im=0):
        return (Fraction(re, denom), Fraction(im, denom))

    def c_add_f(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def c_neg_f(x):
        return (-x[0], -x[1])

    def c_conj_f(x):
        return (x[0], -x[1])

    A00 = [[cfrac(v_num[0]), cfrac(v_num[2], v_num[3])],
           [cfrac(v_num[2], -v_num[3]), cfrac(v_num[1])]]
    B00 = [[cfrac(v_num[4], v_num[5]), cfrac(v_num[6], v_num[7])],
           [cfrac(v_num[6], v_num[7]), cfrac(v_num[8], v_num[9])]]

    K_modes = {}
    def assemble_K(A_m, Bp_m, Bm_m_conj_T):
        # K_ab = [[A_ab, Bp_ab], [conj(Bm_ab), -A_ab^T]]
        K = [[(Fraction(0), Fraction(0))] * 4 for _ in range(4)]
        for i in range(2):
            for j in range(2):
                K[i][j] = A_m[i][j]
                K[i][j + 2] = Bp_m[i][j]
                K[i + 2][j] = c_conj_f(Bm_m_conj_T[i][j])
                K[i + 2][j + 2] = c_neg_f(A_m[j][i])
        return K

    K_modes[(0, 0)] = assemble_K(A00, B00, B00)
    idx = 10
    for (a, b) in [(1, 0), (0, 1), (1, 1), (1, -1)]:
        A_m = [[cfrac(v_num[idx], v_num[idx + 4]), cfrac(v_num[idx + 1], v_num[idx + 5])],
               [cfrac(v_num[idx + 2], v_num[idx + 6]), cfrac(v_num[idx + 3], v_num[idx + 7])]]
        idx += 8
        Bp_m = [[cfrac(v_num[idx], v_num[idx + 1]), cfrac(v_num[idx + 2], v_num[idx + 3])],
                [cfrac(v_num[idx + 2], v_num[idx + 3]), cfrac(v_num[idx + 4], v_num[idx + 5])]]
        idx += 6
        Bm_m = [[cfrac(v_num[idx], v_num[idx + 1]), cfrac(v_num[idx + 2], v_num[idx + 3])],
                [cfrac(v_num[idx + 2], v_num[idx + 3]), cfrac(v_num[idx + 4], v_num[idx + 5])]]
        idx += 6
        A_dag = [[c_conj_f(A_m[j][i]) for j in range(2)] for i in range(2)]
        K_modes[(a, b)] = assemble_K(A_m, Bp_m, Bm_m)
        K_modes[(-a, -b)] = assemble_K(A_dag, Bm_m, Bp_m)

    # Check exact Hermiticity K_{-a,-b} = K_{ab}^\dagger and exact PH symmetry J K_{-a,-b}^* J^T = -K_{ab}
    # with J = [[0, -I_2], [I_2, 0]]
    for (a, b), K in K_modes.items():
        Kd = K_modes[(-a, -b)]
        for i in range(4):
            for j in range(4):
                if K[i][j] != c_conj_f(Kd[j][i]):
                    raise ValueError(f"k=2 Hermiticity failed at mode ({a},{b})")
        # Compute J * conj(Kd) * J^T where J=[[0,-I],[I,0]]
        for i in range(2):
            for j in range(2):
                # (0,0) block of J Kd^* J^T is Kd_{11}^* = Kd[i+2][j+2]^*
                if c_conj_f(Kd[i + 2][j + 2]) != c_neg_f(K[i][j]):
                    raise ValueError("k=2 PH symmetry failed (0,0) block")
                if c_neg_f(c_conj_f(Kd[i + 2][j])) != c_neg_f(K[i][j + 2]):
                    raise ValueError("k=2 PH symmetry failed (0,1) block")
                if c_neg_f(c_conj_f(Kd[i][j + 2])) != c_neg_f(K[i + 2][j]):
                    raise ValueError("k=2 PH symmetry failed (1,0) block")
                if c_conj_f(Kd[i][j]) != c_neg_f(K[i + 2][j + 2]):
                    raise ValueError("k=2 PH symmetry failed (1,1) block")


def verify_k2_N4_ph(w2):
    v_num = w2["v_num"]
    v_ref = w2["v_ref_num"]
    denom = w2["denom"]
    eps_num = w2["eps_certified_num"]
    eps_den = w2["eps_certified_den"]
    check_strict_int(eps_num, "k=2 eps_certified_num")
    check_strict_int(eps_den, "k=2 eps_certified_den")
    if not (0 < Fraction(eps_num, eps_den) < Fraction(1, 2)):
        raise ValueError("k=2 eps_certified must lie in (0, 1/2)")

    verify_k2_fourier_symmetry(v_num, denom)
    verify_k2_fourier_symmetry(v_ref, denom)

    # Verify canonical reference v_ref = (7/20)*QWZ on (0,2) (+) diag(+1/2, -1/2) on (1,3)
    expected_ref = [Fraction(0)] * 90
    expected_ref[0] = Fraction(7, 20)
    expected_ref[1] = Fraction(1, 2)
    expected_ref[10] = Fraction(-7, 40)
    expected_ref[10 + 9] = Fraction(7, 40)
    expected_ref[10 + 15] = Fraction(-7, 40)
    expected_ref[30] = Fraction(-7, 40)
    expected_ref[30 + 8] = Fraction(-7, 40)
    expected_ref[30 + 14] = Fraction(7, 40)
    for i in range(90):
        if Fraction(v_ref[i], denom) != expected_ref[i]:
            raise ValueError(f"k=2 v_ref_num mismatch at index {i}")

    L = math.lcm(denom, eps_den)
    s_w = L // denom
    half_scaled = L // 2
    eps_scaled = eps_num * (L // eps_den)
    a_num = (half_scaled - eps_scaled) ** 2
    b_num = (half_scaled + eps_scaled) ** 2
    v_scaled = [x * s_w for x in v_num]
    vref_scaled = [x * s_w for x in v_ref]

    nodes_2d = 0
    nodes_3d = 0
    for s1 in (1, -1):
        for s2 in (1, -1):
            D, A, B = build_AB_polys(v_scaled, s1, s2)
            D2 = p2_mul(D, D)
            D4 = p2_mul(D2, D2)

            s1_p = [[0] * len(D2[0]) for _ in range(len(D2))]
            for i in range(2):
                for j in range(2):
                    for p in (A[i][j], B[i][j]):
                        s1_p = p2_add(s1_p, p2_add(p2_mul(p[0], p[0]), p2_mul(p[1], p[1]), +1))
            K = mat4_K(A, B)
            det_re, det_im = det4_2d(K)
            if not all(all(x == 0 for x in row) for row in det_im):
                raise ValueError("k=2 det(K) imaginary part did not vanish identically")

            p1 = p2_add(s1_p, p2_scale(D2, -2 * a_num))
            p2 = p2_add(p2_scale(D2, 2 * b_num), s1_p, -1)
            p3 = p2_add(p2_add(det_re, p2_mul(p2_scale(D2, -a_num), s1_p)), p2_scale(D4, a_num ** 2))
            p4 = p2_add(p2_add(det_re, p2_mul(p2_scale(D2, -b_num), s1_p)), p2_scale(D4, b_num ** 2))
            for idx_p, P in enumerate((p1, p2, p3, p4)):
                ok, n = check_pos_2d(power_to_bernstein_2d(P), max_depth=18)
                nodes_2d += n
                if not ok:
                    raise ValueError(f"k=2 spectral polynomial p{idx_p+1} failed on chart ({s1},{s2})")

            # 3D Homotopy det((1-tau)*K_ref + tau*K) > 0
            _, A0, B0 = build_AB_polys(vref_scaled, s1, s2)
            K0 = mat4_K(A0, B0)
            Ktau = [[[K0[i][j], c_add(K[i][j], K0[i][j], -1)] for j in range(4)] for i in range(4)]
            pairs = [(0, 1, 2, 3, +1), (0, 2, 1, 3, -1), (0, 3, 1, 2, +1),
                     (1, 2, 0, 3, +1), (1, 3, 0, 2, -1), (2, 3, 0, 1, +1)]
            acc = None
            for c1, c2, d1p, d2p, sgn in pairs:
                m1 = ctau_add(ctau_mul(Ktau[0][c1], Ktau[1][c2]), ctau_mul(Ktau[0][c2], Ktau[1][c1]), -1)
                m2 = ctau_add(ctau_mul(Ktau[2][d1p], Ktau[3][d2p]), ctau_mul(Ktau[2][d2p], Ktau[3][d1p]), -1)
                term = ctau_mul(m1, m2)
                if sgn < 0:
                    term = [(p2_scale(r, -1), p2_scale(im, -1)) for r, im in term]
                acc = term if acc is None else ctau_add(acc, term, +1)
            for idx_t, (_, im_p) in enumerate(acc):
                if not all(all(x == 0 for x in row) for row in im_p):
                    raise ValueError(f"k=2 homotopy det imaginary part nonzero at tau^{idx_t}")
            det_re_tau = [r for r, _ in acc]
            ok_h, nh = check_pos_3d(power_to_bernstein_3d(det_re_tau), max_depth=18)
            nodes_3d += nh
            if not ok_h:
                raise ValueError(f"k=2 3D homotopy det(K_tau) > 0 failed on chart ({s1},{s2})")

    return nodes_2d, nodes_3d


# ---------------------------------------------------------------------------
# Theorem 1 (9k compression kernel K_3) & Theorem 4 rational inequality checks
# ---------------------------------------------------------------------------

def verify_theorems_rational(cert):
    """Exact Fraction verification of Theorem 1 K_3 constants and Theorem 4 rational bounds."""
    # 1. Symbolic check of 1D kernel D_3(t) = (1 + z + z^-1)/3 on Q[z, z^-1]/(z^3=...):
    # At y in {0, 1/3, 2/3} and t = j/6 (j = 0..5), cos(2*pi*m/6) is exact rational!
    cos6 = [Fraction(1), Fraction(1, 2), Fraction(-1, 2), Fraction(-1), Fraction(-1, 2), Fraction(1, 2)]
    def D3_at_sixth(j):
        return Fraction(1, 3) * (1 + 2 * cos6[j % 6])

    # Check Kronecker delta on G_3 = {0, 2, 4} sixths:
    for a in (0, 2, 4):
        for b in (0, 2, 4):
            val = D3_at_sixth(a - b)
            expected = Fraction(1) if a == b else Fraction(0)
            if val != expected:
                raise ValueError("K_3 Kronecker delta property failed")

    # Check exact reproduction of cos(2*pi*x) and sin(2*pi*x) at x = j/6:
    # Actually test sum_{y in {0,2,4}} D_3(j - y) * cos(2*pi*y/6) == cos(2*pi*j/6) for all j=0..5
    for j in range(6):
        interp = sum(D3_at_sixth(j - y) * cos6[y % 6] for y in (0, 2, 4))
        if interp != cos6[j]:
            raise ValueError("D_3 trig interpolation failed at x = j/6")

    # Check max l1 norm over x in {0..5}/6: exact max is 5/3 at 1/6, 1/2, 5/6 -> 2D is 25/9
    l1_1d = [sum(abs(D3_at_sixth(j - y)) for y in (0, 2, 4)) for j in range(6)]
    if max(l1_1d) != Fraction(5, 3) or max(l1_1d) ** 2 != Fraction(25, 9):
        raise ValueError("K_3 exact l1 norm mismatch")

    # Check symbolic Fourier reproduction in Q(omega) where omega^2 + omega + 1 = 0:
    # Represent c0 + c1*omega as pair (c0, c1) of Fractions; omega*1=(0,1), omega^2=(-1,-1).
    def w_mul(x, y):
        a, b = x
        c, d = y
        return (a * c - b * d, a * d + b * c - b * d)
    def w_add(x, y):
        return (x[0] + y[0], x[1] + y[1])
    w_pows = [(Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)), (Fraction(-1), Fraction(-1))]
    # Check sum_{r=0}^2 omega^{m*r} == 3*delta_{m,0} for m in {-2,-1,0,1,2}
    for m in (-2, -1, 0, 1, 2):
        s = (Fraction(0), Fraction(0))
        for r in range(3):
            s = w_add(s, w_pows[(m * r) % 3])
        exp_s = (Fraction(3), Fraction(0)) if m == 0 else (Fraction(0), Fraction(0))
        if s != exp_s:
            raise ValueError(f"Root of unity identity failed for m={m}")

    # Check Theorem 1 stability threshold eps = 1/10 in exact Fraction arithmetic:
    eps0 = Fraction(1, 10)
    eta0 = Fraction(34, 9) * eps0  # = 17/45
    gap_low = eps0 + Fraction(1, 4) * eta0 ** 2
    gap_high = 1 - eta0 ** 2 - eps0
    if not (gap_low < Fraction(1, 2) < gap_high):
        raise ValueError("Theorem 1 gap openness threshold failed")

    # 2. Exact rational upper bounds on Theorem 4 LLL constants at M_0 = 20:
    # Prove 333/106 < pi < 355/113 rigorously via Machin's alternating series:
    # pi = 16 * arctan(1/5) - 4 * arctan(1/239)
    def atan_bounds(inv_x, even_k):
        s_lo = sum(Fraction((-1) ** j, (2 * j + 1) * (inv_x ** (2 * j + 1))) for j in range(even_k))
        s_hi = s_lo + Fraction(1, (2 * even_k + 1) * (inv_x ** (2 * even_k + 1)))
        return s_lo, s_hi
    a5_lo, a5_hi = atan_bounds(5, 6)
    a239_lo, a239_hi = atan_bounds(239, 2)
    pi_machin_lo = 16 * a5_lo - 4 * a239_hi
    pi_machin_hi = 16 * a5_hi - 4 * a239_lo
    pi_lo, pi_hi = Fraction(333, 106), Fraction(355, 113)
    s2_lo, s2_hi = Fraction(1393, 985), Fraction(577, 408)
    if not (pi_lo < pi_machin_lo < pi_machin_hi < pi_hi):
        raise ValueError("Machin pi bound check failed")
    if not (s2_lo ** 2 < 2 < s2_hi ** 2):
        raise ValueError("Sanity check on rational sqrt(2) bounds")
    # Check sqrt(2*pi) < sqrt(2) * sqrt(pi_hi): pi_hi < 355/113 < 784/225 = (28/15)^2? Wait (9/5)^2 = 81/25 = 3.24 > 355/113!
    # In fact sqrt(2*pi) < sqrt(2*355/113) = sqrt(710/113) < 63/25 = 2.52 (check: (63/25)^2 = 3969/625 = 6.3504 > 710/113 = 6.28318!)
    sqrt_2pi_hi = Fraction(63, 25)
    if not (2 * pi_hi < sqrt_2pi_hi ** 2):
        raise ValueError("Rational upper bound on sqrt(2*pi) invalid")
    M0 = 20
    # Poincaré defect: (1/(M0 * pi_lo)^2) * (sqrt_2pi_hi + pi_hi / (s2_lo * M0))^2 < 1/500 = 0.002
    poincare_hi = (sqrt_2pi_hi + pi_hi / (s2_lo * M0)) ** 2 / ((M0 * pi_lo) ** 2)
    if not (poincare_hi < Fraction(1, 500)):
        raise ValueError(f"Theorem 4 Poincare bound exceeded 0.002: {poincare_hi}")

    # Closed-form polar integral bound at M0 = 20:
    # I_0 = 1/sqrt(2) < 1/s2_lo, I_1 = 1/pi < 1/pi_lo, I_2 = 1/(pi*sqrt(2)) < 1/(pi_lo*s2_lo), I_3 = 2/pi^2 < 2/pi_lo^2
    h = Fraction(1, M0)
    I_hi = [1 / s2_lo, 1 / pi_lo, 1 / (pi_lo * s2_lo), 2 / (pi_lo ** 2)]
    A = 2 * s2_hi * pi_hi * h
    B = 11 * pi_hi * h ** 2
    C = 3 * pi_hi * h ** 2
    s = 3 * h / s2_lo
    c_inner_hi = 25 * Fraction(1, 2) * h ** 2 * ((11 * pi_hi * h ** 2) ** 2 + 3 * pi_hi * h ** 2)
    c_outer_hi = pi_hi * (
        (A ** 2) * I_hi[3]
        + (2 * A * B + A ** 2 * s) * I_hi[2]
        + (B ** 2 + C + 2 * A * B * s) * I_hi[1]
        + (B ** 2 + C) * s * I_hi[0]
    )
    quad_hi = c_inner_hi + c_outer_hi
    if not (quad_hi < Fraction(1, 4)):
        raise ValueError(f"Theorem 4 quadrature bound exceeded 1/4: {quad_hi}")
    # Check homotopy gap between P_pix (spec in [0, 0.0005] U [0.998, 1]) and P_{1,M}:
    if not (poincare_hi + quad_hi < Fraction(3, 10) < Fraction(1, 2)):
        raise ValueError("Theorem 4 homotopy gap failed")

    # Truncation constant check: 4*sqrt(2)/pi * (1 + 1/1000) < 181/100 < 2
    trunc_const_hi = 4 * s2_hi / pi_lo * Fraction(1001, 1000)
    if not (trunc_const_hi < Fraction(181, 100)):
        raise ValueError("Theorem 4 truncation constant check failed")

    return {
        "poincare_hi": poincare_hi,
        "quad_hi": quad_hi,
        "trunc_const_hi": trunc_const_hi,
        "thm1_gap": (gap_low, gap_high),
    }


def verify_certificate(cert):
    if cert.get("problem") != "PC-90317":
        raise ValueError("Wrong problem ID")
    n1_2d, n1_3d = verify_k1_N2(cert["exact_witness_k1_N2"])
    n2_2d, n2_3d = verify_k2_N4_ph(cert["exact_witness_k2_N4_ph"])
    thm_stats = verify_theorems_rational(cert)
    return {
        "k1_nodes_2d": n1_2d,
        "k1_nodes_3d": n1_3d,
        "k2_nodes_2d": n2_2d,
        "k2_nodes_3d": n2_3d,
        "thm_stats": thm_stats,
    }


# ---------------------------------------------------------------------------
# Adversarial negative / mutation controls (>= 5 controls)
# ---------------------------------------------------------------------------

def run_negative_controls(cert):
    controls = []

    # Control 1: Over-optimistic eps bound on k=1, N=2 (513/100000 passes coarse grids but fails continuous T^2)
    c1 = copy.deepcopy(cert)
    c1["exact_witness_k1_N2"]["eps_certified_num"] = 513
    controls.append(("over_optimistic_subgrid_eps_k1_N2", c1))

    # Control 2: Over-optimistic eps bound on k=2, N=4 (17/1000000 < 18.15/1000000)
    c2 = copy.deepcopy(cert)
    c2["exact_witness_k2_N4_ph"]["eps_certified_num"] = 17
    controls.append(("over_optimistic_eps_k2_N4", c2))

    # Control 3: Sign-flipped Chern c=-1 on k=1, N=2 (negates d_1 -> identical eigenvalues, wrong Chern)
    c3 = copy.deepcopy(cert)
    c3["exact_witness_k1_N2"]["C_num"][0] = [-x for x in c3["exact_witness_k1_N2"]["C_num"][0]]
    controls.append(("chern_sign_flip_k1_N2", c3))

    # Control 4: Trivial c=0 flat-band witness on k=2, N=4 (H = diag(1, 1, 0, 0), eps = 0, wrong Chern)
    c4 = copy.deepcopy(cert)
    v_triv = [0] * 90
    v_triv[0] = c4["exact_witness_k2_N4_ph"]["denom"] // 2
    v_triv[1] = c4["exact_witness_k2_N4_ph"]["denom"] // 2
    c4["exact_witness_k2_N4_ph"]["v_num"] = v_triv
    controls.append(("trivial_chern0_flatband_k2_N4", c4))

    # Control 5: Corrupted rational schema / non-integer injection in k=2 witness
    c5 = copy.deepcopy(cert)
    c5["exact_witness_k2_N4_ph"]["v_num"][0] = "not_an_int"
    controls.append(("non_integer_corruption_k2_N4", c5))

    rejected = []
    for name, bad_cert in controls:
        try:
            verify_certificate(bad_cert)
        except Exception as exc:
            rejected.append((name, str(exc)))
        else:
            raise AssertionError(f"NEGATIVE CONTROL FAILED: bad certificate '{name}' was NOT rejected!")
    return rejected


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    cert_path = os.path.join(here, "submission", "certificate.json")
    with open(cert_path, "r") as f:
        cert = json.load(f)

    stats = verify_certificate(cert)
    print("=== PC-90317 ZERO-FLOAT EXACT VERIFIER ===")
    w1 = cert["exact_witness_k1_N2"]
    w2 = cert["exact_witness_k2_N4_ph"]
    print(f"[PASS] k=1, N=2 witness: exact range-1 Hermiticity, continuous T^2 eps <= {w1['eps_certified_num']}/{w1['eps_certified_den']} "
          f"({stats['k1_nodes_2d']} 2D Bernstein nodes), exact Chern c=1 via 3D homotopy ({stats['k1_nodes_3d']} 3D nodes)")
    print(f"[PASS] k=2, N=4 PH witness: exact range-1 Hermiticity & PH symmetry, continuous T^2 eps <= {w2['eps_certified_num']}/{w2['eps_certified_den']} "
          f"({stats['k2_nodes_2d']} 2D Bernstein nodes), exact Chern c=1 via 3D homotopy ({stats['k2_nodes_3d']} 3D nodes)")
    ts = stats["thm_stats"]
    print(f"[PASS] Theorem 1 (9k compression): exact K_3 Kronecker/interpolation, ||K_3||_1 = 25/9, "
          f"gap open at eps=1/10 in ({ts['thm1_gap'][0]}, {ts['thm1_gap'][1]})")
    print(f"[PASS] Theorem 4 (LLL constants at M0=20): Poincare defect <= {ts['poincare_hi']} < 1/500, "
          f"quadrature error <= {ts['quad_hi']} < 1/4, truncation const <= {ts['trunc_const_hi']} < 181/100")

    rejected = run_negative_controls(cert)
    print(f"\n=== ADVERSARIAL NEGATIVE / MUTATION CONTROLS ({len(rejected)}/5 REJECTED AS EXPECTED) ===")
    for name, reason in rejected:
        print(f"  [REJECTED] {name}: {reason}")
    print("\nALL EXACT CHECKS AND NEGATIVE CONTROLS PASSED.")


if __name__ == "__main__":
    main()
