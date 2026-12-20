"""Exact-integer LP polytope builder (polynomial-combined), Farkas dual finder, and zero-float checker."""
from fractions import Fraction as Q
from itertools import permutations
from math import isqrt
import numpy as np
from scipy.optimize import linprog

from src.poly_cell import F_SCALE, P_SCALE, box_params_P, poly_affine_bounds

U_MIN_F = int(Q(563099, 100000) * F_SCALE)
U_MAX_F = int(Q(670993, 100000) * F_SCALE)
D_MIN_F = int(Q(-541, 1000) * F_SCALE)
D_LINE_RHS_F = int(Q(2579, 1000) * F_SCALE)
UP_MAX_F = 5 * F_SCALE
V_MAX_F = int(Q(15, 10) * F_SCALE)

GAP4_MIN_F = int(Q(5, 100) * F_SCALE)
GAP_MIN_F = int(Q(239, 100) * F_SCALE)
GAP_MAX_F = int(Q(241, 100) * F_SCALE)
SPIN_MIN_F = int(Q(55, 10000) * F_SCALE)

TWO_O1_MIN_F = int(Q(58398, 100) * F_SCALE)
TWO_O1_MAX_F = int(Q(58402, 100) * F_SCALE)
O2_MIN_F = int(Q(31399, 100) * F_SCALE)
O2_MAX_F = int(Q(31401, 100) * F_SCALE)

W1_MAX_F = isqrt(3 * (10**22)) + 1
assert W1_MAX_F * W1_MAX_F > 12 * (5 * (F_SCALE // 10000)) ** 2
W2_MAX_F = isqrt(192 * (5 * (F_SCALE // 10000)) ** 2) + 1
assert W2_MAX_F * W2_MAX_F > 192 * (5 * (F_SCALE // 10000)) ** 2


def combine_poly_bounds(terms, e_polys, err_lo, err_hi):
    """Combine sum_i c_i * E_{s_i}(z) FIRST as degree-3 polynomials, then enclose by affine bounds."""
    n_p = len(e_polys[0])
    p_comb = [0] * n_p
    d_lo = 0
    d_hi = 0
    for c, s in terms:
        if c == 0:
            continue
        ps = e_polys[s]
        for k in range(n_p):
            p_comb[k] += c * ps[k]
        if c > 0:
            d_lo += c * err_lo[s]
            d_hi += c * err_hi[s]
        else:
            ac = -c
            d_lo += ac * err_hi[s]
            d_hi += ac * err_lo[s]
    return poly_affine_bounds(p_comb, extra_lo=d_lo, extra_hi=d_hi)


def leq_row(lo_vec, max_F):
    return [lo_vec[0] - max_F, lo_vec[1], lo_vec[2], lo_vec[3], lo_vec[4]]


def geq_row(hi_vec, min_F):
    return [min_F - hi_vec[0], -hi_vec[1], -hi_vec[2], -hi_vec[3], -hi_vec[4]]


def domain_rows(c_int, r_int):
    p0_P, dp_P, _, _ = box_params_P(c_int, r_int)
    FP = F_SCALE // P_SCALE
    pF = [[int(p0_P[m]) * FP] + [int(dp_P[k, m]) * FP for k in range(4)] for m in range(4)]
    d_v, U_v, Up_v, V_v = pF
    assert all((39 * U_v[k]) % 100 == 0 for k in range(5))
    return [
        ("D_U_lo", geq_row(U_v, U_MIN_F)),
        ("D_U_hi", leq_row(U_v, U_MAX_F)),
        ("D_d_lo", geq_row(d_v, D_MIN_F)),
        ("D_d_line", [d_v[k] + (39 * U_v[k]) // 100 - (D_LINE_RHS_F if k == 0 else 0) for k in range(5)]),
        ("D_Up_lo", geq_row(Up_v, 0)),
        ("D_Up_hi", leq_row(Up_v, UP_MAX_F)),
        ("D_V_lo", geq_row(V_v, 0)),
        ("D_V_hi", leq_row(V_v, V_MAX_F)),
    ]


def max_box_val(row):
    return row[0] + sum(abs(row[k]) for k in range(1, 5))


def min_box_val(row):
    return row[0] - sum(abs(row[k]) for k in range(1, 5))


def valid_n4_orderings(e_polys, err_lo, err_hi):
    """Return all energy orderings (p5, p6) of n=4 blocks {0..4} not excluded by polynomial difference bounds."""
    must_lt = [[False] * 5 for _ in range(5)]
    for a in range(5):
        for b in range(5):
            if a != b:
                # E_a - E_b < 0 everywhere on [-1,1]^4 iff upper bound max_z (E_a - E_b) < 0
                _, diff_hi = combine_poly_bounds([(1, a), (-1, b)], e_polys, err_lo, err_hi)
                if max_box_val(diff_hi) < 0:
                    must_lt[a][b] = True

    valid_perms = []
    for p5 in permutations(range(5)):
        ok = True
        for i in range(5):
            for j in range(i + 1, 5):
                if must_lt[p5[j]][p5[i]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            idx3 = p5.index(3)
            p6 = p5[:idx3] + (3, 3) + p5[idx3 + 1:]
            valid_perms.append((p5, p6))
    return valid_perms


def n4_ols_rows(e_polys, err_lo, err_hi, p5, p6):
    """Exact polynomial-cancelled affine LP rows for n=4 constraints under ordering p6."""
    rows = []
    for i in range(4):
        a, b = p5[i], p5[i + 1]
        diff_lo, _ = combine_poly_bounds([(1, a), (-1, b)], e_polys, err_lo, err_hi)
        rows.append((f"ord_{a}_{b}", diff_lo))

    # Singlet ground state requirement: E[p5[1]] - E[p5[0]] >= 0.05 (also impossible if p5[0] not in (0,2))
    gs, nxt = p5[0], p5[1]
    if gs not in (0, 2):
        # Explicitly infeasible spin-0 ground state! Emit impossible row 1 <= 0
        rows.append(("not_singlet_gs", [F_SCALE, 0, 0, 0, 0]))
        return rows
    _, g4_hi = combine_poly_bounds([(1, nxt), (-1, gs)], e_polys, err_lo, err_hi)
    rows.append(("gap4_05", geq_row(g4_hi, GAP4_MIN_F)))

    c1_2 = (-2065, -3540, 5605, 1475, 1475, -2950)
    o1_lo, o1_hi = combine_poly_bounds([(c1_2[i], p6[i]) for i in range(6)], e_polys, err_lo, err_hi)
    rows.append(("o1_lo", geq_row(o1_hi, TWO_O1_MIN_F)))
    rows.append(("o1_hi", leq_row(o1_lo, TWO_O1_MAX_F)))

    c2 = (-590, -1770, 1770, 590, 590, -590)
    o2_lo, o2_hi = combine_poly_bounds([(c2[i], p6[i]) for i in range(6)], e_polys, err_lo, err_hi)
    rows.append(("o2_lo", geq_row(o2_hi, O2_MIN_F)))
    rows.append(("o2_hi", leq_row(o2_lo, O2_MAX_F)))

    w1 = (0, 0, 0, 1, -1, 0)
    w1_lo, w1_hi = combine_poly_bounds([(w1[i], p6[i]) for i in range(6)], e_polys, err_lo, err_hi)
    rows.append(("w1_lo", geq_row(w1_hi, -W1_MAX_F)))
    rows.append(("w1_hi", leq_row(w1_lo, W1_MAX_F)))

    w2 = (1, 0, 3, -3, -3, 2)
    w2_lo, w2_hi = combine_poly_bounds([(w2[i], p6[i]) for i in range(6)], e_polys, err_lo, err_hi)
    rows.append(("w2_lo", geq_row(w2_hi, -W2_MAX_F)))
    rows.append(("w2_hi", leq_row(w2_lo, W2_MAX_F)))
    return rows


def n35_rows(e_polys, err_lo, err_hi, mode="A", gs_idx=0):
    rows = []
    g6_lo, g6_hi = combine_poly_bounds([(1, 5), (1, 6), (-2, gs_idx)], e_polys, err_lo, err_hi)
    g7_lo, g7_hi = combine_poly_bounds([(1, 5), (1, 7), (-2, gs_idx)], e_polys, err_lo, err_hi)
    rows.append(("gap6_lo", geq_row(g6_hi, GAP_MIN_F)))
    rows.append(("gap7_lo", geq_row(g7_hi, GAP_MIN_F)))
    if mode == "A":
        rows.append(("gap6_hi", leq_row(g6_lo, GAP_MAX_F)))
        _, sp_hi = combine_poly_bounds([(1, 7), (-1, 6)], e_polys, err_lo, err_hi)
        rows.append(("spin_A", geq_row(sp_hi, SPIN_MIN_F)))
    elif mode == "B":
        rows.append(("gap7_hi", leq_row(g7_lo, GAP_MAX_F)))
        _, sp_hi = combine_poly_bounds([(1, 6), (-1, 7)], e_polys, err_lo, err_hi)
        rows.append(("spin_B", geq_row(sp_hi, SPIN_MIN_F)))
    return rows


def find_integer_farkas_dual(rows, objective_row=None):
    m = len(rows)
    scale = float(F_SCALE)
    A_mat = np.array([[x / scale for x in r[1]] for r in rows], dtype=float)
    obj_vec = np.array([x / scale for x in objective_row], dtype=float) if objective_row is not None else np.zeros(5)

    c_lp = np.zeros(m + 4, dtype=float)
    c_lp[:m] = -A_mat[:, 0] + 1e-7
    c_lp[m:] = 1.0

    A_ub = []
    b_ub = []
    for k in range(1, 5):
        r1 = np.zeros(m + 4)
        r1[:m] = A_mat[:, k]
        r1[m + k - 1] = -1.0
        A_ub.append(r1)
        b_ub.append(-obj_vec[k])
        r2 = np.zeros(m + 4)
        r2[:m] = -A_mat[:, k]
        r2[m + k - 1] = -1.0
        A_ub.append(r2)
        b_ub.append(obj_vec[k])
    r_sum = np.zeros(m + 4)
    if objective_row is None:
        r_sum[:m] = 1.0
        A_ub.append(r_sum)
        b_ub.append(100.0)
    else:
        r_sum[:m] = 1e-4
        A_ub.append(r_sum)
        b_ub.append(1e3)

    res = linprog(c_lp, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=[(0.0, None)] * (m + 4), method="highs")
    if not res.success:
        return None
    if -res.fun + obj_vec[0] <= 1e-12:
        return None

    lam_flt = res.x[:m]
    for mult_int in (10**4, 10**6, 10**8):
        if objective_row is None:
            mx = float(np.max(lam_flt))
            if mx <= 0:
                return None
            lam_int = [max(0, int(round(x / mx * mult_int))) for x in lam_flt]
            if check_exact_dual_cert(rows, lam_int, None):
                return lam_int
        else:
            lam_int = [max(0, int(round(x * mult_int))) for x in lam_flt]
            if check_exact_dual_cert(rows, lam_int, (mult_int, objective_row)):
                return (mult_int, lam_int)
    return None


def check_exact_dual_cert(rows, lam_int, obj_pair=None):
    assert len(lam_int) == len(rows)
    assert all(isinstance(x, int) and x >= 0 for x in lam_int)
    comb = [0, 0, 0, 0, 0]
    for mult, (_, r) in zip(lam_int, rows):
        if mult:
            for k in range(5):
                comb[k] += mult * int(r[k])
    if obj_pair is not None:
        s_obj, o_row = obj_pair
        assert isinstance(s_obj, int) and s_obj > 0
        for k in range(5):
            comb[k] += s_obj * int(o_row[k])
    return min_box_val(comb) > 0
