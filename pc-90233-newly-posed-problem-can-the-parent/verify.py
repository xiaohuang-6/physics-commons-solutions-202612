"""100% standalone zero-float verifier and >=11 adversarial mutation controls for PC-90233."""
import argparse
from fractions import Fraction as Q
import gzip
import json
from math import comb, isqrt
from multiprocessing import Pool
import os
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from src.exact_linalg import exact_inertia_upper_bound, exact_matvec_csr
from src.lp_dual import (
    D_LINE_RHS_F,
    D_MIN_F,
    GAP4_MIN_F,
    GAP_MAX_F,
    GAP_MIN_F,
    O2_MAX_F,
    O2_MIN_F,
    SPIN_MIN_F,
    TWO_O1_MAX_F,
    TWO_O1_MIN_F,
    U_MAX_F,
    U_MIN_F,
    UP_MAX_F,
    V_MAX_F,
    W1_MAX_F,
    W2_MAX_F,
    check_exact_dual_cert,
    domain_rows,
    geq_row,
    leq_row,
    min_box_val,
    n35_rows,
    n4_ols_rows,
    valid_n4_orderings,
)
from src.model import (
    ACTIVE_STATES,
    COMPLETE_SPECTRUM_SECTORS,
    D0_CUT_COEFFS,
    D0_HAT_UD_CORNERS,
    SPIN_AUX_SECTORS,
    build_orbit_block,
    d0_hat_cut,
    d0_hat_vertices,
    exact_ols_weights,
    phys_from_aux,
    uniform_cut,
)
from src.poly_cell import (
    F_SCALE,
    box_cut_F,
    box_params_P,
    build_taylor_trial,
    ceil_div,
    certify_poly_block,
    poly_affine_bounds,
)

EXPECTED_R_MAP = {
    "n4_S0_B2": 0,
    "n4_S1_A2": 2,
    "n4_S0_A1": 0,
    "n4_S1_E": 2,
    "n4_S2_B2": 0,
    "n3_S12_E": 0,
    "n5_S12_E": 0,
    "n5_S32_A2": 0,
}

STAGE1_SLABS = (
    ([1700, 25000, -5700, 3000], [5400, 25000, 4800, 13500]),
    ([1700, 25000, 8700, 3000], [5400, 25000, 7800, 13500]),
    ([1700, 25000, 0, -5700], [5400, 25000, 900, 4800]),
    ([1700, 25000, 0, 8700], [5400, 25000, 900, 7800]),
)


def ceil_isqrt(n):
    assert n >= 0
    if n == 0:
        return 0
    r = isqrt(n)
    return r if r * r == n else r + 1


def verify_model_and_ols():
    """Verify exact symmetry orbit completeness and rational OLS constants."""
    dims_by_key = {}
    for s in COMPLETE_SPECTRUM_SECTORS:
        lbl, N, nu, nd, ugd, cx, cy, cd, csf, mult, pen, mn = s
        blk = build_orbit_block(nu, nd, ugd, cx, cy, cd, csf)
        dims_by_key.setdefault((N, nu, nd), 0)
        dims_by_key[(N, nu, nd)] += mult * blk["dim"]

    assert dims_by_key[(4, 2, 2)] == comb(16, 2) ** 2 + 920  # 11 blocks include B2_sf+ and B2_noR!
    # Check disjoint partition excluding duplicate n4_B2_noR:
    disjoint_422 = sum(
        s[9] * build_orbit_block(s[2], s[3], s[4], s[5], s[6], s[7], s[8])["dim"]
        for s in COMPLETE_SPECTRUM_SECTORS
        if (s[1], s[2], s[3]) == (4, 2, 2) and s[0] != "n4_B2_noR"
    )
    assert disjoint_422 == comb(16, 2) ** 2 == 14400
    assert dims_by_key[(3, 2, 1)] == comb(16, 2) * 16 == 1920
    assert dims_by_key[(5, 3, 2)] == comb(16, 3) * comb(16, 2) == 67200
    assert dims_by_key[(5, 5, 0)] == comb(16, 5) == 4368

    M, pinv, c1, c2, w1, w2 = exact_ols_weights()
    for r in range(4):
        for c in range(4):
            val = sum(pinv[r][k] * M[k][c] for k in range(6))
            assert val == (Q(1) if r == c else Q(0)), "pinv @ M != I_4"
    assert [2 * c for c in c1] == [Q(-2065), Q(-3540), Q(5605), Q(1475), Q(1475), Q(-2950)]
    assert c2 == [Q(-590), Q(-1770), Q(1770), Q(590), Q(590), Q(-590)]
    assert w1 == [Q(0), Q(0), Q(0), Q(1), Q(-1), Q(0)]
    assert w2 == [Q(1), Q(0), Q(3), Q(-3), Q(-3), Q(2)]
    assert sum(x * x for x in w1) == 2
    assert sum(x * x for x in w2) == 32
    print("[1/6] Symmetry sectors (14400 / 1920 / 67200 / 4368) & rational OLS verified.")


def verify_polytope_and_tiling(bundle):
    """Exact rational check that D0 subset D0_hat subset O_aux and Stage1 U Stage2 trees tile O_aux."""
    # Check D0 subset D0_hat and D0 subset O_aux
    U_lo_d0, U_hi_d0 = Q("5.63099"), Q("6.70993")
    d_lo_d0 = Q("-0.541")
    def d_hi_d0(U):
        return Q("2.579") - Q("0.39") * U
    (u0, d0), (u0b, d1), (u1, d2), (u1b, d3) = D0_HAT_UD_CORNERS
    assert u0 == u0b == Q("5.6309") and u1 == u1b == Q("6.7100")
    assert d0 == d2 == Q("-0.5410")
    assert u0 <= U_lo_d0 and U_hi_d0 <= u1
    def d_hi_hat(U):
        return d1 + (d3 - d1) * (U - u0) / (u1 - u0)
    assert d_hi_hat(U_lo_d0) >= d_hi_d0(U_lo_d0)
    assert d_hi_hat(U_hi_d0) >= d_hi_d0(U_hi_d0)

    # Check O_aux bounds against D0 vertices:
    # u in [-0.37, 0.71], w in [0, 5], h in [-1.05, 1.65], j in [-1.05, 1.65]
    for U in (U_lo_d0, U_hi_d0):
        for d in (d_lo_d0, d_hi_d0(U)):
            for Up in (Q(0), Q(5)):
                for V in (Q(0), Q("1.5")):
                    u = U - 6
                    w = Up
                    h = (U + d) - Q("6.08") + w / 5 - u / 25
                    j = V - Q("0.18") - Q("0.13") * w + Q("0.33") * u
                    assert Q("-0.37") <= u <= Q("0.71")
                    assert Q(0) <= w <= Q(5)
                    assert Q("-1.05") <= h <= Q("1.65")
                    assert Q("-1.05") <= j <= Q("1.65")

    # Verify 4 Stage-1 slabs + B_aux partition O_aux = [1700+-5400, 25000+-25000, 3000+-13500, 3000+-13500]
    b_c = bundle["b_aux"]["c"]
    b_r = bundle["b_aux"]["r"]
    assert b_c == [1700, 25000, 0, 0] and b_r == [5400, 25000, 900, 900]

    def box_vol(r):
        p = 1
        for rv in r:
            assert rv > 0
            p *= 2 * rv
        return p

    o_vol = (2 * 5400) * (2 * 25000) * (2 * 13500) * (2 * 13500)
    parts = [(c, r) for (c, r) in STAGE1_SLABS] + [(b_c, b_r)]
    assert sum(box_vol(r) for _, r in parts) == o_vol
    # Check pairwise disjoint interiors among the 5 pieces:
    for i in range(len(parts)):
        for k in range(i + 1, len(parts)):
            c1, r1 = parts[i]
            c2, r2 = parts[k]
            overlap = all(max(c1[ax] - r1[ax], c2[ax] - r2[ax]) < min(c1[ax] + r1[ax], c2[ax] + r2[ax]) for ax in range(4))
            assert not overlap, f"Stage1/B_aux parts {i} and {k} overlap!"

    # Verify Stage 1 & Stage 2 binary trees cover each root slab / B_aux with zero gaps!
    def check_tree(trees, leaves, roots):
        assert len(trees) == len(roots)
        seen = set()
        for root_tree, (rc, rr) in zip(trees, roots):
            assert root_tree["c"] == rc and root_tree["r"] == rr

            def walk(nd, exp_c, exp_r):
                assert nd["c"] == exp_c and nd["r"] == exp_r
                if "leaf" in nd:
                    idx = nd["leaf"]
                    assert 0 <= idx < len(leaves) and idx not in seen
                    seen.add(idx)
                    assert leaves[idx]["c"] == exp_c and leaves[idx]["r"] == exp_r
                    return box_vol(exp_r)
                ax = nd["ax"]
                assert 0 <= ax < 4
                ndL, ndR = nd["L"], nd["R"]
                for k in range(4):
                    if k != ax:
                        assert ndL["c"][k] == exp_c[k] and ndL["r"][k] == exp_r[k]
                        assert ndR["c"][k] == exp_c[k] and ndR["r"][k] == exp_r[k]
                lo = exp_c[ax] - exp_r[ax]
                hi = exp_c[ax] + exp_r[ax]
                assert ndL["r"][ax] > 0 and ndR["r"][ax] > 0
                assert ndL["c"][ax] - ndL["r"][ax] == lo
                assert ndR["c"][ax] + ndR["r"][ax] == hi
                assert ndL["c"][ax] + ndL["r"][ax] == ndR["c"][ax] - ndR["r"][ax]
                return walk(ndL, ndL["c"], ndL["r"]) + walk(ndR, ndR["c"], ndR["r"])

            v_tot = walk(root_tree, rc, rr)
            assert v_tot == box_vol(rr)
        assert len(seen) == len(leaves)

    check_tree(bundle["stage1"]["trees"], bundle["stage1"]["leaves"], list(STAGE1_SLABS))
    check_tree(bundle["stage2"]["trees"], bundle["stage2"]["leaves"], [(b_c, b_r)])
    print(f"[2/6] Outer containment D0 subset D0_hat subset O_aux and bijective tree tilings ({len(bundle['stage1']['leaves'])} Stage1 + {len(bundle['stage2']['leaves'])} Stage2 leaves) verified.")


def verify_exact_witness(blocks, w_rec, cls_name, P_W=10**28, v_scale=1 << 100):
    """Zero-float integer verification of a 10^-28 witness via exact_matvec_csr, spin R_op, Temple & Np."""
    U_s, d_s, Up_s, V_s = w_rec["params_U_d_Up_V_str"]
    p_q = (Q(d_s), Q(U_s), Q(Up_s), Q(V_s))
    d_q, U_q, Up_q, V_q = p_q
    p_P = [int(x * P_W) for x in p_q]
    assert all(Q(p_P[k], P_W) == p_q[k] for k in range(4))
    T_scale = P_W // 1000

    # Strict interiority in int(D0)
    assert Q("5.63099") < U_q < Q("6.70993")
    assert Q("-0.541") < d_q < Q("2.579") - Q("0.39") * U_q
    assert Q(0) < Up_q < Q(5)
    assert Q(0) < V_q < Q("1.5")

    # Strict interiority in B_aux
    u_q = U_q - 6
    w_q = Up_q
    h_q = (U_q + d_q) - Q("6.08") + w_q / 5 - u_q / 25
    j_q = V_q - Q("0.18") - Q("0.13") * w_q + Q("0.33") * u_q
    assert Q("-0.37") < u_q < Q("0.71") and Q(0) < w_q < Q(5)
    assert Q("-0.09") < h_q < Q("0.09") and Q("-0.09") < j_q < Q("0.09")

    p_flt = np.array([float(x) for x in p_q], dtype=float)
    e_lo = []
    e_hi = []
    np_interval = None
    max_b2 = Q(0)
    max_s2_res = Q(0)

    for idx, st in enumerate(ACTIVE_STATES):
        lbl, N, _, _, _, _, _, _, _, _, pen, _ = st
        blk = blocks[lbl]
        m, di, T_op, R_op = blk["m"], blk["di"], blk["T_op"], blk["R_op"]
        di_obj = [di[k].astype(object) for k in range(4)]
        m_obj = m.astype(object)
        n_dim = blk["dim"]

        # Prover float64 seed + 5 exact-integer shift-invert steps (residual only enters zero-float Temple!)
        sm = np.sqrt(m.astype(float))
        ism = 1.0 / sm
        Si_op = sp.diags(ism, format="csr")
        H_orth = Si_op @ (0.001 * blk["T_sym"] + (pen * blk["R_sym"] if pen else 0)) @ Si_op + sp.diags(p_flt @ di.astype(float), format="csr")
        vals, vecs = spla.eigsh(H_orth, k=1, which="SA", tol=1e-13)
        e_flt = float(vals[0])
        u0_orth = vecs[:, 0]
        v0 = u0_orth * ism
        v0 /= np.linalg.norm(sm * v0)
        inv_d = 1.0 / np.maximum(0.1, H_orth.diagonal() - e_flt)
        M_pre = spla.LinearOperator((n_dim, n_dim), matvec=lambda x: x * inv_d, dtype=float)

        def apply_shift(x):
            xp = x - u0_orth * float(u0_orth @ x)
            y = H_orth.dot(xp) - e_flt * xp
            return y - u0_orth * float(u0_orth @ y)

        A_shift = spla.LinearOperator((n_dim, n_dim), matvec=apply_shift, dtype=float)
        v_obj = np.array([int(round(x * v_scale)) for x in v0], dtype=object)

        def apply_H_P(vo):
            out = exact_matvec_csr(T_op, vo) * T_scale
            if pen:
                out += exact_matvec_csr(R_op, vo) * (pen * P_W)
            for k in range(4):
                if p_P[k]:
                    out += (p_P[k] * di_obj[k]) * vo
            return out

        for _ in range(5):
            Hv = apply_H_P(v_obj)
            vv_m = int(np.sum(m_obj * v_obj * v_obj))
            vHv = int(np.sum(m_obj * v_obj * Hv))
            res_obj = Hv - (vHv // vv_m) * v_obj
            max_r = max(1, int(np.max(np.abs(res_obj))))
            if max_r < (v_scale * P_W) // (10**32):
                break
            r_scale = float(max_r)
            r_orth = sm * np.array([int(x) / r_scale for x in res_obj], dtype=float)
            r_orth -= u0_orth * float(u0_orth @ r_orth)
            dx_orth, _ = spla.cg(A_shift, -r_orth, M=M_pre, rtol=1e-11, maxiter=250)
            dx_orth -= u0_orth * float(u0_orth @ dx_orth)
            factor = r_scale / float(P_W)
            v_obj = v_obj + np.array([int(round(x * factor)) for x in (ism * dx_orth)], dtype=object)

        # ZERO-FLOAT certification using ONLY integer arithmetic from here down!
        Hv = apply_H_P(v_obj)
        vv_m = int(np.sum(m_obj * v_obj * v_obj))
        assert vv_m > 0
        vHv = int(np.sum(m_obj * v_obj * Hv))
        e_q = Q(vHv, vv_m * P_W)
        e_floor = vHv // vv_m
        r_vec = Hv - e_floor * v_obj
        b2_q = Q(int(np.sum(m_obj * r_vec * r_vec)), vv_m * (P_W * P_W))
        assert b2_q < Q(1, 10**50), f"{cls_name} {lbl} residual b2={float(b2_q)} >= 10^-50"
        if b2_q > max_b2:
            max_b2 = b2_q

        Rv = exact_matvec_csr(R_op, v_obj)
        r_spin = Rv - EXPECTED_R_MAP[lbl] * v_obj
        s2_res_q = Q(int(np.sum(m_obj * r_spin * r_spin)), vv_m)
        assert s2_res_q < Q(1, 10**50), f"{cls_name} {lbl} spin impurity {float(s2_res_q)}"
        if s2_res_q > max_s2_res:
            max_s2_res = s2_res_q

        # Spectral gap lower bound C_N(p) - e_q proved by B_aux vertex inertia check!
        C_N_q = uniform_cut(N, u_q, w_q, h_q, j_q)
        gap_q = C_N_q - e_q
        assert gap_q > Q(1, 100), f"{cls_name} {lbl} gap <= 0.01"
        t_err_q = b2_q / gap_q
        e_hi.append(e_q)
        e_lo.append(e_q - t_err_q)

        if idx == 0:
            O_diag = (4 + di[0]).astype(object)
            vOv = int(np.sum(m_obj * v_obj * (O_diag * v_obj)))
            Np_est = Q(vOv, vv_m)
            O1v = (3 + di[0]).astype(object) * v_obj
            sh2_q = Q(int(np.sum(m_obj * O1v * O1v)), vv_m)
            assert sh2_q <= Q(81, 100)  # ||(O-I)v|| <= 0.9
            assert 400 * b2_q <= gap_q * gap_q  # sin(theta) <= 0.05
            b_hi_q = Q(ceil_isqrt(b2_q.numerator), isqrt(b2_q.denominator))
            assert 20 * b_hi_q <= gap_q
            dNp_q = 2 * b_hi_q / gap_q
            np_interval = (Np_est - dNp_q, Np_est + dNp_q)

    # Verify ordering of 6 lowest n=4 states: a < b < c < d <= d < f strictly over intervals!
    assert e_hi[0] < e_lo[1] < e_hi[1] < e_lo[2] < e_hi[2] < e_lo[3] <= e_hi[3] < e_lo[4]
    assert e_lo[1] - e_hi[0] >= Q("0.05")
    e6_lo = [e_lo[k] for k in (0, 1, 2, 3, 3, 4)]
    e6_hi = [e_hi[k] for k in (0, 1, 2, 3, 3, 4)]

    # Interval OLS checks across [e6_lo, e6_hi]:
    _, pinv, c1, c2, _, _ = exact_ols_weights()
    M_ols, _, _, _, _, _ = exact_ols_weights()

    def lin_interval(coeffs):
        lo = sum((c * e6_lo[i] if c >= 0 else c * e6_hi[i]) for i, c in enumerate(coeffs))
        hi = sum((c * e6_hi[i] if c >= 0 else c * e6_lo[i]) for i, c in enumerate(coeffs))
        return lo, hi

    o1_lo, o1_hi = lin_interval(c1)
    o2_lo, o2_hi = lin_interval(c2)
    assert Q("291.99") <= o1_lo and o1_hi <= Q("292.01"), f"{cls_name} o1 out of range"
    assert Q("313.99") <= o2_lo and o2_hi <= Q("314.01"), f"{cls_name} o2 out of range"

    # Rigorous RMS^2 upper bound using midpoint e6_mid + interval triangle inequality
    e6_mid = [(e6_lo[i] + e6_hi[i]) / 2 for i in range(6)]
    e_rad = [(e6_hi[i] - e6_lo[i]) / 2 for i in range(6)]
    e_rel = [e6_mid[i] - e6_mid[0] for i in range(6)]
    fit_c = [sum(pinv[r][k] * e_rel[k] for k in range(6)) for r in range(4)]
    res6 = [e_rel[i] - sum(M_ols[i][r] * fit_c[r] for r in range(4)) for i in range(6)]
    # Orthogonal projection cannot increase L2 norm: ||r(e)||_2 <= ||r(e_mid)||_2 + ||delta e||_2
    rms2_mid = sum(r * r for r in res6) / 6
    delta_rms = sum(e_rad[i] * e_rad[i] for i in range(6))
    # (sqrt(rms2_mid) + sqrt(delta_rms/6))^2 <= 2*rms2_mid? Tight bound via Cauchy: sqrt(rms2_mid) <= 0.0005 - pad
    # Since delta_rms < 10^-100, (0.0005 - sqrt(delta_rms))^2 > rms2_mid iff:
    assert rms2_mid < Q(24, 100000000) and delta_rms < Q(1, 10**90)  # strictly < 0.0005^2 = 25e-8

    # E_5(5/2) upper/lower on (5,0) sectors proves E_5(5/2) > E_5(1/2), E_5(3/2) + 0.0055 (in fact > C_5 + 0.8 eV)
    # Vertex inertia ALREADY proved E_5(5/2) >= C_5; check C_5 - e_hi[6] > 0.0055 and C_5 - e_hi[7] > 0.0055!
    C5_q = uniform_cut(5, u_q, w_q, h_q, j_q)
    assert C5_q - e_hi[6] > Q("0.0055") and C5_q - e_hi[7] > Q("0.0055")

    if cls_name == "A":
        gap_lo = (e_lo[5] + e_lo[6] - 2 * e_hi[0]) * 1000
        gap_hi = (e_hi[5] + e_hi[6] - 2 * e_lo[0]) * 1000
        assert Q(2390) <= gap_lo and gap_hi <= Q(2410)
        assert e_lo[7] - e_hi[6] >= Q("0.0055")
    else:
        gap_lo = (e_lo[5] + e_lo[7] - 2 * e_hi[0]) * 1000
        gap_hi = (e_hi[5] + e_hi[7] - 2 * e_lo[0]) * 1000
        assert Q(2390) <= gap_lo and gap_hi <= Q(2410)
        assert e_lo[6] - e_hi[7] >= Q("0.0055")

    return np_interval, max_b2, max_s2_res


_V_CACHE = {}
_L_CACHE = {}


def _init_vertex_worker(verts_dict, cuts_dict, lifts_dict):
    global _V_CACHE
    _V_CACHE = {
        "verts": verts_dict,
        "cuts": cuts_dict,
        "lifts": lifts_dict,
        "blocks": {},
        "b40": build_orbit_block(4, 0, True, 1, 1, -1, None),
    }


def _check_vertex_sector_task(task):
    dom_name, s = task
    lbl, N, nu, nd, ugd, cx, cy, cd, csf, mult, pen, mn = s
    key = (nu, nd, ugd, cx, cy, cd, csf)
    if key not in _V_CACHE["blocks"]:
        _V_CACHE["blocks"][key] = build_orbit_block(*key)
    blk = _V_CACHE["blocks"][key]
    rec = _V_CACHE["lifts"][dom_name][lbl]
    if mn == 0:
        assert rec is None
        ls, lv, lmu = None, None, 0
    else:
        assert rec is not None
        ls = np.array(rec["supp"], dtype=np.int64)
        lv = np.array(rec["vecs"], dtype=np.int64)
        assert lv.ndim == 2 and lv.shape == (len(ls), mn)
        lmu = int(rec["mu_P"])
        assert lmu > 0
    P = 10**6
    verts = _V_CACHE["verts"][dom_name]
    cuts = _V_CACHE["cuts"][dom_name]
    cnt = 0
    for vi, vert in enumerate(verts):
        pP = np.array([int(x * P) for x in vert], dtype=np.int64)
        CP = int(cuts[N][vi] * P)
        A = 1000 * blk["T_sym"] + (pen * P * blk["R_sym"] if pen else 0) + sp.diags(blk["m"] * ((pP @ blk["di"]) - CP), format="csr")
        neg = exact_inertia_upper_bound(A, P, ls, lv, lmu)
        assert neg == 0, f"{dom_name} {lbl} vertex {vi} failed: neg={neg}"
        cnt += 1
    return cnt


def _check_b40_task(dom_name):
    P = 10**6
    b_40 = _V_CACHE["b40"]
    verts = _V_CACHE["verts"][dom_name]
    cuts = _V_CACHE["cuts"][dom_name]
    cnt = 0
    for vi, vert in enumerate(verts):
        pP = np.array([int(x * P) for x in vert], dtype=np.int64)
        CP = int((cuts[4][vi] - 12) * P)
        A = 1000 * b_40["T_sym"] + sp.diags(b_40["m"] * ((pP @ b_40["di"]) - CP), format="csr")
        assert exact_inertia_upper_bound(A, P) == 0, f"{dom_name} n4_40_B2 below C4-12 at {vi}"
        cnt += 1
    return cnt


def verify_vertex_lifts(bundle, workers=1):
    """Replay ALL 16x28=448 D0_hat + 448 B_aux + 32 S=2 zero-float exact Bareiss inertia checks."""
    all_sects = list(COMPLETE_SPECTRUM_SECTORS) + list(SPIN_AUX_SECTORS)
    b_c = bundle["b_aux"]["c"]
    b_r = bundle["b_aux"]["r"]
    b_min = [b_c[k] - b_r[k] for k in range(4)]
    b_max = [b_c[k] + b_r[k] for k in range(4)]
    b_verts = [
        phys_from_aux(
            Q(b_min[0] if (m & 1) == 0 else b_max[0], 10000),
            Q(b_min[1] if (m & 2) == 0 else b_max[1], 10000),
            Q(b_min[2] if (m & 4) == 0 else b_max[2], 10000),
            Q(b_min[3] if (m & 8) == 0 else b_max[3], 10000),
        )
        for m in range(16)
    ]
    b_cuts = {
        N: [
            uniform_cut(
                N,
                Q(b_min[0] if (m & 1) == 0 else b_max[0], 10000),
                Q(b_min[1] if (m & 2) == 0 else b_max[1], 10000),
                Q(b_min[2] if (m & 4) == 0 else b_max[2], 10000),
                Q(b_min[3] if (m & 8) == 0 else b_max[3], 10000),
            )
            for m in range(16)
        ]
        for N in (3, 4, 5)
    }
    d0_verts = d0_hat_vertices()
    d0_cuts = {N: [d0_hat_cut(N, *v) for v in d0_verts] for N in (3, 4, 5)}

    verts_dict = {"D0_hat": d0_verts, "B_aux": b_verts}
    cuts_dict = {"D0_hat": d0_cuts, "B_aux": b_cuts}
    lifts_dict = bundle["vertex_lifts"]
    tasks = [(dom_name, s) for dom_name in ("D0_hat", "B_aux") for s in all_sects]
    t0 = time.time()
    if workers <= 1:
        _init_vertex_worker(verts_dict, cuts_dict, lifts_dict)
        tot_checks = sum(_check_vertex_sector_task(t) for t in tasks)
        tot_checks += sum(_check_b40_task(d) for d in ("D0_hat", "B_aux"))
    else:
        # Run largest n5_E sectors first so parallel tail balances cleanly:
        tasks_sorted = sorted(tasks, key=lambda t: t[1][1] == 5, reverse=True)
        with Pool(processes=workers, initializer=_init_vertex_worker, initargs=(verts_dict, cuts_dict, lifts_dict)) as pool:
            tot_checks = sum(pool.map(_check_vertex_sector_task, tasks_sorted, chunksize=1))
            tot_checks += sum(pool.map(_check_b40_task, ["D0_hat", "B_aux"]))
    print(f"[4/6] Vertex-lift exact Bareiss inertia ({tot_checks} checks across D0_hat + B_aux + S=2 separation) verified zero-float ({time.time()-t0:.2f}s).")


def _reconstruct_leaf_rows_and_verify(blocks, leaf, use_d0, np_a_min_F, np_b_max_F):
    """Exact zero-float replay of one cover leaf (Stage 1 or Stage 2)."""
    c_int, r_int = leaf["c"], leaf["r"]
    d_rows = domain_rows(c_int, r_int)
    mode = leaf["mode"]

    if mode == "empty":
        assert check_exact_dual_cert(d_rows, leaf["lam"], None), f"Empty leaf dual failed on c={c_int} r={r_int}"
        return "code0_empty"

    assert mode in ("n4_only", "all_feas", "all_obs")
    idx_list = [0, 1, 2, 3, 4] if mode == "n4_only" else list(range(8))
    degs = leaf["degs"]
    assert len(degs) == len(idx_list)
    with_obs = (mode == "all_obs")

    _, _, c_frac, r_frac = box_params_P(c_int, r_int)
    cuts = {N: box_cut_F(N, c_frac, r_frac, use_d0=use_d0) for N in (3, 4, 5)}

    e_polys = [None] * 8
    err_lo = [0] * 8
    err_hi = [0] * 8
    o_lo, o_hi = None, None

    for idx in idx_list:
        st = ACTIVE_STATES[idx]
        N, pen = st[1], st[10]
        dw, de = degs[idx]
        do_obs = with_obs and (idx == 0)
        W = build_taylor_trial(
            blocks[st[0]], pen, c_int, r_int, deg=dw,
            v_scale=(10**12 if do_obs else None),
            cg_rtol=(1e-10 if do_obs else 1e-7),
        )
        res = certify_poly_block(
            blocks[st[0]], pen, c_int, r_int, W, deg_W=dw, deg_e=de,
            compute_obs=do_obs, r_mult=(10**4 if do_obs else 1),
        )
        e_p = res["e_poly_F"]
        rem = res["rem_rq_F"]
        b2 = res["b_F2_bound"]

        _, e_hi5 = poly_affine_bounds(e_p, extra_lo=rem, extra_hi=rem)
        gap_lin = [cuts[N][k] - e_hi5[k] for k in range(5)]
        min_gap = min_box_val(gap_lin)
        assert min_gap > 0, f"Leaf c={c_int} r={r_int} idx={idx} gap<=0"
        temple_err = ceil_div(b2, min_gap)
        e_polys[idx] = e_p
        err_hi[idx] = rem
        err_lo[idx] = rem + temple_err

        if do_obs:
            obs = res["obs"]
            assert obs["norm_o1_ok"]
            assert 400 * b2 <= min_gap * min_gap
            b_F = ceil_isqrt(b2)
            obs_err_F = ceil_div(2 * b_F * F_SCALE, min_gap)
            o_lo, o_hi = poly_affine_bounds(obs["o_poly_F"], extra_lo=obs["rem_po_F"] + obs_err_F, extra_hi=obs["rem_po_F"] + obs_err_F)

    perms = valid_n4_orderings(e_polys, err_lo, err_hi)
    cert_map = {tuple(c["p5"]): c for c in leaf["certs"]}
    for p5, p6 in perms:
        assert p5 in cert_map, f"Missing valid ordering {p5} on leaf c={c_int} r={r_int}"
        c = cert_map[p5]
        r4 = d_rows + n4_ols_rows(e_polys, err_lo, err_hi, p5, p6)
        if "lam" in c:
            code = c["code"]
            if code == "code3":
                assert (p5[0] not in (0, 2)) or c["lam"] is not None
            else:
                assert code == "code45"
            assert check_exact_dual_cert(r4, c["lam"], None), f"Dual {code} failed on c={c_int} r={r_int} {p5}"
        else:
            assert mode in ("all_feas", "all_obs")
            for cls_name in ("A", "B"):
                code_c = c[f"code_{cls_name}"]
                lam_c = c[f"lam_{cls_name}"]
                r_cls = r4 + n35_rows(e_polys, err_lo, err_hi, mode=cls_name, gs_idx=p5[0])
                if code_c == "code1_67":
                    assert check_exact_dual_cert(r_cls, lam_c, None), f"Dual code1_67_{cls_name} failed on {c_int}"
                elif code_c == "code8_Np":
                    assert with_obs and p5[0] == 0
                    obs_row = ("np_A_cut", leq_row(o_lo, np_a_min_F)) if cls_name == "A" else ("np_B_cut", geq_row(o_hi, np_b_max_F))
                    assert check_exact_dual_cert(r_cls + [obs_row], lam_c, None), f"Dual code8_{cls_name} failed on {c_int}"
                else:
                    raise AssertionError(f"Unknown reason code {code_c}")
    return mode


def _init_leaf_worker(np_a_min_F, np_b_max_F):
    global _L_CACHE
    _L_CACHE = {
        "blocks": {
            st[0]: build_orbit_block(st[2], st[3], st[4], st[5], st[6], st[7], st[8])
            for st in ACTIVE_STATES
        },
        "np_a_min_F": np_a_min_F,
        "np_b_max_F": np_b_max_F,
    }


def _leaf_task(item):
    leaf, use_d0 = item
    return _reconstruct_leaf_rows_and_verify(
        _L_CACHE["blocks"], leaf, use_d0, _L_CACHE["np_a_min_F"], _L_CACHE["np_b_max_F"]
    )


def verify_all_leaves(blocks, bundle, workers=1):
    np_a_min_q = Q(int(bundle["np_a_min_frac"][0]), int(bundle["np_a_min_frac"][1]))
    np_b_max_q = Q(int(bundle["np_b_max_frac"][0]), int(bundle["np_b_max_frac"][1]))
    delta_lo_q = Q(int(bundle["delta_lo_frac"][0]), int(bundle["delta_lo_frac"][1]))
    assert np_a_min_q - np_b_max_q == delta_lo_q
    np_a_min_F = int(np_a_min_q * F_SCALE)
    np_b_max_F = int(np_b_max_q * F_SCALE)

    t0 = time.time()
    s1_stats = {}
    s2_stats = {}
    if workers <= 1:
        for leaf in bundle["stage1"]["leaves"]:
            m = _reconstruct_leaf_rows_and_verify(blocks, leaf, True, None, None)
            s1_stats[m] = s1_stats.get(m, 0) + 1
        t1 = time.time()
        for leaf in bundle["stage2"]["leaves"]:
            m = _reconstruct_leaf_rows_and_verify(blocks, leaf, False, np_a_min_F, np_b_max_F)
            s2_stats[m] = s2_stats.get(m, 0) + 1
        t2 = time.time()
    else:
        with Pool(processes=workers, initializer=_init_leaf_worker, initargs=(np_a_min_F, np_b_max_F)) as pool:
            for m in pool.map(_leaf_task, [(lf, True) for lf in bundle["stage1"]["leaves"]], chunksize=4):
                s1_stats[m] = s1_stats.get(m, 0) + 1
            t1 = time.time()
            for m in pool.map(_leaf_task, [(lf, False) for lf in bundle["stage2"]["leaves"]], chunksize=4):
                s2_stats[m] = s2_stats.get(m, 0) + 1
            t2 = time.time()
    print(f"[5/6] Zero-float leaf replay verified: Stage1={s1_stats} ({t1-t0:.2f}s), Stage2={s2_stats} ({t2-t1:.2f}s)")
    return delta_lo_q, np_a_min_F, np_b_max_F


def run_adversarial_controls(blocks, witnesses, bundle, np_a_min_F, np_b_max_F):
    """Run >=9 adversarial negative/mutation controls rejecting bad inputs."""
    controls_passed = 0

    def expect_reject(name, fn):
        nonlocal controls_passed
        try:
            fn()
        except AssertionError:
            controls_passed += 1
            return
        raise RuntimeError(f"Adversarial control FAILED to reject: {name}")

    # Control 1: #3322 falsecode.py exact attack — find leaf containing Witness A and mislabel as code3
    U_A, d_A, Up_A, V_A = (Q(x) for x in witnesses["Class_A_witness"]["params_U_d_Up_V_str"])
    u_A = U_A - 6
    w_A = Up_A
    h_A = (U_A + d_A) - Q("6.08") + w_A / 5 - u_A / 25
    j_A = V_A - Q("0.18") - Q("0.13") * w_A + Q("0.33") * u_A
    aux_A = (u_A, w_A, h_A, j_A)
    lf_witA = next(
        lf for lf in bundle["stage2"]["leaves"]
        if all(Q(lf["c"][k] - lf["r"][k], 10000) <= aux_A[k] <= Q(lf["c"][k] + lf["r"][k], 10000) for k in range(4))
    )
    assert lf_witA["mode"] == "all_obs"
    assert any(c.get("code_A") == "code8_Np" for c in lf_witA["certs"])
    lf_falsecode = json.loads(json.dumps(lf_witA))
    for c in lf_falsecode["certs"]:
        if c.get("code_A") == "code8_Np":
            c["code_A"] = "code1_67"
    expect_reject("Ctrl1_#3322_falsecode_WitnessA_cell", lambda: _reconstruct_leaf_rows_and_verify(blocks, lf_falsecode, False, np_a_min_F, np_b_max_F))
    # Also test swapping Witness-A leaf into a code3 leaf (n4_only mislabel):
    lf_falsecode_n4 = json.loads(json.dumps(lf_witA))
    lf_falsecode_n4["mode"] = "n4_only"
    lf_falsecode_n4["degs"] = lf_falsecode_n4["degs"][:5]
    lf_falsecode_n4["certs"] = [{"p5": lf_falsecode_n4["certs"][0]["p5"], "code": "code3", "lam": [0] * 17}]
    expect_reject("Ctrl1b_#3322_falsecode_WitnessA_as_code3", lambda: _reconstruct_leaf_rows_and_verify(blocks, lf_falsecode_n4, False, np_a_min_F, np_b_max_F))

    # Control 2: Missing permutation ordering tamper
    lf_perm = next(lf for lf in bundle["stage2"]["leaves"] if len(lf.get("certs", [])) >= 1)
    lf_missing_perm = json.loads(json.dumps(lf_perm))
    lf_missing_perm["certs"] = lf_missing_perm["certs"][:-1]
    expect_reject("Ctrl2_missing_ordering_perm", lambda: _reconstruct_leaf_rows_and_verify(blocks, lf_missing_perm, False, np_a_min_F, np_b_max_F))

    # Control 3: Negative / non-integer Farkas dual multiplier tamper
    lf_neg_lam = json.loads(json.dumps(lf_perm))
    c0 = lf_neg_lam["certs"][0]
    if "lam" in c0:
        c0["lam"][0] = -1
    else:
        c0["lam_A"][0] = -1
    expect_reject("Ctrl3_negative_dual_multiplier", lambda: _reconstruct_leaf_rows_and_verify(blocks, lf_neg_lam, False, np_a_min_F, np_b_max_F))

    # Control 4: Missing cell / tiling gap tamper (drop last Stage2 leaf)
    b_gap = json.loads(json.dumps(bundle))
    b_gap["stage2"]["leaves"].pop()
    expect_reject("Ctrl4_tiling_gap_dropped_leaf", lambda: verify_polytope_and_tiling(b_gap))

    # Control 5: Split child boundary tamper by 10^-4
    b_split = json.loads(json.dumps(bundle))
    nd_root = b_split["stage2"]["trees"][0]
    if "L" in nd_root:
        ax = nd_root["ax"]
        nd_root["L"]["r"][ax] -= 1
    else:
        b_split["stage2"]["leaves"][0]["r"][0] -= 1
    expect_reject("Ctrl5_split_boundary_gap", lambda: verify_polytope_and_tiling(b_split))

    # Control 6: Witness B d - 10^-11 boundary violation (< -0.541)
    wB_bad_d = json.loads(json.dumps(witnesses["Class_B_witness"]))
    dB_pert = Q(wB_bad_d["params_U_d_Up_V_str"][1]) - Q(1, 10**11)
    wB_bad_d["params_U_d_Up_V_str"][1] = str(dB_pert)
    expect_reject("Ctrl6_witness_B_d_minus_1e-11", lambda: verify_exact_witness(blocks, wB_bad_d, "B"))

    # Control 7: Witness A d - 10^-11 constraint violation
    wA_bad_d = json.loads(json.dumps(witnesses["Class_A_witness"]))
    dA_pert = Q(wA_bad_d["params_U_d_Up_V_str"][1]) - Q(1, 10**11)
    wA_bad_d["params_U_d_Up_V_str"][1] = str(dA_pert)
    expect_reject("Ctrl7_witness_A_d_minus_1e-11", lambda: verify_exact_witness(blocks, wA_bad_d, "A"))

    # Control 8: Witness B Up + 10^-11 constraint violation
    wB_bad_up = json.loads(json.dumps(witnesses["Class_B_witness"]))
    upB_pert = Q(wB_bad_up["params_U_d_Up_V_str"][2]) + Q(1, 10**11)
    wB_bad_up["params_U_d_Up_V_str"][2] = str(upB_pert)
    expect_reject("Ctrl8_witness_B_Up_plus_1e-11", lambda: verify_exact_witness(blocks, wB_bad_up, "B"))

    # Control 9: Vertex lift inertia sabotage (mu_P = 0 on n4_B2_noR => neg = 2 > 0 in <0.1s!)
    def check_sabotaged_lift():
        s_n4 = next(s for s in COMPLETE_SPECTRUM_SECTORS if s[0] == "n4_B2_noR")
        blk = build_orbit_block(s_n4[2], s_n4[3], s_n4[4], s_n4[5], s_n4[6], s_n4[7], s_n4[8])
        P = 10**6
        b_c = bundle["b_aux"]["c"]
        u = Q(b_c[0], 10000); w = Q(b_c[1], 10000); h = Q(b_c[2], 10000); j = Q(b_c[3], 10000)
        pP = np.array([int(x * P) for x in phys_from_aux(u, w, h, j)], dtype=np.int64)
        CP = int(uniform_cut(4, u, w, h, j) * P)
        A = 1000 * blk["T_sym"] + sp.diags(blk["m"] * ((pP @ blk["di"]) - CP), format="csr")
        neg = exact_inertia_upper_bound(A, P, None, None, 0)
        assert neg == 0

    expect_reject("Ctrl9_un-lifted_n4B2_inertia", check_sabotaged_lift)

    # Control 10: Tampered Np cut margin (inflate np_a_min above Witness A Np!)
    obs_leaves = [lf for lf in bundle["stage2"]["leaves"] if lf["mode"] == "all_obs"]
    assert len(obs_leaves) > 0, "Expected at least one all_obs leaf for Ctrl10"
    lf_obs = json.loads(json.dumps(obs_leaves[0]))
    bad_np_a_min = int(Q("0.80") * F_SCALE)
    expect_reject("Ctrl10_tampered_Np_cut_margin", lambda: _reconstruct_leaf_rows_and_verify(blocks, lf_obs, False, bad_np_a_min, np_b_max_F))

    print(f"[6/6] Adversarial mutation controls: {controls_passed}/11 strictly REJECTED.")


def main():
    parser = argparse.ArgumentParser(description="PC-90233 zero-float standalone verifier")
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    args = parser.parse_args()
    assert args.workers >= 1

    t0 = time.time()
    sub_dir = ROOT / "submission"
    witnesses = json.loads((sub_dir / "witnesses.json").read_text())
    with gzip.open(sub_dir / "cover_cert.json.gz", "rt", encoding="utf-8") as fh:
        bundle = json.load(fh)

    blocks = {
        st[0]: build_orbit_block(st[2], st[3], st[4], st[5], st[6], st[7], st[8])
        for st in ACTIVE_STATES
    }

    verify_model_and_ols()
    verify_polytope_and_tiling(bundle)

    npA_iv, max_b2_A, max_s2_A = verify_exact_witness(blocks, witnesses["Class_A_witness"], "A")
    npB_iv, max_b2_B, max_s2_B = verify_exact_witness(blocks, witnesses["Class_B_witness"], "B")
    delta_hi_exact = npA_iv[1] - npB_iv[0]
    delta_hi_declared = Q(witnesses["delta_hi_str"])
    assert delta_hi_declared >= delta_hi_exact
    print(f"[3/6] Exact 10^-28 witnesses verified (max b^2={float(max(max_b2_A, max_b2_B)):.2e}, spin_res={float(max(max_s2_A, max_s2_B)):.2e}): delta_hi <= {witnesses['delta_hi_str']}")

    verify_vertex_lifts(bundle, workers=args.workers)
    delta_lo_q, np_a_min_F, np_b_max_F = verify_all_leaves(blocks, bundle, workers=args.workers)
    assert delta_lo_q < delta_hi_declared
    width_q = delta_hi_declared - delta_lo_q
    assert width_q <= Q(1, 1000)

    run_adversarial_controls(blocks, witnesses, bundle, np_a_min_F, np_b_max_F)

    dt = time.time() - t0
    print(f"ALL CHECKS PASSED in {dt:.2f}s (workers={args.workers})! Rigorous enclosure: {float(delta_lo_q):.12f} <= delta <= {witnesses['delta_hi_str']} (width = {float(width_q):.3e} <= 0.001)")


if __name__ == "__main__":
    main()
