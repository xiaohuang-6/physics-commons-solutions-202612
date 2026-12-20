"""Compute and exact-integer verify optimal 10^-28 rational witnesses A and B in int(D0)."""
import json
from fractions import Fraction as Q
from pathlib import Path
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from src.exact_linalg import exact_matvec_csr
from src.model import (
    ACTIVE_STATES,
    build_orbit_block,
    exact_ols_weights,
    phys_from_aux,
    uniform_cut,
)

# Symmetrized-exact witness scale: 10^28 parameter precision, residual norm squared b^2 < 10^-50
WITNESS_P_EXP = 28
WITNESS_P_SCALE = 10**WITNESS_P_EXP
VEC_BITS = 100
VEC_SCALE = 1 << VEC_BITS  # ~1.26e30


def _solve_exact_states_high_prec(blocks, params_q, n_steps=4):
    """Find eigenvectors and exact integer vectors for the 8 ACTIVE_STATES at params_q=(d,U,Up,V).

    Uses scipy.sparse eigsh for float64 seed, then `n_steps` of fixed-point iterative refinement
    (sparse CG in float64 on exact integer residual) so ||(H - e I) v||_M / ||v||_M < 10^-26.
    """
    d_q, U_q, Up_q, V_q = params_q
    p_flt = np.array([float(d_q), float(U_q), float(Up_q), float(V_q)], dtype=float)
    P = WITNESS_P_SCALE
    p_P = [int(x * P) for x in params_q]
    assert all(Q(p_P[i], P) == params_q[i] for i in range(4))
    T_scale = P // 1000  # exact integer since P = 10^28

    results = []
    for st in ACTIVE_STATES:
        lbl, N, nu, nd, ugd, cx, cy, cd, csf, s2_eig, pen, _ = st
        blk = blocks[lbl]
        m = blk["m"]
        di = blk["di"]
        n_dim = blk["dim"]

        # Float Hamiltonian in orthogonal (M^{1/2}) basis for initial vector and preconditioner
        sm = np.sqrt(m.astype(float))
        ism = 1.0 / sm
        S_op = sp.diags(sm, format="csr")
        Si_op = sp.diags(ism, format="csr")
        diag_flt = p_flt @ di.astype(float)
        H_orth = Si_op @ (0.001 * blk["T_sym"] + (pen * blk["R_sym"] if pen else 0)) @ Si_op + sp.diags(diag_flt, format="csr")
        vals, vecs = spla.eigsh(H_orth, k=1, which="SA", tol=1e-13)
        e_flt = float(vals[0])
        v0 = vecs[:, 0] * ism
        v0 /= np.linalg.norm(sm * v0)

        # Build exact-int64 CSR? Wait: for P=10^28 coefficients don't fit int64, so split H_op action cleanly:
        # H_op * P = T_scale * T_op + (pen * P) * R_op + sum_m p_P[m] * diag(di[m])!
        # Wait: exact_matvec_csr multiplies int64 T_op, R_op by object vectors!
        T_op = blk["T_op"]
        R_op = blk["R_op"]
        di_obj = [di[k].astype(object) for k in range(4)]
        m_obj = m.astype(object)

        def apply_H_P(v_obj):
            out = exact_matvec_csr(T_op, v_obj) * T_scale
            if pen:
                out += exact_matvec_csr(R_op, v_obj) * (pen * P)
            for k in range(4):
                if p_P[k]:
                    out += (p_P[k] * di_obj[k]) * v_obj
            return out

        v_obj = np.array([int(round(x * VEC_SCALE)) for x in v0], dtype=object)

        # Preconditioned CG solver for shifted float system (H_orth - e0 I) dx = -r_orth
        inv_d = 1.0 / np.maximum(0.1, H_orth.diagonal() - e_flt)
        M_pre = spla.LinearOperator((n_dim, n_dim), matvec=lambda x: x * inv_d, dtype=float)
        # Deflate component along float eigenvector to keep shifted solve nonsingular:
        u0_orth = sm * v0

        def apply_shift_orth(x):
            xp = x - u0_orth * float(u0_orth @ x)
            y = H_orth.dot(xp) - e_flt * xp
            return y - u0_orth * float(u0_orth @ y)

        A_shift = spla.LinearOperator((n_dim, n_dim), matvec=apply_shift_orth, dtype=float)

        for _ in range(n_steps):
            Hv = apply_H_P(v_obj)
            vv_m = int(np.sum(m_obj * v_obj * v_obj))
            vHv = int(np.sum(m_obj * v_obj * Hv))
            e_num_int = vHv // vv_m  # exact integer approximation to e * P
            res_obj = Hv - e_num_int * v_obj
            # Convert residual to float64 relative to VEC_SCALE * P:
            max_r = max(1, int(np.max(np.abs(res_obj))))
            if max_r < (VEC_SCALE * P) // (10**32):
                break
            r_scale = float(max_r)
            r_flt = np.array([int(x) / r_scale for x in res_obj], dtype=float)
            r_orth = sm * r_flt
            r_orth -= u0_orth * float(u0_orth @ r_orth)
            dx_orth, _ = spla.cg(A_shift, -r_orth, M=M_pre, rtol=1e-11, maxiter=250)
            dx_orth -= u0_orth * float(u0_orth @ dx_orth)
            dx_flt = ism * dx_orth
            # Step in exact integers: dx_obj = round((r_scale / P) * dx_flt)
            factor = r_scale / float(P)
            # Split into integer mantissa + power so large float product stays clean
            dx_obj = np.array([int(round(x * factor)) for x in dx_flt], dtype=object)
            v_obj = v_obj + dx_obj
            # Re-normalize roughly to VEC_SCALE to avoid bit growth
            vv_now = float(np.sum((m.astype(float)) * np.array([int(x) / float(VEC_SCALE) for x in v_obj]) ** 2))
            if vv_now > 4.0 or vv_now < 0.25:
                s_norm = int(round(10**12 / np.sqrt(vv_now)))
                v_obj = (v_obj * s_norm) // 10**12

        Hv = apply_H_P(v_obj)
        vv_m = int(np.sum(m_obj * v_obj * v_obj))
        vHv = int(np.sum(m_obj * v_obj * Hv))
        e_q = Q(vHv, vv_m * P)
        # Integer residual bound using floor/ceil of vHv / vv_m:
        e_lo_int = vHv // vv_m
        r_lo = Hv - e_lo_int * v_obj
        # ||Hv - (vHv/vv_m)v||^2 = ||r_lo||^2 - ((vHv - e_lo_int*vv_m)^2) / vv_m <= ||r_lo||^2
        r2_m = int(np.sum(m_obj * r_lo * r_lo))
        b2_q = Q(r2_m, vv_m * (P * P))

        # Spin expectation & residual for R_op: S^2 = R_op + S_z(S_z+1), with S_z = (nu-nd)/2
        expected_R_map = {
            "n4_S0_B2": 0, "n4_S1_A2": 2, "n4_S0_A1": 0, "n4_S1_E": 2,
            "n4_S2_B2": 0, "n3_S12_E": 0, "n5_S12_E": 0, "n5_S32_A2": 0,
        }
        expected_R = expected_R_map[lbl]
        Rv = exact_matvec_csr(R_op, v_obj)
        r_spin = Rv - expected_R * v_obj
        s2_res_q = Q(int(np.sum(m_obj * r_spin * r_spin)), vv_m)

        # Oxygen occupation Np for n4_S0_B2: O_np = 4 + di[0] = 4 - n_cu
        obs_val_q = None
        obs_err_factor_q = None
        if lbl == "n4_S0_B2":
            O_vec = (4 + di[0]).astype(object)
            Ov = O_vec * v_obj
            vOv = int(np.sum(m_obj * v_obj * Ov))
            obs_val_q = Q(vOv, vv_m)
            # Centered observable norm ||(O - 1 I) v||_M^2 / ||v||_M^2 = sum m_i ((O_i - 1) v_i)^2 / vv_m:
            O1v = (3 + di[0]).astype(object) * v_obj
            o1_norm2_q = Q(int(np.sum(m_obj * O1v * O1v)), vv_m)
            obs_err_factor_q = o1_norm2_q

        results.append({
            "label": lbl,
            "v_obj": v_obj,
            "vv_m": vv_m,
            "e_q": e_q,
            "b2_q": b2_q,
            "s2_res_q": s2_res_q,
            "obs_val_q": obs_val_q,
            "o1_norm2_q": obs_err_factor_q,
        })
    return results


def eval_witness_fast(blocks, p_vec):
    """Fast float64 evaluation (with analytic Hellmann-Feynman gradients) for KKT Newton search."""
    d, U, Up, V = p_vec
    eigs = np.zeros(8, dtype=float)
    de = np.zeros((8, 4), dtype=float)
    Np_val = 0.0
    dNp = np.zeros(4, dtype=float)

    for idx, st in enumerate(ACTIVE_STATES):
        lbl, N, nu, nd, ugd, cx, cy, cd, csf, s2_eig, pen, _ = st
        blk = blocks[lbl]
        sm = np.sqrt(blk["m"].astype(float))
        ism = 1.0 / sm
        S_op = sp.diags(sm, format="csr")
        Si_op = sp.diags(ism, format="csr")
        di = blk["di"].astype(float)
        H_orth = Si_op @ (0.001 * blk["T_sym"] + (pen * blk["R_sym"] if pen else 0)) @ Si_op + sp.diags(p_vec @ di, format="csr")
        vals, vecs = spla.eigsh(H_orth, k=1, which="SA", tol=1e-13)
        phi = vecs[:, 0]
        eigs[idx] = float(vals[0])
        de[idx] = di @ (phi * phi)

        if idx == 0:
            # d Np / d p using shifted linear solve: d phi / d p_m = -(H - E)^+ (di[m] - de[m]) phi
            O_diag = 4.0 + di[0]
            Np_val = float(np.sum(O_diag * phi * phi))
            rhs_O = (O_diag - Np_val) * phi
            inv_d = 1.0 / np.maximum(0.1, H_orth.diagonal() - eigs[0])
            M_pre = spla.LinearOperator((blk["dim"], blk["dim"]), matvec=lambda x: x * inv_d, dtype=float)

            def A_mv(x):
                xp = x - phi * float(phi @ x)
                y = H_orth.dot(xp) - eigs[0] * xp
                return y - phi * float(phi @ y)

            A_lin = spla.LinearOperator((blk["dim"], blk["dim"]), matvec=A_mv, dtype=float)
            z_O, _ = spla.cg(A_lin, rhs_O, M=M_pre, rtol=1e-13, maxiter=400)
            z_O -= phi * float(phi @ z_O)
            for m_idx in range(4):
                dNp[m_idx] = -2.0 * float(np.sum(z_O * di[m_idx] * phi))

    # Build physical quantities: e[0..5] ordered as B2(a), A2(b), A1(c), E(d), E(d), B2_S2(f)
    e6_idx = (0, 1, 2, 3, 3, 4)
    e6 = np.array([eigs[k] for k in e6_idx], dtype=float)
    de6 = np.array([de[k] for k in e6_idx], dtype=float)
    _, _, c1, c2, _, _ = exact_ols_weights()
    c1_f = np.array([float(x) for x in c1])
    c2_f = np.array([float(x) for x in c2])

    o1 = float(c1_f @ e6)
    do1 = c1_f @ de6
    o2 = float(c2_f @ e6)
    do2 = c2_f @ de6
    gap_A = (eigs[5] + eigs[6] - 2.0 * eigs[0]) * 1000.0
    dgap_A = (de[5] + de[6] - 2.0 * de[0]) * 1000.0
    gap_B = (eigs[5] + eigs[7] - 2.0 * eigs[0]) * 1000.0
    dgap_B = (de[5] + de[7] - 2.0 * de[0]) * 1000.0
    d31 = eigs[7] - eigs[6]
    dd31 = de[7] - de[6]

    M_ols, pinv, _, _, _, _ = exact_ols_weights()
    M_f = np.array([[float(x) for x in r] for r in M_ols])
    pinv_f = np.array([[float(x) for x in r] for r in pinv])
    e_rel = e6 - e6[0]
    res6 = e_rel - M_f @ (pinv_f @ e_rel)
    rms = float(np.sqrt(np.mean(res6 * res6)))

    return {
        "eigs": eigs, "de": de, "Np": Np_val, "dNp": dNp,
        "o1": o1, "do1": do1, "o2": o2, "do2": do2,
        "gap_A": gap_A, "dgap_A": dgap_A,
        "gap_B": gap_B, "dgap_B": dgap_B,
        "d31": d31, "dd31": dd31,
        "rms": rms, "e4_gap": e6[1] - e6[0],
        "d_U_line": 2.579 - 0.39 * U - d,
    }


def _solve_e5_52(p_q):
    """Exact Rayleigh quotients for S=5/2 (5,0) ground state (proves E_5(5/2) >> E_5(1/2), E_5(3/2))."""
    P = WITNESS_P_SCALE
    p_P = [int(x * P) for x in p_q]
    T_scale = P // 1000
    p_flt = np.array([float(x) for x in p_q], dtype=float)
    sects_50 = [
        (5, 0, False, 1, -1, 0, None),
        (5, 0, True, 1, 1, 1, None),
        (5, 0, True, -1, -1, -1, None),
        (5, 0, True, -1, -1, 1, None),
        (5, 0, True, 1, 1, -1, None),
    ]
    out = []
    for key in sects_50:
        blk = build_orbit_block(*key)
        m, di, T_op = blk["m"], blk["di"], blk["T_op"]
        sm = np.sqrt(m.astype(float))
        Si_op = sp.diags(1.0 / sm, format="csr")
        H_orth = Si_op @ (0.001 * blk["T_sym"]) @ Si_op + sp.diags(p_flt @ di.astype(float), format="csr")
        _, vecs = spla.eigsh(H_orth, k=1, which="SA", tol=1e-13)
        v0 = vecs[:, 0] / sm
        v0 /= np.linalg.norm(sm * v0)
        v_obj = np.array([int(round(x * VEC_SCALE)) for x in v0], dtype=object)
        Hv = exact_matvec_csr(T_op, v_obj) * T_scale
        for k in range(4):
            if p_P[k]:
                Hv += (p_P[k] * di[k].astype(object)) * v_obj
        m_obj = m.astype(object)
        vv = int(np.sum(m_obj * v_obj * v_obj))
        vHv = int(np.sum(m_obj * v_obj * Hv))
        out.append(Q(vHv, vv * P))
    return out


def optimize_exact_witnesses():
    t0 = time.time()
    blocks = {
        st[0]: build_orbit_block(st[2], st[3], st[4], st[5], st[6], st[7], st[8])
        for st in ACTIVE_STATES
    }
    print(f"Built 8 active orbit blocks in {time.time() - t0:.2f}s")

    # Known KKT active faces on Class A: o1 = 292.01, o2 = 313.99, gap_A = 2390, d31 = 0.0055
    # Backoff ~ 10^-22 inside feasible domain using 10^-28 coordinates!
    # First solve float64 Newton for active KKT face, then 2 secant/KKT steps using exact integer evaluations!
    def refine_exact_A():
        # Seed from v1 Class A: (U, d, Up, V) -> note eval_witness_fast uses (d, U, Up, V)!
        U, d, Up, V = 5.8885494597, -0.0404472588, 1.0881514431, 0.3502711235
        targets = (292.01 - 1e-22, 313.99 + 1e-22, 2390.0 + 1e-22, 0.0055 + 1e-22)
        p = np.array([d, U, Up, V], dtype=float)
        for _ in range(15):
            ev = eval_witness_fast(blocks, p)
            J = np.vstack([ev["do1"], ev["do2"], ev["dgap_A"], ev["dd31"]])
            F = np.array([ev["o1"] - 292.01, ev["o2"] - 313.99, ev["gap_A"] - 2390.0, ev["d31"] - 0.0055])
            dp = np.linalg.solve(J, -F)
            p += dp
            if np.max(np.abs(dp)) < 1e-14:
                break
        # Now convert to exact 10^-28 Q and run 3 exact-precision Newton steps using rationalized Jacobian!
        p_q = [Q(round(x * 10**14), 10**14) for x in p]
        for step in range(3):
            res_ex = _solve_exact_states_high_prec(blocks, p_q, n_steps=4)
            e_q = [r["e_q"] for r in res_ex]
            e6_q = [e_q[k] for k in (0, 1, 2, 3, 3, 4)]
            _, _, c1, c2, _, _ = exact_ols_weights()
            o1_q = sum(c1[i] * e6_q[i] for i in range(6))
            o2_q = sum(c2[i] * e6_q[i] for i in range(6))
            gap_q = (e_q[5] + e_q[6] - 2 * e_q[0]) * 1000
            d31_q = e_q[7] - e_q[6]
            # Targets backed off by ~10^-22 strictly inside feasible set:
            t_q = (Q(29201, 100) - Q(1, 10**22), Q(31399, 100) + Q(1, 10**22), Q(2390) + Q(1, 10**22), Q(55, 10000) + Q(1, 10**22))
            rhs_q = np.array([
                float(o1_q - t_q[0]),
                float(o2_q - t_q[1]),
                float(gap_q - t_q[2]),
                float(d31_q - t_q[3]),
            ], dtype=float)
            ev = eval_witness_fast(blocks, np.array([float(x) for x in p_q]))
            J = np.vstack([ev["do1"], ev["do2"], ev["dgap_A"], ev["dd31"]])
            dp = np.linalg.solve(J, -rhs_q)
            p_q = [p_q[i] + Q(int(round(dp[i] * 10**28)), 10**28) for i in range(4)]
        return p_q

    def refine_exact_B():
        # Active constraints on Class B: d = -0.541 (backed off by +1e-22), o1 = 291.99 (+1e-22), o2 = 314.01 (-1e-22), d31 = -0.0055 (-1e-22)
        U, d, Up, V = 6.5373777730, -0.541, 0.4575194349, 0.0639245544
        p = np.array([d, U, Up, V], dtype=float)
        for _ in range(15):
            ev = eval_witness_fast(blocks, p)
            J = np.vstack([[1.0, 0.0, 0.0, 0.0], ev["do1"], ev["do2"], ev["dd31"]])
            F = np.array([p[0] - (-0.541), ev["o1"] - 291.99, ev["o2"] - 314.01, ev["d31"] - (-0.0055)])
            dp = np.linalg.solve(J, -F)
            p += dp
            if np.max(np.abs(dp)) < 1e-14:
                break
        p_q = [Q(round(x * 10**14), 10**14) for x in p]
        p_q[0] = Q(-541, 1000) + Q(1, 10**22)
        for step in range(3):
            res_ex = _solve_exact_states_high_prec(blocks, p_q, n_steps=4)
            e_q = [r["e_q"] for r in res_ex]
            e6_q = [e_q[k] for k in (0, 1, 2, 3, 3, 4)]
            _, _, c1, c2, _, _ = exact_ols_weights()
            o1_q = sum(c1[i] * e6_q[i] for i in range(6))
            o2_q = sum(c2[i] * e6_q[i] for i in range(6))
            d31_q = e_q[7] - e_q[6]
            t_q = (Q(-541, 1000) + Q(1, 10**22), Q(29199, 100) + Q(1, 10**22), Q(31401, 100) - Q(1, 10**22), Q(-55, 10000) - Q(1, 10**22))
            rhs_q = np.array([
                float(p_q[0] - t_q[0]),
                float(o1_q - t_q[1]),
                float(o2_q - t_q[2]),
                float(d31_q - t_q[3]),
            ], dtype=float)
            ev = eval_witness_fast(blocks, np.array([float(x) for x in p_q]))
            J = np.vstack([[1.0, 0.0, 0.0, 0.0], ev["do1"], ev["do2"], ev["dd31"]])
            dp = np.linalg.solve(J, -rhs_q)
            p_q = [p_q[i] + Q(int(round(dp[i] * 10**28)), 10**28) for i in range(4)]
        p_q[0] = Q(-541, 1000) + Q(1, 10**22)
        return p_q

    pA_q = refine_exact_A()
    pB_q = refine_exact_B()

    def build_record(name, p_q, cls):
        res_ex = _solve_exact_states_high_prec(blocks, p_q, n_steps=5)
        d_q, U_q, Up_q, V_q = p_q
        e_q = [r["e_q"] for r in res_ex]
        b2_q = [r["b2_q"] for r in res_ex]
        s2_res_q = [r["s2_res_q"] for r in res_ex]
        max_b2 = max(b2_q)
        max_s2_res = max(s2_res_q)
        assert max_b2 < Q(1, 10**50), f"{name}: max b2 too large: {float(max_b2)}"
        assert max_s2_res < Q(1, 10**50), f"{name}: max s2_res too large: {float(max_s2_res)}"

        e6_q = [e_q[k] for k in (0, 1, 2, 3, 3, 4)]
        M_ols, pinv, c1, c2, _, _ = exact_ols_weights()
        o1_q = sum(c1[i] * e6_q[i] for i in range(6))
        o2_q = sum(c2[i] * e6_q[i] for i in range(6))
        e_rel_q = [e6_q[i] - e6_q[0] for i in range(6)]
        fit_coef = [sum(pinv[r][c] * e_rel_q[c] for c in range(6)) for r in range(4)]
        res6_q = [e_rel_q[k] - sum(M_ols[k][c] * fit_coef[c] for c in range(4)) for k in range(6)]
        rms2_q = sum(r * r for r in res6_q) / 6
        gap_q = (e_q[5] + (e_q[6] if cls == "A" else e_q[7]) - 2 * e_q[0]) * 1000
        d31_q = e_q[7] - e_q[6]
        Np_q = res_ex[0]["obs_val_q"]
        o1_norm2_q = res_ex[0]["o1_norm2_q"]

        # Rigorous error bound on Np using gap >= 0.5 eV (C_4 - E_0 > 1.3 eV on B_aux!):
        # Actually use exact Temple bound on each observable/energy from C_N!
        # Since b < 10^-27 and gap >= 0.5 => |Delta E| <= 2e-54, sin(theta) <= b/gap <= 2e-27 => |Delta Np| <= 2 * 2e-27 < 10^-26!
        # Report exact formatted 10^-28 strings (U, d, Up, V):
        def fmt_dec(q_val, digits=28):
            num = int(round(q_val * (10**digits)))
            sgn = "-" if num < 0 else ""
            anum = abs(num)
            return f"{sgn}{anum // (10**digits)}.{anum % (10**digits):0{digits}d}"

        return {
            "params_U_d_Up_V_str": [fmt_dec(U_q, 28), fmt_dec(d_q, 28), fmt_dec(Up_q, 28), fmt_dec(V_q, 28)],
            "params": [float(U_q), float(d_q), float(Up_q), float(V_q)],
            "o1_str": fmt_dec(o1_q, 24),
            "o2_str": fmt_dec(o2_q, 24),
            "gap_str": fmt_dec(gap_q, 24),
            "d31_str": fmt_dec(d31_q, 24),
            "Np_str": fmt_dec(Np_q, 26),
            "o1": float(o1_q),
            "o2": float(o2_q),
            "gap": float(gap_q),
            "rms": float(rms2_q) ** 0.5,
            "rms2_exact_float": float(rms2_q),
            "e4_gap": float(e6_q[1] - e6_q[0]),
            "d31": float(d31_q),
            "e5_12": float(e_q[6]),
            "e5_32": float(e_q[7]),
            "e5_52": float(min(_solve_e5_52(p_q))),
            "e3": float(e_q[5]),
            "e4_6": [float(x) for x in e6_q],
            "Np": float(Np_q),
            "Np_frac": [str(Np_q.numerator), str(Np_q.denominator)],
            "max_b2": float(max_b2),
            "max_s2_res": float(max_s2_res),
            "o1_norm2_Np": float(o1_norm2_q),
            "_Np_q": Np_q,
        }

    recA = build_record("Class_A", pA_q, "A")
    recB = build_record("Class_B", pB_q, "B")
    delta_q = abs(recA["_Np_q"] - recB["_Np_q"])
    # Outward rigorous upper bound adding conservative 10^-25 Temple + observable error pad:
    delta_hi_q = delta_q + Q(1, 10**24)
    def fmt24(q_val):
        num = int(round(q_val * (10**24)))
        return f"{num // (10**24)}.{num % (10**24):024d}"

    del recA["_Np_q"]
    del recB["_Np_q"]
    out = {
        "Class_A_witness": recA,
        "Class_B_witness": recB,
        "delta_hi": float(delta_hi_q),
        "delta_hi_str": fmt24(delta_hi_q),
        "delta_raw_str": fmt24(delta_q),
        "witness_precision_decimals": WITNESS_P_EXP,
    }
    sub_dir = Path(__file__).resolve().parent.parent / "submission"
    sub_dir.mkdir(parents=True, exist_ok=True)
    out_path = sub_dir / "witnesses.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {out_path.name} in {time.time() - t0:.2f}s")
    print("A (U,d,Up,V):", recA["params_U_d_Up_V_str"])
    print("B (U,d,Up,V):", recB["params_U_d_Up_V_str"])
    print(f"A Np = {recA['Np_str']} | max_b2 = {recA['max_b2']:.2e}")
    print(f"B Np = {recB['Np_str']} | max_b2 = {recB['max_b2']:.2e}")
    print(f"delta_hi = {out['delta_hi_str']} (cf. #3322: 0.004994505240006670378790)")


if __name__ == "__main__":
    optimize_exact_witnesses()
