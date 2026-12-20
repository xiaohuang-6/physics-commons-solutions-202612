"""Exact-integer degree-2/3 polynomial Temple & centered observable cell verifier + Taylor builder."""
from itertools import combinations_with_replacement
from math import isqrt
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from fractions import Fraction as Q

from src.exact_linalg import exact_gemm_int64_T, split_int64_limbs
from src.model import ACTIVE_STATES, phys_from_aux, uniform_cut, uniform_cut_d0_aux

P_SCALE = 10**6
V_SCALE = 10**8
F_SCALE = 10**14


def make_monomial_basis(max_deg):
    inds = []
    for deg in range(max_deg + 1):
        for comb in combinations_with_replacement(range(4), deg):
            t = [0, 0, 0, 0]
            for c in comb:
                t[c] += 1
            inds.append(tuple(t))
    return tuple(inds), {t: i for i, t in enumerate(inds)}


K1_TRIAL, K1_MAP = make_monomial_basis(1)   # 5
K2_TRIAL, K2_MAP = make_monomial_basis(2)   # 15
K3_TRIAL, K3_MAP = make_monomial_basis(3)   # 35
K4_TRIAL, K4_MAP = make_monomial_basis(4)   # 70
K5_TRIAL, K5_MAP = make_monomial_basis(5)   # 126
J6_POLY, J6_MAP = make_monomial_basis(6)    # 210
J7_POLY, J7_MAP = make_monomial_basis(7)    # 330
J10_POLY, J10_MAP = make_monomial_basis(10) # 1001
J12_POLY, J12_MAP = make_monomial_basis(12) # 1820

TRIAL_BY_DEG = {
    1: (K1_TRIAL, K1_MAP),
    2: (K2_TRIAL, K2_MAP),
    3: (K3_TRIAL, K3_MAP),
}
RES_BY_DEG = {
    (1, 1): (2, K2_TRIAL, K2_MAP),
    (2, 1): (3, K3_TRIAL, K3_MAP),
    (2, 2): (4, K4_TRIAL, K4_MAP),
    (3, 2): (5, K5_TRIAL, K5_MAP),
    (3, 3): (6, J6_POLY, J6_MAP),
}

EVEN_GE2_J7 = tuple(i for i, t in enumerate(J7_POLY) if sum(t) >= 2 and all((x & 1) == 0 for x in t))
EVEN_GE2_J10 = tuple(i for i, t in enumerate(J10_POLY) if sum(t) >= 2 and all((x & 1) == 0 for x in t))
EVEN_GE2_J12 = tuple(i for i, t in enumerate(J12_POLY) if sum(t) >= 2 and all((x & 1) == 0 for x in t))
EVEN_GE2_K3 = tuple(i for i, t in enumerate(K3_TRIAL) if sum(t) >= 2 and all((x & 1) == 0 for x in t))
EVEN_GE2_J7_SET = frozenset(EVEN_GE2_J7)
EVEN_GE2_J10_SET = frozenset(EVEN_GE2_J10)
EVEN_GE2_J12_SET = frozenset(EVEN_GE2_J12)
EVEN_GE2_K3_SET = frozenset(EVEN_GE2_K3)


def _precompute_scatter_j7(k_list):
    n_k = len(k_list)
    pair_j7 = np.empty((n_k, n_k), dtype=np.int32)
    pair_dir_j7 = np.empty((4, n_k, n_k), dtype=np.int32)
    for a, ba in enumerate(k_list):
        for b, bb in enumerate(k_list):
            s = tuple(ba[i] + bb[i] for i in range(4))
            pair_j7[a, b] = J7_MAP[s]
            for d in range(4):
                sd = list(s)
                sd[d] += 1
                pair_dir_j7[d, a, b] = J7_MAP[tuple(sd)]
    return pair_j7, pair_dir_j7


def _precompute_scatter_r(r_list):
    n_r = len(r_list)
    pair_j12 = np.empty((n_r, n_r), dtype=np.int32)
    for a, ba in enumerate(r_list):
        for b, bb in enumerate(r_list):
            pair_j12[a, b] = J12_MAP[tuple(ba[i] + bb[i] for i in range(4))]
    return pair_j12


SCATTER_J7 = {d: _precompute_scatter_j7(TRIAL_BY_DEG[d][0]) for d in (1, 2, 3)}
SCATTER_R = {pair: _precompute_scatter_r(RES_BY_DEG[pair][1]) for pair in RES_BY_DEG}


def _scatter_add_obj(poly_obj, idx_mat, val_mat):
    for p, v in zip(idx_mat.ravel().tolist(), val_mat.ravel().tolist()):
        if v:
            poly_obj[p] += v


def ceil_div(num, den):
    assert den > 0
    return (num + den - 1) // den if num >= 0 else -((-num) // den)


def sparse_csr_mat_int64_safe(A_csr, W_int, row_bound=None):
    """Exact CSR matrix @ int64 array returning int64 if guaranteed overflow-free, else object."""
    if row_bound is None:
        row_bound = int(np.max(np.abs(A_csr).sum(axis=1))) if A_csr.nnz else 0
    w_bound = int(np.max(np.abs(W_int))) if W_int.size else 0
    if W_int.dtype == np.int64 and row_bound * w_bound < (1 << 61):
        return A_csr.dot(W_int)
    BASE = 1 << 18
    HALF = BASE >> 1
    limbs = []
    cur = W_int
    while True:
        mi = (cur + HALF) % BASE - HALF
        limbs.append(mi)
        nxt = (cur - mi) // BASE
        if not np.any(nxt):
            break
        cur = nxt
    out_obj = np.zeros(W_int.shape, dtype=object)
    pow_b = 1
    for l_arr in limbs:
        out_obj += A_csr.dot(l_arr).astype(object) * pow_b
        pow_b *= BASE
    if row_bound * w_bound < (1 << 61):
        return out_obj.astype(np.int64)
    return out_obj


def exact_gemm_auto_T(A_arr, B_arr, base_bits=14):
    """Exact A.T @ B via int64 limbs if inputs fit int64, else arbitrary-precision chunks."""
    if A_arr.dtype == np.int64 and B_arr.dtype == np.int64:
        return exact_gemm_int64_T(A_arr, B_arr, base_bits=base_bits)
    BASE = 1 << base_bits
    k_dim = A_arr.shape[0]
    assert k_dim * (BASE * BASE) < (1 << 52)

    def decomp(M):
        if M.dtype == np.int64:
            return split_int64_limbs(M, base_bits)
        mx = int(np.max(np.abs(M)))
        if mx < (1 << 61):
            return split_int64_limbs(M.astype(np.int64), base_bits)
        BIG = BASE ** 3
        La = []
        cur = M
        while True:
            if cur.dtype == np.int64:
                La.extend(split_int64_limbs(cur, base_bits))
                break
            if int(np.max(np.abs(cur))) < (1 << 61):
                La.extend(split_int64_limbs(cur.astype(np.int64), base_bits))
                break
            flat = cur.ravel().tolist()
            lo_list = [v % BIG for v in flat]
            hi_list = [(v - d) // BIG for v, d in zip(flat, lo_list)]
            lo_arr = np.array(lo_list, dtype=np.int64).reshape(M.shape)
            l0 = lo_arr % BASE
            r1 = lo_arr // BASE
            l1 = r1 % BASE
            l2 = r1 // BASE
            La.extend([l0.astype(np.float64), l1.astype(np.float64), l2.astype(np.float64)])
            if not any(hi_list):
                break
            cur = np.array(hi_list, dtype=object).reshape(M.shape)
        return La

    La, Lb = decomp(A_arr), decomp(B_arr)
    m, n = A_arr.shape[1], B_arr.shape[1]
    HALF = BASE >> 1
    out = np.zeros((m, n), dtype=object)
    carry = np.zeros((m, n), dtype=np.int64)
    pow_val = 1
    for p in range(len(La) + len(Lb) - 1):
        acc = carry.copy()
        for ia, a in enumerate(La):
            ib = p - ia
            if 0 <= ib < len(Lb):
                acc += np.rint(a.T @ Lb[ib]).astype(np.int64)
        mi = (acc + HALF) % BASE - HALF
        out += mi.astype(object) * pow_val
        carry = (acc - mi) // BASE
        pow_val *= BASE
    while np.any(carry):
        mi = (carry + HALF) % BASE - HALF
        out += mi.astype(object) * pow_val
        carry = (carry - mi) // BASE
        pow_val *= BASE
    return out


def box_params_P(c_int, r_int):
    c_frac = [Q(int(v), 10000) for v in c_int]
    r_frac = [Q(int(v), 10000) for v in r_int]
    p0_q = phys_from_aux(*c_frac)
    dp_q = [phys_from_aux(*([r_frac[i] if i == k else Q(0) for i in range(4)])) for k in range(4)]
    p0_zero = phys_from_aux(Q(0), Q(0), Q(0), Q(0))
    p0_P = np.array([int(x * P_SCALE) for x in p0_q], dtype=np.int64)
    dp_P = np.array([[int((d[m] - p0_zero[m]) * P_SCALE) for m in range(4)] for d in dp_q], dtype=np.int64)
    for k in range(4):
        assert all(((dp_q[k][m] - p0_zero[m]) * P_SCALE).denominator == 1 for m in range(4))
    assert all((x * P_SCALE).denominator == 1 for x in p0_q)
    return p0_P, dp_P, c_frac, r_frac


def box_cut_F(N, c_frac, r_frac, use_d0=False):
    cut_fn = uniform_cut_d0_aux if use_d0 else uniform_cut
    C0_q = cut_fn(N, *c_frac)
    C0_zero = cut_fn(N, Q(0), Q(0), Q(0), Q(0))
    dC_q = [
        cut_fn(N, *([r_frac[i] if i == k else Q(0) for i in range(4)])) - C0_zero
        for k in range(4)
    ]
    assert (C0_q * F_SCALE).denominator == 1
    assert all((x * F_SCALE).denominator == 1 for x in dC_q)
    return [int(C0_q * F_SCALE)] + [int(x * F_SCALE) for x in dC_q]


def _get_cached_block_ops(block, pen):
    cache = block.setdefault("_poly_ops_cache", {})
    if pen not in cache:
        T_op, R_op, m = block["T_op"], block["R_op"], block["m"]
        sm = np.sqrt(m.astype(float))
        ism = 1.0 / sm
        T_sym, R_sym = block["T_sym"], block["R_sym"]
        H_sym_f = (0.001 * T_sym + (pen * R_sym if pen else 0)).tocsr()
        n_dim = len(m)
        H_base_orth = (sp.diags(ism, format="csr") @ H_sym_f @ sp.diags(ism, format="csr")).tocsr()
        # Wait: note earlier H0 = sp.diags(sm) @ (T_op*0.001 + pen*R_op) @ sp.diags(ism),
        # and T_sym = diag(m) @ T_op => sm * T_op * ism = ism * (diag(m)*T_op) * ism = ism * T_sym * ism!
        H_base_orth.sum_duplicates()
        H_base_orth.eliminate_zeros()
        H_base_diag = H_base_orth.diagonal()
        H_off_P = (T_op * (P_SCALE // 1000) + R_op * (pen * P_SCALE)).tocsr()
        H_off_P.sum_duplicates()
        H_off_P_row_bound = int(np.max(np.abs(H_off_P).sum(axis=1))) if H_off_P.nnz else 0
        cache[pen] = (sm, ism, H_base_orth, H_base_diag, H_off_P, H_off_P_row_bound)
    return cache[pen]


def build_taylor_trial(block, pen, c_int, r_int, deg=3, v_scale=None, cg_rtol=1e-7):
    """Prover-side degree-`deg` perturbation Taylor polynomial W_int (dim x |K|)."""
    if v_scale is None:
        v_scale = V_SCALE
    p0_P, dp_P, _, _ = box_params_P(c_int, r_int)
    p0 = p0_P.astype(float) / float(P_SCALE)
    dp = dp_P.astype(float) / float(P_SCALE)
    m, di = block["m"], block["di"]
    sm, ism, H_base_orth, H_base_diag, _, _ = _get_cached_block_ops(block, pen)
    diag_f = p0 @ di
    H0 = (H_base_orth + sp.diags(diag_f, format="csr")).tocsr()
    H_diag = H_base_diag + diag_f
    n_dim = len(m)
    v0_seed = np.cos(np.arange(1, n_dim + 1, dtype=float))
    v0_seed /= np.linalg.norm(v0_seed)
    eig_tol = 1e-12 if cg_rtol <= 1e-9 else 1e-10
    vals, vecs = spla.eigsh(H0, k=1, which="SA", v0=v0_seed, tol=eig_tol)
    e0 = float(vals[0])
    w0 = vecs[:, 0]
    if w0[np.argmax(np.abs(w0))] < 0:
        w0 = -w0
    Dk = dp @ di.astype(float)
    inv_diag = 1.0 / np.maximum(0.25, H_diag - e0)

    k_list, _ = TRIAL_BY_DEG[deg]
    W_flt = {(0, 0, 0, 0): w0}
    E_flt = {(0, 0, 0, 0): e0}

    def solve_batched_pcg(B_mat):
        m_rhs = B_mat.shape[1]
        X = np.zeros_like(B_mat)
        R = B_mat - np.outer(w0, w0 @ B_mat)
        b_norms2 = np.sum(B_mat * B_mat, axis=0)
        tol2 = (cg_rtol * cg_rtol) * np.maximum(b_norms2, 1e-30)
        r_norms2 = np.sum(R * R, axis=0)
        active = np.nonzero(r_norms2 > tol2)[0]
        if len(active) == 0:
            return X
        Z = inv_diag[:, None] * R
        Z -= np.outer(w0, w0 @ Z)
        P = Z.copy()
        rz = np.sum(R * Z, axis=0)
        for _ in range(400):
            if len(active) == 0:
                break
            Pa = P[:, active]
            Qa = H0 @ Pa - e0 * Pa
            Qa -= np.outer(w0, w0 @ Qa)
            pq = np.sum(Pa * Qa, axis=0)
            p_n2 = np.sum(Pa * Pa, axis=0)
            good = pq > 1e-30 * np.maximum(p_n2, 1e-30)
            if not np.any(good):
                break
            idx_g = active[good]
            alpha = rz[idx_g] / pq[good]
            Qg = Qa[:, good] if np.all(good) else Qa[:, good]
            Pg = Pa[:, good]
            X[:, idx_g] += Pg * alpha[None, :]
            R[:, idx_g] -= Qg * alpha[None, :]
            r_n2_g = np.sum(R[:, idx_g] * R[:, idx_g], axis=0)
            still = r_n2_g > tol2[idx_g]
            if not np.any(still):
                break
            idx_s = idx_g[still]
            Rs = R[:, idx_s]
            Zs = inv_diag[:, None] * Rs
            Zs -= np.outer(w0, w0 @ Zs)
            rz_new = np.sum(Rs * Zs, axis=0)
            beta = rz_new / np.maximum(rz[idx_s], 1e-30)
            P[:, idx_s] = Zs + P[:, idx_s] * beta[None, :]
            rz[idx_s] = rz_new
            active = idx_s
        X -= np.outer(w0, w0 @ X)
        return X

    for d_cur in range(1, deg + 1):
        alphas = [a for a in k_list if sum(a) == d_cur]
        B_mat = np.zeros((n_dim, len(alphas)), dtype=float)
        for col, alpha in enumerate(alphas):
            rhs_h = np.zeros(n_dim, dtype=float)
            for d in range(4):
                if alpha[d] > 0:
                    prev = list(alpha)
                    prev[d] -= 1
                    rhs_h += Dk[d] * W_flt[tuple(prev)]
            E_flt[alpha] = float(w0 @ rhs_h)
            rhs = -rhs_h
            for beta, eb in E_flt.items():
                if sum(beta) > 0 and all(beta[d] <= alpha[d] for d in range(4)) and beta != alpha:
                    diff = tuple(alpha[d] - beta[d] for d in range(4))
                    rhs += eb * W_flt[diff]
            B_mat[:, col] = rhs
        X_mat = solve_batched_pcg(B_mat)
        for col, alpha in enumerate(alphas):
            W_flt[alpha] = X_mat[:, col]

    W_mat = np.zeros((n_dim, len(k_list)), dtype=np.int64)
    for col, alpha in enumerate(k_list):
        W_mat[:, col] = np.rint((W_flt[alpha] * ism) * v_scale).astype(np.int64)
    return W_mat


def poly_divide_j10(num_poly_j7, G_poly_j6, g0, g_min, scale_mult, deg_out):
    """Exact zero-float integer Taylor polynomial division tracking ALL terms up to deg 9 cleanly."""
    q_list, _ = TRIAL_BY_DEG[deg_out]
    D_poly = [0] * len(J10_POLY)
    for idx_j, val in enumerate(num_poly_j7):
        if val:
            D_poly[J10_MAP[J7_POLY[idx_j]]] = scale_mult * int(val)

    nz_g = [(J6_POLY[idx_g], int(G_poly_j6[idx_g])) for idx_g in range(len(J6_POLY)) if G_poly_j6[idx_g] != 0]
    q_out = [0] * len(K3_TRIAL)
    for tup in q_list:
        val = D_poly[J10_MAP[tup]]
        coeff = (val + g0 // 2) // g0 if val >= 0 else -((-val + g0 // 2) // g0)
        if coeff:
            q_out[K3_MAP[tup]] = coeff
            for g_tup, gv in nz_g:
                ts = (tup[0] + g_tup[0], tup[1] + g_tup[1], tup[2] + g_tup[2], tup[3] + g_tup[3])
                D_poly[J10_MAP[ts]] -= coeff * gv

    # Even-monomial midpoint shift into q_out[0] for degree >= 2 even terms of D_poly:
    c_even = sum(D_poly[idx] for idx in EVEN_GE2_J10)
    q0_shift = c_even // (2 * g0) if c_even >= 0 else -((-c_even) // (2 * g0))
    if q0_shift:
        q_out[0] += q0_shift
        for g_tup, gv in nz_g:
            D_poly[J10_MAP[g_tup]] -= q0_shift * gv

    c_even2 = sum(D_poly[idx] for idx in EVEN_GE2_J10)
    num_bound = abs(2 * D_poly[0] + c_even2) + sum(abs(D_poly[idx]) for idx in EVEN_GE2_J10) + 2 * sum(
        abs(D_poly[idx]) for idx in range(1, len(D_poly)) if idx not in EVEN_GE2_J10_SET
    )
    rem_bound = ceil_div(num_bound, 2 * g_min)
    return q_out, rem_bound


def poly_affine_bounds(poly_k3, extra_lo=0, extra_hi=0):
    """Enclose degree-3 polynomial (len=35 in F_SCALE) by affine bounds (lo_5, hi_5) with even-monomial tightening."""
    # Split poly_k3 = c0 + c_lin . z + sum_{even>=2} c_e (z^e - 1/2) + c_even/2 + sum_{other>=2} c_o z^o
    c_even = sum(poly_k3[idx] for idx in EVEN_GE2_K3)
    mid_shift = c_even // 2
    rad_deg23 = abs(c_even - 2 * mid_shift) + sum(abs(poly_k3[idx]) for idx in EVEN_GE2_K3)
    rad_deg23 = ceil_div(rad_deg23, 2) + sum(
        abs(poly_k3[idx]) for idx in range(5, len(poly_k3)) if idx not in EVEN_GE2_K3_SET
    )
    base = [poly_k3[0] + mid_shift, poly_k3[1], poly_k3[2], poly_k3[3], poly_k3[4]]
    lo = [base[0] - rad_deg23 - extra_lo, base[1], base[2], base[3], base[4]]
    hi = [base[0] + rad_deg23 + extra_hi, base[1], base[2], base[3], base[4]]
    return lo, hi


def certify_poly_block(block, pen, c_int, r_int, W_int, deg_W=3, deg_e=3, compute_obs=False, r_mult=1):
    """100% Zero-Float Exact Integer verifier for one block returning degree-3 polynomials at F_SCALE.

    Also computes exact squared residual b_F2_bound using degree-`deg_e` Rayleigh polynomial e_tilde(z)
    in monomial vector basis R_mat, slashing residual inflation from quadratic curvature by ~100x.
    `r_mult` scales R_mat (and rounds e_tilde to P_SCALE * r_mult) when sub-10^-6 residual bounds are needed.
    """
    p0_P, dp_P, _, _ = box_params_P(c_int, r_int)
    m, di = block["m"], block["di"]
    T_op, R_op = block["T_op"], block["R_op"]
    n_dim = block["dim"]
    k_list, k_map = TRIAL_BY_DEG[deg_W]
    pair_j7, pair_dir_j7 = SCATTER_J7[deg_W]

    Wm = W_int * m[:, None]
    G_mat = exact_gemm_int64_T(Wm, W_int, base_bits=14)
    G_poly = np.zeros(len(J7_POLY), dtype=object)
    _scatter_add_obj(G_poly, pair_j7, G_mat)
    g0 = int(G_poly[0])
    g_min = g0 - sum(abs(int(x)) for x in G_poly[1:])
    assert g_min > 0, f"Degenerate Gram g_min={g_min}"

    diag0_P = (p0_P @ di).astype(np.int64)
    _, _, _, _, H_off_P, row_b = _get_cached_block_ops(block, pen)
    HW_off = sparse_csr_mat_int64_safe(H_off_P, W_int, row_bound=row_b)
    d0_max = int(np.max(np.abs(diag0_P)))
    w_max = int(np.max(np.abs(W_int)))
    if HW_off.dtype == np.int64 and d0_max * w_max < (1 << 60) and row_b * w_max < (1 << 60):
        HW0 = HW_off + diag0_P[:, None] * W_int
    else:
        HW0 = HW_off.astype(object) + diag0_P[:, None].astype(object) * W_int.astype(object)

    N_poly = np.zeros(len(J7_POLY), dtype=object)
    M0_mat = exact_gemm_auto_T(Wm, HW0, base_bits=14)
    _scatter_add_obj(N_poly, pair_j7, M0_mat)

    Dk_P = (dp_P @ di).astype(np.int64)
    m_max = int(np.max(m))
    for d in range(4):
        dk_max = int(np.max(np.abs(Dk_P[d])))
        if w_max * m_max * dk_max < (1 << 61):
            Md_mat = exact_gemm_int64_T(Wm * Dk_P[d, :, None], W_int, base_bits=14)
        else:
            Md_mat = exact_gemm_auto_T(Wm.astype(object) * Dk_P[d, :, None].astype(object), W_int, base_bits=14)
        _scatter_add_obj(N_poly, pair_dir_j7[d], Md_mat)

    # Polynomial enclosure of N(z)/G(z) at F_SCALE = 10^14 (deg_e <= 3)
    FP = F_SCALE // P_SCALE
    e_poly_F, rem_rq_F = poly_divide_j10(N_poly, G_poly[:210], g0, g_min, FP, deg_e)

    # Compute exact squared residual R2(z) = || (P*r_mult H(z) - e_tilde(z)) W(z) ||_M^2
    # where e_tilde(z) is rounded from e_poly_F at P_SCALE * r_mult!
    assert FP % r_mult == 0
    FP_R = FP // r_mult
    e_PR = [
        (e_poly_F[idx] + FP_R // 2) // FP_R if e_poly_F[idx] >= 0 else -((-e_poly_F[idx] + FP_R // 2) // FP_R)
        for idx in range(len(TRIAL_BY_DEG[deg_e][0]))
    ]
    deg_R, r_list, r_map = RES_BY_DEG[(deg_W, deg_e)]
    e_list, _ = TRIAL_BY_DEG[deg_e]

    # Check if R_mat safely fits int64:
    use_obj = (r_mult > 1) or (HW0.dtype == object) or (w_max * m_max * 10**8 > (1 << 60))
    dtype_R = object if use_obj else np.int64
    R_mat = np.zeros((n_dim, len(r_list)), dtype=dtype_R)
    for col_w, a_w in enumerate(k_list):
        if r_mult == 1:
            R_mat[:, r_map[a_w]] += HW0[:, col_w]
        else:
            R_mat[:, r_map[a_w]] += HW0[:, col_w].astype(object) * r_mult
        w_col = W_int[:, col_w].astype(dtype_R)
        for d in range(4):
            td = [a_w[0], a_w[1], a_w[2], a_w[3]]
            td[d] += 1
            if r_mult == 1:
                R_mat[:, r_map[tuple(td)]] += w_col * Dk_P[d].astype(dtype_R)
            else:
                R_mat[:, r_map[tuple(td)]] += w_col * (Dk_P[d].astype(object) * r_mult)
        for idx_e, a_e in enumerate(e_list):
            ce = e_PR[idx_e]
            if ce:
                ts = (a_w[0] + a_e[0], a_w[1] + a_e[1], a_w[2] + a_e[2], a_w[3] + a_e[3])
                R_mat[:, r_map[ts]] -= ce * w_col

    Rm_mat = R_mat * m[:, None].astype(dtype_R)
    Gr_mat = exact_gemm_auto_T(Rm_mat, R_mat, base_bits=14)
    pair_j12 = SCATTER_R[(deg_W, deg_e)]
    R2_poly = np.zeros(len(J12_POLY), dtype=object)
    _scatter_add_obj(R2_poly, pair_j12, Gr_mat)

    r2_even = sum(int(R2_poly[idx]) for idx in EVEN_GE2_J12)
    r2_num = abs(2 * int(R2_poly[0]) + r2_even) + sum(abs(int(R2_poly[idx])) for idx in EVEN_GE2_J12) + 2 * sum(
        abs(int(R2_poly[idx])) for idx in range(1, len(R2_poly)) if idx not in EVEN_GE2_J12_SET
    )
    P_R = P_SCALE * r_mult
    b_F2_bound = ceil_div(r2_num * (F_SCALE ** 2), 2 * (P_R ** 2) * g_min)

    obs_data = None
    if compute_obs:
        O_vec = (4 + di[0]).astype(np.int64)
        O_mat = exact_gemm_int64_T(Wm * O_vec[:, None], W_int, base_bits=14)
        O_poly = np.zeros(len(J7_POLY), dtype=object)
        _scatter_add_obj(O_poly, pair_j7, O_mat)
        o_poly_F, rem_po_F = poly_divide_j10(O_poly, G_poly[:210], g0, g_min, F_SCALE, deg_W)

        O1_sq = (di[0] + 3).astype(np.int64) ** 2
        Sh2_mat = exact_gemm_int64_T(Wm * O1_sq[:, None], W_int, base_bits=14)
        Sh2_poly = np.zeros(len(J7_POLY), dtype=object)
        _scatter_add_obj(Sh2_poly, pair_j7, Sh2_mat)
        sh2_bound = sum(abs(int(x)) for x in Sh2_poly)
        norm_o1_ok = (100 * sh2_bound <= 81 * g_min)
        obs_data = {
            "o_poly_F": o_poly_F,
            "rem_po_F": rem_po_F,
            "norm_o1_ok": norm_o1_ok,
            "o1_ratio": float(sh2_bound / g_min),
        }

    return {
        "e_poly_F": e_poly_F,
        "rem_rq_F": rem_rq_F,
        "b_F2_bound": b_F2_bound,
        "obs": obs_data,
    }
