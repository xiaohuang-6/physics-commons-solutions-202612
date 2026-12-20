"""Zero-float exact-integer linear algebra kernels for inertia, moments, and witness refinement."""
from fractions import Fraction as Q
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as la


def exact_matvec_csr(A_csr, v_obj):
    """Exact int64 CSR sparse matrix * Python int object vector -> Python int object vector."""
    out = np.zeros(len(v_obj), dtype=object)
    B = 10**9
    half = B // 2
    place = 1
    cur = v_obj.copy()
    while np.any(cur != 0):
        limbs = ((cur + half) % B - half).astype(np.int64)
        prod = A_csr.dot(limbs)
        out += prod.astype(object) * place
        cur = (cur - limbs.astype(object)) // B
        place *= B
    return out


def split_int64_limbs(M, base_bits=14):
    """Split an int64 array into signed Base-(2^base_bits) float64 limb slices."""
    BASE = 1 << base_bits
    HALF = BASE >> 1
    limbs = []
    cur = M
    while True:
        mi = (cur + HALF) % BASE - HALF
        limbs.append(mi.astype(np.float64))
        nxt = (cur - mi) // BASE
        if not np.any(nxt):
            break
        cur = nxt
    return limbs


def exact_gemm_int64_T(A_i, B_i, base_bits=15):
    """Exact integer product A_i.T @ B_i returned as Python int object array (2D).

    Uses signed Base-(2^base_bits) limbs so each inner-product term is strictly < 2^52
    and every float64 BLAS DGEMM entry represents an exact mathematical integer.
    """
    BASE = 1 << base_bits
    HALF = BASE >> 1
    k_dim = A_i.shape[0]
    assert k_dim * (HALF * HALF) < (1 << 52), "Limb inner product exceeds exact float64 range"
    La = split_int64_limbs(A_i, base_bits)
    Lb = split_int64_limbs(B_i, base_bits)
    n_out = len(La) + len(Lb) - 1
    m, n = A_i.shape[1], B_i.shape[1]
    out = np.zeros((m, n), dtype=object)
    carry = np.zeros((m, n), dtype=np.int64)
    pow_val = 1
    for p in range(n_out):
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


def exact_gemm_div_pow2_T(A_i, B_i, div_limbs=2, base_bits=14):
    """Compute exact integer (A_i.T @ B_i) // S_g (nearest rounded) and exact row-sum remainder bound."""
    BASE = 1 << base_bits
    HALF = BASE >> 1
    S_g = 1 << (div_limbs * base_bits)
    half_sg = S_g >> 1
    k_dim = A_i.shape[0]
    assert k_dim * (HALF * HALF) < (1 << 52)
    La = split_int64_limbs(A_i, base_bits)
    Lb = split_int64_limbs(B_i, base_bits)
    n_out = len(La) + len(Lb) - 1
    m, n = A_i.shape[1], B_i.shape[1]

    rem = np.zeros((m, n), dtype=np.int64)
    q_out = np.zeros((m, n), dtype=np.int64)
    carry = np.zeros((m, n), dtype=np.int64)
    p = 0
    while p < n_out or np.any(carry):
        acc = carry.copy()
        if p < n_out:
            for ia, a in enumerate(La):
                ib = p - ia
                if 0 <= ib < len(Lb):
                    acc += np.rint(a.T @ Lb[ib]).astype(np.int64)
        mi = (acc + HALF) % BASE - HALF
        carry = (acc - mi) // BASE
        if p < div_limbs:
            rem += mi * (1 << (p * base_bits))
        else:
            q_out += mi * (1 << ((p - div_limbs) * base_bits))
        p += 1
    adj_up = rem > half_sg
    adj_dn = rem < -half_sg
    q_out[adj_up] += 1
    rem[adj_up] -= S_g
    q_out[adj_dn] -= 1
    rem[adj_dn] += S_g
    err_diag = (int(np.max(np.sum(np.abs(rem), axis=1))) + S_g - 1) // S_g
    return q_out, err_diag


def bareiss_neg_count(M_obj):
    """Exact rational LDL^T / Bunch-Kaufman inertia (count of negative eigenvalues) on tiny symmetric matrix."""
    n = len(M_obj)
    if n == 0:
        return 0
    A = [[Q(int(M_obj[i, j])) for j in range(n)] for i in range(n)]
    neg = 0
    i = 0
    while i < n:
        if A[i][i] != 0:
            piv = A[i][i]
            if piv < 0:
                neg += 1
            for r in range(i + 1, n):
                f = A[r][i] / piv
                if f != 0:
                    for c in range(r, n):
                        A[r][c] -= f * A[i][c]
                        A[c][r] = A[r][c]
            i += 1
        else:
            sw = next((k for k in range(i + 1, n) if A[k][k] != 0), None)
            if sw is not None:
                A[i], A[sw] = A[sw], A[i]
                for row in A:
                    row[i], row[sw] = row[sw], row[i]
            else:
                sw = next((k for k in range(i + 1, n) if A[i][k] != 0), None)
                assert sw is not None, "Zero pivot encountered in exact inertia check"
                if sw != i + 1:
                    A[i + 1], A[sw] = A[sw], A[i + 1]
                    for row in A:
                        row[i + 1], row[sw] = row[sw], row[i + 1]
                neg += 1
                a = A[i][i + 1]
                for r in range(i + 2, n):
                    f1, f2 = A[r][i + 1] / a, A[r][i] / a
                    for c in range(r, n):
                        A[r][c] -= f1 * A[i][c] + f2 * A[i + 1][c]
                        A[c][r] = A[r][c]
                i += 2
    return neg


def exact_congruence_Z2(U_int, Z_perm, base_bits=14):
    """Compute Z2 = U_int.T @ Z_perm @ U_int returned as exact int64 signed Base-(2^base_bits) limbs."""
    BASE = 1 << base_bits
    HALF = BASE >> 1
    m_c = Z_perm.shape[0]
    assert m_c * HALF * HALF < (1 << 52)
    Lz = split_int64_limbs(Z_perm, base_bits)
    Lu = split_int64_limbs(U_int, base_bits)
    Z1_limbs = []
    carry = np.zeros((m_c, m_c), dtype=np.int64)
    for p in range(len(Lz) + len(Lu) - 1):
        acc = carry.copy()
        for ia, a in enumerate(Lz):
            ib = p - ia
            if 0 <= ib < len(Lu):
                acc += np.rint(a @ Lu[ib]).astype(np.int64)
        mi = (acc + HALF) % BASE - HALF
        Z1_limbs.append(mi.astype(np.float64))
        carry = (acc - mi) // BASE
    while np.any(carry):
        mi = (carry + HALF) % BASE - HALF
        Z1_limbs.append(mi.astype(np.float64))
        carry = (carry - mi) // BASE

    LuT = [u.T for u in Lu]
    Z2_limbs = []
    carry = np.zeros((m_c, m_c), dtype=np.int64)
    for p in range(len(LuT) + len(Z1_limbs) - 1):
        acc = carry.copy()
        for ia, a in enumerate(LuT):
            ib = p - ia
            if 0 <= ib < len(Z1_limbs):
                acc += np.rint(a @ Z1_limbs[ib]).astype(np.int64)
        mi = (acc + HALF) % BASE - HALF
        Z2_limbs.append(mi.astype(np.int64))
        carry = (acc - mi) // BASE
    while np.any(carry):
        mi = (carry + HALF) % BASE - HALF
        Z2_limbs.append(mi.astype(np.int64))
        carry = (carry - mi) // BASE
    return Z2_limbs, BASE


def split_csr_limbs(M_csr, base_bits=16):
    """Split an int64 CSR sparse matrix into signed Base-(2^base_bits) CSR limbs."""
    M_canon = M_csr.tocsr()
    M_canon.sum_duplicates()
    M_canon.sort_indices()
    BASE = 1 << base_bits
    HALF = BASE >> 1
    d = M_canon.data.astype(np.int64, copy=True)
    ind, ptr, shp = M_canon.indices.copy(), M_canon.indptr.copy(), M_canon.shape
    limbs = []
    while np.any(d):
        lo = (d + HALF) % BASE - HALF
        L = sp.csr_matrix((lo.astype(np.int64), ind.copy(), ptr.copy()), shape=shp, dtype=np.int64)
        L.eliminate_zeros()
        limbs.append(L)
        d = (d - lo) // BASE
    return limbs, BASE


def sparse_RT_Q_R_div32(R_csr, q_vec):
    """Exact computation of M_round + err_diag*I >= R^T diag(q_vec / 2^32) R.

    Uses signed Base-2^14 BLAS-DGEMM limbs (exact integers via np.rint) when m_c is small
    so dense (k x m_c) avoids O(k * m_c^2) sparse CSR fill-in, and exact CSR limbs otherwise.
    Rounding each symmetric entry of R^T diag(q) R symmetrically to nearest 2^32 guarantees
    exact symmetry M_round == M_round.T and tight Gershgorin remainder err_diag.
    """
    nz_rows = np.nonzero(np.diff(R_csr.indptr) > 0)[0]
    m_c = R_csr.shape[1]
    if len(nz_rows) == 0:
        return np.zeros((m_c, m_c), dtype=np.int64), 0
    R_nz = R_csr[nz_rows, :].tocsr()
    R_nz.sum_duplicates()
    R_nz.sort_indices()
    q_sub = q_vec[nz_rows].astype(np.int64)
    max_q = int(np.max(np.abs(q_sub))) if len(q_sub) else 0
    max_r = int(np.max(np.abs(R_nz.data))) if R_nz.nnz else 0

    if len(nz_rows) * m_c <= 8_000_000 and max_q * max_r < (1 << 62) and len(nz_rows) * (1 << 30) < (1 << 49):
        # Fast exact dense BLAS-DGEMM Base-2^16 integer limb path (zero dtype=object loops!):
        # p=0,1 give rem_raw = mi0 + (mi1 << 16) in (-2^32, 2^32); p>=2 shift directly by 16*(p-2) into int64 out.
        R_d = R_nz.toarray()
        QR_d = R_d * q_sub[:, None]
        BASE = 1 << 16
        HALF = BASE >> 1
        La = split_int64_limbs(R_d, 16)
        Lb = split_int64_limbs(QR_d, 16)
        assert len(nz_rows) * HALF * HALF * max(1, min(len(La), len(Lb))) + HALF < (1 << 52)
        n_out = len(La) + len(Lb) - 1
        out = np.zeros((m_c, m_c), dtype=np.int64)
        mi0 = np.zeros((m_c, m_c), dtype=np.int64)
        mi1 = np.zeros((m_c, m_c), dtype=np.int64)
        carry = np.zeros((m_c, m_c), dtype=np.int64)
        p = 0
        while p < n_out or np.any(carry):
            acc = carry.copy()
            if p < n_out:
                for ia, a in enumerate(La):
                    ib = p - ia
                    if 0 <= ib < len(Lb):
                        acc += np.rint(a.T @ Lb[ib]).astype(np.int64)
            mi = (acc + HALF) % BASE - HALF
            carry = (acc - mi) // BASE
            if p == 0:
                mi0 = mi
            elif p == 1:
                mi1 = mi
            else:
                shift = 16 * (p - 2)
                if np.any(mi):
                    max_m = int(np.max(np.abs(mi)))
                    assert shift < 60 and (max_m << shift) < (1 << 60), f"int64 overflow in p={p}"
                    out += mi << shift
            p += 1

        HALF32 = 1 << 31
        S32 = 1 << 32
        rem_raw = mi0 + (mi1 << 16)
        c32 = np.where(rem_raw >= 0, (rem_raw + HALF32) // S32, -((-rem_raw + HALF32) // S32))
        out += c32
        rem_abs = np.abs(rem_raw - c32 * S32)
        row_sums = rem_abs.sum(axis=1)
        assert np.array_equal(out, out.T), "Symmetric rounding parity mismatch"
        err_diag = int((int(np.max(row_sums)) + S32 - 1) // S32)
        return out, err_diag

    assert max_q * max_r < (1 << 62), f"QR_nz int64 overflow risk: {max_q} * {max_r}"
    QR_nz = (sp.diags(q_sub, format="csr", dtype=np.int64) @ R_nz).tocsr()
    QR_nz.sum_duplicates()
    QR_nz.sort_indices()
    La, BASE = split_csr_limbs(R_nz, 16)
    Lb, _ = split_csr_limbs(QR_nz, 16)
    LaT = [a.T.tocsr() for a in La]
    for a in LaT:
        a.sort_indices()
    HALF = BASE >> 1
    assert len(nz_rows) * HALF * HALF < (1 << 58)
    max_p = len(LaT) + len(Lb) - 2
    carry = sp.csr_matrix((m_c, m_c), dtype=np.int64)
    out = np.zeros((m_c, m_c), dtype=np.int64)
    rem_row_abs = np.zeros(m_c, dtype=np.int64)
    for p in range(max_p + 1):
        acc = carry.copy() if p <= 2 else sp.csr_matrix((m_c, m_c), dtype=np.int64)
        for ia, a in enumerate(LaT):
            ib = p - ia
            if 0 <= ib < len(Lb):
                acc = acc + (a @ Lb[ib])
        acc.sum_duplicates()
        acc.sort_indices()
        if p < 2:
            d = acc.data
            lo = (d + HALF) % BASE - HALF
            hi = (d - lo) // BASE
            abs_lo = sp.csr_matrix((np.abs(lo), acc.indices.copy(), acc.indptr.copy()), shape=(m_c, m_c), dtype=np.int64)
            rem_row_abs += np.asarray(abs_lo.sum(axis=1)).ravel().astype(np.int64) * (1 if p == 0 else BASE)
            carry = sp.csr_matrix((hi, acc.indices.copy(), acc.indptr.copy()), shape=(m_c, m_c), dtype=np.int64)
            carry.eliminate_zeros()
        else:
            shift = 16 * (p - 2)
            if acc.nnz:
                max_a = int(np.max(np.abs(acc.data)))
                assert (max_a << shift) < (1 << 61)
                out += acc.toarray() * (1 << shift)
    err_diag = int((np.max(rem_row_abs) + (1 << 32) - 1) >> 32)
    return out, err_diag


def _exact_inertia_pass(A_csr, P, lift_supp=None, lift_vecs=None, lift_mu_P=0, k_steps=0):
    """Single pass of exact Schur-peel + LDL-congruence + Bareiss inertia upper bound."""
    n = A_csr.shape[0]
    if n <= 200:
        E_idx = np.empty(0, dtype=np.int64)
        C_idx = np.arange(n, dtype=np.int64)
        Z_CC = A_csr.toarray().astype(np.int64)
        if lift_vecs is not None:
            V_full = np.zeros((n, lift_vecs.shape[1]), dtype=np.int64)
            V_full[lift_supp] = lift_vecs
            Z_CC += int(lift_mu_P) * (V_full @ V_full.T)
        assert np.array_equal(Z_CC, Z_CC.T)
    else:
        d_vec = A_csr.diagonal()
        abs_off = np.abs(A_csr).copy()
        abs_off.setdiag(0)
        abs_off.eliminate_zeros()
        d_pos = np.maximum(float(P), d_vec.astype(float))
        w_flt = np.ones(n, dtype=float)
        for _ in range(4):
            w_flt = (abs_off.dot(w_flt)) / d_pos + 0.5
        w_int = np.maximum(16, np.rint(w_flt * 256.0).astype(np.int64))

        in_E = d_vec > (P // 4)
        if lift_supp is not None and len(lift_supp) > 0:
            in_E[lift_supp] = False
        min_margin = P // 4
        for _ in range(30):
            rhs = abs_off.dot(w_int * in_E.astype(np.int64))
            bad = in_E & ((w_int * (d_vec - min_margin)) <= rhs)
            if not bad.any():
                break
            in_E[bad] = False
        E_idx = np.nonzero(in_E)[0]
        C_idx = np.nonzero(~in_E)[0]

        if len(C_idx) == 0:
            assert np.all(w_int * d_vec > abs_off.dot(w_int))
            return 0

        if len(E_idx) > 0:
            A_EE = A_csr[E_idx][:, E_idx].tocsr()
            A_CC = A_csr[C_idx][:, C_idx].tocsr()
            A_EC = A_csr[E_idx][:, C_idx].tocsr()
            d_E = A_EE.diagonal()
            w_E = w_int[E_idx]
            abs_EE = np.abs(A_EE)
            abs_EE.setdiag(0)
            g_E = w_E * d_E - abs_EE.dot(w_E)
            assert np.all(g_E > 0)

            A_EE.sort_indices()
            S = 1024
            B_sp = (S * A_EC).astype(float).tocsr()
            inv_dE = 1.0 / d_E.astype(float)
            D_inv = sp.diags(inv_dE, format="csr")
            X_sp = D_inv @ B_sp
            for _ in range(k_steps):
                R_sp = B_sp - A_EE @ X_sp
                X_sp = X_sp + (0.9 * D_inv) @ R_sp
                X_sp.data[np.abs(X_sp.data) < 2.0] = 0.0
                X_sp.eliminate_zeros()
            K_sp = X_sp.copy()
            K_sp.data = np.rint(K_sp.data).astype(np.int64)
            K_sp.eliminate_zeros()
            B_int_sp = (S * A_EC).astype(np.int64).tocsr()
            R_sp_int = (B_int_sp - A_EE.astype(np.int64) @ K_sp).tocsr()

            q_E = np.array(
                [((1 << 32) * int(w_E[i]) + int(g_E[i]) - 1) // int(g_E[i]) for i in range(len(E_idx))],
                dtype=np.int64,
            )
            M_round, err_diag = sparse_RT_Q_R_div32(R_sp_int, q_E)

            max_k = int(np.max(np.abs(K_sp.data))) if K_sp.nnz else 0
            max_b = int(np.max(np.abs(B_int_sp.data))) if B_int_sp.nnz else 0
            max_r = int(np.max(np.abs(R_sp_int.data))) if R_sp_int.nnz else 0
            assert max_k * max(max_b, max_r) * 200 < (1 << 62), f"int64 overflow risk: {max_k} * {max(max_b, max_r)}"
            # Exact symmetric Schur identity: B^T A_EE^{-1} B - R^T A_EE^{-1} R = K^T B + R^T K
            sym_schur = (K_sp.T @ B_int_sp + R_sp_int.T @ K_sp).toarray()
            m_c = len(C_idx)
            Z_CC = (S * S) * A_CC.toarray().astype(np.int64) - sym_schur - M_round
            if lift_vecs is not None:
                c_pos = {int(g_i): i for i, g_i in enumerate(C_idx)}
                V_C = np.zeros((m_c, lift_vecs.shape[1]), dtype=np.int64)
                for row_l, g_i in enumerate(lift_supp):
                    V_C[c_pos[int(g_i)]] = lift_vecs[row_l]
                Z_CC += (S * S * int(lift_mu_P)) * (V_C @ V_C.T)
            Z_CC[np.arange(m_c), np.arange(m_c)] -= err_diag
            assert np.array_equal(Z_CC, Z_CC.T), "Schur complement Z_CC must be symmetric"
        else:
            Z_CC = A_csr.toarray().astype(np.int64)
            if lift_vecs is not None:
                V_full = np.zeros((n, lift_vecs.shape[1]), dtype=np.int64)
                V_full[lift_supp] = lift_vecs
                Z_CC += int(lift_mu_P) * (V_full @ V_full.T)
            assert np.array_equal(Z_CC, Z_CC.T)

    m_c = len(C_idx)
    if m_c <= 16:
        return bareiss_neg_count(Z_CC.astype(object))

    lu_f, d_f, perm_f = la.ldl(Z_CC.astype(float))
    L_f = lu_f[perm_f, :]
    S_c = 4096
    U_inv = la.solve_triangular(L_f.T, np.eye(m_c) * float(S_c), lower=False)
    U_int = np.triu(np.rint(U_inv).astype(np.int64), k=1) + np.diag(np.full(m_c, S_c, dtype=np.int64))
    Z_perm = Z_CC[np.ix_(perm_f, perm_f)]

    Z2_limbs, BASE = exact_congruence_Z2(U_int, Z_perm, base_bits=14)
    n_L = len(Z2_limbs)
    d2 = np.zeros(m_c, dtype=object)
    pow_b = 1
    for li in range(n_L):
        d2 += np.diag(Z2_limbs[li]).astype(object) * pow_b
        pow_b *= BASE

    sign_Z2 = np.zeros((m_c, m_c), dtype=np.int64)
    for li in range(n_L - 1, -1, -1):
        need = sign_Z2 == 0
        if not need.any():
            break
        sign_Z2[need] = np.sign(Z2_limbs[li])[need]
    off_sgn = sign_Z2.copy()
    np.fill_diagonal(off_sgn, 0)

    d2_flt = np.array([float(x) for x in d2])
    pos_vals = d2_flt[d2_flt > 0]
    pos_min = float(np.min(pos_vals)) if len(pos_vals) else 1.0
    w2 = np.maximum(16, np.rint(np.sqrt(pos_min / np.maximum(1.0, d2_flt)) * 65536.0).astype(np.int64))
    in_E2 = np.array([int(x) > 0 for x in d2], dtype=bool)
    for _ in range(10):
        w_col = np.where(in_E2, w2, 0).astype(np.int64)
        row_sums = np.zeros(m_c, dtype=object)
        pb = 1
        for li in range(n_L):
            row_sums += ((off_sgn * Z2_limbs[li]) @ w_col).astype(object) * pb
            pb *= BASE
        bad = np.array([in_E2[i] and (int(w2[i]) * int(d2[i]) <= int(row_sums[i])) for i in range(m_c)], dtype=bool)
        if not bad.any():
            break
        in_E2[bad] = False

    E2_idx = np.nonzero(in_E2)[0]
    C2_idx = np.nonzero(~in_E2)[0]
    if len(C2_idx) == 0:
        return 0
    Z2_obj = Z2_limbs[0].astype(object)
    pow_b = BASE
    for li in range(1, n_L):
        Z2_obj += Z2_limbs[li].astype(object) * pow_b
        pow_b *= BASE
    if len(E2_idx) > 0:
        w_col = np.where(in_E2, w2, 0).astype(np.int64)
        row_sums_E2 = np.zeros(m_c, dtype=object)
        pb = 1
        for li in range(n_L):
            row_sums_E2 += ((off_sgn * Z2_limbs[li]) @ w_col).astype(object) * pb
            pb *= BASE
        g2 = [int(w2[e]) * int(d2[e]) - int(row_sums_E2[e]) for e in E2_idx]
        assert all(x > 0 for x in g2)
        abs_Z2_EC = [[abs(int(Z2_obj[e, c])) for c in C2_idx] for e in E2_idx]
        row_s2 = [sum(row) for row in abs_Z2_EC]
        eps2 = max(
            sum((int(w2[E2_idx[ei]]) * abs_Z2_EC[ei][ci] * row_s2[ei] + g2[ei] - 1) // g2[ei] for ei in range(len(E2_idx)))
            for ci in range(len(C2_idx))
        )
        Z_rem = np.empty((len(C2_idx), len(C2_idx)), dtype=object)
        for a_i, ci in enumerate(C2_idx):
            for b_i, cj in enumerate(C2_idx):
                Z_rem[a_i, b_i] = int(Z2_obj[ci, cj]) - (eps2 if a_i == b_i else 0)
        return bareiss_neg_count(Z_rem)
    return bareiss_neg_count(Z2_obj)


def exact_inertia_upper_bound(A_csr, P, lift_supp=None, lift_vecs=None, lift_mu_P=0):
    """Certified zero-float upper bound on neg(A_csr + lift_mu_P * V @ V^T)."""
    if A_csr.shape[0] > 4000 and lift_vecs is not None:
        neg1 = _exact_inertia_pass(A_csr, P, lift_supp, lift_vecs, lift_mu_P, k_steps=1)
        if neg1 == 0:
            return 0
        neg0 = _exact_inertia_pass(A_csr, P, lift_supp, lift_vecs, lift_mu_P, k_steps=0)
        return min(neg1, neg0)
    neg = _exact_inertia_pass(A_csr, P, lift_supp, lift_vecs, lift_mu_P, k_steps=0)
    if neg > 0 and A_csr.shape[0] > 200:
        neg1 = _exact_inertia_pass(A_csr, P, lift_supp, lift_vecs, lift_mu_P, k_steps=1)
        if neg1 < neg:
            return neg1
    return neg
