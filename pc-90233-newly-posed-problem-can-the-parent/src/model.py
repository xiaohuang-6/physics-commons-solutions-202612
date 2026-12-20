"""Cu4O12 three-band Hubbard Hamiltonian, D4 x Z2 symmetry reduction, and rational transforms."""
from fractions import Fraction as Q
from itertools import combinations
import numpy as np
import scipy.sparse as sp

CU = ((0, 0), (0, 2), (2, 0), (2, 2))
O_SITES = tuple(sorted({
    (cx + dx, cy + dy)
    for cx, cy in CU
    for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))
}))
SITES = CU + O_SITES
SITE_IDX = {xy: k for k, xy in enumerate(SITES)}


def _build_hopping_and_bonds():
    t = np.zeros((16, 16), dtype=np.int64)
    cu_o_bonds = []
    for ci, (cx, cy) in enumerate(CU):
        nbrs = []
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            oj = SITE_IDX[(cx + dx, cy + dy)]
            sj = -dx - dy
            nbrs.append((oj, dx, dy, sj))
            cu_o_bonds.append((ci, oj))
            t[ci, oj] = t[oj, ci] = 1335 * sj
        for a in range(4):
            for b in range(a + 1, 4):
                ja, dxa, dya, sa = nbrs[a]
                jb, dxb, dyb, sb = nbrs[b]
                t_val = (-680 if (dxa * dxb + dya * dyb) == 0 else 126) * sa * sb
                t[ja, jb] = t[jb, ja] = t_val
    hop_pairs = tuple(
        (i, j, int(t[i, j]))
        for i in range(16)
        for j in range(i + 1, 16)
        if t[i, j] != 0
    )
    return t, tuple(cu_o_bonds), hop_pairs


T_INT, CU_O_BONDS, HOP_PAIRS = _build_hopping_and_bonds()


def _make_sym(fn_xy, sign_fn):
    perm = tuple(SITE_IDX[fn_xy(x, y)] for x, y in SITES)
    sgn = tuple(sign_fn(x, y) for x, y in SITES)
    return perm, sgn


GX = _make_sym(lambda x, y: (2 - x, y), lambda x, y: -1 if ((x, y) not in CU and y in (0, 2)) else 1)
GY = _make_sym(lambda x, y: (x, 2 - y), lambda x, y: -1 if ((x, y) not in CU and x in (0, 2)) else 1)
GD = _make_sym(lambda x, y: (y, x), lambda x, y: 1)
ID_SYM = (tuple(range(16)), (1,) * 16)


def _compose(g1, g2):
    p1, s1 = g1
    p2, s2 = g2
    return (
        tuple(p1[p2[k]] for k in range(16)),
        tuple(s1[p2[k]] * s2[k] for k in range(16)),
    )


def _act_mask(m, perm, sgn):
    new_bits = []
    phase = 1
    tmp = m
    while tmp:
        lsb = tmp & -tmp
        i = lsb.bit_length() - 1
        tmp ^= lsb
        new_bits.append(perm[i])
        phase *= sgn[i]
    inv = 0
    nb = len(new_bits)
    for a in range(nb):
        ba = new_bits[a]
        for b in range(a + 1, nb):
            if ba > new_bits[b]:
                inv += 1
    if inv & 1:
        phase = -phase
    nm = 0
    for b in new_bits:
        nm |= (1 << b)
    return nm, phase


def build_orbit_block(n_up, n_dn, use_gd=True, chi_x=1, chi_y=1, chi_d=1, chi_sf=None):
    """Construct exact integer orbit-reduced block (m, di, T_op, R_op, T_sym, R_sym).

    Every basis vector is an orthogonal sum over a symmetry orbit with integer entries +-1
    and squared norm m[i] in 1..|G|.
    Diagonal matrix entries di[0..3] correspond to physical operators (H_d, H_U, H_Up, H_V),
    so H(d, U, Up, V) = T_op/1000 + diag(d*di[0] + U*di[1] + Up*di[2] + V*di[3]).
    R_op = S_- S_+ satisfies (diag(m) @ R_op) symmetric with integer eigenvalues
    {0, 2, 6} for n=4 (S_z=0), {0, 3} for n=3 (S_z=1/2), and {0, 3, 8} for n=5 (S_z=1/2).
    """
    ups = [sum(1 << i for i in c) for c in combinations(range(16), n_up)]
    dns = ups if n_up == n_dn else [sum(1 << i for i in c) for c in combinations(range(16), n_dn)]
    umap = {m: i for i, m in enumerate(ups)}
    dmap = umap if n_up == n_dn else {m: i for i, m in enumerate(dns)}
    nu, nd = len(ups), len(dns)
    dim_full = nu * nd

    g_spatial = [
        (ID_SYM, 1),
        (GX, chi_x),
        (GY, chi_y),
        (_compose(GX, GY), chi_x * chi_y),
    ]
    if use_gd:
        assert chi_x == chi_y, "1D D4 irrep with GD requires chi_x == chi_y"
        g_spatial = g_spatial + [(_compose(GD, g), chi_d * ch) for g, ch in g_spatial]

    u_imgs, d_imgs = [], []
    for (p, s), ch in g_spatial:
        um_s = [_act_mask(m, p, s) for m in ups]
        ui = np.array([umap[x[0]] for x in um_s], dtype=np.int32)
        us_a = np.array([x[1] for x in um_s], dtype=np.int8)
        u_imgs.append((ui, us_a, ch))
        if n_up == n_dn:
            d_imgs.append((ui, us_a, ch))
        else:
            dm_s = [_act_mask(m, p, s) for m in dns]
            di_a = np.array([dmap[x[0]] for x in dm_s], dtype=np.int32)
            ds_a = np.array([x[1] for x in dm_s], dtype=np.int8)
            d_imgs.append((di_a, ds_a, ch))

    g_ops = []
    sf_sign = (-1 if ((n_up * n_dn) & 1) else 1) * (chi_sf if chi_sf is not None else 1)
    for (ui, us_a, ch), (di_a, ds_a, _) in zip(u_imgs, d_imgs):
        perm = (ui[:, None] * nd + di_a[None, :]).ravel()
        sgn = (us_a[:, None] * ds_a[None, :]).ravel()
        g_ops.append((perm, sgn, ch))
        if chi_sf is not None:
            perm_sf = (di_a[None, :] * nd + ui[:, None]).ravel()
            g_ops.append((perm_sf, sgn, ch * sf_sign))

    min_idx = np.arange(dim_full, dtype=np.int32)
    valid = np.ones(dim_full, dtype=bool)
    idx_all = np.arange(dim_full, dtype=np.int32)
    for perm, sgn, ch in g_ops:
        valid[(perm == idx_all) & ((sgn * ch) != 1)] = False
        better = perm < min_idx
        min_idx[better] = perm[better]

    cand_reps = np.nonzero(valid & (min_idx == idx_all))[0]
    G_sz = len(g_ops)
    P_rep = np.empty((G_sz, len(cand_reps)), dtype=np.int32)
    S_rep = np.empty((G_sz, len(cand_reps)), dtype=np.int8)
    for gi, (perm, sgn, ch) in enumerate(g_ops):
        P_rep[gi] = perm[cand_reps]
        S_rep[gi] = sgn[cand_reps] * ch

    order = np.argsort(P_rep, axis=0)
    cols = np.arange(len(cand_reps))[None, :]
    P_sorted = P_rep[order, cols]
    S_sorted = S_rep[order, cols]
    bad = np.any((P_sorted[1:] == P_sorted[:-1]) & (S_sorted[1:] != S_sorted[:-1]), axis=0)
    good = ~bad
    reps = cand_reps[good]
    P_good = P_sorted[:, good]
    S_good = S_sorted[:, good]
    is_new = np.ones_like(P_good, dtype=bool)
    is_new[1:] = P_good[1:] != P_good[:-1]
    m_arr = is_new.sum(axis=0).astype(np.int64)

    d_red = len(reps)
    rep_of = np.full(dim_full, -1, dtype=np.int32)
    coef_of = np.zeros(dim_full, dtype=np.int8)
    r_ids = np.broadcast_to(np.arange(d_red, dtype=np.int32)[None, :], P_good.shape)
    rep_of[P_good[is_new]] = r_ids[is_new]
    coef_of[P_good[is_new]] = S_good[is_new]
    assert np.all(coef_of[reps] == 1)

    rep_u = np.array([ups[r // nd] for r in reps], dtype=np.uint32)
    rep_d = np.array([dns[r % nd] for r in reps], dtype=np.uint32)
    pop4 = np.array([k.bit_count() for k in range(16)], dtype=np.int64)
    pop12 = np.array([k.bit_count() for k in range(4096)], dtype=np.int64)
    n_cu = pop4[rep_u & 0xF] + pop4[rep_d & 0xF]
    docc_cu = pop4[(rep_u & rep_d) & 0xF]
    docc_o = pop12[(rep_u & rep_d) >> 4]
    H_V = np.zeros(d_red, dtype=np.int64)
    for ci, oj in CU_O_BONDS:
        H_V += (((rep_u >> ci) & 1) + ((rep_d >> ci) & 1)) * (((rep_u >> oj) & 1) + ((rep_d >> oj) & 1))
    di = np.vstack([-n_cu, -n_cu + docc_cu, docc_o, H_V]).astype(np.int64)

    rows_T, cols_T, vals_T = [], [], []
    pop16 = np.array([k.bit_count() for k in range(65536)], dtype=np.int64)
    for p, q, val in HOP_PAIRS:
        lo, hi = (p, q) if p < q else (q, p)
        btw_mask = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
        for is_dn in (False, True):
            r_spin = rep_d if is_dn else rep_u
            msk = np.nonzero(((r_spin >> p) & 1) ^ ((r_spin >> q) & 1))[0]
            if len(msk):
                sgn = np.where((pop16[r_spin[msk] & btw_mask] & 1) == 1, -1, 1)
                new_s = r_spin[msk] ^ ((1 << p) | (1 << q))
                mp_spin = dmap if is_dn else umap
                new_si = np.array([mp_spin[int(x)] for x in new_s], dtype=np.int32)
                full_t = ((reps[msk] // nd) * nd + new_si) if is_dn else (new_si * nd + (reps[msk] % nd))
                j_idx = rep_of[full_t]
                keep = j_idx >= 0
                rows_T.append(msk[keep])
                cols_T.append(j_idx[keep])
                vals_T.append(val * sgn[keep] * coef_of[full_t[keep]].astype(np.int64))

    T_op = sp.csr_matrix(
        (np.concatenate(vals_T), (np.concatenate(rows_T), np.concatenate(cols_T))),
        shape=(d_red, d_red),
        dtype=np.int64,
    )
    T_op.sum_duplicates()
    T_op.eliminate_zeros()

    diag_R = pop16[rep_d & ~rep_u].astype(np.int64)
    rows_R = [np.arange(d_red, dtype=np.int32)]
    cols_R = [np.arange(d_red, dtype=np.int32)]
    vals_R = [diag_R]
    if n_dn > 0 and (16 - n_up) > 0:
        for k in range(d_red):
            mu, md = int(rep_u[k]), int(rep_d[k])
            ti = mu & ~md
            mj = md & ~mu
            while ti:
                bi = ti & -ti
                i = bi.bit_length() - 1
                ti ^= bi
                tj = mj
                while tj:
                    bj = tj & -tj
                    j = bj.bit_length() - 1
                    tj ^= bj
                    lo, hi = (i, j) if i < j else (j, i)
                    btw = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
                    su = -1 if ((mu & btw).bit_count() & 1) else 1
                    sd = -1 if ((md & btw).bit_count() & 1) else 1
                    full_t = umap[mu ^ (1 << i) ^ (1 << j)] * nd + dmap[md ^ (1 << i) ^ (1 << j)]
                    j_col = int(rep_of[full_t])
                    if j_col >= 0:
                        rows_R.append(np.array([k], dtype=np.int32))
                        cols_R.append(np.array([j_col], dtype=np.int32))
                        vals_R.append(np.array([-su * sd * int(coef_of[full_t])], dtype=np.int64))
    R_op = sp.csr_matrix(
        (np.concatenate(vals_R), (np.concatenate(rows_R), np.concatenate(cols_R))),
        shape=(d_red, d_red),
        dtype=np.int64,
    )
    R_op.sum_duplicates()
    R_op.eliminate_zeros()

    dm = sp.diags(m_arr, format="csr")
    T_sym = (dm @ T_op).tocsr()
    R_sym = (dm @ R_op).tocsr()
    assert (T_sym - T_sym.T).nnz == 0
    assert (R_sym - R_sym.T).nnz == 0
    return {
        "m": m_arr,
        "di": di,
        "T_op": T_op,
        "R_op": R_op,
        "T_sym": T_sym,
        "R_sym": R_sym,
        "dim": d_red,
    }


# Active 8 blocks ordered matching E[0..4] (n=4 levels a,b,c,d,f), E[5] (n=3), E[6] (n=5 S=1/2), E[7] (n=5 S=3/2)
ACTIVE_STATES = (
    ("n4_S0_B2",  4, 2, 2, True,   1,  1, -1,  1,    0, 10, (0, 2, 6)),
    ("n4_S1_A2",  4, 2, 2, True,  -1, -1, -1, -1,    1,  0, (0, 2, 6)),
    ("n4_S0_A1",  4, 2, 2, True,   1,  1,  1,  1,    0,  0, (0, 2, 6)),
    ("n4_S1_E",   4, 2, 2, False,  1, -1,  0, -1,    1,  0, (0, 2, 6)),
    ("n4_S2_B2",  4, 4, 0, True,   1,  1, -1, None,  6,  0, (6,)),
    ("n3_S12_E",  3, 2, 1, False,  1, -1,  0, None,  0,  0, (0, 3)),
    ("n5_S12_E",  5, 3, 2, False,  1, -1,  0, None,  0, 10, (0, 3, 8)),
    ("n5_S32_A2", 5, 4, 1, True,  -1, -1, -1, None,  3,  0, (3, 8)),
)

# Exhaustive symmetry-sector partition of n=4 (2,2), n=3 (2,1), n=5 (3,2) for global completeness proofs:
# (label, N_holes, nu, nd, use_gd, cx, cy, cd, csf, mult, spin_pen, max_neg_allowed)
COMPLETE_SPECTRUM_SECTORS = (
    # n=4 (2,2): sum(mult * dim) must equal C(16,2)^2 = 14400
    ("n4_B2_sf+", 4, 2, 2, True,   1,  1, -1,  1, 1,  2, 1),  # S=0 ground state (S=2 shifted +12 eV; S=0 unshifted)
    ("n4_A2_sf-", 4, 2, 2, True,  -1, -1, -1, -1, 1,  0, 1),  # S=1 state b
    ("n4_A1_sf+", 4, 2, 2, True,   1,  1,  1,  1, 1,  0, 1),  # S=0 state c
    ("n4_E_sf-",  4, 2, 2, False,  1, -1,  0, -1, 2,  0, 1),  # S=1 doubly degenerate state d
    ("n4_B2_noR", 4, 2, 2, True,   1,  1, -1,  1, 1,  0, 2),  # B2 sf+ unshifted: contains S=0 and S=2 (<=2 total)
    ("n4_B2_sf-", 4, 2, 2, True,   1,  1, -1, -1, 1,  0, 0),
    ("n4_A2_sf+", 4, 2, 2, True,  -1, -1, -1,  1, 1,  0, 0),
    ("n4_A1_sf-", 4, 2, 2, True,   1,  1,  1, -1, 1,  0, 0),
    ("n4_B1_sf+", 4, 2, 2, True,  -1, -1,  1,  1, 1,  0, 0),
    ("n4_B1_sf-", 4, 2, 2, True,  -1, -1,  1, -1, 1,  0, 0),
    ("n4_E_sf+",  4, 2, 2, False,  1, -1,  0,  1, 2,  0, 0),
    # n=3 (2,1): sum(mult * dim) must equal C(16,2)*16 = 1920
    ("n3_E",      3, 2, 1, False,  1, -1,  0, None, 2, 0, 1),
    ("n3_A1",     3, 2, 1, True,   1,  1,  1, None, 1, 0, 0),
    ("n3_A2",     3, 2, 1, True,  -1, -1, -1, None, 1, 0, 0),
    ("n3_B1",     3, 2, 1, True,  -1, -1,  1, None, 1, 0, 0),
    ("n3_B2",     3, 2, 1, True,   1,  1, -1, None, 1, 0, 0),
    # n=5 (3,2): sum(mult * dim) must equal C(16,3)*C(16,2) = 67200
    ("n5_E",      5, 3, 2, False,  1, -1,  0, None, 2, 0, 1),  # S=1/2 ground state (S=3/2 in E >= +0.8 eV)
    ("n5_A2",     5, 3, 2, True,  -1, -1, -1, None, 1, 0, 1),  # S=3/2 ground state
    ("n5_A1",     5, 3, 2, True,   1,  1,  1, None, 1, 0, 0),
    ("n5_B1",     5, 3, 2, True,  -1, -1,  1, None, 1, 0, 0),
    ("n5_B2",     5, 3, 2, True,   1,  1, -1, None, 1, 0, 0),
    # n=5 (5,0) pure S=5/2: sum(mult * dim) must equal C(16,5) = 4368
    ("n5_50_E",   5, 5, 0, False,  1, -1,  0, None, 2, 0, 0),
    ("n5_50_A1",  5, 5, 0, True,   1,  1,  1, None, 1, 0, 0),
    ("n5_50_A2",  5, 5, 0, True,  -1, -1, -1, None, 1, 0, 0),
    ("n5_50_B1",  5, 5, 0, True,  -1, -1,  1, None, 1, 0, 0),
    ("n5_50_B2",  5, 5, 0, True,   1,  1, -1, None, 1, 0, 0),
)

# Direct highest-weight blocks matching ACTIVE_STATES[4] (n4_S2_B2) and ACTIVE_STATES[7] (n5_S32_A2):
SPIN_AUX_SECTORS = (
    ("n4_40_B2",  4, 4, 0, True,   1,  1, -1, None, 1, 0, 1),
    ("n5_41_A2",  5, 4, 1, True,  -1, -1, -1, None, 1, 0, 1),
)

# Exact 10^-4 outer trapezoid vertices containing the full problem domain D0
D0_HAT_UD_CORNERS = (
    (Q("5.6309"), Q("-0.5410")),
    (Q("5.6309"), Q("0.3830")),
    (Q("6.7100"), Q("-0.5410")),
    (Q("6.7100"), Q("-0.0378")),
)

# Exact 10^-2 rational global linear cuts C_{N,D0} for H_raw(p) - N*a across D0_hat
D0_CUT_COEFFS = {
    4: (Q(-828, 100), Q(-729, 100), Q(-730, 100), Q(0), Q(27, 100)),
    3: (Q(-744, 100), Q(-547, 100), Q(-546, 100), Q(0), Q(14, 100)),
    5: (Q(-1313, 100), Q(-874, 100), Q(-842, 100), Q(3, 100), Q(111, 100)),
}


def d0_hat_vertices():
    """Return the 16 exact rational vertices of outer polytope D0_hat >= D0 as (d, U, Up, V)."""
    return [
        (d, U, Up, V)
        for (U, d) in D0_HAT_UD_CORNERS
        for Up in (Q(0), Q(5))
        for V in (Q(0), Q(3, 2))
    ]


def d0_hat_cut(N, d, U, Up, V):
    """Exact rational global linear cut C_{N,D0}(d, U, Up, V) for H_raw across D0_hat."""
    c0, c1, c2, c3, c4 = D0_CUT_COEFFS[N]
    return c0 + c1 * d + c2 * U + c3 * Up + c4 * V + N * (U + d)


def uniform_cut_d0_aux(N, u, w, h, j):
    """Evaluate C_{N,D0} in auxiliary coordinates (u, w, h, j)."""
    d, U, Up, V = phys_from_aux(u, w, h, j)
    return d0_hat_cut(N, d, U, Up, V)


def phys_from_aux(u, w, h, j):
    """Exact affine map from auxiliary coordinates (u, w, h, j) to physical (d, U, Up, V)."""
    U = Q(6) + u
    Up = w
    d = Q(8, 100) - Q(96, 100) * u - Q(20, 100) * w + h
    V = Q(18, 100) - Q(33, 100) * u + Q(13, 100) * w + j
    return (d, U, Up, V)


def aux_from_phys(d, U, Up, V):
    """Exact inverse affine map from physical (d, U, Up, V) to auxiliary (u, w, h, j)."""
    u = U - Q(6)
    w = Up
    a = U + d
    h = a - Q(608, 100) + w / 5 - u / 25
    j = V - Q(18, 100) - Q(13, 100) * w + Q(33, 100) * u
    return (u, w, h, j)


def uniform_cut(N, u, w, h, j):
    """Exact rational spectral cut C_N(p) separating low-lying multiplet from higher excitations."""
    a = Q(608, 100) + Q(4, 100) * u - Q(20, 100) * w + h
    V = Q(18, 100) - Q(33, 100) * u + Q(13, 100) * w + j
    if N == 4:
        return Q(-371, 100) + Q(608, 1000) * (a - 6) + Q(227, 1000) * (V - Q(75, 100)) - 4 * a
    if N == 3:
        return (-41075 - 174 * u - 988 * w + 6383 * h + 1251 * j) * Q(1, 10000) - 3 * a
    if N == 5:
        return (-32903 - 435 * u - 858 * w + 13379 * h + 11525 * j) * Q(1, 10000) - 5 * a
    raise ValueError(f"Unsupported N={N}")


def exact_ols_weights():
    """Return exact rational OLS matrix M, pseudoinverse, c1, c2, and residual basis w1, w2."""
    S_lbl = [0, 1, 0, 1, 1, 2]
    z_lbl = [Q(1, 2), Q(1, 2), Q(-3, 2), Q(-1, 2), Q(-1, 2), Q(1, 2)]
    q_lbl = [2, -2, -2, 0, 0, 2]
    M = []
    for S, z, q in zip(S_lbl, z_lbl, q_lbl):
        a = Q(S * (S + 1) - 3, 2)
        M.append([Q(1), a - z, z, (Q(q) - Q(1, 4) - a) / 4])
    MtM = [[sum(M[k][r] * M[k][c] for k in range(6)) for c in range(4)] for r in range(4)]
    aug = [MtM[r][:] + [Q(1 if r == c else 0) for c in range(4)] for r in range(4)]
    for i in range(4):
        piv = aug[i][i]
        aug[i] = [x / piv for x in aug[i]]
        for r in range(4):
            if r != i:
                f = aug[r][i]
                aug[r] = [aug[r][j] - f * aug[i][j] for j in range(8)]
    inv = [row[4:] for row in aug]
    pinv = [[sum(inv[r][c] * M[k][c] for c in range(4)) for k in range(6)] for r in range(4)]
    c1 = [2360 * (pinv[1][k] - 3 * pinv[2][k] - Q(1, 4) * pinv[3][k]) for k in range(6)]
    c2 = [2360 * (pinv[1][k] - 2 * pinv[2][k]) for k in range(6)]
    w1 = [Q(0), Q(0), Q(0), Q(1), Q(-1), Q(0)]
    w2 = [Q(1), Q(0), Q(3), Q(-3), Q(-3), Q(2)]
    return M, pinv, c1, c2, w1, w2
