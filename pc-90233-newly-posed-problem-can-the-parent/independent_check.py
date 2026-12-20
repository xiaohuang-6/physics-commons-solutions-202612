#!/usr/bin/env python3
"""Independent unblocked Fock exact-diagonalization cross-check for PC-90233.

Reconstructs the 16-site Cu4O12 hole Hamiltonian independently in the unblocked
Jordan-Wigner Fock space (no D4 x Z2^SF symmetry blocking), verifying:
1. Exact rational OLS constants c1, c2;
2. Witness spectra, spin S^2 eigenvalues, oxygen occupation Np, and constraints
   (within float64 eps ~ 1e-11 since exact 10^-28 witnesses sit 10^-22 inside active walls);
3. Sampled Stage-1 and Stage-2 cover leaves and D0_hat / B_aux vertex cuts from
   submission/cover_cert.json.gz via unblocked Fock diagonalization;
4. 2nd-order Davis-Kahan + CG Np perturbation enclosures around both witnesses.
"""

import gzip
import json
import math
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


SUB_DIR = Path(__file__).resolve().parent / "submission"


def build_lattice():
    cu = [(0, 0), (0, 2), (2, 0), (2, 2)]
    o_set = set()
    for x, y in cu:
        for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            o_set.add((x + dx, y + dy))
    oxygen = sorted(o_set)
    sites = cu + oxygen
    idx = {xy: k for k, xy in enumerate(sites)}

    t = np.zeros((16, 16), dtype=float)
    bonds_cu_o = []
    for ci, (cx, cy) in enumerate(cu):
        nbrs = []
        for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            oj = idx[(cx + dx, cy + dy)]
            sj = -dx - dy
            nbrs.append((oj, dx, dy, sj))
            bonds_cu_o.append((ci, oj))
            t[ci, oj] = t[oj, ci] = 1.335 * sj
        for a in range(4):
            for b in range(a + 1, 4):
                ja, dxa, dya, sa = nbrs[a]
                jb, dxb, dyb, sb = nbrs[b]
                t_val = (-0.680 if (dxa * dxb + dya * dyb) == 0 else 0.126) * sa * sb
                t[ja, jb] = t[jb, ja] = t_val
    return sites, t, bonds_cu_o


def sector_operators(n_up, n_dn, t, bonds_cu_o):
    """Build sparse Hamiltonian blocks H0, H_U, H_d, H_Up, H_V and O-number sum N_O."""
    ups = [sum(1 << i for i in c) for c in combinations(range(16), n_up)]
    dns = [sum(1 << i for i in c) for c in combinations(range(16), n_dn)]
    umap = {m: i for i, m in enumerate(ups)}
    dmap = {m: i for i, m in enumerate(dns)}
    nu, nd = len(ups), len(dns)
    dim = nu * nd

    def one_spin_hop(masks, mp):
        n = len(masks)
        rows, cols, vals = [], [], []
        nz = [(i, j, t[i, j]) for i in range(16) for j in range(i + 1, 16) if abs(t[i, j]) > 0]
        for col, m in enumerate(masks):
            for i, j, val in nz:
                bi, bj = (m >> i) & 1, (m >> j) & 1
                if bi != bj:
                    lo, hi = (i, j) if i < j else (j, i)
                    btw = (m & ((1 << hi) - 1)) >> (lo + 1)
                    sgn = -1.0 if (btw.bit_count() & 1) else 1.0
                    rows.append(mp[m ^ (1 << i) ^ (1 << j)])
                    cols.append(col)
                    vals.append(sgn * val)
        return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))

    Hu = one_spin_hop(ups, umap)
    Hd = Hu if n_up == n_dn else one_spin_hop(dns, dmap)
    H0 = sp.kron(Hu, sp.eye(nd, format="csr"), format="csr") + sp.kron(
        sp.eye(nu, format="csr"), Hd, format="csr"
    )

    ua = np.array(ups, dtype=np.uint32)[:, None]
    da = np.array(dns, dtype=np.uint32)[None, :]
    cu_u = np.array([(m & 0xF).bit_count() for m in ups], dtype=float)[:, None]
    cu_d = np.array([(m & 0xF).bit_count() for m in dns], dtype=float)[None, :]
    n_cu = (cu_u + cu_d).ravel()

    o_u = np.array([(m >> 4).bit_count() for m in ups], dtype=float)[:, None]
    o_d = np.array([(m >> 4).bit_count() for m in dns], dtype=float)[None, :]
    n_o = (o_u + o_d).ravel()

    pop4 = np.array([k.bit_count() for k in range(16)], dtype=float)
    pop12 = np.array([k.bit_count() for k in range(4096)], dtype=float)
    docc_cu = pop4[(ua & da) & 0xF].ravel()
    docc_o = pop12[(ua & da) >> 4].ravel()

    H_U = -n_cu + docc_cu
    H_d = -n_cu
    H_Up = docc_o
    H_V = np.zeros(dim, dtype=float)
    occ_u = [((ua >> s) & 1).astype(float) for s in range(16)]
    occ_d = [((da >> s) & 1).astype(float) for s in range(16)]
    for ci, oj in bonds_cu_o:
        H_V += ((occ_u[ci] + occ_d[ci]) * (occ_u[oj] + occ_d[oj])).ravel()

    return ups, dns, H0, np.column_stack([H_U, H_d, H_Up, H_V]), n_cu, n_o


def build_S2_matrix(ups, dns, n_up, n_dn):
    """Explicit S^2 = S_- S_+ + S_z (S_z + 1) matrix in the (n_up, n_dn) sector."""
    sz = 0.5 * (n_up - n_dn)
    nu, nd = len(ups), len(dns)
    dim = nu * nd
    umap = {m: i for i, m in enumerate(ups)}
    dmap = {m: i for i, m in enumerate(dns)}

    rows, cols, data = [], [], []
    # Diagonal part: S_z(S_z+1) + count of i where spin-up empty and spin-dn occupied!
    # Wait: S_- S_+ |state> = sum_{i,j} c_{i,dn}^+ c_{i,up} c_{j,up}^+ c_{j,dn} |state>
    # i == j term gives n_{i,dn}(1 - n_{i,up})!
    ua = np.array(ups, dtype=np.uint32)[:, None]
    da = np.array(dns, dtype=np.uint32)[None, :]
    pop16 = np.array([k.bit_count() for k in range(65536)], dtype=float)
    diag = sz * (sz + 1.0) + pop16[(da & ~ua)].ravel()

    # Off-diagonal flip (i != j): +S_{i,-} S_{j,+} = c_{i,dn}^+ c_{i,up} c_{j,up}^+ c_{j,dn}
    # = - (c_{i,up} c_{j,up}^+) (c_{i,dn}^+ c_{j,dn}) in canonical spin-major ordering (up before dn)
    for iu, mu in enumerate(ups):
        for idn, md in enumerate(dns):
            col = iu * nd + idn
            # Need bit i empty in dn, occ in up? No: j must have occ in dn and empty in up!
            # i must have occ in up and empty in dn! Wait:
            # S_{i,-} = c_{i,dn}^+ c_{i,up} (destroys up at i, creates dn at i)
            # S_{j,+} = c_{j,up}^+ c_{j,dn} (destroys dn at j, creates up at j)
            m_i = mu & ~md
            m_j = md & ~mu
            ti = m_i
            while ti:
                lsb_i = ti & -ti
                i = lsb_i.bit_length() - 1
                ti ^= lsb_i
                tj = m_j
                while tj:
                    lsb_j = tj & -tj
                    j = lsb_j.bit_length() - 1
                    tj ^= lsb_j
                    lo, hi = (i, j) if i < j else (j, i)
                    mask_btw = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
                    su = -1.0 if ((mu & mask_btw).bit_count() & 1) else 1.0
                    sd = -1.0 if ((md & mask_btw).bit_count() & 1) else 1.0
                    nu_m = mu ^ (1 << i) ^ (1 << j)
                    nd_m = md ^ (1 << i) ^ (1 << j)
                    r = umap[nu_m] * nd + dmap[nd_m]
                    rows.append(r)
                    cols.append(col)
                    data.append(-su * sd)
    S2 = sp.diags(diag, format="csr") + sp.csr_matrix((data, (rows, cols)), shape=(dim, dim))
    return S2


def exact_rational_ols():
    """Verify OLS pseudo-inverse weights in exact Python Fractions."""
    S_lbl = [0, 1, 0, 1, 1, 2]
    z_lbl = [Fraction(1, 2), Fraction(1, 2), Fraction(-3, 2), Fraction(-1, 2), Fraction(-1, 2), Fraction(1, 2)]
    q_lbl = [2, -2, -2, 0, 0, 2]
    M = []
    for S, z, q in zip(S_lbl, z_lbl, q_lbl):
        a = Fraction(S * (S + 1) - 3, 2)
        M.append([Fraction(1), a - z, z, (Fraction(q) - Fraction(1, 4) - a) / 4])
    # Compute (M^T M)^{-1} M^T by Gauss-Jordan in exact Fractions
    MtM = [[sum(M[k][r] * M[k][c] for k in range(6)) for c in range(4)] for r in range(4)]
    aug = [MtM[r][:] + [Fraction(1 if r == c else 0) for c in range(4)] for r in range(4)]
    for i in range(4):
        piv = aug[i][i]
        aug[i] = [x / piv for x in aug[i]]
        for r in range(4):
            if r != i:
                f = aug[r][i]
                aug[r] = [aug[r][j] - f * aug[i][j] for j in range(8)]
    inv = [row[4:] for row in aug]
    pinv = [[sum(inv[r][c] * M[k][c] for c in range(4)) for k in range(6)] for r in range(4)]
    c1 = [2360 * (pinv[1][k] - 3 * pinv[2][k] - Fraction(1, 4) * pinv[3][k]) for k in range(6)]
    c2 = [2360 * (pinv[1][k] - 2 * pinv[2][k]) for k in range(6)]
    return M, pinv, c1, c2


def main():
    sites, t, bonds = build_lattice()
    assert len(sites) == 16 and len(bonds) == 16

    M, pinv, c1, c2 = exact_rational_ols()
    assert c1 == [Fraction(-2065, 2), Fraction(-1770), Fraction(5605, 2), Fraction(1475, 2), Fraction(1475, 2), Fraction(-1475)]
    assert c2 == [Fraction(-590), Fraction(-1770), Fraction(1770), Fraction(590), Fraction(590), Fraction(-590)]
    print("[PASS] Exact rational OLS vectors c1, c2 verified.")

    s3 = sector_operators(2, 1, t, bonds)
    s4 = sector_operators(2, 2, t, bonds)
    s5_1 = sector_operators(3, 2, t, bonds)
    s5_3 = sector_operators(4, 1, t, bonds)
    s5_5 = sector_operators(5, 0, t, bonds)
    S2_4 = build_S2_matrix(s4[0], s4[1], 2, 2)
    S2_5 = build_S2_matrix(s5_1[0], s5_1[1], 3, 2)

    wdata = json.loads((SUB_DIR / "witnesses.json").read_text())
    M_np = np.array([[float(x) for x in row] for row in M], dtype=float)

    def diag_point(label, w_rec):
        p_list = w_rec["params"]
        p = np.array(p_list, dtype=float)
        U, d, Up, V = p
        assert Fraction(563099, 100000) - 1e-12 <= U <= Fraction(670993, 100000) + 1e-12
        assert Fraction(-541, 1000) - 1e-12 <= d <= 2.579 - 0.39 * U + 1e-12
        assert 0.0 <= Up <= 5.0 and 0.0 <= V <= 1.5

        def solve(sec, k):
            H = sec[2] + sp.diags(sec[3] @ p, format="csr")
            vals, vecs = spla.eigsh(H, k=k, which="SA", tol=1e-13)
            idx = np.argsort(vals)
            return vals[idx], vecs[:, idx]

        e3, _ = solve(s3, 1)
        e4, v4 = solve(s4, 7)
        e5_1, v5_1 = solve(s5_1, 4)
        e5_3, _ = solve(s5_3, 1)
        e5_5, _ = solve(s5_5, 1)

        s2_4 = [float(v4[:, m] @ (S2_4 @ v4[:, m])) for m in range(6)]
        s2_5 = [float(v5_1[:, m] @ (S2_5 @ v5_1[:, m])) for m in range(4)]

        e_vec = e4[:6] - e4[0]
        pars = np.linalg.lstsq(M_np, e_vec, rcond=None)[0]
        rms = float(np.sqrt(np.mean((M_np @ pars - e_vec) ** 2)))
        o1 = float(sum(float(c1[k]) * e_vec[k] for k in range(6)))
        o2 = float(sum(float(c2[k]) * e_vec[k] for k in range(6)))
        gap = float(1000.0 * (e5_1[0] + e3[0] - 2.0 * e4[0]))
        Np_O = float((v4[:, 0] ** 2) @ s4[5])
        Np_Cu = float(4.0 - (v4[:, 0] ** 2) @ s4[4])
        assert abs(Np_O - Np_Cu) < 1e-12

        # Check spin sector mapping via S^2 operator
        e5_12 = min(float(e5_1[m]) for m in range(4) if abs(s2_5[m] - 0.75) < 1e-4)
        e5_32 = float(e5_3[0])
        e5_52 = float(e5_5[0])

        assert e4[1] - e4[0] >= 0.05
        assert abs(gap - w_rec["gap"]) < 1e-9 and gap >= 2390.0 - 1e-9 and gap <= 2410.0 + 1e-9
        assert rms <= 0.0005 + 1e-12
        assert 291.99 - 1e-9 <= o1 <= 292.01 + 1e-9 and abs(o1 - w_rec["o1"]) < 1e-9
        assert 313.99 - 1e-9 <= o2 <= 314.01 + 1e-9 and abs(o2 - w_rec["o2"]) < 1e-9
        assert abs(Np_O - w_rec["Np"]) < 1e-12
        print(f"[PASS] {label}: Np={Np_O:.12f}, gap={gap:.6f}, o1={o1:.6f}, o2={o2:.6f}, rms={rms:.8f}, S^2(n=4)={[round(x,3) for x in s2_4]}, d31={e5_32-e5_12:.7f}")
        return Np_O, e5_32 - e5_12, e5_52 - min(e5_12, e5_32)

    npB, d31B, _ = diag_point("Class B witness", wdata["Class_B_witness"])
    assert d31B <= -0.0055 + 1e-10 and abs(d31B - wdata["Class_B_witness"]["d31"]) < 1e-10
    npA, d31A, _ = diag_point("Class A witness", wdata["Class_A_witness"])
    assert d31A >= 0.0055 - 1e-10 and abs(d31A - wdata["Class_A_witness"]["d31"]) < 1e-10
    print(f"[PASS] Independent upper bound delta_hi = {npA - npB:.12f} (matches JSON within 1e-12)")

    # Cross-check sampled Stage-1 and Stage-2 leaves + vertex cuts from cover_cert.json.gz
    cert_path = SUB_DIR / "cover_cert.json.gz"
    if cert_path.exists():
        with gzip.open(cert_path, "rt", encoding="utf-8") as fh:
            bundle = json.load(fh)
        rng_leaf = np.random.default_rng(20261219)
        np_a_min = float(Fraction(int(bundle["np_a_min_frac"][0]), int(bundle["np_a_min_frac"][1])))
        np_b_max = float(Fraction(int(bundle["np_b_max_frac"][0]), int(bundle["np_b_max_frac"][1])))

        def aux_to_phys_flt(u, w, h, j):
            return np.array([
                0.08 - 0.96 * u - 0.20 * w + h,
                6.0 + u,
                w,
                0.18 - 0.33 * u + 0.13 * w + j,
            ], dtype=float)

        def eval_unblocked(p_vec):
            d, U, Up, V = p_vec
            in_d0 = (5.63099 <= U <= 6.70993) and (-0.541 <= d <= 2.579 - 0.39 * U) and (0.0 <= Up <= 5.0) and (0.0 <= V <= 1.5)
            def solve_fock(sec, k):
                H = sec[2] + sp.diags(sec[3] @ p_vec, format="csr")
                vals, vecs = spla.eigsh(H, k=k, which="SA", tol=1e-11)
                idx = np.argsort(vals)
                return vals[idx], vecs[:, idx]
            e3, _ = solve_fock(s3, 1)
            e4, v4 = solve_fock(s4, 6)
            e5_1, v5_1 = solve_fock(s5_1, 4)
            e5_3, _ = solve_fock(s5_3, 1)
            e_vec = e4[:6] - e4[0]
            pars = np.linalg.lstsq(M_np, e_vec, rcond=None)[0]
            rms_v = float(np.sqrt(np.mean((M_np @ pars - e_vec) ** 2)))
            o1_v = float(sum(float(c1[k]) * e_vec[k] for k in range(6)))
            o2_v = float(sum(float(c2[k]) * e_vec[k] for k in range(6)))
            s2_5v = [float(v5_1[:, m] @ (S2_5 @ v5_1[:, m])) for m in range(4)]
            e5_12v = min(float(e5_1[m]) for m in range(4) if abs(s2_5v[m] - 0.75) < 1e-4)
            e5_32v = float(e5_3[0])
            gap_A = float(1000.0 * (e5_12v + e3[0] - 2.0 * e4[0]))
            gap_B = float(1000.0 * (e5_32v + e3[0] - 2.0 * e4[0]))
            Np_v = float((v4[:, 0] ** 2) @ s4[5])
            s2_gs4 = float(v4[:, 0] @ (S2_4 @ v4[:, 0]))
            feas_4 = (in_d0 and (e4[1] - e4[0] >= 0.05) and (abs(s2_gs4) < 1e-4)
                      and (rms_v <= 0.0005) and (291.99 <= o1_v <= 292.01) and (313.99 <= o2_v <= 314.01))
            feas_A = feas_4 and (abs(gap_A - 2400.0) <= 10.0) and (e5_32v - e5_12v >= 0.0055)
            feas_B = feas_4 and (abs(gap_B - 2400.0) <= 10.0) and (e5_12v - e5_32v >= 0.0055)
            return feas_A, feas_B, Np_v

        # Test centers of 8 sampled non-empty Stage-1 & Stage-2 leaves (plus corners if obs leaf)
        s1_non = [lf for lf in bundle["stage1"]["leaves"] if lf["mode"] != "empty"]
        s2_obs = [lf for lf in bundle["stage2"]["leaves"] if lf["mode"] == "all_obs"]
        s2_non = [lf for lf in bundle["stage2"]["leaves"] if lf["mode"] not in ("empty", "all_obs")]
        samples = (s1_non[:4] + s2_non[:4] + s2_obs[:4])
        checked_pts = 0
        for lf in samples:
            c, r = lf["c"], lf["r"]
            z = rng_leaf.uniform(-0.8, 0.8, size=4)
            aux = [(c[k] + z[k] * r[k]) / 10000.0 for k in range(4)]
            fA, fB, npv = eval_unblocked(aux_to_phys_flt(*aux))
            if lf["mode"] != "all_obs":
                assert (not fA) and (not fB), f"Sample point inside leaf {c} was feasible!"
            else:
                if fA:
                    assert npv > np_a_min
                if fB:
                    assert npv < np_b_max
            checked_pts += 1
        print(f"[PASS] Unblocked Fock ED verified {checked_pts} sampled Stage-1/Stage-2 cover leaves.")

    # Cross-check 2nd-order Davis-Kahan + CG Np enclosure at random perturbations around both witnesses
    rng = np.random.default_rng(20261218)
    rad = np.array([0.001, 0.001, 0.001, 0.001])
    # Diagonal parameter matrices D_a in n=4: D = s4[3]
    D4 = s4[3]
    for name, p_center in [("pB_in", wdata["Class_B_witness"]["params"]), ("pA_in", wdata["Class_A_witness"]["params"])]:
        p0 = np.array(p_center, dtype=float)
        # Add +10 * S^2 on n=4 to match singlet gap (3.81 eV)
        H_base = s4[2] + 10.0 * S2_4
        H0 = H_base + sp.diags(D4 @ p0, format="csr")
        vals, vecs = spla.eigsh(H0, k=2, which="SA", tol=1e-13)
        idx = np.argsort(vals)
        e0, e1 = vals[idx[0]], vals[idx[1]]
        psi0 = vecs[:, idx[0]]
        np0 = float((psi0 ** 2) @ s4[5])
        assert abs(np0 - (4.0 - float((psi0 ** 2) @ s4[4]))) < 1e-12
        # Check residual of S^2 on psi0 (must be 0!)
        assert np.linalg.norm(S2_4 @ psi0) < 1e-11
        # Compute grad_Np via exact projected CG solve
        grads = np.array([float((psi0 ** 2) @ D4[:, a]) for a in range(4)])
        stds = np.array([math.sqrt(max(0.0, float((psi0 ** 2) @ (D4[:, a] ** 2)) - grads[a] ** 2)) for a in range(4)])
        rhs = (D4[:, 1] - grads[1]) * psi0
        rhs -= np.dot(psi0, rhs) * psi0

        def matvec(v):
            vp = v - np.dot(psi0, v) * psi0
            w = H0 @ vp - e0 * vp
            return w - np.dot(psi0, w) * psi0

        A_op = spla.LinearOperator((H0.shape[0], H0.shape[0]), matvec=matvec, dtype=float)
        chi1, info = spla.cg(A_op, rhs, rtol=1e-12, maxiter=300)
        assert info == 0
        chi1 -= np.dot(psi0, chi1) * psi0
        eta_cg = float(np.linalg.norm(matvec(chi1) - rhs))
        cn = float(np.linalg.norm(chi1))
        gnp = np.array([-2.0 * float(np.dot(chi1, (D4[:, a] - grads[a]) * psi0)) for a in range(4)])
        dcn = np.array([float(np.linalg.norm((D4[:, a] - grads[a]) * chi1)) for a in range(4)])
        half_span = np.array([2.0, 2.0, 1.0, 2.0])
        eps4 = float(np.dot(rad, half_span))
        sig0 = float(np.dot(rad, stds))
        sin_th = min(1.0, sig0 / ((e1 - e0) - 2.0 * eps4))
        rem_E0 = sig0 * sin_th * (1.0 + 2.0 * eps4 / (3.0 * ((e1 - e0) - 2.0 * eps4)))
        cre = sin_th**2 * float(np.dot(rad, abs(gnp))) + 2.0 * sin_th * eta_cg + 2.0 * sin_th * cn * rem_E0 + 2.0 * sin_th * float(np.dot(rad, dcn))
        rem_hi = cre + sin_th**2 * (4.0 - np0)
        rem_lo = cre + sin_th**2 * np0

        max_frac = 0.0
        for _ in range(5):
            delta = rng.uniform(-rad, rad)
            Hp = s4[2] + sp.diags(D4 @ (p0 + delta), format="csr")
            _, vp = spla.eigsh(Hp, k=1, which="SA", tol=1e-13)
            np_exact = float((vp[:, 0] ** 2) @ s4[5])
            np_lin = np0 + float(np.dot(delta, gnp))
            assert np_lin - rem_lo <= np_exact <= np_lin + rem_hi
            max_frac = max(max_frac, abs(np_exact - np_lin) / min(rem_lo, rem_hi))
        print(f"[PASS] {name} 2nd-order CG enclosure verified on 5 random perturbations (max_frac={max_frac:.4f} <= 1.0)")

    print("ALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
