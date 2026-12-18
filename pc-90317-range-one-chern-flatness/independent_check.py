#!/usr/bin/env python3
"""
Independent NumPy/SciPy numerical cross-check for PC-90317.
Completely separate implementation from verify.py (uses complex matrix
diagonalization, dense momentum grids, Nelder-Mead continuous refinement,
Fukui-Hatsugai-Suzuki Chern numbers, Berry curvature quadrature, SVD
subspace compression, LLL supercell discretization, and Voronoi search).
"""

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import json
import math
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import Voronoi


def chern_fhs(evecs, k):
    """Gauge-invariant Fukui-Hatsugai-Suzuki lattice Chern number for top k bands."""
    U = evecs[:, :, :, -k:]
    U1 = np.roll(U, -1, axis=0)
    U2 = np.roll(U, -1, axis=1)
    U12 = np.roll(np.roll(U, -1, axis=0), -1, axis=1)
    L1 = np.linalg.det(np.einsum("xyai,xyaj->xyij", U.conj(), U1))
    L2 = np.linalg.det(np.einsum("xyai,xyaj->xyij", U1.conj(), U12))
    L3 = np.linalg.det(np.einsum("xyai,xyaj->xyij", U12.conj(), U2))
    L4 = np.linalg.det(np.einsum("xyai,xyaj->xyij", U2.conj(), U))
    return float(np.sum(np.angle(L1 * L2 * L3 * L4)) / (2.0 * np.pi))


def eval_bloch_grid(modes_dict, M_grid):
    xs = np.arange(M_grid) / M_grid
    z1 = np.exp(2j * np.pi * xs)[:, None]
    z2 = np.exp(2j * np.pi * xs)[None, :]
    N = next(iter(modes_dict.values())).shape[0]
    H = np.zeros((M_grid, M_grid, N, N), dtype=complex)
    for (a, b), mat in modes_dict.items():
        H += ((z1 ** a) * (z2 ** b))[:, :, None, None] * mat[None, None, :, :]
    return H


def eval_bloch_point(modes_dict, x1, x2):
    z1 = np.exp(2j * np.pi * x1)
    z2 = np.exp(2j * np.pi * x2)
    N = next(iter(modes_dict.values())).shape[0]
    H = np.zeros((N, N), dtype=complex)
    for (a, b), mat in modes_dict.items():
        H += (z1 ** a) * (z2 ** b) * mat
    return H


def modes_from_k1_cert(w1):
    C = np.array(w1["C_num"], dtype=float) / float(w1["denom"])
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    sig = [s1, s2, s3]
    modes = {}
    modes[(0, 0)] = 0.5 * np.eye(2, dtype=complex) + sum(C[a, 0] * sig[a] for a in range(3))
    pairs = [((1, 0), 1, 2), ((0, 1), 3, 4), ((1, 1), 5, 6), ((1, -1), 7, 8)]
    for (a, b), ic, is_ in pairs:
        Mp = sum(0.5 * (C[m, ic] - 1j * C[m, is_]) * sig[m] for m in range(3))
        Mm = sum(0.5 * (C[m, ic] + 1j * C[m, is_]) * sig[m] for m in range(3))
        modes[(a, b)] = Mp
        modes[(-a, -b)] = Mm
    return modes


def modes_from_k2_cert(w2):
    v = np.array(w2["v_num"], dtype=float) / float(w2["denom"])
    A00 = np.array([[v[0], v[2] + 1j * v[3]], [v[2] - 1j * v[3], v[1]]], dtype=complex)
    B00 = np.array([[v[4] + 1j * v[5], v[6] + 1j * v[7]], [v[6] + 1j * v[7], v[8] + 1j * v[9]]], dtype=complex)

    def make_K(A_m, Bp_m, Bm_m, add_half=False):
        K = np.zeros((4, 4), dtype=complex)
        K[:2, :2] = A_m
        K[:2, 2:] = Bp_m
        K[2:, :2] = Bm_m.conj()
        K[2:, 2:] = -A_m.T
        if add_half:
            K += 0.5 * np.eye(4, dtype=complex)
        return K

    modes = {(0, 0): make_K(A00, B00, B00, add_half=True)}
    idx = 10
    for (a, b) in [(1, 0), (0, 1), (1, 1), (1, -1)]:
        A_m = (v[idx:idx + 4] + 1j * v[idx + 4:idx + 8]).reshape(2, 2)
        idx += 8
        Bp_m = np.array([[v[idx] + 1j * v[idx + 1], v[idx + 2] + 1j * v[idx + 3]],
                         [v[idx + 2] + 1j * v[idx + 3], v[idx + 4] + 1j * v[idx + 5]]], dtype=complex)
        idx += 6
        Bm_m = np.array([[v[idx] + 1j * v[idx + 1], v[idx + 2] + 1j * v[idx + 3]],
                         [v[idx + 2] + 1j * v[idx + 3], v[idx + 4] + 1j * v[idx + 5]]], dtype=complex)
        idx += 6
        modes[(a, b)] = make_K(A_m, Bp_m, Bm_m)
        modes[(-a, -b)] = make_K(A_m.conj().T, Bm_m, Bp_m)
    return modes


def check_small_k_witness(name, modes, k, eps_cert):
    N = next(iter(modes.values())).shape[0]
    # Check Hermiticity in Fourier space
    herm_err = max(np.linalg.norm(modes[(-a, -b)] - modes[(a, b)].conj().T) for (a, b) in modes)
    assert herm_err < 1e-14, f"{name} Hermiticity error {herm_err}"

    # Dense 256x256 evaluation + Nelder-Mead continuous refinement
    M_dense = 256
    H_grid = eval_bloch_grid(modes, M_dense)
    evals = np.linalg.eigvalsh(H_grid)
    err_low = np.max(np.abs(evals[:, :, :N - k]))
    err_high = np.max(np.abs(evals[:, :, N - k:] - 1.0))
    eps_grid = float(max(err_low, err_high))

    def point_err(xy):
        Hp = eval_bloch_point(modes, xy[0], xy[1])
        ev = np.linalg.eigvalsh(Hp)
        return float(max(np.max(np.abs(ev[:N - k])), np.max(np.abs(ev[N - k:] - 1.0))))

    # Refine from top-3 worst grid points
    max_per_pt = np.maximum(np.max(np.abs(evals[:, :, :N - k]), axis=2),
                            np.max(np.abs(evals[:, :, N - k:] - 1.0), axis=2))
    flat_idx = np.argsort(max_per_pt.ravel())[-3:]
    eps_cont = eps_grid
    for fi in flat_idx:
        ix, iy = np.unravel_index(fi, max_per_pt.shape)
        res = minimize(lambda xy: -point_err(xy), [ix / M_dense, iy / M_dense], method="Nelder-Mead",
                       options={"xatol": 1e-11, "fatol": 1e-13})
        eps_cont = max(eps_cont, -float(res.fun))

    assert eps_cont <= eps_cert, f"{name} continuous eps {eps_cont} exceeds certified {eps_cert}"

    # FHS Chern on 16x16 and 32x32, plus direct Berry curvature integral on 48x48
    _, evec16 = np.linalg.eigh(eval_bloch_grid(modes, 16))
    _, evec32 = np.linalg.eigh(eval_bloch_grid(modes, 32))
    c16 = chern_fhs(evec16, k)
    c32 = chern_fhs(evec32, k)
    assert abs(c16 - 1.0) < 1e-10 and abs(c32 - 1.0) < 1e-10

    # Independent continuous Berry curvature integration via exact analytical d_j H
    M_curv = 64
    xs_c = np.arange(M_curv) / M_curv
    z1c = np.exp(2j * np.pi * xs_c)[:, None]
    z2c = np.exp(2j * np.pi * xs_c)[None, :]
    Hc = np.zeros((M_curv, M_curv, N, N), dtype=complex)
    d1H = np.zeros((M_curv, M_curv, N, N), dtype=complex)
    d2H = np.zeros((M_curv, M_curv, N, N), dtype=complex)
    for (a, b), mat in modes.items():
        fac = (z1c ** a) * (z2c ** b)
        Hc += fac[:, :, None, None] * mat[None, None, :, :]
        if a != 0:
            d1H += (2j * np.pi * a * fac)[:, :, None, None] * mat[None, None, :, :]
        if b != 0:
            d2H += (2j * np.pi * b * fac)[:, :, None, None] * mat[None, None, :, :]
    ev_c, V_c = np.linalg.eigh(Hc)
    U_occ = V_c[:, :, :, N - k:]
    U_emp = V_c[:, :, :, :N - k]
    M1 = np.einsum("xyan,xyab,xybm->xynm", U_occ.conj(), d1H, U_emp)
    M2 = np.einsum("xyam,xyab,xybn->xymn", U_emp.conj(), d2H, U_occ)
    denom_sq = (ev_c[:, :, N - k:, None] - ev_c[:, :, None, :N - k]) ** 2
    curv = 2.0 * np.imag(np.sum((M1 * np.swapaxes(M2, -1, -2)) / denom_sq, axis=(-2, -1)))
    # Wait: (M1 * M2^T - conj) / (2pi i): (z - z^*) / (2pi i) = Im(z) / pi! Check sign:
    # trace = sum (M1_{nm} M2_{mn} - M2'_{nm} M1'_{mn}) = 2i Im(sum M1_{nm} M2_{mn}) -> /(2pi i) = Im / pi
    c_int = float(np.sum(curv) / (2.0 * np.pi * M_curv * M_curv))
    assert abs(c_int - 1.0) < 1e-6, f"{name} Berry integral {c_int}"

    ph_err = None
    if k == 2 and N == 4:
        ph_err = float(np.max(np.abs((evals[:, :, :2] - 0.5) + (evals[:, :, 2:][:, :, ::-1] - 0.5))))
        assert ph_err < 1e-13

    print(f"[PASS] {name}: eps_grid256={eps_grid:.9e}, eps_cont={eps_cont:.9e} <= {eps_cert:.9e}, "
          f"c_FHS={c32:.6f}, c_Berry64={c_int:.6f}" + (f", PH_err={ph_err:.2e}" if ph_err is not None else ""))


def check_theorem1_compression(modes_k1):
    # Check ||K_3||_1 = 25/9 on 1200-point grid
    xs = np.linspace(0, 1, 1200, endpoint=False)
    d3 = sum(np.abs((1.0 + 2.0 * np.cos(2 * np.pi * (xs - y))) / 3.0) for y in (0.0, 1/3, 2/3))
    l1_2d = float(np.max(d3) ** 2)
    assert abs(l1_2d - 25.0 / 9.0) < 1e-5

    # Embed k=1 witness into N=14 (> 9*k=9), scramble with random unitary, add random range-1 noise
    N_big = 14
    rng = np.random.default_rng(2026)
    A = rng.normal(size=(N_big, N_big)) + 1j * rng.normal(size=(N_big, N_big))
    Q, _ = np.linalg.qr(A)
    big_modes = {}
    for (a, b), M2 in modes_k1.items():
        Mb = np.zeros((N_big, N_big), dtype=complex)
        Mb[:2, :2] = M2
        big_modes[(a, b)] = Q @ Mb @ Q.conj().T
    # Add small range-1 perturbation of amplitude 0.008 across all 14x14 entries
    for (a, b) in [(0, 0), (1, 0), (0, 1), (1, 1), (1, -1)]:
        P = rng.normal(0, 0.002, (N_big, N_big)) + 1j * rng.normal(0, 0.002, (N_big, N_big))
        if (a, b) == (0, 0):
            P = 0.5 * (P + P.conj().T)
            big_modes[(0, 0)] += P
        else:
            big_modes[(a, b)] += P
            big_modes[(-a, -b)] += P.conj().T

    H32 = eval_bloch_grid(big_modes, 32)
    ev, evec = np.linalg.eigh(H32)
    eps_orig = float(max(np.max(np.abs(ev[:, :, :N_big - 1])), np.max(np.abs(ev[:, :, -1] - 1.0))))
    c_orig = chern_fhs(evec, 1)
    assert abs(c_orig - 1.0) < 1e-10 and eps_orig < 0.1

    # Span W = sum_{y in G_3} ran P(y) where G_3 = {0, 1/3, 2/3}^2
    vecs = []
    for y1 in (0.0, 1/3, 2/3):
        for y2 in (0.0, 1/3, 2/3):
            Hy = eval_bloch_point(big_modes, y1, y2)
            _, Vy = np.linalg.eigh(Hy)
            vecs.append(Vy[:, -1:])
    U_w, s_w, _ = np.linalg.svd(np.hstack(vecs), full_matrices=False)
    rank_W = int(np.sum(s_w > 1e-12))
    assert 1 < rank_W <= 9
    Pi_W = U_w[:, :rank_W]
    comp_modes = {ab: Pi_W.conj().T @ M @ Pi_W for ab, M in big_modes.items()}
    Hc = eval_bloch_grid(comp_modes, 32)
    evc, evecc = np.linalg.eigh(Hc)
    eps_comp = float(max(np.max(np.abs(evc[:, :, :rank_W - 1])), np.max(np.abs(evc[:, :, -1] - 1.0))))
    cc = chern_fhs(evecc, 1)
    thm1_rhs = eps_orig + ((34.0 / 9.0) * eps_orig) ** 2
    assert abs(cc - 1.0) < 1e-10 and eps_comp <= thm1_rhs
    print(f"[PASS] Theorem 1 (9k compression): N={N_big} -> dim(W)={rank_W} <= 9, "
          f"eps_orig={eps_orig:.6e} -> eps_W={eps_comp:.6e} <= bound {thm1_rhs:.6e}, c_W={cc:.6f}")


def build_lll_supercell(L, M, R_trunc=1):
    LM = L * M
    N = LM * LM
    h2 = 1.0 / (M * M)
    coords = np.array([((ix + 0.5) / M, (iy + 0.5) / M) for ix in range(LM) for iy in range(LM)])
    xr, yr = coords[:, 0:1], coords[:, 1:2]
    xrp, yrp = coords[:, 0:1].T, coords[:, 1:2].T
    modes = {}
    for a in range(-R_trunc, R_trunc + 1):
        for b in range(-R_trunc, R_trunc + 1):
            Rx, Ry = a * L, b * L
            dx, dy = xr - (xrp + Rx), yr - (yrp + Ry)
            sign = (-1) ** (a * b * L * L)
            phase = np.pi * (yr * (xrp + Rx) - xr * (yrp + Ry) + Rx * yrp - Ry * xrp)
            modes[(a, b)] = h2 * sign * np.exp(-0.5 * np.pi * (dx ** 2 + dy ** 2) + 1j * phase)
    return modes


def check_theorem4_lll(cert):
    # 1. Check Poisson idempotency bound for M=2..5 (L=1, R=5 machine precision)
    for M in (2, 3, 4, 5):
        modes = build_lll_supercell(1, M, R_trunc=5)
        P8 = eval_bloch_grid(modes, 8)
        op_err = float(np.max(np.linalg.norm(P8 @ P8 - P8, ord=2, axis=(-2, -1))))
        bound = 9.0 * math.exp(-0.5 * math.pi * M * M)
        assert op_err <= bound + 1e-15, f"M={M}: op_err {op_err} > {bound}"
    print("[PASS] Theorem 4 Poisson idempotency: ||P_{1,M}^2 - P_{1,M}||_op <= 9*exp(-pi/2*M^2) + 1e-15 (FP64) verified for M=2..5")

    # 2. Check all LLL range-1 supercell instances in certificate
    for inst in cert["lll_supercell_instances"]:
        L, M, k, N = inst["L"], inst["M"], inst["k"], inst["N"]
        modes = build_lll_supercell(L, M, R_trunc=1)
        H8 = eval_bloch_grid(modes, 8)
        ev, evec = np.linalg.eigh(H8)
        eps = float(max(np.max(np.abs(ev[:, :, :N - k])), np.max(np.abs(ev[:, :, N - k:] - 1.0))))
        c = chern_fhs(evec, k)
        ratio = math.log(1.0 / eps) / k
        schur_bound = (2.0 / L) * math.exp(-0.5 * math.pi * L * L) + 18.0 * math.exp(-0.5 * math.pi * M * M)
        assert abs(c - 1.0) < 1e-6 and eps <= schur_bound and ratio > 0.5 * math.pi
        print(f"[PASS] LLL (L={L}, M={M}, k={k:2d}, N={N:3d}): eps={eps:.6e} <= {schur_bound:.3e}, "
              f"c={c:.6f}, log(1/eps)/k={ratio:.4f} > pi/2")

    # 3. Verify flat-band padding preserves Chern=1 and eps (k=5,6,7 from L=2, M=4)
    modes_L2 = build_lll_supercell(2, 4, R_trunc=1)
    N0, k0 = 64, 4
    H_L2 = eval_bloch_grid(modes_L2, 8)
    ev0 = np.linalg.eigvalsh(H_L2)
    eps0 = float(max(np.max(np.abs(ev0[:, :, :N0 - k0])), np.max(np.abs(ev0[:, :, N0 - k0:] - 1.0))))
    for k_pad in (5, 6, 7):
        pad = k_pad - k0
        N_pad = N0 + pad
        pad_modes = {}
        for ab, mat in modes_L2.items():
            M_new = np.zeros((N_pad, N_pad), dtype=complex)
            M_new[:N0, :N0] = mat
            if ab == (0, 0):
                for j in range(N0, N_pad):
                    M_new[j, j] = 1.0
            pad_modes[ab] = M_new
        H_p = eval_bloch_grid(pad_modes, 8)
        ev_p, evec_p = np.linalg.eigh(H_p)
        eps_p = float(max(np.max(np.abs(ev_p[:, :, :N_pad - k_pad])), np.max(np.abs(ev_p[:, :, N_pad - k_pad:] - 1.0))))
        c_p = chern_fhs(evec_p, k_pad)
        assert abs(c_p - 1.0) < 1e-6 and abs(eps_p - eps0) < 1e-13
    print("[PASS] Monotonicity padding (k=5,6,7 from L=2, M=4): eps unchanged and c=1.000000")


def check_two_band_folded():
    # Folded 2-band range-(R, R) QWZ smoothed via spectral sign projection P_QWZ = 1/2 (I + d/|d| . sigma)
    # Wait: compute exact Fourier modes of the smoothed flat 2-band projection P_smooth(x) = 1/2(I + d_hat . sigma)
    # and truncate to range (R, R), then fold by R x R into range-1 with k=R^2, N=2*R^2!
    M_fft = 32
    xs = np.arange(M_fft) / M_fft
    X1, X2 = np.meshgrid(xs, xs, indexing="ij")
    # Use smoothed Berry-flat QWZ-like d(x) from k=1 optimum? Even simpler: standard analytic QWZ P_0(x)!
    d1 = -np.sin(2 * np.pi * X1)
    d2 = np.sin(2 * np.pi * X2)
    d3 = 1.0 - np.cos(2 * np.pi * X1) - np.cos(2 * np.pi * X2)
    norm = np.sqrt(d1 ** 2 + d2 ** 2 + d3 ** 2)
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    P_flat = 0.5 * (np.eye(2)[None, None, :, :] +
                    (d1 / norm)[:, :, None, None] * s1 +
                    (d2 / norm)[:, :, None, None] * s2 +
                    (d3 / norm)[:, :, None, None] * s3)
    # Fourier transform
    F = np.fft.fft2(P_flat, axes=(0, 1)) / (M_fft * M_fft)
    for R in (1, 2, 3):
        # Fold range-(R, R) 2-band into R x R supercell (k = R^2, N = 2 R^2)
        N_f = 2 * R * R
        k_f = R * R
        folded = {}
        for A in (-1, 0, 1):
            for B in (-1, 0, 1):
                M_blk = np.zeros((N_f, N_f), dtype=complex)
                for ix in range(R):
                    for iy in range(R):
                        for jx in range(R):
                            for jy in range(R):
                                da = (jx + A * R) - ix
                                db = (jy + B * R) - iy
                                if abs(da) <= R and abs(db) <= R:
                                    r_i = 2 * (ix * R + iy)
                                    c_j = 2 * (jx * R + jy)
                                    M_blk[r_i:r_i + 2, c_j:c_j + 2] = F[da % M_fft, db % M_fft]
                folded[(A, B)] = M_blk
        Hf = eval_bloch_grid(folded, 16)
        ev, evec = np.linalg.eigh(Hf)
        eps = float(max(np.max(np.abs(ev[:, :, :N_f - k_f])), np.max(np.abs(ev[:, :, N_f - k_f:] - 1.0))))
        c = chern_fhs(evec, k_f)
        assert abs(c - 1.0) < 1e-6
        print(f"[PASS] 2-band folded QWZ projection range-({R},{R}) -> k={k_f}, N={N_f}: "
              f"eps={eps:.6e}, c={c:.6f}, log(1/eps)/R={math.log(1/eps)/R:.4f}")


def check_theorem5_voronoi():
    def vor_min_d2(a, b):
        v1 = np.array([a, 0.0])
        v2 = np.array([b, 1.0 / a])
        pts = np.array([p * v1 + q * v2 for p in range(-8, 9) for q in range(-8, 9)])
        vor = Voronoi(pts)
        idx0 = 8 * 17 + 8
        verts = vor.vertices[vor.regions[vor.point_region[idx0]]]
        th = np.linspace(0, 2 * np.pi, 360, endpoint=False)
        U = np.column_stack([np.cos(th), np.sin(th)])
        proj = np.max(U @ verts.T, axis=1)
        dmin = 1e9
        for m1 in range(-5, 6):
            for m2 in range(-5, 6):
                if max(abs(m1), abs(m2)) <= 1:
                    continue
                s = m1 * v1 + m2 * v2
                d = max(0.0, float(np.max(U @ s - 2.0 * proj)))
                dmin = min(dmin, d)
        return dmin ** 2

    sq = vor_min_d2(1.0, 0.0)
    a_hex = math.sqrt(2.0 / math.sqrt(3.0))
    hx = vor_min_d2(a_hex, 0.5 * a_hex)
    best = max(vor_min_d2(a, b) for a in np.linspace(0.6, 1.5, 19) for b in np.linspace(-0.5 * a, 0.5 * a, 11))
    assert abs(sq - 1.0) < 1e-4 and abs(hx - 2.0 / (3.0 * math.sqrt(3.0))) < 1e-4 and best <= 1.0001
    print(f"[PASS] Theorem 5 Voronoi lattice geometry: square d_min^2={sq:.6f}, hex d_min^2={hx:.6f}, grid max={best:.6f}")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "submission", "certificate.json"), "r") as f:
        cert = json.load(f)

    print("=== PC-90317 INDEPENDENT NUMERICAL CROSS-CHECK ===")
    w1 = cert["exact_witness_k1_N2"]
    modes_k1 = modes_from_k1_cert(w1)
    check_small_k_witness("k=1, N=2 witness", modes_k1, 1, w1["eps_certified_num"] / w1["eps_certified_den"])

    w2 = cert["exact_witness_k2_N4_ph"]
    modes_k2 = modes_from_k2_cert(w2)
    check_small_k_witness("k=2, N=4 PH witness", modes_k2, 2, w2["eps_certified_num"] / w2["eps_certified_den"])

    check_theorem1_compression(modes_k1)
    check_theorem4_lll(cert)
    check_two_band_folded()
    check_theorem5_voronoi()
    print("\nALL INDEPENDENT NUMERICAL CROSS-CHECKS PASSED.")


if __name__ == "__main__":
    main()
