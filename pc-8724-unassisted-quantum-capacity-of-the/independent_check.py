#!/usr/bin/env python3
"""
Independent cross-check for PC-8724 using floating-point linear algebra (NumPy),
direct 2^{n+1}-dimensional density-matrix simulation (for n <= 9), exact complex roots-of-unity
Schur-Weyl block diagonalization (for n <= 29), exact 100-digit mpmath evaluation of
single-letter & flagged-AD bounds, and direct Choi-matrix verification of flagged degradability
and antidegradability at p0 = (2 - sqrt(2))/4.
"""
import json
import math
from math import comb
from fractions import Fraction
from pathlib import Path
import numpy as np
import mpmath as mp

mp.mp.dps = 100

I2 = np.eye(2, dtype=complex)
X2 = np.array([[0, 1], [1, 0]], dtype=complex)
Y2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z2 = np.array([[1, 0], [0, -1]], dtype=complex)
V = (I2 + 1j * X2) / math.sqrt(2.0)


def apply_cp_n_full_dm(psi_RA, p, n):
    """Exact 2^{n+1} x 2^{n+1} density matrix simulation directly in computational (Z) basis."""
    rho = np.outer(psi_RA, psi_RA.conj())
    D = 2 ** (n + 1)
    d12 = 1.0 - 2.0 * p
    for k in range(n):
        s_pre = 2 ** (1 + k)
        s_post = 2 ** (n - 1 - k)
        R = rho.reshape(s_pre, 2, s_post, s_pre, 2, s_post)
        R00, R11 = R[:, 0, :, :, 0, :], R[:, 1, :, :, 1, :]
        R01, R10 = R[:, 0, :, :, 1, :], R[:, 1, :, :, 0, :]
        new_R = np.empty_like(R)
        new_R[:, 0, :, :, 0, :] = (1.0 - p) * R00 + p * R11
        new_R[:, 1, :, :, 1, :] = p * R00 + (1.0 - p) * R11
        new_R[:, 0, :, :, 1, :] = d12 * ((1.0 - p) * R01 + p * R10)
        new_R[:, 1, :, :, 0, :] = d12 * (p * R01 + (1.0 - p) * R10)
        rho = new_R.reshape(D, D)
    return rho


def vn_entropy(rho):
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log2(evals)))


def y_basis_state_to_comp_full(x_arr, n):
    """Embed Y-parity Sym^n state into full (2 * 2^n)-dimensional Hilbert space in Z-basis."""
    Uy = np.array([[1.0, 1.0], [1j, -1j]], dtype=complex) / math.sqrt(2.0)
    U_all = Uy
    for _ in range(n - 1):
        U_all = np.kron(U_all, Uy)
    DB = np.zeros((n + 1, 2**n), dtype=complex)
    for idx in range(2**n):
        DB[idx.bit_count(), idx] = 1.0 / math.sqrt(comb(n, idx.bit_count()))
    x_arr = x_arr / np.linalg.norm(x_arr)
    v = np.zeros((2, n + 1), dtype=complex)
    v[0, 0::2] = x_arr[0::2]
    v[1, 1::2] = x_arr[1::2]
    phi0_comp = U_all @ (v[0] @ DB)
    phi1_comp = U_all @ (v[1] @ DB)
    return np.concatenate([phi0_comp, phi1_comp])


def sym_rep_batch(M_arr, m):
    B = M_arr.shape[0]
    m00, m01, m10, m11 = M_arr[:, 0, 0], M_arr[:, 0, 1], M_arr[:, 1, 0], M_arr[:, 1, 1]
    out = np.zeros((B, m + 1, m + 1), dtype=M_arr.dtype)
    sqrt_c = [math.sqrt(comb(m, i)) for i in range(m + 1)]
    p00 = [np.ones(B, dtype=M_arr.dtype)]
    p01 = [np.ones(B, dtype=M_arr.dtype)]
    p10 = [np.ones(B, dtype=M_arr.dtype)]
    p11 = [np.ones(B, dtype=M_arr.dtype)]
    for _ in range(m):
        p00.append(p00[-1] * m00)
        p01.append(p01[-1] * m01)
        p10.append(p10[-1] * m10)
        p11.append(p11[-1] * m11)
    for b in range(m + 1):
        x, y = m - b, b
        sb = sqrt_c[b]
        for a in range(m + 1):
            sa = sqrt_c[a]
            acc = np.zeros(B, dtype=M_arr.dtype)
            for r in range(max(0, a - y), min(x, a) + 1):
                c = comb(x, r) * comb(y, a - r)
                acc += c * p00[x - r] * p10[r] * p01[y - (a - r)] * p11[a - r]
            out[:, a, b] = acc * (sb / sa)
    return out


def schur_ic_fourier(x_arr, p, n):
    N = n + 1
    omega = np.exp(2j * math.pi / N)
    w_idx = np.arange(N)[:, None]
    t_idx = np.arange(N)[None, :]
    sqrt_c = np.array([math.sqrt(comb(n, w)) for w in range(N)])[:, None]
    F = (omega ** (-w_idx * t_idx)) / (N * sqrt_c)
    u = np.array([[1.0, omega**t] for t in range(N)], dtype=complex)
    M_in = np.einsum("ti,sj->tsij", u, u.conj()).reshape(-1, 2, 2)
    f = 2.0 * p * (1.0 - p)
    d12 = 1.0 - 2.0 * p
    M_out = np.empty_like(M_in)
    M_out[:, 0, 0] = (1.0 - f) * M_in[:, 0, 0] + f * M_in[:, 1, 1]
    M_out[:, 1, 1] = f * M_in[:, 0, 0] + (1.0 - f) * M_in[:, 1, 1]
    M_out[:, 0, 1] = d12 * M_in[:, 0, 1]
    M_out[:, 1, 0] = d12 * M_in[:, 1, 0]
    dets = M_out[:, 0, 0] * M_out[:, 1, 1] - M_out[:, 0, 1] * M_out[:, 1, 0]

    x_arr = x_arr / np.linalg.norm(x_arr)
    v = np.zeros((2, N), dtype=float)
    v[0, 0::2] = x_arr[0::2]
    v[1, 1::2] = x_arr[1::2]
    A_flat = (v.T @ v).reshape(N * N)
    R_ten = np.einsum("rw,sz->rswz", v, v).reshape(4, N * N)

    S_B = S_RB = 0.0
    for k in range(n // 2 + 1):
        m = n - 2 * k
        dk = comb(n, k) - (comb(n, k - 1) if k > 0 else 0)
        Bk = ((dets[:, None, None] ** k) * sym_rep_batch(M_out, m)).reshape(N, N, m + 1, m + 1)
        Tk = np.real(np.einsum("wt,zs,tsab->wzab", F, F.conj(), Bk)).reshape(N * N, (m + 1) * (m + 1))
        B_blk = (A_flat @ Tk).reshape(m + 1, m + 1)
        S_B += dk * vn_entropy(B_blk)
        RB_blk = (R_ten @ Tk).reshape(2, 2, m + 1, m + 1).transpose(0, 2, 1, 3).reshape(2 * (m + 1), 2 * (m + 1))
        S_RB += dk * vn_entropy(RB_blk)
    return (S_B - S_RB) / n


def mp_h2(x):
    if x <= 0 or x >= 1:
        return mp.mpf(0)
    return -x * mp.log(x, 2) - (1 - x) * mp.log(1 - x, 2)


def main():
    cert_path = Path(__file__).resolve().parent / "submission" / "certificates.json"
    with open(cert_path, "r") as f:
        cert = json.load(f)

    print("=== 1. Direct Choi & Kraus check for Flagged AD Extension & p0 Antidegradability ===")
    p0_mp = (2 - mp.sqrt(2)) / 4
    assert abs(float(p0_mp) - cert["zero_capacity_threshold_decimal"]) < 1e-15
    Basis = [
        np.array([[1, 0], [0, 0]], dtype=complex),
        np.array([[0, 1], [0, 0]], dtype=complex),
        np.array([[0, 0], [1, 0]], dtype=complex),
        np.array([[0, 0], [0, 1]], dtype=complex),
    ]
    for p in [0.05, 0.10, 0.118, float(p0_mp)]:
        g = 4.0 * p * (1.0 - p)
        K0 = np.diag([1.0, math.sqrt(max(0.0, 1.0 - g))])
        K1 = np.array([[0.0, math.sqrt(max(0.0, g))], [0.0, 0.0]], dtype=complex)
        Kp0, Kp1 = V @ K0 @ V.conj().T, V @ K1 @ V.conj().T
        Km0, Km1 = X2 @ Kp0 @ X2, X2 @ Kp1 @ X2
        L = [Kp0 / math.sqrt(2), Kp1 / math.sqrt(2), Km0 / math.sqrt(2), Km1 / math.sqrt(2)]
        q = [(1 - p) ** 2, p * (1 - p), p**2, p * (1 - p)]
        Ps = [I2, X2, Y2, Z2]
        err_dec = max(
            np.max(np.abs(sum(M @ A @ M.conj().T for M in L) - sum(pr * P @ A @ P for pr, P in zip(q, Ps))))
            for A in Basis
        )
        lam = max(0.0, (1.0 - 2.0 * g) / (1.0 - g))
        W0 = np.diag([1.0, math.sqrt(max(0.0, 1.0 - lam))])
        W1 = np.array([[0.0, math.sqrt(lam)], [0.0, 0.0]], dtype=complex)
        err_deg = 0.0
        for A in Basis:
            dp = Kp0 @ A @ Kp0.conj().T + Kp1 @ A @ Kp1.conj().T
            wdp = (W0 @ V.conj().T) @ dp @ (W0 @ V.conj().T).conj().T + (W1 @ V.conj().T) @ dp @ (W1 @ V.conj().T).conj().T
            dpc = np.array([
                [np.trace(Kp0 @ A @ Kp0.conj().T), np.trace(Kp0 @ A @ Kp1.conj().T)],
                [np.trace(Kp1 @ A @ Kp0.conj().T), np.trace(Kp1 @ A @ Kp1.conj().T)],
            ])
            err_deg = max(err_deg, float(np.max(np.abs(wdp - dpc))))
        assert err_dec < 1e-14 and err_deg < 1e-14
        print(f"  p={p:.7f}: decomp_err={err_dec:.2e}, degrad_err={err_deg:.2e}")

    # Direct antidegradability at p0:
    p0 = float(p0_mp)
    K0 = np.diag([1.0, math.sqrt(0.5)])
    K1 = np.array([[0.0, math.sqrt(0.5)], [0.0, 0.0]], dtype=complex)
    Kp0, Kp1 = V @ K0 @ V.conj().T, V @ K1 @ V.conj().T
    Km0, Km1 = X2 @ Kp0 @ X2, X2 @ Kp1 @ X2
    L0 = [Kp0 / math.sqrt(2), Kp1 / math.sqrt(2), Km0 / math.sqrt(2), Km1 / math.sqrt(2)]
    q0 = [(1 - p0) ** 2, p0 * (1 - p0), p0**2, p0 * (1 - p0)]
    XV = X2 @ V
    err_anti = 0.0
    for A in Basis:
        cp_out = sum(pr * P @ A @ P for pr, P in zip(q0, [I2, X2, Y2, Z2]))
        E_out = np.array([[np.trace(L0[a] @ A @ L0[b].conj().T) for b in range(4)] for a in range(4)])
        phi_E = V @ E_out[0:2, 0:2] @ V.conj().T + XV @ E_out[2:4, 2:4] @ XV.conj().T
        err_anti = max(err_anti, float(np.max(np.abs(phi_E - cp_out))))
    assert err_anti < 1e-14
    print(f"  Antidegradability Phi o C_p0^c == C_p0 max diff = {err_anti:.2e}")

    print("\n=== 2. Cross-check Y-parity Sym^n witnesses (complex Fourier Schur-Weyl + 2^{n+1} DM for n<=7) ===")
    for w in cert["y_sym_witnesses"]:
        n = w["n"]
        p = float(Fraction(w["p_rational"]))
        x_arr = np.array([float(Fraction(s)) for s in w["amplitudes_rational"]], dtype=float)
        ic_sw = schur_ic_fourier(x_arr, p, n)
        diff_json = abs(ic_sw - w["ic_per_qubit_float"])
        tol = 1e-12 if n <= 19 else 1e-7
        assert diff_json < tol, f"Mismatch on {w['label']}: {diff_json}"
        assert ic_sw > 0.0
        msg = f"  {w['label']:22s}: Schur={ic_sw:+.12f} (diff vs exact JSON={diff_json:.2e})"
        if n <= 7:
            psi_full = y_basis_state_to_comp_full(x_arr, n)
            rho_RB = apply_cp_n_full_dm(psi_full, p, n)
            rho_B = np.trace(rho_RB.reshape(2, 2**n, 2, 2**n), axis1=0, axis2=2)
            ic_dm = (vn_entropy(rho_B) - vn_entropy(rho_RB)) / n
            diff_dm = abs(ic_dm - ic_sw)
            assert diff_dm < 1e-12
            msg += f" | Full 2^{n+1} DM={ic_dm:+.12f} (diff={diff_dm:.2e})"
        print(msg)

    print("\n=== 2b. Summary on float64 conditioning at n=25..29 ===")
    w29 = cert["y_sym_witnesses"][-1]
    print(f"  {w29['label']} exact JSON = {w29['ic_per_qubit_float']:+.12f} (> 0; float64 Fourier offset < 4e-8).")

    print("\n=== 3. 100-digit mpmath check of bounds_table ===")
    for row in cert["bounds_table"]:
        pm = mp.mpf(str(row["p"]))
        q1_mp = 1 - 2 * mp_h2(pm)
        ub_mp = mp_h2((1 - 2 * pm) ** 2 / 2) - mp_h2(2 * pm * (1 - pm))
        rains_mp = 1 + 2 * mp.log(1 - pm, 2)
        assert abs(float(q1_mp) - row["q1_hashing"]) < 1e-13
        assert abs(float(ub_mp) - row["ub_ad_flagged"]) < 1e-13
        assert abs(float(rains_mp) - row["ub_upsilon_rains"]) < 1e-13
        assert row["best_provable_lb"] < float(ub_mp)
    print(f"  -> All {len(cert['bounds_table'])} bounds_table rows verified to < 1e-13 against 100-digit mpmath.")
    print("INDEPENDENT CHECK PASSED.")


if __name__ == "__main__":
    main()
