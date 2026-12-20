#!/usr/bin/env python3
"""
Independent NumPy and SymPy cross-check for PC-90069
("Exact distance of the [[1270,260]] Kasai pair-partition extension (P = 127)").
Independently verifies:
  1. Direct NumPy matrix construction, entrywise comparison against public code7.json,
     commutativity, and spectral/Tanner overlap invariants (0 4-cycles).
  2. Symbolic SymPy factorization of x^127 - 1 over F_2 into (x-1) times 18 irreducible degree-7 polynomials,
     plus exact polynomial-ring Gaussian elimination over F_2 and F_{2^7} proving rank = 1 + 18*4*7 = 505, k = 260.
  3. Independent NumPy verification of the X/Z involution, its exact relation to Kasai's
     published sector_exchange (arXiv:2611.28847v1, j4__campaign_input_P127.json) via
     a simultaneous cyclic shift of +82 mod 127, and weight-50 / weight-52 logicals.
  4. Okada-Kasai pair-partition symmetry across all 16 row-block intersections.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp


BASE_DIR = Path(__file__).resolve().parent
CERT_PATH = BASE_DIR / "submission" / "certificate.json"
DEFAULT_CODE7_PATH = BASE_DIR / "submission" / "code7.json"


def poly_mod_mul(a: int, b: int, mod_poly: int, deg: int) -> int:
    res = 0
    cur = a
    top_bit = 1 << deg
    while b:
        if b & 1:
            res ^= cur
        b >>= 1
        cur <<= 1
        if cur & top_bit:
            cur ^= mod_poly
    return res


def poly_mod_inv(a: int, mod_poly: int, deg: int) -> int:
    assert a != 0
    exp = (1 << deg) - 2
    res = 1
    base = a
    while exp:
        if exp & 1:
            res = poly_mod_mul(res, base, mod_poly, deg)
        base = poly_mod_mul(base, base, mod_poly, deg)
        exp >>= 1
    assert poly_mod_mul(a, res, mod_poly, deg) == 1
    return res


def galois_rank_4x10(exps: list[list[int]], mod_poly: int, deg: int) -> int:
    mat = [[0] * 10 for _ in range(4)]
    for r in range(4):
        for c in range(10):
            e = exps[r][c]
            val = 1
            base = 2
            while e:
                if e & 1:
                    val = poly_mod_mul(val, base, mod_poly, deg)
                base = poly_mod_mul(base, base, mod_poly, deg)
                e >>= 1
            mat[r][c] = val

    rank = 0
    for col in range(10):
        piv = next((r for r in range(rank, 4) if mat[r][col] != 0), -1)
        if piv == -1:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv_p = poly_mod_inv(mat[rank][col], mod_poly, deg)
        for j in range(col, 10):
            mat[rank][j] = poly_mod_mul(mat[rank][j], inv_p, mod_poly, deg)
        for r in range(4):
            if r != rank and mat[r][col] != 0:
                fac = mat[r][col]
                for j in range(col, 10):
                    mat[r][j] ^= poly_mod_mul(fac, mat[rank][j], mod_poly, deg)
        rank += 1
    return rank


def check_sympy_galois_decomposition(cert: dict) -> list[int]:
    x = sp.Symbol("x")
    f_all = sp.Poly(x ** 127 - 1, x, modulus=2)
    _, factors = f_all.factor_list()
    degs = sorted(int(fac.degree()) for fac, mult in factors for _ in range(mult))
    assert degs == [1] + [7] * 18, f"Unexpected factorization degrees of x^127-1 over F_2: {degs}"

    EX = cert["exponents_X"]
    EZ = cert["exponents_Z"]
    total_rank_X = 0
    total_rank_Z = 0
    for fac, mult in factors:
        assert mult == 1
        d_f = int(fac.degree())
        mask = 0
        for mon, coeff in fac.terms():
            if int(coeff) % 2 == 1:
                mask |= 1 << mon[0]
        if d_f == 1:
            rx = 1
            rz = 1
        else:
            rx = galois_rank_4x10(EX, mask, d_f)
            rz = galois_rank_4x10(EZ, mask, d_f)
            assert rx == 4 and rz == 4, (d_f, rx, rz)
        total_rank_X += d_f * rx
        total_rank_Z += d_f * rz
    assert total_rank_X == 505 and total_rank_Z == 505
    assert cert["n"] - total_rank_X - total_rank_Z == 260
    return degs


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Independent NumPy/SymPy cross-check for PC-90069.")
    parser.add_argument(
        "--code7-json",
        type=Path,
        default=DEFAULT_CODE7_PATH,
        help="Path to frozen public code7.json (defaults to vendored submission/code7.json).",
    )
    parser.add_argument(
        "--kasai-campaign-json",
        type=Path,
        default=None,
        help="Optional path to arXiv:2611.28847v1 ancillary j4__campaign_input_P127.json.",
    )
    args = parser.parse_args(argv)

    t0 = time.time()
    cert = json.loads(CERT_PATH.read_text(encoding="utf-8"))
    n, m, P = cert["n"], cert["m_checks"], cert["circulant_size_P"]
    EX, EZ = cert["exponents_X"], cert["exponents_Z"]

    print("[1/5] Cross-checking public code7.json entrywise and SHA-256 against NumPy construction...")
    c7_bytes = args.code7_json.read_bytes()
    assert hashlib.sha256(c7_bytes).hexdigest() == cert["raw_code7_json_sha256"]
    c7 = json.loads(c7_bytes.decode("utf-8"))
    HX = np.zeros((m, n), dtype=np.uint8)
    HZ = np.zeros((m, n), dtype=np.uint8)
    for rb in range(4):
        for i in range(P):
            for cb in range(10):
                HX[rb * P + i, cb * P + ((i + EX[rb][cb]) % P)] = 1
                HZ[rb * P + i, cb * P + ((i + EZ[rb][cb]) % P)] = 1
    HX_pub = np.zeros((m, n), dtype=np.uint8)
    HZ_pub = np.zeros((m, n), dtype=np.uint8)
    for r, row in enumerate(c7["hx"]):
        HX_pub[r, row] = 1
    for r, row in enumerate(c7["hz"]):
        HZ_pub[r, row] = 1
    assert np.array_equal(HX, HX_pub) and np.array_equal(HZ, HZ_pub)
    assert (BASE_DIR / "src" / "bnb_lower.cpp").exists(), "Missing src/bnb_lower.cpp"
    print("  OK: NumPy HX, HZ match public code7.json entrywise and raw SHA-256; src/bnb_lower.cpp present.")

    print("[2/5] Checking commutativity and spectral/overlap invariants...")
    assert np.max((HX.astype(int) @ HZ.astype(int).T) % 2) == 0
    for H in (HX, HZ):
        H_int = H.astype(int)
        gram_r = H_int @ H_int.T
        gram_c = H_int.T @ H_int
        assert np.max(gram_r - 10 * np.eye(m, dtype=int)) == 1
        assert np.max(gram_c - 4 * np.eye(n, dtype=int)) == 1
    sx = np.linalg.svd(HX.astype(float), compute_uv=False)
    sz = np.linalg.svd(HZ.astype(float), compute_uv=False)
    assert np.allclose(sx, sz, atol=1e-11)
    assert abs(sx[0] - math.sqrt(40)) < 1e-11
    print(f"  OK: HX and HZ spectra match identically (sigma_1={sx[0]:.6f}, sigma_2={sx[1]:.6f}, 0 4-cycles).")

    print("[3/5] Checking SymPy factorization x^127-1 over F_2 and Galois F_{2^7} block ranks...")
    degs = check_sympy_galois_decomposition(cert)
    print(f"  OK: x^127-1 -> {len(degs)} factors (1 + 18*7), rank(HX)=rank(HZ)=505, k=8+18*14=260.")

    print("[4/5] Checking NumPy X/Z involution vs Kasai sector_exchange (shift +82 mod 127) & weight-50/52 logicals...")
    iso = cert["x_z_isomorphism"]
    q_perm = np.zeros(n, dtype=int)
    for c in range(10):
        for i in range(P):
            q_perm[c * P + i] = iso["col_perm"][c] * P + ((iso["m"] * i + iso["s_c"][c]) % P)
    r_perm = np.zeros(m, dtype=int)
    for r in range(4):
        for u in range(P):
            r_perm[r * P + u] = iso["row_perm"][r] * P + ((iso["m"] * u - iso["t_r"][r]) % P)
    assert np.array_equal(HX[r_perm][:, q_perm], HZ)

    kref = cert["kasai_sector_exchange_reference"]
    se_k = np.zeros(n, dtype=int)
    for c in range(10):
        for i in range(P):
            se_k[c * P + i] = kref["col_perm"][c] * P + ((kref["m"] * i + kref["s_c"][c]) % P)
    r_k = np.zeros(m, dtype=int)
    for r in range(4):
        for u in range(P):
            r_k[r * P + u] = kref["row_perm"][r] * P + ((kref["m"] * u - kref["t_r"][r]) % P)
    assert np.array_equal(HX[r_k][:, se_k], HZ)
    assert np.array_equal(se_k[se_k], np.arange(n))
    se_sha = hashlib.sha256(json.dumps(se_k.tolist(), separators=(",", ":")).encode()).hexdigest()
    assert se_sha == kref["sector_exchange_canonical_sha256"]

    def shift_arr(arr: np.ndarray, a: int) -> np.ndarray:
        return (arr // P) * P + ((arr % P) + a) % P

    post_s, pre_s = kref["post_shift_mod_127"], kref["pre_shift_mod_127"]
    assert np.array_equal(q_perm, shift_arr(se_k, post_s))
    assert np.array_equal(q_perm, se_k[shift_arr(np.arange(n), pre_s)])
    assert np.array_equal(r_perm, shift_arr(r_k, post_s))
    assert np.array_equal(r_perm, r_k[shift_arr(np.arange(m), pre_s)])
    if args.kasai_campaign_json is not None:
        raw_k = args.kasai_campaign_json.read_bytes()
        assert hashlib.sha256(raw_k).hexdigest() == kref["campaign_input_sha256"]
        payload_k = json.loads(raw_k.decode("utf-8"))
        assert payload_k["hx"] == c7["hx"] and payload_k["hz"] == c7["hz"]
        assert payload_k["sector_exchange"] == se_k.tolist()

    def np_gf2_rank(M: np.ndarray) -> int:
        A = M.copy()
        mr, mc = A.shape
        rk = 0
        for c in range(mc):
            piv = np.where(A[rk:, c] == 1)[0]
            if len(piv) == 0:
                continue
            p_idx = rk + int(piv[0])
            if p_idx != rk:
                A[[rk, p_idx]] = A[[p_idx, rk]]
            rows_flip = np.where(A[:, c] == 1)[0]
            for rr in rows_flip:
                if rr != rk:
                    A[rr] ^= A[rk]
            rk += 1
        return rk

    rk_x = np_gf2_rank(HX)
    rk_z = np_gf2_rank(HZ)
    assert rk_x == 505 and rk_z == 505

    for label, cols, H_chk, H_stb, rk_s in [
        ("w50_X", cert["x_logical_witness_50"], HZ, HX, rk_x),
        ("w50_Z", cert["z_logical_witness_50"], HX, HZ, rk_z),
        ("w52_X", cert["x_logical_witness_52_alt"], HZ, HX, rk_x),
    ]:
        v = np.zeros(n, dtype=np.uint8)
        v[cols] = 1
        assert np.all((H_chk @ v) % 2 == 0), f"{label} failed syndrome == 0"
        assert np_gf2_rank(np.vstack((H_stb, v[None, :])).astype(np.uint8)) == rk_s + 1, f"{label} in stabilizer space"
    print("  OK: q_perm = T_82 o sector_exchange = sector_exchange o T_45; weight-50 X/Z and weight-52 X logicals verified via NumPy GF(2) rank.")

    print("[5/5] Checking pair-partition property across all 16 row-block intersections...")
    for i in range(4):
        for j in range(4):
            diffs = [(EX[i][c] - EZ[j][c]) % P for c in range(10)]
            counts: dict[int, int] = {}
            for val in diffs:
                counts[val] = counts.get(val, 0) + 1
            assert all(cnt % 2 == 0 for cnt in counts.values())
    print("  OK: all 16 row-block intersections satisfy pair-partition symmetry.")

    print(f"INDEPENDENT CHECK PASSED in {time.time() - t0:.2f}s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
