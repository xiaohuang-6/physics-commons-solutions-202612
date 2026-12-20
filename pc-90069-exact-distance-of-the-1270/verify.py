#!/usr/bin/env python3
"""
Deterministic, zero-float exact verifier for PC-90069
("Exact distance of the [[1270,260]] Kasai pair-partition extension (P = 127)").
Uses ONLY Python standard library exact integer and bitmask F_2 arithmetic.
Verifies rebuilt H_X, H_Z directly against public code7.json (raw SHA-256, canonical
(hx, hz) SHA-256, and exact entrywise matrix equality), provides independent checks of
the known structural properties from arXiv:2611.28847v1 (CSS orthogonality, Tanner
girth 6 from Table 1, even-weight kernels, k = 260, and X/Z symmetry via the published
sector_exchange composed with a simultaneous cyclic shift of +82 mod 127), verifies
independent weight-50/52 logical witnesses, runs pure-Python BnB exclusion (d >= 10),
and checks 8 adversarial negative controls.
"""

from __future__ import annotations

import argparse
from collections import deque
import hashlib
import json
import sys
import tempfile
import time
from pathlib import Path


BASE_DIR = Path(__file__).resolve().parent
CERT_PATH = BASE_DIR / "submission" / "certificate.json"
DEFAULT_CODE7_PATH = BASE_DIR / "submission" / "code7.json"


def canonical_hx_hz_sha256(hx: list[list[int]], hz: list[list[int]]) -> str:
    return hashlib.sha256(json.dumps({"hx": hx, "hz": hz}, separators=(",", ":")).encode()).hexdigest()


def rebuild_matrices(cert: dict) -> tuple[list[list[int]], list[list[int]]]:
    P = cert["circulant_size_P"]
    EX = cert["exponents_X"]
    EZ = cert["exponents_Z"]
    if P != 127 or len(EX) != 4 or len(EZ) != 4:
        raise ValueError("Invalid code dimensions in certificate")
    hx = [[cb * P + ((i + EX[rb][cb]) % P) for cb in range(10)] for rb in range(4) for i in range(P)]
    hz = [[cb * P + ((i + EZ[rb][cb]) % P) for cb in range(10)] for rb in range(4) for i in range(P)]
    sha = canonical_hx_hz_sha256(hx, hz)
    if sha != cert["canonical_hx_hz_sha256"]:
        raise ValueError("Canonical (hx, hz) SHA-256 mismatch")
    return hx, hz


def verify_against_code7(
    hx_rebuilt: list[list[int]],
    hz_rebuilt: list[list[int]],
    cert: dict,
    code7_path: Path,
) -> None:
    if not code7_path.exists():
        raise FileNotFoundError(f"Public code7.json not found: {code7_path}")
    raw_bytes = code7_path.read_bytes()
    raw_sha = hashlib.sha256(raw_bytes).hexdigest()
    if raw_sha != cert["raw_code7_json_sha256"]:
        raise ValueError(
            f"Raw code7.json SHA-256 mismatch: got {raw_sha}, expected {cert['raw_code7_json_sha256']}"
        )
    c7 = json.loads(raw_bytes.decode("utf-8"))
    verify_code7_payload(hx_rebuilt, hz_rebuilt, cert, c7)


def verify_code7_payload(
    hx_rebuilt: list[list[int]],
    hz_rebuilt: list[list[int]],
    cert: dict,
    c7: dict,
) -> None:
    if c7.get("n") != cert["n"]:
        raise ValueError(f"code7.json dimension mismatch: n={c7.get('n')}")
    hx_pub = c7.get("hx")
    hz_pub = c7.get("hz")
    if not isinstance(hx_pub, list) or not isinstance(hz_pub, list):
        raise ValueError("code7.json missing hx/hz lists")
    if hx_rebuilt != hx_pub:
        raise ValueError("Rebuilt H_X does not match code7.json hx entrywise")
    if hz_rebuilt != hz_pub:
        raise ValueError("Rebuilt H_Z does not match code7.json hz entrywise")
    pub_sha = canonical_hx_hz_sha256(hx_pub, hz_pub)
    if pub_sha != cert["canonical_hx_hz_sha256"]:
        raise ValueError("code7.json canonical (hx, hz) SHA-256 mismatch")


def rows_to_bitmasks(rows: list[list[int]]) -> list[int]:
    masks = []
    for row in rows:
        m = 0
        for c in row:
            m |= 1 << c
        masks.append(m)
    return masks


def gf2_rref(row_masks: list[int], n_cols: int) -> tuple[list[int], list[int]]:
    mat = list(row_masks)
    m_rows = len(mat)
    piv_cols = []
    rref_rows = []
    rank = 0
    for col in range(n_cols):
        piv = -1
        for r in range(rank, m_rows):
            if (mat[r] >> col) & 1:
                piv = r
                break
        if piv == -1:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        pv = mat[rank]
        for r in range(m_rows):
            if r != rank and ((mat[r] >> col) & 1):
                mat[r] ^= pv
        piv_cols.append(col)
        rref_rows.append(pv)
        rank += 1
    return piv_cols, rref_rows


def in_span(vec_mask: int, piv_cols: list[int], rref_rows: list[int]) -> bool:
    v = vec_mask
    for col, r_row in zip(piv_cols, rref_rows):
        if (v >> col) & 1:
            v ^= r_row
    return v == 0


def in_ker(vec_mask: int, check_masks: list[int]) -> bool:
    for r_m in check_masks:
        if (vec_mask & r_m).bit_count() & 1:
            return False
    return True


def verify_logical_witness(
    cols: list[int],
    n: int,
    check_masks: list[int],
    stab_piv: list[int],
    stab_rref: list[int],
    label: str,
) -> int:
    if len(cols) != len(set(cols)):
        raise ValueError(f"{label}: duplicate qubit index")
    if any(c < 0 or c >= n for c in cols):
        raise ValueError(f"{label}: out-of-range qubit index")
    v = 0
    for c in cols:
        v |= 1 << c
    if v == 0:
        raise ValueError(f"{label}: zero vector")
    if not in_ker(v, check_masks):
        raise ValueError(f"{label}: violates orthogonality (syndrome != 0)")
    if in_span(v, stab_piv, stab_rref):
        raise ValueError(f"{label}: trivial stabilizer inside row space")
    return v.bit_count()


def verify_xz_isomorphism(hx_masks: list[int], hz_masks: list[int], iso: dict, n: int, P: int) -> tuple[list[int], list[int]]:
    m = iso["m"]
    rp = iso["row_perm"]
    cp = iso["col_perm"]
    tr = iso["t_r"]
    sc = iso["s_c"]
    if len(rp) != 4 or sorted(rp) != [0, 1, 2, 3]:
        raise ValueError("Invalid row_perm")
    if len(cp) != 10 or sorted(cp) != list(range(10)):
        raise ValueError("Invalid col_perm")

    q_perm = [0] * n
    for c in range(10):
        for i in range(P):
            q_perm[c * P + i] = cp[c] * P + ((m * i + sc[c]) % P)
    if sorted(q_perm) != list(range(n)):
        raise ValueError("q_perm is not a bijection on [0..1269]")
    for i in range(n):
        if q_perm[q_perm[i]] != i:
            raise ValueError(f"q_perm is not an involution at {i}")

    m_rows = len(hx_masks)
    r_perm = [0] * m_rows
    for r in range(4):
        for u in range(P):
            r_perm[r * P + u] = rp[r] * P + ((m * u - tr[r]) % P)
    if sorted(r_perm) != list(range(m_rows)):
        raise ValueError("r_perm is not a bijection on [0..507]")

    for r_z in range(m_rows):
        row_x = hx_masks[r_perm[r_z]]
        mapped_z = 0
        zm = hz_masks[r_z]
        while zm:
            lsb = zm & -zm
            c = lsb.bit_length() - 1
            mapped_z |= 1 << q_perm[c]
            zm ^= lsb
        if mapped_z != row_x:
            raise ValueError(f"X/Z matrix identity fails on row {r_z}")
    return q_perm, r_perm


def simultaneous_cyclic_shift(idx: int, shift: int, P: int) -> int:
    blk, pos = divmod(idx, P)
    return blk * P + ((pos + shift) % P)


def verify_kasai_sector_exchange_relation(
    hx_rows: list[list[int]],
    hz_rows: list[list[int]],
    hx_masks: list[int],
    hz_masks: list[int],
    q_perm: list[int],
    r_perm: list[int],
    kasai_ref: dict,
    n: int,
    P: int,
    kasai_campaign_path: Path | None = None,
) -> None:
    se_k, r_k = verify_xz_isomorphism(hx_masks, hz_masks, kasai_ref, n, P)
    se_sha = hashlib.sha256(json.dumps(se_k, separators=(",", ":")).encode()).hexdigest()
    if se_sha != kasai_ref["sector_exchange_canonical_sha256"]:
        raise ValueError(
            f"Reconstructed Kasai sector_exchange SHA-256 mismatch: got {se_sha}, "
            f"expected {kasai_ref['sector_exchange_canonical_sha256']}"
        )

    post_s = kasai_ref["post_shift_mod_127"]
    pre_s = kasai_ref["pre_shift_mod_127"]
    if (post_s + pre_s) % P != 0:
        raise ValueError(f"Inconsistent post/pre shifts: {post_s} + {pre_s} != 0 mod {P}")
    for x in range(n):
        if q_perm[x] != simultaneous_cyclic_shift(se_k[x], post_s, P):
            raise ValueError(f"q_perm({x}) != T_{post_s}(sector_exchange({x}))")
        if q_perm[x] != se_k[simultaneous_cyclic_shift(x, pre_s, P)]:
            raise ValueError(f"q_perm({x}) != sector_exchange(T_{pre_s}({x}))")
    m_rows = len(hx_masks)
    for u in range(m_rows):
        if r_perm[u] != simultaneous_cyclic_shift(r_k[u], post_s, P):
            raise ValueError(f"r_perm({u}) != T_{post_s}^row(r_K({u}))")
        if r_perm[u] != r_k[simultaneous_cyclic_shift(u, pre_s, P)]:
            raise ValueError(f"r_perm({u}) != r_K(T_{pre_s}^row({u}))")

    if kasai_campaign_path is not None:
        if not kasai_campaign_path.exists():
            raise FileNotFoundError(f"Kasai campaign input not found: {kasai_campaign_path}")
        raw = kasai_campaign_path.read_bytes()
        raw_sha = hashlib.sha256(raw).hexdigest()
        if raw_sha != kasai_ref["campaign_input_sha256"]:
            raise ValueError(
                f"j4__campaign_input_P127.json SHA-256 mismatch: got {raw_sha}, "
                f"expected {kasai_ref['campaign_input_sha256']}"
            )
        payload = json.loads(raw.decode("utf-8"))
        if payload.get("hx") != hx_rows or payload.get("hz") != hz_rows:
            raise ValueError("j4__campaign_input_P127.json matrices do not match code7.json entrywise")
        if payload.get("sector_exchange") != se_k:
            raise ValueError("j4__campaign_input_P127.json sector_exchange does not match compact formula")


def tanner_girth_from_row0(rows: list[list[int]], m_rows: int, n: int) -> int:
    adj: list[list[int]] = [[] for _ in range(m_rows + n)]
    for r, cols in enumerate(rows):
        for c in cols:
            adj[r].append(m_rows + c)
            adj[m_rows + c].append(r)
    dist = [-1] * (m_rows + n)
    parent = [-1] * (m_rows + n)
    dist[0] = 0
    q = deque([0])
    best = m_rows + n + 1
    while q:
        u = q.popleft()
        if 2 * dist[u] >= best:
            continue
        for v in adj[u]:
            if v == parent[u]:
                continue
            if dist[v] == -1:
                dist[v] = dist[u] + 1
                parent[v] = u
                q.append(v)
            else:
                cyc = dist[u] + dist[v] + 1
                if cyc < best:
                    best = cyc
    return best


def verify_bnb_exclude_weight8(rows_Z: list[list[int]], n: int, P: int) -> int:
    """
    Exact Z_127-reduced branch-and-bound proving NO nonzero vector of weight <= 8
    exists in ker(H_Z). Together with 2 | d and X/Z isomorphism, proves d >= 10.
    """
    m_rows = len(rows_Z)
    chk_Z = [[0] * 4 for _ in range(n)]
    for r in range(m_rows):
        for c in rows_Z[r]:
            chk_Z[c][r // P] = r

    parity = [0] * m_rows
    u_rb = [0, 0, 0, 0]
    used = [0] * n
    nodes = 0
    max_w = 8

    def dfs(w_cur: int) -> bool:
        nonlocal nodes
        nodes += 1
        rem = max_w - w_cur
        lb = max(u_rb)
        if lb > rem:
            return False
        if lb == 0 and w_cur > 0:
            return True
        if rem == 0:
            return False
        best_r = -1
        best_fc = 100
        for r in range(m_rows):
            if parity[r]:
                fc = 0
                for c in rows_Z[r]:
                    if used[c] == 0:
                        fc += 1
                if fc == 0:
                    return False
                if fc < best_fc:
                    best_fc = fc
                    best_r = r
                    if fc == 1:
                        break
        if best_r == -1:
            return False
        c_pick = next(c for c in rows_Z[best_r] if used[c] == 0)
        used[c_pick] = 1
        for b in range(4):
            rr = chk_Z[c_pick][b]
            u_rb[b] += -1 if parity[rr] else 1
            parity[rr] ^= 1
        if dfs(w_cur + 1):
            return True
        for b in range(4):
            rr = chk_Z[c_pick][b]
            u_rb[b] += -1 if parity[rr] else 1
            parity[rr] ^= 1
        if best_fc > 1:
            used[c_pick] = 2
            if dfs(w_cur):
                return True
        used[c_pick] = 0
        return False

    for a in range(9):
        for k in range(a):
            used[rows_Z[0][k]] = 2
        c0 = rows_Z[0][a]
        used[c0] = 1
        for b in range(4):
            rr = chk_Z[c0][b]
            parity[rr] ^= 1
            u_rb[b] += 1
        if dfs(1):
            raise ValueError("Unexpected codeword of weight <= 8 found in ker(H_Z)")
        for b in range(4):
            rr = chk_Z[c0][b]
            parity[rr] ^= 1
            u_rb[b] -= 1
        for k in range(a + 1):
            used[rows_Z[0][k]] = 0
    return nodes


def mask_to_cols(mask: int) -> list[int]:
    cols = []
    while mask:
        lsb = mask & -mask
        cols.append(lsb.bit_length() - 1)
        mask ^= lsb
    return cols


def run_negative_controls(
    cert: dict,
    hx_rows: list[list[int]],
    hz_rows: list[list[int]],
    hx_masks: list[int],
    hz_masks: list[int],
    q_perm: list[int],
    r_perm: list[int],
    pivX: list[int],
    rrefX: list[int],
    pivZ: list[int],
    rrefZ: list[int],
    code7_path: Path,
) -> list[str]:
    msgs = []

    def expect_reject(name: str, fn):
        try:
            fn()
        except Exception as exc:
            msgs.append(f"PASS (rejected as expected): {name} -> {type(exc).__name__}: {exc}")
            return
        raise AssertionError(f"Negative control '{name}' FAILED to reject!")

    # Control 1: Flip 1 bit of weight-50 X-logical -> breaks H_Z v == 0
    bad_w50 = list(cert["x_logical_witness_50"])
    bad_w50[0] ^= 1
    expect_reject(
        "Control 1 (flip 1 bit in x_logical_witness_50)",
        lambda: verify_logical_witness(bad_w50, 1270, hz_masks, pivX, rrefX, "bad_X"),
    )

    # Control 2: Pass a stabilizer sum of 2 rows of H_X -> fails not in row(H_X)
    stab_cols = mask_to_cols(hx_masks[0] ^ hx_masks[1])
    expect_reject(
        "Control 2 (weight-20 stabilizer in row(H_X))",
        lambda: verify_logical_witness(stab_cols, 1270, hz_masks, pivX, rrefX, "stab_20"),
    )

    # Control 3: Corrupt one shift in x_z_isomorphism -> breaks involution / matrix identity
    bad_iso = {k: (list(v) if isinstance(v, list) else v) for k, v in cert["x_z_isomorphism"].items()}
    bad_iso["s_c"][0] = (bad_iso["s_c"][0] + 1) % 127
    expect_reject(
        "Control 3 (corrupt shift in x_z_isomorphism)",
        lambda: verify_xz_isomorphism(hx_masks, hz_masks, bad_iso, 1270, 127),
    )

    # Control 4: Corrupt 1 exponent in EX -> SHA-256 mismatch
    bad_cert = {k: (list(v) if isinstance(v, list) else v) for k, v in cert.items()}
    bad_cert["exponents_X"] = [row[:] for row in cert["exponents_X"]]
    bad_cert["exponents_X"][1][1] = (bad_cert["exponents_X"][1][1] + 1) % 127
    expect_reject(
        "Control 4 (corrupt exponent in EX)",
        lambda: rebuild_matrices(bad_cert),
    )

    # Control 5: Inject weight-2 candidate on Z side -> fails H_X v == 0
    expect_reject(
        "Control 5 (weight-2 candidate on Z side)",
        lambda: verify_logical_witness([0, 1], 1270, hx_masks, pivZ, rrefZ, "wt2"),
    )

    # Control 6: Mutate one matrix entry in public code7.json payload -> canonical SHA-256 / entrywise check rejects
    bad_c7 = json.loads(code7_path.read_text(encoding="utf-8"))
    bad_c7["hx"][0][0] = (bad_c7["hx"][0][0] + 1) % 127
    expect_reject(
        "Control 6 (mutate 1 entry in code7.json hx)",
        lambda: verify_code7_payload(hx_rows, hz_rows, cert, bad_c7),
    )

    # Control 7: Mutate raw bytes in a temporary code7.json file -> file SHA-256 check rejects
    with tempfile.NamedTemporaryFile("wb", suffix=".json", delete=True) as tf:
        tf.write(code7_path.read_bytes() + b"\n")
        tf.flush()
        tf_path = Path(tf.name)
        expect_reject(
            "Control 7 (mutate raw code7.json bytes)",
            lambda: verify_against_code7(hx_rows, hz_rows, cert, tf_path),
        )

    # Control 8: Corrupt simultaneous cyclic shift (+82 -> +83 mod 127) relative to Kasai sector_exchange
    bad_kasai = {
        k: (list(v) if isinstance(v, list) else v)
        for k, v in cert["kasai_sector_exchange_reference"].items()
    }
    bad_kasai["post_shift_mod_127"] = 83
    bad_kasai["pre_shift_mod_127"] = 44
    expect_reject(
        "Control 8 (corrupt cyclic shift vs Kasai sector_exchange)",
        lambda: verify_kasai_sector_exchange_relation(
            hx_rows, hz_rows, hx_masks, hz_masks, q_perm, r_perm, bad_kasai, 1270, 127
        ),
    )

    return msgs


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Exact zero-float verifier for PC-90069 (code7).")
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
    code7_label = "submission/code7.json" if args.code7_json.resolve() == DEFAULT_CODE7_PATH.resolve() else args.code7_json.name
    print(f"Loading certificate: {CERT_PATH.name}; public code7 reference: {code7_label}")
    cert = json.loads(CERT_PATH.read_text(encoding="utf-8"))
    n = cert["n"]
    P = cert["circulant_size_P"]

    print("[1/7] Rebuilding H_X, H_Z from exponents and matching public code7.json (SHA-256 + exact entrywise)...")
    hx_rows, hz_rows = rebuild_matrices(cert)
    verify_against_code7(hx_rows, hz_rows, cert, args.code7_json)
    print(f"  OK: raw & canonical SHA-256 + all 508x10 entries of H_X, H_Z match {code7_label} identically.")

    print("[2/7] Independently checking CSS commutativity, girth 6 (Table 1 of arXiv:2611.28847v1), and 2 | d...")
    hx_masks = rows_to_bitmasks(hx_rows)
    hz_masks = rows_to_bitmasks(hz_rows)
    for rx in hx_masks:
        for rz in hz_masks:
            if (rx & rz).bit_count() & 1:
                raise ValueError("Non-commuting H_X and H_Z rows")
    all_ones = (1 << n) - 1
    xor_b0_x = 0
    xor_b0_z = 0
    for i in range(P):
        xor_b0_x ^= hx_masks[i]
        xor_b0_z ^= hz_masks[i]
    if xor_b0_x != all_ones or xor_b0_z != all_ones:
        raise ValueError("All-ones vector not in block-0 span")
    for H_m, lbl in [(hx_masks, "HX"), (hz_masks, "HZ")]:
        for i in range(len(H_m)):
            for j in range(i + 1, len(H_m)):
                if (H_m[i] & H_m[j]).bit_count() >= 2:
                    raise ValueError(f"4-cycle found in {lbl} at ({i}, {j})")
    gx = tanner_girth_from_row0(hx_rows, len(hx_rows), n)
    gz = tanner_girth_from_row0(hz_rows, len(hz_rows), n)
    if gx != 6 or gz != 6:
        raise ValueError(f"Unexpected Tanner girth from row 0: gx={gx}, gz={gz}")
    print("  OK: H_X H_Z^T = 0, girth = 6 (0 4-cycles; 6-cycle confirmed; matches Table 1), 111...1 in row(HX) cap row(HZ) => 2 | d.")

    print("[3/7] Independently verifying exact GF(2) ranks and known dimension k = 260...")
    pivX, rrefX = gf2_rref(hx_masks, n)
    pivZ, rrefZ = gf2_rref(hz_masks, n)
    if len(pivX) != 505 or len(pivZ) != 505 or (n - len(pivX) - len(pivZ)) != 260:
        raise ValueError(f"Unexpected ranks: rankX={len(pivX)}, rankZ={len(pivZ)}")
    print("  OK: rank(H_X) = rank(H_Z) = 505, k = 1270 - 505 - 505 = 260.")

    print("[4/7] Verifying compact X/Z involution == Kasai sector_exchange followed by cyclic shift +82 mod 127...")
    q_perm, r_perm = verify_xz_isomorphism(hx_masks, hz_masks, cert["x_z_isomorphism"], n, P)
    verify_kasai_sector_exchange_relation(
        hx_rows,
        hz_rows,
        hx_masks,
        hz_masks,
        q_perm,
        r_perm,
        cert["kasai_sector_exchange_reference"],
        n,
        P,
        args.kasai_campaign_json,
    )
    if args.kasai_campaign_json is not None:
        print(f"  OK: exact match to {args.kasai_campaign_json.name} (SHA-256 + hx, hz, sector_exchange) and q_perm = T_82 o sector_exchange = sector_exchange o T_45.")
    else:
        print("  OK: q_perm = T_82 o sector_exchange = sector_exchange o T_45 (SHA-256 04e3856a...; proves d_X = d_Z = d).")

    print("[5/7] Verifying independent weight-50 X/Z logicals and weight-52 X-logical (note: prior record is d <= 48)...")
    w50x = verify_logical_witness(cert["x_logical_witness_50"], n, hz_masks, pivX, rrefX, "w50_X")
    w50z = verify_logical_witness(cert["z_logical_witness_50"], n, hx_masks, pivZ, rrefZ, "w50_Z")
    w52x = verify_logical_witness(cert["x_logical_witness_52_alt"], n, hz_masks, pivX, rrefX, "w52_X")
    if sorted(q_perm[c] for c in cert["x_logical_witness_50"]) != sorted(cert["z_logical_witness_50"]):
        raise ValueError("z_logical_witness_50 is not q_perm(x_logical_witness_50)")
    if w50x != 50 or w50z != 50 or w52x != 52:
        raise ValueError("Unexpected witness weights")
    print("  OK: independent witnesses verified valid at weights 50 (X, Z) and 52 (X); confirms d <= 50 (prior record d <= 48).")

    print("[6/7] Verifying self-contained pure-Python exact branch-and-bound exclusion W <= 8 (d >= 10)...")
    nodes = verify_bnb_exclude_weight8(hz_rows, n, P)
    print(f"  OK: 0 codewords of weight <= 8 in ker(H_Z) ({nodes} BnB nodes); with 2|d and d_X=d_Z => d >= 10 (src/bnb_lower.cpp extends to d >= 14).")

    print("[7/7] Running 8 adversarial negative controls...")
    for msg in run_negative_controls(
        cert, hx_rows, hz_rows, hx_masks, hz_masks, q_perm, r_perm, pivX, rrefX, pivZ, rrefZ, args.code7_json
    ):
        print(f"  {msg}")

    print(f"ALL CHECKS PASSED in {time.time() - t0:.2f}s (zero floats used).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
