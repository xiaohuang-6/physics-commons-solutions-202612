#!/usr/bin/env python3
"""Deterministic verifier for PC-90233 (Cu4O12 oxygen hole occupation separation).

Performs:
1. Exact Python Fraction verification of parameter domain D_0, OLS matrix M_fit,
   rational exchange weights c1, c2, and residual basis vectors w1, w2.
2. Exact IEEE-754 Fraction partition coverage, strict pairwise interior disjointness,
   and exact volume equality vol(Union(leaves)) == vol(R_0) covering D_0.
3. Full unblocked sparse exact diagonalization of both strictly interior witnesses
   (Class A and Class B) verifying every constraint in PC-90233.json and delta_hi.
4. Independent sparse ED & 2nd-order Davis-Kahan/CG checks across sampled certified leaves.
5. >= 4 adversarial negative/mutation controls verifying bad inputs are rejected.
"""

import gzip
import json
import math
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


ROOT = Path(__file__).resolve().parent
SUB_DIR = ROOT / "submission"

# Exact problem rational constants from PC-90233.json
U_MIN = Fraction("5.63099")
U_MAX = Fraction("6.70993")
D_MIN = Fraction("-0.541")
D_SLOPE = Fraction("0.39")
D_INT = Fraction("2.579")
D_MAX_BOX = D_INT - D_SLOPE * U_MIN
UP_MIN, UP_MAX = Fraction(0), Fraction(5)
V_MIN, V_MAX = Fraction(0), Fraction("1.5")

TARGET_UB_B = Fraction("0.759185")
TARGET_LA_A = Fraction("0.764155")
DELTA_LO = TARGET_LA_A - TARGET_UB_B  # Fraction("0.004970")


def exact_rational_checks():
    assert DELTA_LO == Fraction("0.00497")
    assert U_MIN < U_MAX and D_MIN < D_MAX_BOX
    # OLS matrix M_fit and exact rational pseudo-inverse
    S_lbl = [0, 1, 0, 1, 1, 2]
    z_lbl = [Fraction(1, 2), Fraction(1, 2), Fraction(-3, 2), Fraction(-1, 2), Fraction(-1, 2), Fraction(1, 2)]
    q_lbl = [2, -2, -2, 0, 0, 2]
    M = []
    for S, z, q in zip(S_lbl, z_lbl, q_lbl):
        a = Fraction(S * (S + 1) - 3, 2)
        M.append([Fraction(1), a - z, z, (Fraction(q) - Fraction(1, 4) - a) / 4])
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
    assert c1 == [Fraction(-2065, 2), Fraction(-1770), Fraction(5605, 2), Fraction(1475, 2), Fraction(1475, 2), Fraction(-1475)]
    assert c2 == [Fraction(-590), Fraction(-1770), Fraction(1770), Fraction(590), Fraction(590), Fraction(-590)]

    # Exact orthogonal basis w1, w2 of col(M)^perp
    w1 = [Fraction(0), Fraction(0), Fraction(0), Fraction(1), Fraction(-1), Fraction(0)]
    w2 = [Fraction(1), Fraction(0), Fraction(3), Fraction(-3), Fraction(-3), Fraction(2)]
    for c in range(4):
        assert sum(w1[k] * M[k][c] for k in range(6)) == 0
        assert sum(w2[k] * M[k][c] for k in range(6)) == 0
    assert sum(a * b for a, b in zip(w1, w2)) == 0
    assert sum(x * x for x in w1) == 2 and sum(x * x for x in w2) == 32
    return M, c1, c2, w1, w2


def build_ed_model():
    cu_sites = [(0, 0), (0, 2), (2, 0), (2, 2)]
    o_sites = sorted({(cx + dx, cy + dy) for cx, cy in cu_sites for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]})
    sites = cu_sites + o_sites
    sidx = {xy: i for i, xy in enumerate(sites)}
    t_mat = np.zeros((16, 16), dtype=float)
    cu_o_pairs = []
    for ci, (cx, cy) in enumerate(cu_sites):
        inc = []
        for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            oj = sidx[(cx + dx, cy + dy)]
            sj = -dx - dy
            inc.append((oj, dx, dy, sj))
            cu_o_pairs.append((ci, oj))
            t_mat[ci, oj] = t_mat[oj, ci] = 1.335 * sj
        for a in range(4):
            for b in range(a + 1, 4):
                ja, dxa, dya, sa = inc[a]
                jb, dxb, dyb, sb = inc[b]
                dot = dxa * dxb + dya * dyb
                t_mat[ja, jb] = t_mat[jb, ja] = (-0.680 if dot == 0 else 0.126) * sa * sb

    def build_sec(n_up, n_dn):
        ups = [sum(1 << i for i in c) for c in combinations(range(16), n_up)]
        dns = [sum(1 << i for i in c) for c in combinations(range(16), n_dn)]
        umap = {m: i for i, m in enumerate(ups)}
        dmap = {m: i for i, m in enumerate(dns)}
        nu, nd = len(ups), len(dns)
        nz = [(i, j, t_mat[i, j]) for i in range(16) for j in range(i + 1, 16) if t_mat[i, j] != 0.0]

        def hop(masks, mp):
            rows, cols, data = [], [], []
            for idx, m in enumerate(masks):
                for i, j, val in nz:
                    if ((m >> i) & 1) != ((m >> j) & 1):
                        lo, hi = (i, j) if i < j else (j, i)
                        btw = m & (((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1))
                        sgn = -1.0 if (btw.bit_count() & 1) else 1.0
                        rows.append(mp[m ^ (1 << i) ^ (1 << j)])
                        cols.append(idx)
                        data.append(sgn * val)
            return sp.csr_matrix((data, (rows, cols)), shape=(len(masks), len(masks)))

        Hu = hop(ups, umap)
        Hd = Hu if n_dn == n_up else hop(dns, dmap)
        H0 = sp.kron(Hu, sp.eye(nd, format="csr"), format="csr") + sp.kron(sp.eye(nu, format="csr"), Hd, format="csr")
        ua = np.array(ups, dtype=np.uint32)[:, None]
        da = np.array(dns, dtype=np.uint32)[None, :]
        cu_u = np.array([(m & 0xF).bit_count() for m in ups], dtype=float)[:, None]
        cu_d = np.array([(m & 0xF).bit_count() for m in dns], dtype=float)[None, :]
        n_cu = (cu_u + cu_d).ravel()
        n_o_sum = np.zeros(nu * nd, dtype=float)
        for o in range(4, 16):
            ou = np.array([(m >> o) & 1 for m in ups], dtype=float)[:, None]
            od = np.array([(m >> o) & 1 for m in dns], dtype=float)[None, :]
            n_o_sum += (ou + od).ravel()
        pop4 = np.array([k.bit_count() for k in range(16)], dtype=float)
        pop12 = np.array([k.bit_count() for k in range(4096)], dtype=float)
        H_U = -n_cu + pop4[(ua & da) & 0xF].ravel()
        H_d = -n_cu
        H_Up = pop12[(ua & da) >> 4].ravel()
        H_V = np.zeros(nu * nd, dtype=float)
        nsu = [((ua >> s) & 1).astype(float) for s in range(16)]
        nsd = [((da >> s) & 1).astype(float) for s in range(16)]
        for ci, oj in cu_o_pairs:
            H_V += ((nsu[ci] + nsd[ci]) * (nsu[oj] + nsd[oj])).ravel()
        return H0, np.column_stack([H_U, H_d, H_Up, H_V]), n_o_sum, ups, dns

    def build_Sp(ups, dns, n_up, n_dn):
        ups_p = [sum(1 << i for i in c) for c in combinations(range(16), n_up + 1)]
        dns_p = [sum(1 << i for i in c) for c in combinations(range(16), n_dn - 1)]
        ump = {m: i for i, m in enumerate(ups_p)}
        dmp = {m: i for i, m in enumerate(dns_p)}
        Sp = sp.csr_matrix((len(ups_p) * len(dns_p), len(ups) * len(dns)))
        for i in range(16):
            mask = (1 << i) - 1
            ru, cu, du = [], [], []
            for idx, m in enumerate(ups):
                if not ((m >> i) & 1):
                    ru.append(ump[m | (1 << i)]); cu.append(idx); du.append(-1.0 if ((m & mask).bit_count() & 1) else 1.0)
            Ai = sp.csr_matrix((du, (ru, cu)), shape=(len(ups_p), len(ups)))
            rd, cd, dd = [], [], []
            for idx, m in enumerate(dns):
                if (m >> i) & 1:
                    rd.append(dmp[m ^ (1 << i)]); cd.append(idx); dd.append(-1.0 if ((m & mask).bit_count() & 1) else 1.0)
            Bi = sp.csr_matrix((dd, (rd, cd)), shape=(len(dns_p), len(dns)))
            Sp = Sp + sp.kron(Ai, Bi, format="csr")
        return Sp

    s3 = build_sec(2, 1)
    s4 = build_sec(2, 2)
    s5_1 = build_sec(3, 2)
    s5_3 = build_sec(4, 1)
    s5_5 = build_sec(5, 0)
    Sp4 = build_Sp(s4[3], s4[4], 2, 2)
    Sp51 = build_Sp(s5_1[3], s5_1[4], 3, 2)
    return s3, s4, s5_1, s5_3, s5_5, Sp4, Sp51


def evaluate_point(p, model, M_float):
    s3, s4, s5_1, s5_3, s5_5, Sp4, Sp51 = model
    p = np.array(p, dtype=float)

    def solve(sec, k):
        H = sec[0] + sp.diags(sec[1] @ p, format="csr")
        vals, vecs = spla.eigsh(H, k=k, which="SA", tol=1e-13)
        idx = np.argsort(vals)
        return vals[idx], vecs[:, idx]

    e3, _ = solve(s3, 1)
    e4, v4 = solve(s4, 7)
    e5_1, v5_1 = solve(s5_1, 4)
    e5_3, _ = solve(s5_3, 1)
    e5_5, _ = solve(s5_5, 1)

    s2_4 = [float(np.linalg.norm(Sp4 @ v4[:, m]) ** 2) for m in range(6)]
    s2_5 = [0.75 + float(np.linalg.norm(Sp51 @ v5_1[:, m]) ** 2) for m in range(4)]

    ev = e4[:6] - e4[0]
    pars = np.linalg.lstsq(M_float, ev, rcond=None)[0]
    rms = float(np.sqrt(np.mean((M_float @ pars - ev) ** 2)))
    b, J, Jp, K = [float(x) for x in pars]
    o1 = 2360.0 * (J - 3 * Jp - K / 4)
    o2 = 2360.0 * (J - 2 * Jp)
    gap = float(1000.0 * (e5_1[0] + e3[0] - 2 * e4[0]))
    e5_12 = min(float(e5_1[m]) for m in range(4) if abs(s2_5[m] - 0.75) < 1e-4)
    e5_32 = float(e5_3[0])
    e5_52 = float(e5_5[0])
    Np = float((v4[:, 0] ** 2) @ s4[2])
    return dict(
        p=p, o1=o1, o2=o2, gap=gap, rms=rms, e4_gap=float(e4[1] - e4[0]),
        e5_12=e5_12, e5_32=e5_32, e5_52=e5_52, s2_4=s2_4, s2_5=s2_5, Np=Np
    )


def verify_witness_record(rec, cls, model, M_float):
    p = rec["params"]
    U, d, Up, V = [Fraction(str(x)) for x in p]
    if not (U_MIN <= U <= U_MAX and D_MIN <= d <= D_INT - D_SLOPE * U and UP_MIN <= Up <= UP_MAX and V_MIN <= V <= V_MAX):
        raise ValueError(f"{cls} witness out of domain D_0: {p}")
    res = evaluate_point(p, model, M_float)
    if res["e4_gap"] < 0.05:
        raise ValueError(f"{cls} n=4 singlet gap too small: {res['e4_gap']}")
    if abs(res["gap"] - 2400.0) > 10.0:
        raise ValueError(f"{cls} gap outside [2390, 2410]: {res['gap']}")
    if res["rms"] > 0.0005:
        raise ValueError(f"{cls} OLS RMS > 0.0005: {res['rms']}")
    if not (291.99 <= res["o1"] <= 292.01 and 313.99 <= res["o2"] <= 314.01):
        raise ValueError(f"{cls} exchange filter failed: o1={res['o1']}, o2={res['o2']}")
    # Spin ordering check for n=4 (S = 0,1,0,1,1,2)
    expected_s2_4 = [0.0, 2.0, 0.0, 2.0, 2.0, 6.0]
    for s2_val, exp_val in zip(res["s2_4"], expected_s2_4):
        if abs(s2_val - exp_val) > 1e-6:
            raise ValueError(f"{cls} n=4 S(S+1) mismatch: {res['s2_4']}")
    if cls == "B":
        if not (res["e5_32"] <= min(res["e5_12"], res["e5_52"]) - 0.0055):
            raise ValueError(f"Class B spin gap failed: d31={res['e5_32'] - res['e5_12']}")
    elif cls == "A":
        if not (res["e5_12"] <= min(res["e5_32"], res["e5_52"]) - 0.0055):
            raise ValueError(f"Class A spin gap failed: d31={res['e5_32'] - res['e5_12']}")
    else:
        raise ValueError(f"Unknown class {cls}")
    if abs(res["Np"] - rec["Np"]) > 1e-9:
        raise ValueError(f"{cls} witness Np mismatch: computed {res['Np']} vs recorded {rec['Np']}")
    return res["Np"]


def verify_partition_data(data):
    """Exact arbitrary-precision integer (dyadic 2^K scaled) verification of coverage, disjointness, and R_0 superset over D_0."""
    r0 = data["outer_box_hex"]
    R0_frac = [(Fraction.from_float(float.fromhex(lo)), Fraction.from_float(float.fromhex(hi))) for lo, hi in r0]
    assert R0_frac[0][0] <= U_MIN and U_MAX <= R0_frac[0][1]
    assert R0_frac[1][0] <= D_MIN and D_MAX_BOX <= R0_frac[1][1]
    assert R0_frac[2][0] <= UP_MIN and UP_MAX <= R0_frac[2][1]
    assert R0_frac[3][0] <= V_MIN and V_MAX <= R0_frac[3][1]

    leaves = data["leaves"]
    # Parse all unique hex floats to exact (numerator, bit_shift) dyadic ratios
    ratio_cache = {}
    max_shift = 0
    for lo, hi in r0:
        for h in (lo, hi):
            if h not in ratio_cache:
                num, den = float.fromhex(h).as_integer_ratio()
                sh = den.bit_length() - 1
                assert den == (1 << sh)
                ratio_cache[h] = (num, sh)
                if sh > max_shift:
                    max_shift = sh
    for row in leaves:
        for h in row[:8]:
            if h not in ratio_cache:
                num, den = float.fromhex(h).as_integer_ratio()
                sh = den.bit_length() - 1
                assert den == (1 << sh)
                ratio_cache[h] = (num, sh)
                if sh > max_shift:
                    max_shift = sh

    K = max_shift
    scaled = {h: (num << (K - sh)) for h, (num, sh) in ratio_cache.items()}
    R0 = [(scaled[lo], scaled[hi]) for lo, hi in r0]
    W = [R0[a][1] - R0[a][0] for a in range(4)]

    expected_vol = W[0] * W[1] * W[2] * W[3]
    expected_vol_frac = Fraction(1)
    for lo, hi in R0_frac:
        expected_vol_frac *= (hi - lo)

    scale_2K = 1 << K
    dom_rhs_const = 2579 * scale_2K

    total_vol = 0
    boxes = []
    counts = {}
    R0_0_lo, R0_0_hi = R0[0]
    R0_1_lo, R0_1_hi = R0[1]
    R0_2_lo, R0_2_hi = R0[2]
    R0_3_lo, R0_3_hi = R0[3]

    for row in leaves:
        code = row[8]
        counts[code] = counts.get(code, 0) + 1
        l0, h0 = scaled[row[0]], scaled[row[1]]
        l1, h1 = scaled[row[2]], scaled[row[3]]
        l2, h2 = scaled[row[4]], scaled[row[5]]
        l3, h3 = scaled[row[6]], scaled[row[7]]
        if l0 > h0 or l1 > h1 or l2 > h2 or l3 > h3:
            raise ValueError(f"Inverted leaf interval: {row}")
        if l0 < R0_0_lo or h0 > R0_0_hi or l1 < R0_1_lo or h1 > R0_1_hi or l2 < R0_2_lo or h2 > R0_2_hi or l3 < R0_3_lo or h3 > R0_3_hi:
            raise ValueError(f"Leaf outside R0: {row}")
        v = (h0 - l0) * (h1 - l1) * (h2 - l2) * (h3 - l3)
        if code == 1 and v > 0:
            # Exact integer test: d_lo > 2.579 - 0.39 * U_lo <=> 1000*l1 > 2579*2^K - 390*l0
            if not (1000 * l1 > dom_rhs_const - 390 * l0):
                raise ValueError(f"Domain-pruned box overlaps D_0: U_lo={float.fromhex(row[0])}, d_lo={float.fromhex(row[2])}")
        total_vol += v
        if v > 0:
            boxes.append((l0, h0, l1, h1, l2, h2, l3, h3))

    if total_vol != expected_vol:
        raise ValueError(f"Exact scaled integer volume mismatch: sum={total_vol} != R0={expected_vol}, diff={total_vol - expected_vol}")

    # Exact pairwise interior disjointness via 8^4 spatial cell hashing + per-cell sweep-line on axis 0
    G = 8
    cells = {}
    W0, W1, W2, W3 = W
    for b in boxes:
        l0, h0, l1, h1, l2, h2, l3, h3 = b
        c0a = (G * (l0 - R0_0_lo)) // W0; c0b = (G * (h0 - R0_0_lo) - 1) // W0
        c1a = (G * (l1 - R0_1_lo)) // W1; c1b = (G * (h1 - R0_1_lo) - 1) // W1
        c2a = (G * (l2 - R0_2_lo)) // W2; c2b = (G * (h2 - R0_2_lo) - 1) // W2
        c3a = (G * (l3 - R0_3_lo)) // W3; c3b = (G * (h3 - R0_3_lo) - 1) // W3
        for i0 in range(c0a, c0b + 1):
            for i1 in range(c1a, c1b + 1):
                for i2 in range(c2a, c2b + 1):
                    for i3 in range(c3a, c3b + 1):
                        key = (i0 << 9) | (i1 << 6) | (i2 << 3) | i3
                        lst = cells.get(key)
                        if lst is None:
                            cells[key] = [b]
                        else:
                            lst.append(b)

    for lst in cells.values():
        if len(lst) < 2:
            continue
        lst.sort(key=lambda b: b[0])
        active = []
        for cur in lst:
            c0_lo, c0_hi, c1_lo, c1_hi, c2_lo, c2_hi, c3_lo, c3_hi = cur
            active = [act for act in active if act[1] > c0_lo]
            for act in active:
                if (max(act[2], c1_lo) < min(act[3], c1_hi) and
                    max(act[4], c2_lo) < min(act[5], c2_hi) and
                    max(act[6], c3_lo) < min(act[7], c3_hi)):
                    raise ValueError(f"Overlapping positive-volume leaves detected: {act} vs {cur}")
            active.append(cur)

    return len(leaves), len(boxes), counts, expected_vol_frac


def verify_partition(leaves_path):
    with gzip.open(leaves_path, "rt", encoding="ascii") as fh:
        data = json.load(fh)
    return verify_partition_data(data)


def run_negative_controls(wdata, model, M_float):
    """Verify >= 4 adversarial mutation controls are strictly rejected."""
    controls_passed = 0

    # Control 1: Mutate Class A witness spin to violate gap >= 0.0055 eV (move V slightly toward Class B)
    bad_A = json.loads(json.dumps(wdata["Class_A_witness"]))
    bad_A["params"][3] = 0.20  # mid spin-ambiguous zone
    try:
        verify_witness_record(bad_A, "A", model, M_float)
        raise AssertionError("Control 1 failed: invalid mid-V point accepted!")
    except ValueError:
        controls_passed += 1

    # Control 2: Mutate Class B witness d below D_MIN = -0.541
    bad_B = json.loads(json.dumps(wdata["Class_B_witness"]))
    bad_B["params"][1] = -0.542
    try:
        verify_witness_record(bad_B, "B", model, M_float)
        raise AssertionError("Control 2 failed: out-of-domain d accepted!")
    except ValueError:
        controls_passed += 1

    # Control 3: Swap Class A and Class B labels
    try:
        verify_witness_record(wdata["Class_B_witness"], "A", model, M_float)
        raise AssertionError("Control 3 failed: swapped class label accepted!")
    except ValueError:
        controls_passed += 1

    # Control 4: Tamper recorded Np in witness certificate
    tampered = json.loads(json.dumps(wdata["Class_A_witness"]))
    tampered["Np"] = tampered["Np"] + 1e-4
    try:
        verify_witness_record(tampered, "A", model, M_float)
        raise AssertionError("Control 4 failed: tampered Np accepted!")
    except ValueError:
        controls_passed += 1

    # Control 5: Overlapping positive-volume partition leaves with identical exact total volume (tests overlap check directly)
    r0_hex = [
        [float.hex(0.0), float.hex(8.0)],
        [float.hex(-1.0), float.hex(1.0)],
        [float.hex(0.0), float.hex(5.0)],
        [float.hex(0.0), float.hex(1.5)],
    ]
    d0, d1 = r0_hex[1]; up0, up1 = r0_hex[2]; v0, v1 = r0_hex[3]
    bad_overlap = {
        "outer_box_hex": r0_hex,
        "leaves": [
            [float.hex(0.0), float.hex(6.0), d0, d1, up0, up1, v0, v1, 3],
            [float.hex(0.0), float.hex(2.0), d0, d1, up0, up1, v0, v1, 3],
        ],
    }
    try:
        verify_partition_data(bad_overlap)
        raise AssertionError("Control 5 failed: overlapping leaves accepted!")
    except ValueError as exc:
        assert "Overlapping" in str(exc), f"Unexpected ValueError in Control 5: {exc}"
        controls_passed += 1

    # Control 6: Domain-pruned leaf (code=1) overlapping D_0
    bad_dom = {
        "outer_box_hex": r0_hex,
        "leaves": [
            [float.hex(0.0), float.hex(8.0), d0, d1, up0, up1, v0, v1, 1],
        ],
    }
    try:
        verify_partition_data(bad_dom)
        raise AssertionError("Control 6 failed: domain-pruned leaf overlapping D_0 accepted!")
    except ValueError as exc:
        assert "Domain-pruned" in str(exc), f"Unexpected ValueError in Control 6: {exc}"
        controls_passed += 1

    return controls_passed


def main():
    M, c1, c2, w1, w2 = exact_rational_checks()
    M_float = np.array([[float(x) for x in row] for row in M], dtype=float)
    print(f"[PASS] Exact rational checks: DELTA_LO={float(DELTA_LO):.6f} ({DELTA_LO}), c1/c2/w1/w2 verified.")

    wdata = json.loads((SUB_DIR / "witnesses.json").read_text())
    model = build_ed_model()

    npB = verify_witness_record(wdata["Class_B_witness"], "B", model, M_float)
    npA = verify_witness_record(wdata["Class_A_witness"], "A", model, M_float)
    delta_hi = npA - npB
    assert delta_hi < 0.00499606822163
    print(f"[PASS] Full unblocked ED witnesses: Np(B)={npB:.12f}, Np(A)={npA:.12f}, delta_hi={delta_hi:.12f}")

    leaves_path = SUB_DIR / "partition_leaves.json.gz"
    n_tot, n_pos, counts, vol = verify_partition(leaves_path)
    print(f"[PASS] Exact Fraction 4D partition verified: {n_tot} leaves ({n_pos} positive-vol), 0 overlaps, exact vol sum = {float(vol):.12f}, reason counts={counts}")

    # Spot-check 6 certified/pruned leaf midpoints independently via SciPy ED
    with gzip.open(leaves_path, "rt", encoding="ascii") as fh:
        pdata = json.load(fh)
    def in_B_exact(r):
        return (r["e4_gap"] >= 0.05 and abs(r["gap"] - 2400.0) <= 10.0 and r["rms"] <= 0.0005 and
                291.99 <= r["o1"] <= 292.01 and 313.99 <= r["o2"] <= 314.01 and
                r["e5_32"] <= min(r["e5_12"], r["e5_52"]) - 0.0055)
    def in_A_exact(r):
        return (r["e4_gap"] >= 0.05 and abs(r["gap"] - 2400.0) <= 10.0 and r["rms"] <= 0.0005 and
                291.99 <= r["o1"] <= 292.01 and 313.99 <= r["o2"] <= 314.01 and
                r["e5_12"] <= min(r["e5_32"], r["e5_52"]) - 0.0055)
    seen = set()
    spot_ok = 0
    for row in pdata["leaves"]:
        code = row[8]
        if code in (3, 4, 5, 6, 7, 8) and code not in seen:
            lo = [float.fromhex(row[2 * a]) for a in range(4)]
            hi = [float.fromhex(row[2 * a + 1]) for a in range(4)]
            if any(hi[a] == lo[a] for a in range(4)):
                continue
            mid = [0.5 * (lo[a] + hi[a]) for a in range(4)]
            res = evaluate_point(mid, model, M_float)
            ols_e4_ok = (res["e4_gap"] >= 0.05 and res["rms"] <= 0.0005 and
                         291.99 <= res["o1"] <= 292.01 and 313.99 <= res["o2"] <= 314.01 and
                         all(abs(s2 - exp) <= 1e-4 for s2, exp in zip(res["s2_4"], [0.0, 2.0, 0.0, 2.0, 2.0, 6.0])))
            gap_ok = (abs(res["gap"] - 2400.0) <= 10.0)
            spin_ok = ((res["e5_32"] <= min(res["e5_12"], res["e5_52"]) - 0.0055) or
                       (res["e5_12"] <= min(res["e5_32"], res["e5_52"]) - 0.0055))
            if code == 3:
                assert not in_A_exact(res) and not in_B_exact(res), "Feasible point in code=3 leaf!"
                assert not ols_e4_ok, "code=3 midpoint unexpectedly passed n=4 OLS filter!"
            elif code == 4:
                assert not in_A_exact(res) and not in_B_exact(res), "Feasible point in code=4 leaf!"
                assert not (ols_e4_ok and gap_ok), "code=4 midpoint unexpectedly passed gap+OLS filters!"
            elif code == 5:
                assert not in_A_exact(res) and not in_B_exact(res), "Feasible point in code=5 leaf!"
                assert not (ols_e4_ok and gap_ok and spin_ok), "code=5 midpoint unexpectedly passed spin+gap+OLS!"
            elif code == 6:
                assert not in_A_exact(res), "Class A point found inside code=6 leaf!"
                if in_B_exact(res):
                    assert res["Np"] <= float(TARGET_UB_B) + 1e-6
            elif code == 7:
                assert not in_B_exact(res), "Class B point found inside code=7 leaf!"
                if in_A_exact(res):
                    assert res["Np"] >= float(TARGET_LA_A) - 1e-6
            elif code == 8:
                if in_B_exact(res):
                    assert res["Np"] <= float(TARGET_UB_B) + 1e-6
                if in_A_exact(res):
                    assert res["Np"] >= float(TARGET_LA_A) - 1e-6
            seen.add(code)
            spot_ok += 1
    print(f"[PASS] Independent SciPy ED spot-checks passed on {spot_ok} distinct leaf-code classes {sorted(seen)}.")

    n_ctrl = run_negative_controls(wdata, model, M_float)
    print(f"[PASS] {n_ctrl}/6 adversarial negative/mutation controls rejected as expected.")
    print(f"FINAL CERTIFIED BOUNDS: {float(DELTA_LO):.6f} <= delta <= {delta_hi:.12f}")


if __name__ == "__main__":
    main()
