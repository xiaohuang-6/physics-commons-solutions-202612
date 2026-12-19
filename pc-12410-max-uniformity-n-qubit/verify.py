#!/usr/bin/env python3
"""
Deterministic, zero-float exact verifier for PC-12410 ("Maximum uniformity of pure n-qubit states").
Uses ONLY Python standard library exact integer and fractions.Fraction arithmetic.
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from itertools import combinations, permutations as iter_perms
from pathlib import Path


BASE_DIR = Path(__file__).resolve().parent
CERT_PATH = BASE_DIR / "submission" / "certificate.json"


def parse_frac(s: str) -> Fraction:
    if isinstance(s, int):
        return Fraction(s)
    if "/" in s:
        num, den = s.split("/", 1)
        return Fraction(int(num), int(den))
    return Fraction(int(s))


def rains_bound(n: int) -> int:
    if n <= 1:
        return 0
    return 2 * (n // 6) + 1 + (1 if n % 6 == 5 else 0)


# ---------------------------------------------------------------------------
# 1. Exact Graph State Distance Verifier
# ---------------------------------------------------------------------------
def build_adj_masks(n: int, kind: str, steps: list[int] | None, adj_masks: list[int]) -> list[int]:
    if len(adj_masks) != n:
        raise ValueError(f"Expected {n} adj_masks, got {len(adj_masks)}")
    if kind in ("circulant", "bordered_circulant"):
        if not steps:
            raise ValueError(f"Missing steps for {kind}")
        rebuilt = [0] * n
        if kind == "circulant":
            for i in range(n):
                m = 0
                for s in steps:
                    m |= 1 << ((i + s) % n)
                    m |= 1 << ((i - s) % n)
                rebuilt[i] = m & ~(1 << i)
        else:
            m_c = n - 1
            apex = m_c
            for i in range(m_c):
                m = 1 << apex
                for s in steps:
                    m |= 1 << ((i + s) % m_c)
                    m |= 1 << ((i - s) % m_c)
                rebuilt[i] = m & ~(1 << i)
            rebuilt[apex] = (1 << m_c) - 1
        if rebuilt != adj_masks:
            raise ValueError(f"Rebuilt {kind} adjacency does not match adj_masks at n={n}")
    elif kind != "explicit_adjacency":
        raise ValueError(f"Unknown graph type: {kind}")

    # Verify simple undirected graph (irreflexive and symmetric)
    for i in range(n):
        if (adj_masks[i] >> i) & 1:
            raise ValueError(f"Self-loop at vertex {i} for n={n}")
        if adj_masks[i] < 0 or adj_masks[i] >= (1 << n):
            raise ValueError(f"Out-of-range mask at vertex {i} for n={n}")
        for j in range(i + 1, n):
            b_ij = (adj_masks[i] >> j) & 1
            b_ji = (adj_masks[j] >> i) & 1
            if b_ij != b_ji:
                raise ValueError(f"Asymmetric edge ({i}, {j}) for n={n}")
    return adj_masks


def exact_graph_distance(n: int, adj: list[int]) -> tuple[int, int]:
    """
    Exact minimum Pauli weight over all 2^n - 1 nontrivial stabilizers K_S = prod_{i in S} X_i Z_{N(i)}.
    Because wt(K_S) = |S union (XOR_{i in S} N(i))| >= |S|, iterating |S| = 1, 2, ... and stopping
    once |S| > d_best guarantees exact minimum distance d_best and exact minimum-weight count A_d!
    """
    d_best = n + 1
    cnt = 0
    for w in range(1, n + 1):
        if w > d_best:
            break
        for comb in combinations(range(n), w):
            u = 0
            z = 0
            for idx in comb:
                u |= 1 << idx
                z ^= adj[idx]
            wt = (u | z).bit_count()
            if wt < d_best:
                d_best = wt
                cnt = 1
            elif wt == d_best:
                cnt += 1
    return d_best, cnt


def verify_graphs(graphs: dict) -> None:
    for n in range(2, 25):
        key = str(n)
        if key not in graphs:
            raise ValueError(f"Missing graph witness for n={n}")
        g = graphs[key]
        if g["n"] != n:
            raise ValueError(f"Mismatched n in graph entry {key}")
        adj = build_adj_masks(n, g["type"], g.get("steps"), g["adj_masks"])
        d, cnt = exact_graph_distance(n, adj)
        if d != g["distance"] or (d - 1) != g["uniformity"] or cnt != g["A_d"]:
            raise ValueError(
                f"Graph verification failed for n={n}: got d={d}, A_d={cnt}, "
                f"expected d={g['distance']}, A_d={g['A_d']}"
            )


# ---------------------------------------------------------------------------
# 2. Exact Rational LP Farkas Dual Verifier
# ---------------------------------------------------------------------------
def build_shadow_matrix_int(n: int) -> list[list[int]]:
    """M[w][r] = [y^w] (1 + y)^(n - 2r) (1 - 3y)^(2r) for 0 <= w <= n, 0 <= r <= n//2."""
    R = n // 2
    M = [[0] * (R + 1) for _ in range(n + 1)]
    for r in range(R + 1):
        a = n - 2 * r
        b = 2 * r
        p1 = [math.comb(a, i) for i in range(a + 1)]
        p2 = [math.comb(b, j) * ((-3) ** j) for j in range(b + 1)]
        for i, ci in enumerate(p1):
            for j, cj in enumerate(p2):
                M[i + j][r] += ci * cj
    return M


def verify_single_lp_dual(n: int, k: int, y_list: list[Fraction]) -> None:
    if len(y_list) != n + 1:
        raise ValueError(f"LP dual length {len(y_list)} != {n + 1}")
    if not (y_list[0] < 0):
        raise ValueError(f"LP dual ({n},{k}) fails y[0] < 0: {y_list[0]}")
    for w in range(k + 1, n + 1):
        if y_list[w] > 0:
            raise ValueError(f"LP dual ({n},{k}) fails y[{w}] <= 0: {y_list[w]}")
    M = build_shadow_matrix_int(n)
    R = n // 2
    for r in range(R + 1):
        col_ip = sum(y_list[w] * M[w][r] for w in range(n + 1))
        if col_ip < 0:
            raise ValueError(f"LP dual ({n},{k}) fails (M^T y)_{r} >= 0: {col_ip}")


def verify_lp_duals(lp_duals: list[dict]) -> dict[tuple[int, int], list[Fraction]]:
    seen = {}
    for entry in lp_duals:
        n = entry["n"]
        k = entry["k"]
        y_list = [parse_frac(s) for s in entry["y_rat"]]
        verify_single_lp_dual(n, k, y_list)
        if entry["beats_rains"] != (k <= rains_bound(n)):
            raise ValueError(f"Mismatch in beats_rains flag at ({n},{k})")
        seen[(n, k)] = y_list
    for n in range(1, 31):
        kb = rains_bound(n) + 1
        if (n, kb) not in seen:
            raise ValueError(f"Missing LP dual for (n={n}, k={kb})")
    for pair in [(101, 34), (102, 35)]:
        if pair not in seen:
            raise ValueError(f"Missing LP dual for strict improvement {pair}")
    return seen


# ---------------------------------------------------------------------------
# 3. Exact Rational Terwilliger SDP Verifier for (n=7, k=3)
# ---------------------------------------------------------------------------
def build_int_terwilliger_blocks(n: int, orb_list: list[tuple[int, int, int, int, int]]):
    orb_map = {o: idx for idx, o in enumerate(orb_list)}
    blocks = []
    for m in range(n + 1):
        f1_terms = [(u, m - u, math.comb(m, u) * ((-1) ** (m - u))) for u in range(m + 1)]
        for p in range((n - m) // 2 + 1):
            q = n - m - 2 * p
            mult = math.comb(n, m) * (2 ** m) * (math.comb(n - m, p) - (math.comb(n - m, p - 1) if p > 0 else 0))
            f2_terms = []
            for p1 in range(p + 1):
                for p2 in range(p + 1 - p1):
                    p3 = p - p1 - p2
                    cf2 = (math.factorial(p) // (math.factorial(p1) * math.factorial(p2) * math.factorial(p3))) * (2 ** p2) * ((-3) ** p3)
                    f2_terms.append((p1 + p2, p3, p3, p1, p2, cf2))
            poly12 = {}
            for u, e1, cf1 in f1_terms:
                for a2, b2, c2, d2, e2, cf2 in f2_terms:
                    key = (a2, b2, c2, d2 + u, e2 + e1)
                    poly12[key] = poly12.get(key, 0) + cf1 * cf2
            poly12 = [(k, v) for k, v in poly12.items() if v != 0]

            mats = [[[0] * (q + 1) for _ in range(q + 1)] for _ in range(len(orb_list))]
            for i in range(q + 1):
                for j in range(q + 1):
                    r_min = max(0, i - j)
                    r_max = min(i, q - j)
                    cj = math.comb(q, j)
                    for r in range(r_min, r_max + 1):
                        s = i - r
                        a3 = (q - j) - r
                        c3 = r
                        b3 = j - s
                        base_cf3 = cj * math.comb(q - j, r) * math.comb(j, s) * (3 ** (j + r))
                        for t in range(s + 1):
                            cf3 = base_cf3 * math.comb(s, t) * (2 ** (s - t))
                            d3 = t
                            e3 = s - t
                            for (a12, b12, c12, d12, e12), cf12 in poly12:
                                a = a12 + a3
                                b = b12 + b3
                                c = c12 + c3
                                d = d12 + d3
                                e = e12 + e3
                                bcd = tuple(sorted((b, c, d)))
                                canon = (a, bcd[0], bcd[1], bcd[2], e)
                                idx = orb_map.get(canon)
                                if idx is not None:
                                    mats[idx][i][j] += cf12 * cf3
            blocks.append((m, p, q, mult, mats))
    return blocks


def exact_rational_rank(rows: list[list[Fraction]]) -> int:
    mat = [r[:] for r in rows]
    n_r = len(mat)
    n_c = len(mat[0]) if n_r else 0
    rank = 0
    for col in range(n_c):
        piv = -1
        for r in range(rank, n_r):
            if mat[r][col] != 0:
                piv = r
                break
        if piv == -1:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv_p = Fraction(1) / mat[rank][col]
        for j in range(col, n_c):
            mat[rank][j] *= inv_p
        for r in range(n_r):
            if r != rank and mat[r][col] != 0:
                factor = mat[r][col]
                for j in range(col, n_c):
                    mat[r][j] -= factor * mat[rank][j]
        rank += 1
    return rank


def exact_ldlt_strict_pd(mat: list[list[Fraction]]) -> Fraction:
    nn = len(mat)
    L = [[Fraction(0)] * nn for _ in range(nn)]
    D = [Fraction(0)] * nn
    for i in range(nn):
        L[i][i] = Fraction(1)
        for j in range(i, nn):
            if mat[i][j] != mat[j][i]:
                raise ValueError(f"Non-symmetric SDP dual block at ({i},{j})")
        s = mat[i][i] - sum((L[i][k] ** 2) * D[k] for k in range(i))
        if s <= 0:
            raise ValueError(f"Non-positive LDL^T pivot at index {i}: {s}")
        D[i] = s
        for j in range(i + 1, nn):
            L[j][i] = (mat[j][i] - sum(L[j][k] * L[i][k] * D[k] for k in range(i))) / D[i]
    return min(D)


def solve_linear_square_exact(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    nn = len(A)
    aug = [A[i][:] + [b[i]] for i in range(nn)]
    for col in range(nn):
        piv = next((r for r in range(col, nn) if aug[r][col] != 0), -1)
        if piv == -1:
            raise ValueError("Singular matrix in exact linear solve")
        aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = Fraction(1) / aug[col][col]
        for j in range(col, nn + 1):
            aug[col][j] *= inv_p
        for r in range(nn):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                for j in range(col, nn + 1):
                    aug[r][j] -= fac * aug[col][j]
    return [aug[i][nn] for i in range(nn)]


def verify_sdp_7_3(cert: dict, Y_override: list[list[list[Fraction]]] | None = None) -> tuple[Fraction, Fraction]:
    if cert["n"] != 7 or cert["k"] != 3:
        raise ValueError("SDP certificate must be for (n=7, k=3)")

    # 1) Independently recompute unique A_0..A_7 from shadow expansion M[0..3][0..3] s = [1,0,0,0]
    M7 = build_shadow_matrix_int(7)
    s_sol = solve_linear_square_exact(
        [[Fraction(M7[w][r]) for r in range(4)] for w in range(4)],
        [Fraction(1), Fraction(0), Fraction(0), Fraction(0)],
    )
    A_sol = [sum(M7[w][r] * s_sol[r] for r in range(4)) for w in range(8)]
    if [int(x) for x in A_sol] != cert["A_unique"]:
        raise ValueError(f"Unique A_w mismatch: {A_sol} vs {cert['A_unique']}")

    # 2) Recompute active orbits
    orbs = []
    for a in range(8):
        for b in range(8 - a):
            for c in range(b, 8 - a - b):
                for d in range(c, 8 - a - b - c):
                    e = 7 - a - b - c - d
                    if e % 2 != 0:
                        continue
                    if (c + d + e) in (1, 2, 3) or (b + d + e) in (1, 2, 3) or (b + c + e) in (1, 2, 3):
                        continue
                    orbs.append((a, b, c, d, e))
    if [list(o) for o in orbs] != cert["active_orbits"] or len(orbs) != 23:
        raise ValueError("Active orbits mismatch for (7, 3)")
    orb_idx = {o: i for i, o in enumerate(orbs)}

    # 3) Build exact 9 equations
    eqs = []
    rhs = []
    for w in [0, 4, 5, 6, 7]:
        row = [Fraction(0)] * 23
        row[orb_idx[(7 - w, 0, 0, w, 0)]] = Fraction(1)
        eqs.append(row)
        rhs.append(A_sol[w] / (math.comb(7, w) * (3 ** w)))
    for w in [4, 5, 6, 7]:
        row = [Fraction(0)] * 23
        for idx, (a, b0, c0, d0, e) in enumerate(orbs):
            for (bp, cp, dp) in set(iter_perms((b0, c0, d0))):
                if cp + dp + e != w:
                    continue
                cnt = (
                    math.comb(7 - w, bp)
                    * (3 ** bp)
                    * (math.factorial(w) // (math.factorial(cp) * math.factorial(dp) * math.factorial(e)))
                    * (2 ** e)
                )
                row[idx] += cnt
        row[orb_idx[(7 - w, 0, 0, w, 0)]] -= Fraction(128)
        eqs.append(row)
        rhs.append(Fraction(0))

    g0 = [parse_frac(s) for s in cert["g0_rat"]]
    N = [[parse_frac(s) for s in vec] for vec in cert["N_rat"]]
    if len(g0) != 23 or len(N) != 14:
        raise ValueError("Unexpected g0 or N dimension")
    if exact_rational_rank(eqs) != 9:
        raise ValueError("Expected rank 9 for A_eq")
    if exact_rational_rank(N) != 14:
        raise ValueError("Nullspace basis N does not have full rank 14")
    for r_i in range(9):
        if sum(eqs[r_i][j] * g0[j] for j in range(23)) != rhs[r_i]:
            raise ValueError(f"A_eq g0 != b_eq on row {r_i}")
        for r_k in range(14):
            if sum(eqs[r_i][j] * N[r_k][j] for j in range(23)) != 0:
                raise ValueError(f"A_eq N_{r_k} != 0 on row {r_i}")

    # 4) Rebuild exact integer Terwilliger blocks and check dual SDP certificate Y
    blocks = build_int_terwilliger_blocks(7, orbs)
    if len(blocks) != len(cert["Y_blocks_rat"]) or len(blocks) != 20:
        raise ValueError("Block count mismatch")

    Y_blocks = Y_override
    if Y_blocks is None:
        Y_blocks = []
        for b_idx, (m, p, q, mult, _) in enumerate(blocks):
            yb = cert["Y_blocks_rat"][b_idx]
            if (yb["m"], yb["p"], yb["q"], yb["mult"]) != (m, p, q, mult):
                raise ValueError(f"Block metadata mismatch at {b_idx}")
            Y_blocks.append([[parse_frac(s) for s in row] for row in yb["Y"]])

    def block_ip(B_fn) -> Fraction:
        tot = Fraction(0)
        for b_idx, (_, _, q, _, mats) in enumerate(blocks):
            Y = Y_blocks[b_idx]
            for i in range(q + 1):
                for j in range(q + 1):
                    val = sum(B_fn(idx) * mats[idx][i][j] for idx in range(23))
                    tot += Y[i][j] * val
        return tot

    min_pivot = None
    for b_idx, Y in enumerate(Y_blocks):
        pv = exact_ldlt_strict_pd(Y)
        min_pivot = pv if min_pivot is None or pv < min_pivot else min_pivot

    for r_k in range(14):
        ip_n = block_ip(lambda idx, rk=r_k: N[rk][idx])
        if ip_n != 0:
            raise ValueError(f"<Y, B_N_{r_k}> = {ip_n} != 0")

    ip_g0 = block_ip(lambda idx: g0[idx])
    if not (ip_g0 < 0):
        raise ValueError(f"<Y, B_g0> = {ip_g0} is not strictly negative")

    return ip_g0, min_pivot


# ---------------------------------------------------------------------------
# 4. Zero-Float Asymptotic & Finite-n GV / MRRW1 Checks
# ---------------------------------------------------------------------------
def eval_K_seq_exact(n: int, t_max: int, a_rat: Fraction) -> list[Fraction]:
    K = [Fraction(1), Fraction(3 * n) - 4 * a_rat]
    for r in range(1, t_max):
        val = ((3 * n - 2 * r - 4 * a_rat) * K[r] - 3 * (n - r + 1) * K[r - 1]) / (r + 1)
        K.append(val)
    return K


def verify_asymptotic_and_finite(asym: dict, a_override: Fraction | None = None) -> tuple[Fraction, int, int]:
    lo_gv = parse_frac(asym["gv_delta_lower_rat"])
    hi_gv = parse_frac(asym["gv_delta_upper_rat"])
    if not (0 < lo_gv < hi_gv < Fraction(3, 4)):
        raise ValueError("Invalid GV rational bracket")
    u, v = lo_gv.numerator, lo_gv.denominator
    if not ((3 ** u) * (v ** v) < (u ** u) * ((v - u) ** (v - u)) * (2 ** v)):
        raise ValueError("GV lower bracket fails H_2(u/v) + (u/v)log2(3) < 1")
    u2, v2 = hi_gv.numerator, hi_gv.denominator
    if not ((3 ** u2) * (v2 ** v2) > (u2 ** u2) * ((v2 - u2) ** (v2 - u2)) * (2 ** v2)):
        raise ValueError("GV upper bracket fails H_2(u/v) + (u/v)log2(3) > 1")

    m_lo = parse_frac(asym["mrrw1_delta_lower_rat"])
    m_hi = parse_frac(asym["mrrw1_delta_upper_rat"])
    # Check m_lo < g4(hi_gv) < g4(delta_GV) < g4(lo_gv) < m_hi
    if not (Fraction(3, 4) - hi_gv / 2 - m_lo > 0 and (Fraction(3, 4) - hi_gv / 2 - m_lo) ** 2 > Fraction(3, 4) * hi_gv * (1 - hi_gv)):
        raise ValueError("MRRW1 lower bracket failed exact rational inequality")
    if not (Fraction(3, 4) - lo_gv / 2 - m_hi > 0 and (Fraction(3, 4) - lo_gv / 2 - m_hi) ** 2 < Fraction(3, 4) * lo_gv * (1 - lo_gv)):
        raise ValueError("MRRW1 upper bracket failed exact rational inequality")

    # Finite-n GV existence check
    gv_fin = asym["gv_finite_n_certificate"]
    n_gv = gv_fin["n"]
    k_gv = gv_fin["k_lower_bound"]
    gv_sum = sum(math.comb(n_gv, w) * (3 ** w) for w in range(1, k_gv + 1))
    if not (gv_sum < (1 << n_gv) + 1):
        raise ValueError(f"Finite-n GV union bound failed at n={n_gv}, k={k_gv}")

    # Finite-n MRRW1 exact rational polynomial bound
    mr_fin = asym["mrrw1_finite_n_certificate"]
    n_m = mr_fin["n"]
    t_m = mr_fin["t"]
    a_rat = a_override if a_override is not None else parse_frac(mr_fin["a_rat"])
    K_seq = eval_K_seq_exact(n_m, t_m + 1, a_rat)
    if not all(K_seq[r] > 0 for r in range(t_m + 1)):
        raise ValueError(f"MRRW1 sign check failed: not all K_0..K_{t_m} > 0 at a={a_rat}")
    if not (K_seq[t_m + 1] < 0):
        raise ValueError(f"MRRW1 sign check failed: K_{t_m + 1}(a) >= 0 at a={a_rat}")

    U_rat = Fraction(3 * (n_m - t_m), t_m + 1)
    Kt_a = K_seq[t_m]
    Ktp1_a = K_seq[t_m + 1]
    ratio_rat = Fraction(t_m + 1, 4) / a_rat * math.comb(n_m, t_m) * (3 ** t_m) * ((U_rat * Kt_a - Ktp1_a) ** 2) / ((-Ktp1_a) * Kt_a)
    if not (ratio_rat < (1 << n_m)):
        raise ValueError(f"MRRW1 ratio f(0)/f_0 >= 2^{n_m}")
    # Exact ceil(a_rat) - 1 without floats:
    ceil_a = (a_rat.numerator + a_rat.denominator - 1) // a_rat.denominator
    k_ub = ceil_a - 1
    if k_ub != mr_fin["k_upper_bound"]:
        raise ValueError(f"MRRW1 k_upper_bound mismatch: {k_ub} vs {mr_fin['k_upper_bound']}")

    return ratio_rat / (1 << n_m), k_gv, k_ub


def _rat_sqrt_bracket(x: Fraction, prec_exp: int = 24) -> tuple[Fraction, Fraction]:
    """Exact zero-float rational enclosure [lo, hi] for sqrt(x) via integer isqrt."""
    if x <= 0:
        raise ValueError(f"Expected positive rational for sqrt, got {x}")
    scale = 10 ** prec_exp
    scaled = (x.numerator * (scale * scale)) // x.denominator
    s = math.isqrt(scaled)
    lo = Fraction(s, scale)
    hi = Fraction(s + 1, scale)
    if not (lo * lo <= x < hi * hi):
        raise AssertionError("Exact integer sqrt bracket check failed")
    return lo, hi


def _rat_ln_bracket(x: Fraction, terms: int = 22) -> tuple[Fraction, Fraction]:
    """
    Exact zero-float rational enclosure [lo, hi] for ln(x), x > 0.
    Scales x into [1, 2] by an exact power of 2 and bounds ln(m) = 2 * sum u^(2j+1)/(2j+1)
    with rigorous alternating/geometric tail bound 2*u^(2N+1) / ((2N+1)*(1 - u^2)).
    """
    if x <= 0:
        raise ValueError(f"ln domain error for x={x}")

    def _ln_1_to_2(m: Fraction) -> tuple[Fraction, Fraction]:
        if m == 1:
            return Fraction(0), Fraction(0)
        u = (m - 1) / (m + 1)
        u2 = u * u
        pow_u = u
        s = Fraction(0)
        for j in range(terms):
            s += pow_u / (2 * j + 1)
            pow_u *= u2
        # Remaining tail = sum_{j>=terms} 2 * u^(2j+1)/(2j+1) in [0, 2*pow_u / ((2*terms+1)*(1-u2))]
        lo = 2 * s
        rem = (2 * pow_u) / ((2 * terms + 1) * (1 - u2))
        return lo, lo + rem

    ln2_lo, ln2_hi = _ln_1_to_2(Fraction(2))
    k = 0
    m = x
    while m >= 2:
        m /= 2
        k += 1
    while m < 1:
        m *= 2
        k -= 1
    lm_lo, lm_hi = _ln_1_to_2(m)
    if k >= 0:
        return lm_lo + k * ln2_lo, lm_hi + k * ln2_hi
    return lm_lo + k * ln2_hi, lm_hi + k * ln2_lo


def _interval_mul_const(c: Fraction, iv: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    lo, hi = iv
    return (c * lo, c * hi) if c >= 0 else (c * hi, c * lo)


def _gamma_times_ln2_bracket(t: Fraction) -> tuple[Fraction, Fraction, Fraction]:
    """
    Exact rational enclosure (lo, hi, a(t)) for ln(2) * Gamma(a(t), x_c(t))
    using Eq. (23) and p. 13 of Zhang & Chen (arXiv:2611.35732) for Q=4, A=3.
    """
    denom_yz = t * t + 6 * t + 3
    P = Fraction(2) / denom_yz
    S = (t * t - 2 * t - 3) / denom_yz
    a = 3 * (t * t + 1) / (t ** 3 + 9 * t * t + 3 * t + 3)
    disc = S * S - 4 * P
    if disc <= 0 or not (0 < a < Fraction(3, 4)):
        raise ValueError(f"Invalid Eq. (23) stationary parameters at t={t}")
    sq_lo, sq_hi = _rat_sqrt_bracket(disc)
    y_lo = (S - sq_hi) / 2
    y_hi = (S - sq_lo) / 2
    z_lo = (S + sq_lo) / 2
    z_hi = (S + sq_hi) / 2
    if not (0 < y_lo < y_hi < z_lo < z_hi < 1):
        raise ValueError(f"Eq. (23) ordering y < z violated at t={t}")

    # Monotone bounds for each ln argument (since ln increases):
    l_1p3z = (_rat_ln_bracket(1 + 3 * z_lo)[0], _rat_ln_bracket(1 + 3 * z_hi)[1])
    l_1p3y2 = (_rat_ln_bracket(1 + 3 * y_lo * y_lo)[0], _rat_ln_bracket(1 + 3 * y_hi * y_hi)[1])
    l_y = (_rat_ln_bracket(y_lo)[0], _rat_ln_bracket(y_hi)[1])
    l_z = (_rat_ln_bracket(z_lo)[0], _rat_ln_bracket(z_hi)[1])
    l_a_over_3 = _rat_ln_bracket(a / 3)
    l_1ma = _rat_ln_bracket(1 - a)
    # ln(2)*Gamma = 2*ln(1+3z) - ln(1+3y^2) + 2a*ln(y) - 2a*ln(z) + a*ln(a/3) + (1-a)*ln(1-a)
    # Note: p. 13 has Gamma = 2*log2(1+3z) - log2(1+3y^2) + 2a*log2(y/z) - H(a),
    # and H(a) = -a*log2(a) - (1-a)*log2(1-a) + a*log2(3) = -[a*ln(a/3) + (1-a)*ln(1-a)]/ln(2).
    terms = [
        _interval_mul_const(Fraction(2), l_1p3z),
        _interval_mul_const(Fraction(-1), l_1p3y2),
        _interval_mul_const(2 * a, l_y),
        _interval_mul_const(-2 * a, l_z),
        _interval_mul_const(a, l_a_over_3),
        _interval_mul_const(1 - a, l_1ma),
    ]
    g_lo = sum(iv[0] for iv in terms)
    g_hi = sum(iv[1] for iv in terms)
    return g_lo, g_hi, a


def _fmt_signed_dec(q: Fraction, digits: int = 9) -> str:
    sign = "-" if q < 0 else ""
    aq = -q if q < 0 else q
    scale = 10 ** digits
    scaled = (aq.numerator * scale) // aq.denominator
    whole, frac = divmod(scaled, scale)
    return f"{sign}{whole}.{frac:0{digits}d}"


def verify_zhang_chen_2611_35732(
    asym: dict,
    t1_override: Fraction | None = None,
    t2_override: Fraction | None = None,
    a_star_lo_override: Fraction | None = None,
) -> tuple[Fraction, Fraction, Fraction, Fraction]:
    """
    Zero-float rational verification of the zero-rate (R=0) asymptotic endpoint separation
    against Zhang & Chen (arXiv:2611.35732, v2, Q=4, A=3, B=2, gamma=1):
      delta_c = g_4(a_c) < delta_MRRW1 = g_4(delta_GV) < (3 - sqrt(3))/4 < delta_* = D_sh(a_*).
    """
    lo_gv = parse_frac(asym["gv_delta_lower_rat"])
    hi_gv = parse_frac(asym["gv_delta_upper_rat"])
    m_hi = parse_frac(asym["mrrw1_delta_upper_rat"])

    # Part A: Eq. (23) first-bound positive-weight contact t_c in (663084/10^5, 663085/10^5)
    t1 = t1_override if t1_override is not None else Fraction(663084, 100000)
    t2 = t2_override if t2_override is not None else Fraction(663085, 100000)
    if not (Fraction(13, 2) < t1 < t2):
        raise ValueError("Invalid t1, t2 ordering for Eq. (23)")
    g1_lo, g1_hi, a1 = _gamma_times_ln2_bracket(t1)
    g2_lo, g2_hi, a2 = _gamma_times_ln2_bracket(t2)
    if not (g1_hi < 0):
        raise ValueError(f"Expected Gamma(t1) < 0 at t1={t1}, got upper bound ~{_fmt_signed_dec(g1_hi)}")
    if not (g2_lo > 0):
        raise ValueError(f"Expected Gamma(t2) > 0 at t2={t2}, got lower bound ~{_fmt_signed_dec(g2_lo)}")
    # Since da/dt = -3(t^4 + 6t^2 + 12t + 3)/(t^3 + 9t^2 + 3t + 3)^2 < 0 on t > 0, a(t) strictly decreases:
    if not (a1 > a2 > hi_gv):
        raise ValueError(f"Expected a_c > a(t2) > hi_gv, got a2~{_fmt_signed_dec(a2)}, hi_gv~{_fmt_signed_dec(hi_gv)}")
    # Therefore delta_c = g_4(a_c) < g_4(a2) < g_4(hi_gv) < delta_MRRW1 and L_1(delta_c) = H(a_c) - 1 > 0.
    # Bound delta_c < delta_c_hi = g_4(a2)_hi directly from (3/4 - a2/2 - d)^2 < 3/4*a2*(1-a2):
    dc_sq_lo, _ = _rat_sqrt_bracket(Fraction(3, 4) * a2 * (1 - a2))
    delta_c_hi = Fraction(3, 4) - a2 / 2 - dc_sq_lo
    m_lo = parse_frac(asym["mrrw1_delta_lower_rat"])
    if not (delta_c_hi < m_lo):
        raise ValueError(f"Expected delta_c < m_lo < delta_MRRW1, got delta_c_hi~{_fmt_signed_dec(delta_c_hi)}")

    # Part B: Eq. (7) & Eq. (62) second-bound zero-rate endpoint delta_* = D_sh(a_*) = g_4(a_*)
    a_star_lo = a_star_lo_override if a_star_lo_override is not None else Fraction(183841, 1000000)
    a_star_hi = Fraction(183842, 1000000)
    if not (0 < a_star_lo < a_star_hi < lo_gv < Fraction(1, 2)):
        raise ValueError("Invalid a_* bracket ordering")

    def D_sh(a: Fraction) -> Fraction:
        return 2 * a - Fraction(4, 3) * a * a

    dsh_lo = D_sh(a_star_lo)
    dsh_hi = D_sh(a_star_hi)
    # At a_star_lo: D_sh(lo) < g_4(lo)  <=>  3/4 - lo/2 - D_sh(lo) > 0 and (3/4 - lo/2 - D_sh(lo))^2 > 3/4*lo*(1-lo)
    lhs_lo = Fraction(3, 4) - a_star_lo / 2 - dsh_lo
    if not (lhs_lo > 0 and lhs_lo * lhs_lo > Fraction(3, 4) * a_star_lo * (1 - a_star_lo)):
        raise ValueError(f"Expected D_sh(a_star_lo) < g_4(a_star_lo) at {a_star_lo}")
    # At a_star_hi: D_sh(hi) > g_4(hi)  <=>  3/4 - hi/2 - D_sh(hi) <= 0 or (3/4 - hi/2 - D_sh(hi))^2 < 3/4*hi*(1-hi)
    lhs_hi = Fraction(3, 4) - a_star_hi / 2 - dsh_hi
    if not (lhs_hi > 0 and lhs_hi * lhs_hi < Fraction(3, 4) * a_star_hi * (1 - a_star_hi)):
        raise ValueError(f"Expected D_sh(a_star_hi) > g_4(a_star_hi) at {a_star_hi}")
    # Check H(a_star_hi) < 1 (exact integer inequality) => H(a_*) < 1:
    u_s, v_s = a_star_hi.numerator, a_star_hi.denominator
    if not ((3 ** u_s) * (v_s ** v_s) < (u_s ** u_s) * ((v_s - u_s) ** (v_s - u_s)) * (2 ** v_s)):
        raise ValueError("Expected H(a_*) < 1")
    # Check delta_MRRW1 < m_hi < (3 - sqrt(3))/4 < dsh_lo < delta_*:
    if not (3 - 4 * m_hi > 0 and (3 - 4 * m_hi) ** 2 > 3):
        raise ValueError("Expected m_hi < (3 - sqrt(3))/4")
    if not (3 - 4 * dsh_lo > 0 and (3 - 4 * dsh_lo) ** 2 < 3):
        raise ValueError(f"Expected (3 - sqrt(3))/4 < D_sh(a_star_lo), got {dsh_lo}")

    return delta_c_hi, a2, a_star_lo, dsh_lo


# ---------------------------------------------------------------------------
# 5. Consistency Across Exact Values and Tight Brackets
# ---------------------------------------------------------------------------
def verify_table_claims(cert: dict, lp_seen: dict[tuple[int, int], list[Fraction]]) -> None:
    graphs = cert["graph_state_witnesses"]
    for n_str, kval in cert["exact_values"].items():
        n = int(n_str)
        if n == 1:
            if kval != 0 or (1, 1) not in lp_seen:
                raise ValueError("Failed n=1 exact value check")
            continue
        if graphs[n_str]["uniformity"] != kval:
            raise ValueError(f"Graph witness for exact n={n} gives {graphs[n_str]['uniformity']} != {kval}")
        if n == 7:
            # Upper bound k_max(7) <= 2 proved by SDP (7, 3) already verified
            if kval != 2:
                raise ValueError("Expected k_max(7) == 2")
        else:
            if (n, kval + 1) not in lp_seen:
                raise ValueError(f"Missing refutation LP for exact n={n}, k={kval + 1}")

    for n_str, br in cert["tight_brackets"].items():
        n = int(n_str)
        if str(n) in graphs:
            if graphs[n_str]["uniformity"] != br["lower"]:
                raise ValueError(f"Graph lower bound mismatch at n={n}")
        if (n, br["upper"] + 1) not in lp_seen:
            raise ValueError(f"Missing refutation LP for bracket n={n}, k={br['upper'] + 1}")


# ---------------------------------------------------------------------------
# 6. Adversarial Negative Controls (>= 6 independent rejection tests)
# ---------------------------------------------------------------------------
def run_negative_controls(cert: dict, lp_seen: dict[tuple[int, int], list[Fraction]]) -> list[str]:
    results = []

    def expect_reject(name: str, fn):
        try:
            fn()
        except Exception as exc:
            results.append(f"PASS (rejected as expected): {name} -> {type(exc).__name__}: {exc}")
            return
        raise AssertionError(f"Negative control '{name}' FAILED to reject bad input!")

    # Control 1: Flip edge (0, 1) in n=11 explicit graph -> drops distance below 5
    bad_g11 = dict(cert["graph_state_witnesses"]["11"])
    bad_adj11 = list(bad_g11["adj_masks"])
    bad_adj11[0] ^= 1 << 1
    bad_adj11[1] ^= 1 << 0
    def ctrl1():
        d, _ = exact_graph_distance(11, bad_adj11)
        if d != bad_g11["distance"]:
            raise ValueError(f"Mutated n=11 graph distance dropped from {bad_g11['distance']} to {d}")
    expect_reject("Control 1 (mutate n=11 graph edge)", ctrl1)

    # Control 2: Remove apex edge in n=18 bordered circulant -> mismatch with steps / lower distance
    bad_g18 = dict(cert["graph_state_witnesses"]["18"])
    bad_adj18 = list(bad_g18["adj_masks"])
    bad_adj18[0] ^= 1 << 17
    bad_adj18[17] ^= 1 << 0
    expect_reject("Control 2 (corrupt n=18 bordered circulant apex edge)", lambda: build_adj_masks(18, "bordered_circulant", bad_g18["steps"], bad_adj18))

    # Control 3: Corrupt (n=12, k=6) LP dual y[6] = +1/10 (violates y_w <= 0 for w > k)
    bad_y12 = list(lp_seen[(12, 6)])
    bad_y12[7] = Fraction(1, 10)
    expect_reject("Control 3 (positive y_7 in (12, 6) LP dual)", lambda: verify_single_lp_dual(12, 6, bad_y12))

    # Control 4: Corrupt (n=102, k=35) LP dual y[0] = +1 (violates y[0] < 0 and columns)
    bad_y102 = list(lp_seen[(102, 35)])
    bad_y102[0] = Fraction(1)
    expect_reject("Control 4 (corrupt y_0 in (102, 35) LP dual)", lambda: verify_single_lp_dual(102, 35, bad_y102))

    # Control 5: Negate block-19 (1x1) diagonal of (7, 3) SDP dual Y -> fails LDL^T PD check
    Y_bad = []
    for yb in cert["sdp_7_3_certificate"]["Y_blocks_rat"]:
        Y_bad.append([[parse_frac(s) for s in row] for row in yb["Y"]])
    Y_bad[-1][0][0] = -Y_bad[-1][0][0]
    expect_reject("Control 5 (negate block-19 entry in (7,3) SDP dual Y)", lambda: verify_sdp_7_3(cert["sdp_7_3_certificate"], Y_override=Y_bad))

    # Control 6: Shift finite-n MRRW1 a_rat outside (x1(t+1), x1(t)) -> fails sign check
    expect_reject("Control 6 (MRRW1 parameter a > x1(t) at n=2000)", lambda: verify_asymptotic_and_finite(cert["asymptotic_bounds"], a_override=Fraction(652)))

    # Control 7: Shift Zhang-Chen Eq. (23) t1 past contact t_c -> fails Gamma(t1) < 0 check
    expect_reject("Control 7 (Zhang-Chen Eq. 23 t1=6.63086 > t_c)", lambda: verify_zhang_chen_2611_35732(cert["asymptotic_bounds"], t1_override=Fraction(663086, 100000), t2_override=Fraction(663087, 100000)))

    # Control 8: Shift Zhang-Chen Eq. (7) a_* lower bound above true root -> fails D_sh < g_4 check
    expect_reject("Control 8 (Zhang-Chen Eq. 7 a_*_lo=0.1838419 > a_*)", lambda: verify_zhang_chen_2611_35732(cert["asymptotic_bounds"], a_star_lo_override=Fraction(1838419, 10000000)))

    return results


def _fmt_dec6(q: Fraction) -> str:
    """Zero-float 6-decimal formatting of a non-negative Fraction in [0, 1)."""
    scaled = (q.numerator * 1_000_000) // q.denominator
    return f"0.{scaled:06d}"


def main() -> int:
    t0 = time.time()
    print(f"Loading certificate: {CERT_PATH.name}")
    cert = json.loads(CERT_PATH.read_text())
    if cert.get("problem") != "PC-12410":
        raise ValueError("Certificate problem ID mismatch")

    print("[1/7] Verifying graph state witnesses (n=2..24)...")
    verify_graphs(cert["graph_state_witnesses"])
    print("  OK: all 23 graph states verified with exact subset distance + A_d count.")

    print("[2/7] Verifying exact rational LP Farkas certificates (n=1..30 + n=101, 102)...")
    lp_seen = verify_lp_duals(cert["lp_duals_rational"])
    print(f"  OK: {len(lp_seen)} exact Fraction LP Farkas proofs verified (including 101->33, 102->34 beating Rains).")

    print("[3/7] Verifying exact rational Terwilliger SDP certificate for (n=7, k=3)...")
    ip_g0, min_piv = verify_sdp_7_3(cert["sdp_7_3_certificate"])
    print(f"  OK: <Y, B_N> == 0 (14/14), <Y, B_g0> = {ip_g0} (< 0), all 20 blocks LDL^T PD (min pivot = {min_piv}).")

    print("[4/7] Verifying exact zero-float asymptotic & finite-n GV/MRRW1 bounds...")
    mr_ratio, k_gv, k_mr = verify_asymptotic_and_finite(cert["asymptotic_bounds"])
    print(f"  OK: GV bracket + n=1000>={k_gv}; MRRW1 bracket + n=2000<={k_mr} (f(0)/f_0 / 2^2000 < 1).")

    print("[5/7] Verifying exact zero-float Zhang-Chen (arXiv:2611.35732) R=0 endpoint bounds...")
    dc_hi, ac_lo, a_star_lo, dsh_lo = verify_zhang_chen_2611_35732(cert["asymptotic_bounds"])
    print(f"  OK: delta_c < {_fmt_dec6(dc_hi)} < delta_MRRW1 < (3-sqrt(3))/4 < {_fmt_dec6(dsh_lo)} < delta_*; H(a_*) < 1.")

    print("[6/7] Verifying 19 exact k_max(n) values and tight brackets...")
    verify_table_claims(cert, lp_seen)
    print("  OK: all 19 exact values and 7 bracket claims fully consistent.")

    print("[7/7] Running 8 adversarial negative controls...")
    ctrl_msgs = run_negative_controls(cert, lp_seen)
    for m in ctrl_msgs:
        print(f"  {m}")

    print(f"ALL CHECKS PASSED in {time.time() - t0:.2f}s (zero floats used).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
