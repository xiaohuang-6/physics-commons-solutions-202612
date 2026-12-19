#!/usr/bin/env python3
"""Zero-float exact rational & scaled-integer verifier for PC-4071.

Uses ONLY Python 3 standard-library arbitrary-precision integers (int), exact
rationals (Fraction), and exact integer floor square root (math.isqrt).
Zero floating-point arithmetic, zero NumPy/SciPy/SymPy anywhere in verify.py.

Certifies:
  For every fermion number N >= 2, mass ratio alpha = M/m in [0, 18/5]
  (i.e. impurity-to-fermion mass ratio m/M >= 5/18 = 0.27777...), and
  spectral parameter lambda > 0, the Bethe-Peierls contact quadratic form
  satisfies Phi_N^lambda[xi] >= 0 uniformly in N.
"""

from fractions import Fraction
import json
import math
import multiprocessing as mp
from pathlib import Path
import sys
import time

# ---------------------------------------------------------------------------
# Pure-integer 64-bit fixed-point interval arithmetic: lo / S <= x <= hi / S
# ---------------------------------------------------------------------------
BITS = 64
S = 1 << BITS
MASK = S - 1
S2 = S * S

HI_BITS = 96
S_HI = 1 << HI_BITS


def i_const_frac(f: Fraction):
    num, den = f.numerator, f.denominator
    val = num * S
    lo, rem = divmod(val, den)
    return (lo, lo if rem == 0 else lo + 1)


def i_const_int(n: int):
    v = n * S
    return (v, v)


def i_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def i_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def i_mul(a, b):
    a0, a1 = a
    b0, b1 = b
    p1 = a0 * b0
    p2 = a0 * b1
    p3 = a1 * b0
    p4 = a1 * b1
    mn = min(p1, p2, p3, p4)
    mx = max(p1, p2, p3, p4)
    lo = mn >> BITS
    hi = mx >> BITS
    if (mx & MASK) != 0:
        hi += 1
    return (lo, hi)


def i_div(a, b):
    b0, b1 = b
    if b0 <= 0 <= b1:
        raise ZeroDivisionError("Interval division crosses zero")
    a0, a1 = a
    lo = None
    hi = None
    for av in (a0, a1):
        for bv in (b0, b1):
            num = av * S
            if bv < 0:
                num, bpos = -num, -bv
            else:
                bpos = bv
            q, r = divmod(num, bpos)
            hi_c = q if r == 0 else q + 1
            if lo is None or q < lo:
                lo = q
            if hi is None or hi_c > hi:
                hi = hi_c
    return (lo, hi)


def i_sqrt_hi(x_hi: int) -> int:
    """Upper bound on sqrt(x_hi / S) scaled by S (exact integer ceil)."""
    r = math.isqrt(x_hi * S)
    return r if r * r == x_hi * S else r + 1


def i_sqrt_lo(x_lo: int) -> int:
    """Lower bound on sqrt(x_lo / S) scaled by S."""
    return 0 if x_lo <= 0 else math.isqrt(x_lo * S)


def _compute_constants():
    """Compute rigorous [lo, hi] for pi and ln(2) using pure integers at S_HI."""
    def atan_recip(m: int):
        # atan(1/m) = sum_{k=0}^{K-1} (-1)^k / ((2k+1) m^{2k+1}) + R_K
        # Exact remainder bounded strictly by 1 / ((2K+1) m^{2K+1}).
        lo = 0
        hi = 0
        p = S_HI // m  # floor(S_HI / m)
        p_hi = p if (S_HI % m == 0) else p + 1
        m2 = m * m
        # Step with exact Fraction power or clean integer bounds:
        pow_m = m
        for k in range(50):
            d = (2 * k + 1) * pow_m
            q, rem = divmod(S_HI, d)
            q_hi = q if rem == 0 else q + 1
            if (k & 1) == 0:
                lo += q
                hi += q_hi
            else:
                lo -= q_hi
                hi -= q
            pow_m *= m2
        # Tail at k=50 for m >= 5: < 5^-101 / 101 << 2^-230 << 1 ulp at 2^-96:
        return (lo - 2, hi + 2)

    a5 = atan_recip(5)
    a239 = atan_recip(239)
    pi_hi = (16 * a5[0] - 4 * a239[1], 16 * a5[1] - 4 * a239[0])

    # ln(2) = 2 * sum_{k=0}^{55} 1 / ((2k+1) * 3^{2k+1})
    ln2_lo = 0
    ln2_hi = 0
    pow3 = 3
    for k in range(56):
        d = (2 * k + 1) * pow3
        q, rem = divmod(2 * S_HI, d)
        ln2_lo += q
        ln2_hi += q if rem == 0 else q + 1
        pow3 *= 9
    # Tail <= (2/113) * (1/3^113) / (1 - 1/9) < 10^-55 << 2^-96:
    ln2_hi += 2
    sh = HI_BITS - BITS
    pi_64 = (pi_hi[0] >> sh, (pi_hi[1] >> sh) + 1)
    ln2_64 = (ln2_lo >> sh, (ln2_hi >> sh) + 1)
    return pi_64, ln2_64


I_PI, I_LN2 = _compute_constants()
I_ONE = (S, S)


def _exp_point(x_int: int):
    """Pure-integer interval [lo, hi] for exp(x_int / S)."""
    ln2_mid = (I_LN2[0] + I_LN2[1]) >> 1
    if x_int >= 0:
        k = (2 * x_int + ln2_mid) // (2 * ln2_mid)
    else:
        k = -((2 * (-x_int) + ln2_mid) // (2 * ln2_mid))
    if k >= 0:
        r = (x_int - k * I_LN2[1], x_int - k * I_LN2[0])
    else:
        r = (x_int - k * I_LN2[0], x_int - k * I_LN2[1])
    res = I_ONE
    for j in range(26, 0, -1):
        # res = 1 + (r * res) / j
        r0, r1 = r
        s0, s1 = res
        p1, p2, p3, p4 = r0 * s0, r0 * s1, r1 * s0, r1 * s1
        mn = min(p1, p2, p3, p4)
        mx = max(p1, p2, p3, p4)
        # divide (mn..mx)/S by j at scale S => divide by (j*S)
        den = j * S
        q_lo = mn // den
        q_hi, rem = divmod(mx, den)
        res = (S + q_lo, S + (q_hi if rem == 0 else q_hi + 1))
    # For |r| <= 0.36, remainder |r|^27 / 27! * exp(0.36) < 1e-40 << 2^-64
    lo = res[0] - 4
    hi = res[1] + 4
    if k >= 0:
        return (lo << k, hi << k)
    sh = -k
    return (lo >> sh, (hi >> sh) + 1)


def i_exp_iv(a0: int, a1: int):
    return (_exp_point(a0)[0], _exp_point(a1)[1])


def div_up(num: int, den: int) -> int:
    q, r = divmod(num, den)
    return q if r == 0 else q + 1


def sq_iv(z0: int, z1: int):
    """Exact interval [lo, hi] for (z/S)^2 at scale S."""
    if z0 <= 0 <= z1:
        mn = 0
        mx = max(-z0, z1) ** 2
    elif z0 > 0:
        mn, mx = z0 * z0, z1 * z1
    else:
        mn, mx = z1 * z1, z0 * z0
    hi = (mx >> BITS) + (1 if (mx & MASK) != 0 else 0)
    return (mn >> BITS, hi)


def diff_sq_min(a0: int, a1: int, b0: int, b1: int) -> int:
    """Lower bound on (a - b)^2 for a in [a0, a1], b in [b0, b1] at scale S."""
    if a0 <= b1 and b0 <= a1:
        return 0
    if a0 > b1:
        d = a0 - b1
    else:
        d = b0 - a1
    return (d * d) >> BITS


# ---------------------------------------------------------------------------
# Grid construction & Pure-Integer Cell Evaluators (std & inv modes)
# ---------------------------------------------------------------------------
S_LEFT = [Fraction(-58, 10), Fraction(-52, 10), Fraction(-46, 10), Fraction(-41, 10), Fraction(-36, 10)]
S_RIGHT = [Fraction(28, 10), Fraction(33, 10), Fraction(38, 10)]
R_MIN_EXP = i_const_frac(Fraction(-58, 10))
R_MAX_EXP = i_const_frac(Fraction(38, 10))
R_MIN_0, R_MIN_1 = i_exp_iv(*R_MIN_EXP)
R_MAX_0, R_MAX_1 = i_exp_iv(*R_MAX_EXP)


def make_s_edges(Ns: int):
    if not (isinstance(Ns, int) and not isinstance(Ns, bool) and Ns >= 8):
        raise ValueError(f"Ns must be an int >= 8, got {Ns!r}")
    n1 = max(2, (15 * Ns) // 100)
    n3 = max(2, (15 * Ns) // 100)
    n2 = max(4, Ns - n1 - n3)
    mid = []
    # [-3.6, -1.5]
    for i in range(n1):
        mid.append(Fraction(-18, 5) + Fraction(21, 10) * i / n1)
    # [-1.5, 1.3]
    for i in range(n2):
        mid.append(Fraction(-3, 2) + Fraction(28, 10) * i / n2)
    # [1.3, 2.8]
    for i in range(n3 + 1):
        mid.append(Fraction(13, 10) + Fraction(15, 10) * i / n3)
    edges = S_LEFT[:-1] + mid + S_RIGHT[1:]
    if len(edges) != Ns + 7 or any(edges[i] >= edges[i + 1] for i in range(len(edges) - 1)):
        raise ValueError(f"Invalid radial grid edges for Ns={Ns}")
    return edges


_WORKER_GRIDS = {}


def get_worker_grid(Ns: int, Nu: int):
    if not (isinstance(Ns, int) and not isinstance(Ns, bool) and Ns >= 8):
        raise ValueError(f"Ns must be an int >= 8, got {Ns!r}")
    if not (isinstance(Nu, int) and not isinstance(Nu, bool) and Nu > 0):
        raise ValueError(f"Nu must be an int > 0, got {Nu!r}")
    key = (Ns, Nu)
    if key in _WORKER_GRIDS:
        return _WORKER_GRIDS[key]
    se = make_s_edges(Ns)
    ue = [Fraction(-1) + Fraction(2 * j, Nu) for j in range(Nu + 1)]
    # Precompute pure-int (lo, hi) arrays per s-row and u-col
    s_rows = []
    for i in range(len(se) - 1):
        sa0, sa1 = i_const_frac(se[i])
        sb0, sb1 = i_const_frac(se[i + 1])
        hs_hi = sb1 - sa0
        r0 = _exp_point(sa0)[0]
        r1 = _exp_point(sb1)[1]
        inv_r0 = _exp_point(-sb1)[0]
        inv_r1 = _exp_point(-sa0)[1]
        r1sq0 = (r0 * r0) >> BITS
        r1sq1 = div_up(r1 * r1, S)
        s_rows.append((hs_hi, r0, r1, inv_r0, inv_r1, r1sq0, r1sq1))
    u_cols = []
    for j in range(Nu):
        ta0, ta1 = i_const_frac(ue[j])
        tb0, tb1 = i_const_frac(ue[j + 1])
        hu_hi = tb1 - ta0
        um2 = sq_iv(ta0, tb1)  # since ue[j] <= ue[j+1]
        om_u2_0 = S - um2[1]
        if om_u2_0 < 0:
            om_u2_0 = 0
        om_u2_1 = S - um2[0]
        u_cols.append((hu_hi, ta0, ta1, tb0, tb1, om_u2_0, om_u2_1))
    # Precompute 2D invariant cell quantities (vol_hi, r1u1_0, r1u1_1, k1p2_0, k1p2_1)
    cells_static = []
    for (hs_hi, r0, r1, inv_r0, inv_r1, r1sq0, r1sq1) in s_rows:
        row = []
        for (hu_hi, ta0, ta1, tb0, tb1, om0, om1) in u_cols:
            vol_hi = div_up(hs_hi * hu_hi, S)
            p1 = (r0 * ta0) >> BITS
            p2 = (r0 * tb0) >> BITS
            p3 = (r1 * ta0) >> BITS
            p4 = (r1 * tb0) >> BITS
            q1 = div_up(r0 * ta1, S)
            q2 = div_up(r0 * tb1, S)
            q3 = div_up(r1 * ta1, S)
            q4 = div_up(r1 * tb1, S)
            r1u1_0 = min(p1, p2, p3, p4)
            r1u1_1 = max(q1, q2, q3, q4)
            k1p2_0 = (r1sq0 * om0) >> BITS
            k1p2_1 = div_up(r1sq1 * om1, S)
            row.append((vol_hi, r0, r1, inv_r0, inv_r1, r1sq0, r1sq1,
                        ta0, tb1, r1u1_0, r1u1_1, k1p2_0, k1p2_1))
        cells_static.append(row)
    _WORKER_GRIDS[key] = cells_static
    return cells_static


def min_convex_r_int(c2: int, c0_min: int, c1_min: int, r0: int, r1: int) -> int:
    """Exact pure-integer lower bound on min_{r in [r0, r1]} (c2*r + c0_min/r + c1_min)."""
    if c2 * r0 * r0 >= c0_min * S2:
        return ((c2 * r0) >> BITS) + (c0_min * S) // r0 + c1_min
    if c2 * r1 * r1 <= c0_min * S2:
        return ((c2 * r1) >> BITS) + (c0_min * S) // r1 + c1_min
    return 2 * math.isqrt(c2 * c0_min) + c1_min


def eval_tail_std_hi(a0_f, a1_f, q0_f, q1_f, t0_f, t1_f) -> int:
    """Pure-integer upper bound on IR (r<R_MIN) + UV (r>R_MAX) tails in std mode."""
    a0 = i_const_frac(a0_f); a1 = i_const_frac(a1_f)
    q0 = i_const_frac(q0_f); q1 = i_const_frac(q1_f)
    t0 = i_const_frac(t0_f); t1 = i_const_frac(t1_f)
    # c0_1 = (1+a1)^(3/2) / (2 * pi^2)
    opa1 = (S + a1[0], S + a1[1])
    sq_opa1 = (i_sqrt_lo(opa1[0]), i_sqrt_hi(opa1[1]))
    num_c0 = i_mul(opa1, sq_opa1)
    pi2 = i_mul(I_PI, I_PI)
    c0_1 = i_div(num_c0, (2 * pi2[0], 2 * pi2[1]))[1]
    hc_1 = i_div((S + 2 * a1[0], S + 2 * a1[1]), opa1)[1]
    rad_1 = S + div_up(hc_1 * div_up(t1[1] * t1[1], S), S)
    pref_1 = div_up(c0_1 * div_up(4 * I_PI[1] * i_sqrt_hi(rad_1), S), S)

    # IR tail [0, R_MIN_1]
    z0 = q0[0] - R_MIN_1
    z1 = q1[1] + R_MIN_1
    zabs = max(abs(z0), abs(z1))
    zsq0 = sq_iv(z0, z1)[0]
    dzm2 = diff_sq_min(z0, z1, t0[0], t1[1])
    dzp2 = diff_sq_min(z0, z1, -t1[1], -t0[0])
    t0sq = (t0[0] * t0[0]) >> BITS
    D_m = S + t0sq + zsq0 + ((a0[0] * dzm2) >> BITS)
    D_p = S + t0sq + zsq0 + ((a0[0] * dzp2) >> BITS)
    ir_num = div_up(R_MIN_1 * div_up(2 * a1[1] * div_up(t1[1] * zabs, S), S), S)
    ir_hi = div_up(pref_1 * div_up(ir_num * S, D_m * D_p >> BITS), S)

    # UV tail [R_MAX_0, inf)
    y0 = R_MAX_0 - q1[1]
    if y0 <= 0:
        raise ValueError("UV tail y0 <= 0")
    inv_y0 = div_up(S2, y0)
    k_m = (S + a0[0]) - div_up(2 * a1[1] * div_up(t1[1] * (inv_y0 + div_up(2 * q1[1] * div_up(inv_y0 * inv_y0, S), S)), S), S)
    k_p = S + a0[0]
    if k_m <= 0:
        raise ValueError("UV tail k_m <= 0")
    uv_num = div_up(2 * a1[1] * div_up(t1[1] * (S + div_up(2 * q1[1] * inv_y0, S)), S), S)
    uv_den = ((k_m * k_p) >> BITS) * (((2 * y0 * y0) >> BITS)) >> BITS
    uv_hi = div_up(pref_1 * div_up(uv_num * S, uv_den), S)
    return ir_hi + uv_hi


def eval_tail_inv_hi(a0_f, a1_f, q0_f, q1_f, s0_f, s1_f) -> int:
    """Pure-integer upper bound on IR + UV tails in inv mode (tau >= 2)."""
    a0 = i_const_frac(a0_f); a1 = i_const_frac(a1_f)
    q0 = i_const_frac(q0_f); q1 = i_const_frac(q1_f)
    s0 = i_const_frac(s0_f); s1 = i_const_frac(s1_f)
    opa1 = (S + a1[0], S + a1[1])
    c0_1 = i_div(i_mul(opa1, (i_sqrt_lo(opa1[0]), i_sqrt_hi(opa1[1]))),
                 (2 * i_mul(I_PI, I_PI)[0], 2 * i_mul(I_PI, I_PI)[1]))[1]
    hc_1 = i_div((S + 2 * a1[0], S + 2 * a1[1]), opa1)[1]
    rad_1 = hc_1 + div_up(s1[1] * s1[1], S)
    pref_1 = div_up(c0_1 * div_up(4 * I_PI[1] * i_sqrt_hi(rad_1), S), S)

    sq0 = (s0[0] * q0[0]) >> BITS
    sq1 = div_up(s1[1] * q1[1], S)
    z0 = sq0 - R_MIN_1
    z1 = sq1 + R_MIN_1
    zabs = max(abs(z0), abs(z1))
    zsq0 = sq_iv(z0, z1)[0]
    dzm2 = diff_sq_min(z0, z1, S, S)
    dzp2 = diff_sq_min(z0, z1, -S, -S)
    s0sq = (s0[0] * s0[0]) >> BITS
    D_m = S + s0sq + zsq0 + ((a0[0] * dzm2) >> BITS)
    D_p = S + s0sq + zsq0 + ((a0[0] * dzp2) >> BITS)
    ir_num = div_up(R_MIN_1 * div_up(2 * a1[1] * zabs, S), S)
    ir_hi = div_up(pref_1 * div_up(ir_num * S, (D_m * D_p) >> BITS), S)

    y0 = R_MAX_0 - sq1
    if y0 <= 0:
        raise ValueError("inv UV tail y0 <= 0")
    inv_y0 = div_up(S2, y0)
    k_m = (S + a0[0]) - div_up(2 * a1[1] * (inv_y0 + div_up(2 * sq1 * div_up(inv_y0 * inv_y0, S), S)), S)
    k_p = S + a0[0]
    if k_m <= 0:
        raise ValueError("inv UV tail k_m <= 0")
    uv_num = div_up(2 * a1[1] * (S + div_up(2 * sq1 * inv_y0, S)), S)
    uv_den = (((k_m * k_p) >> BITS) * ((2 * y0 * y0) >> BITS)) >> BITS
    uv_hi = div_up(pref_1 * div_up(uv_num * S, uv_den), S)
    return ir_hi + uv_hi


def eval_leaf_std_int(box_strs, Ns: int, Nu: int) -> int:
    al_f, ah_f, q0_f, q1_f, t0_f, t1_f = (Fraction(x) for x in box_strs)
    a0 = i_const_frac(al_f)[0]; a1 = i_const_frac(ah_f)[1]
    q0 = i_const_frac(q0_f)[0]; q1 = i_const_frac(q1_f)[1]
    t0 = i_const_frac(t0_f)[0]; t1 = i_const_frac(t1_f)[1]

    # Exact rational EtE_1, c0_1, hc_0, hc_1, pref_1 via safe Fraction + S bounds
    EtE_f = max(Fraction(0), Fraction(1) - (Fraction(2) + Fraction(1) / ah_f) * q0_f * q0_f) if ah_f > 0 else Fraction(0)
    EtE_1 = i_const_frac(EtE_f)[1]
    hc_0 = i_const_frac((1 + 2 * al_f) / (1 + al_f))[0]
    hc_1_iv = i_const_frac((1 + 2 * ah_f) / (1 + ah_f))
    hc_1 = hc_1_iv[1]
    inv_hc_0 = i_const_frac((1 + al_f) / (1 + 2 * al_f))[1]  # max(1/hc) is at a0!
    inv_hc_1 = i_const_frac((1 + ah_f) / (1 + 2 * ah_f))[0]  # min(1/hc) is at a1!

    opa1 = i_const_frac(1 + ah_f)
    num_c0 = i_mul(opa1, (i_sqrt_lo(opa1[0]), i_sqrt_hi(opa1[1])))
    pi2 = i_mul(I_PI, I_PI)
    c0_1 = i_div(num_c0, (2 * pi2[0], 2 * pi2[1]))[1]
    rad_1 = S + div_up(hc_1 * div_up(t1 * t1, S), S)
    pref_1 = div_up(c0_1 * div_up(2 * I_PI[1] * i_sqrt_hi(rad_1), S), S)

    opa0_s = S + a0
    t0sq = (t0 * t0) >> BITS
    q0sq_lo = (q0 * q0) >> BITS
    q0sq_hi = div_up(q1 * q1, S)  # wait: num_w_max subtracts q0^2, so lower bound q0sq_lo!
    dq_t_0 = diff_sq_min(q0, q1, t0, t1)
    c0_Am_0 = q0sq_lo + t0sq + ((a0 * dq_t_0) >> BITS) + S
    c0_Ap_0 = ((opa0_s * (q0sq_lo + t0sq)) >> BITS) + ((2 * a0 * ((q0 * t0) >> BITS)) >> BITS) + S
    c1_Am_lo = ((2 * opa0_s * q0) >> BITS) - div_up(2 * a1 * t1, S)
    c1_Am_hi = div_up(2 * (S + a1) * q1, S) - ((2 * a0 * t0) >> BITS)
    c1_Ap_lo = ((2 * opa0_s * q0) >> BITS) + ((2 * a0 * t0) >> BITS)
    c1_Ap_hi = div_up(2 * (S + a1) * q1, S) + div_up(2 * a1 * t1, S)
    w_base = EtE_1 - inv_hc_1 - q0sq_lo

    grid = get_worker_grid(Ns, Nu)
    cell_sum_hi = 0
    for row in grid:
        for (vol_hi, r0, r1, inv_r0, inv_r1, r1sq0, r1sq1,
             ta0, tb1, r1u1_0, r1u1_1, k1p2_0, k1p2_1) in row:
            z_0 = r1u1_0 + q0
            z_1 = r1u1_1 + q1
            zsq0, zsq1 = sq_iv(z_0, z_1)
            H1_0 = ((hc_0 * (k1p2_0 + zsq0)) >> BITS) + S
            H1_1 = div_up(hc_1 * (k1p2_1 + zsq1), S) + S
            qr_min = min((q0 * r1u1_0) >> BITS, (q0 * r1u1_1) >> BITS,
                         (q1 * r1u1_0) >> BITS, (q1 * r1u1_1) >> BITS)
            num_w = w_base - 2 * qr_min
            if num_w >= 0:
                wt1 = min(S, inv_hc_0 + div_up(num_w * S, H1_0))
            else:
                # num_w < 0: dividing by larger H1_1 gives upper bound (least negative)
                q_neg = (num_w * S) // H1_1
                if (num_w * S) % H1_1 != 0:
                    q_neg += 1
                wt1 = max(0, min(S, inv_hc_0 + q_neg))

            dzm2 = diff_sq_min(z_0, z_1, t0, t1)
            dzp2 = diff_sq_min(z_0, z_1, -t1, -t0)
            AmB_SOS = ((opa0_s * k1p2_0) >> BITS) + zsq0 + t0sq + S + ((a0 * dzm2) >> BITS)
            ApB_SOS = ((opa0_s * k1p2_0) >> BITS) + zsq0 + t0sq + S + ((a0 * dzp2) >> BITS)

            u_c1_Am = min((c1_Am_lo * ta0) >> BITS, (c1_Am_lo * tb1) >> BITS,
                          (c1_Am_hi * ta0) >> BITS, (c1_Am_hi * tb1) >> BITS)
            u_c1_Ap = min((c1_Ap_lo * ta0) >> BITS, (c1_Ap_lo * tb1) >> BITS,
                          (c1_Ap_hi * ta0) >> BITS, (c1_Ap_hi * tb1) >> BITS)
            AmB_r1 = max((AmB_SOS * inv_r0) >> BITS, min_convex_r_int(opa0_s, c0_Am_0, u_c1_Am, r0, r1))
            ApB_r1 = max((ApB_SOS * inv_r0) >> BITS, min_convex_r_int(opa0_s, c0_Ap_0, u_c1_Ap, r0, r1))
            if AmB_r1 <= 0 or ApB_r1 <= 0:
                raise ValueError("Non-positive denominator in std")

            zdr_0 = ta0 + ((q0 * inv_r0) >> BITS)
            zdr_1 = tb1 + div_up(q1 * inv_r1, S)
            at_0 = (a0 * t0) >> BITS
            at_1 = div_up(a1 * t1, S)
            b_lo = (2 * ((at_1 if zdr_0 < 0 else at_0) * zdr_0)) >> BITS
            b_hi = div_up(2 * ((at_1 if zdr_1 > 0 else at_0) * zdr_1), S)
            B_max = max(-b_lo, b_hi)

            den = (AmB_r1 * ApB_r1) >> BITS
            ratio_hi = div_up(B_max * S, den)
            term = div_up(vol_hi * div_up(ratio_hi * wt1, S), S)
            cell_sum_hi += term

    core_hi = div_up(pref_1 * cell_sum_hi, S)
    tail_hi = eval_tail_std_hi(al_f, ah_f, q0_f, q1_f, t0_f, t1_f)
    return core_hi + tail_hi


def eval_leaf_inv_int(box_strs, Ns: int, Nu: int) -> int:
    al_f, ah_f, q0_f, q1_f, s0_f, s1_f = (Fraction(x) for x in box_strs)
    a0 = i_const_frac(al_f)[0]; a1 = i_const_frac(ah_f)[1]
    q0 = i_const_frac(q0_f)[0]; q1 = i_const_frac(q1_f)[1]
    s0 = i_const_frac(s0_f)[0]; s1 = i_const_frac(s1_f)[1]

    EtE_f = max(Fraction(0), Fraction(1) - (Fraction(2) + Fraction(1) / ah_f) * q0_f * q0_f) if ah_f > 0 else Fraction(0)
    EtE_1 = i_const_frac(EtE_f)[1]
    hc_0 = i_const_frac((1 + 2 * al_f) / (1 + al_f))[0]
    hc_1 = i_const_frac((1 + 2 * ah_f) / (1 + ah_f))[1]
    opa1 = i_const_frac(1 + ah_f)
    c0_1 = i_div(i_mul(opa1, (i_sqrt_lo(opa1[0]), i_sqrt_hi(opa1[1]))),
                 (2 * i_mul(I_PI, I_PI)[0], 2 * i_mul(I_PI, I_PI)[1]))[1]
    rad_1 = hc_1 + div_up(s1 * s1, S)
    pref_1 = div_up(c0_1 * div_up(2 * I_PI[1] * i_sqrt_hi(rad_1), S), S)

    opa0_s = S + a0
    sq0 = (s0 * q0) >> BITS
    sq1 = div_up(s1 * q1, S)
    s0sq = (s0 * s0) >> BITS
    s1sq_hi = div_up(s1 * s1, S)
    s1sq_EtE = div_up(s1sq_hi * EtE_1, S)

    dsq_1 = diff_sq_min(sq0, sq1, S, S)
    c0_Am_0 = ((sq0 * sq0) >> BITS) + S + ((a0 * dsq_1) >> BITS) + s0sq
    c0_Ap_0 = ((opa0_s * (((sq0 * sq0) >> BITS) + S)) >> BITS) + ((2 * a0 * sq0) >> BITS) + s0sq
    c1_Am_lo = ((2 * opa0_s * sq0) >> BITS) - 2 * a1
    c1_Am_hi = div_up(2 * (S + a1) * sq1, S) - 2 * a0
    c1_Ap_lo = ((2 * opa0_s * sq0) >> BITS) + 2 * a0
    c1_Ap_hi = div_up(2 * (S + a1) * sq1, S) + 2 * a1

    grid = get_worker_grid(Ns, Nu)
    cell_sum_hi = 0
    for row in grid:
        for (vol_hi, r0, r1, inv_r0, inv_r1, r1sq0, r1sq1,
             ta0, tb1, r1u1_0, r1u1_1, k1p2_0, k1p2_1) in row:
            z_0 = r1u1_0 + sq0
            z_1 = r1u1_1 + sq1
            zsq0 = sq_iv(z_0, z_1)[0]
            H1_0 = ((hc_0 * (k1p2_0 + zsq0)) >> BITS) + s0sq
            if H1_0 <= 0:
                wt1 = S
            else:
                wt1 = min(S, div_up((r1sq1 + s1sq_EtE) * S, H1_0))

            dzm2 = diff_sq_min(z_0, z_1, S, S)
            dzp2 = diff_sq_min(z_0, z_1, -S, -S)
            AmB_SOS = ((opa0_s * k1p2_0) >> BITS) + zsq0 + S + s0sq + ((a0 * dzm2) >> BITS)
            ApB_SOS = ((opa0_s * k1p2_0) >> BITS) + zsq0 + S + s0sq + ((a0 * dzp2) >> BITS)

            u_c1_Am = min((c1_Am_lo * ta0) >> BITS, (c1_Am_lo * tb1) >> BITS,
                          (c1_Am_hi * ta0) >> BITS, (c1_Am_hi * tb1) >> BITS)
            u_c1_Ap = min((c1_Ap_lo * ta0) >> BITS, (c1_Ap_lo * tb1) >> BITS,
                          (c1_Ap_hi * ta0) >> BITS, (c1_Ap_hi * tb1) >> BITS)
            AmB_r1 = max((AmB_SOS * inv_r0) >> BITS, min_convex_r_int(opa0_s, c0_Am_0, u_c1_Am, r0, r1))
            ApB_r1 = max((ApB_SOS * inv_r0) >> BITS, min_convex_r_int(opa0_s, c0_Ap_0, u_c1_Ap, r0, r1))
            if AmB_r1 <= 0 or ApB_r1 <= 0:
                raise ValueError("Non-positive denominator in inv")

            zdr_0 = ta0 + ((sq0 * inv_r0) >> BITS)
            zdr_1 = tb1 + div_up(sq1 * inv_r1, S)
            B_max = div_up(2 * a1 * max(abs(zdr_0), abs(zdr_1)), S)

            den = (AmB_r1 * ApB_r1) >> BITS
            ratio_hi = div_up(B_max * S, den)
            term = div_up(vol_hi * div_up(ratio_hi * wt1, S), S)
            cell_sum_hi += term

    core_hi = div_up(pref_1 * cell_sum_hi, S)
    tail_hi = eval_tail_inv_hi(al_f, ah_f, q0_f, q1_f, s0_f, s1_f)
    return core_hi + tail_hi


# ---------------------------------------------------------------------------
# Exact rational identity & dyadic tiling verifiers
# ---------------------------------------------------------------------------
def verify_exact_algebra():
    """Exact Fraction verification of algebraic identities on test rationals."""
    test_cases = [
        (Fraction(0), Fraction(1), Fraction(1, 2), Fraction(1, 3), Fraction(1, 4), Fraction(2, 5)),
        (Fraction(18, 5), Fraction(3, 7), Fraction(-2, 9), Fraction(5, 11), Fraction(-3, 5), Fraction(4, 7)),
        (Fraction(7, 2), Fraction(4, 9), Fraction(1, 5), Fraction(0), Fraction(2, 3), Fraction(-1, 2)),
    ]
    for a, E, P, kp, tz, r1_test in test_cases:
        # 1. Exact radial symmetry identity for H_theta(k)
        q0 = -(a / (1 + 2 * a)) * P
        Et = E + (a / (1 + 2 * a)) * P * P
        kz = tz + q0
        H_orig = kp * kp + kz * kz + E + (a / (1 + a)) * (kp * kp + (kz + P) ** 2)
        H_rad = ((1 + 2 * a) / (1 + a)) * (kp * kp + tz * tz) + Et
        if H_orig != H_rad:
            raise AssertionError("Radial H_theta identity failed")

        # 2. Exact wt1 decomposition identity
        EtE = E / Et
        qh = q0 / 1  # scale Et = 1 test
        t1z = kp
        r1sq = (kp - q0) ** 2 + P * P + r1_test * r1_test  # arbitrary radial k1^2
        # Evaluate on normalized k1 = (k1p, r1*u1) with r1^2 = k1p^2 + z^2 - 2*z*q + q^2? Wait:
        # Check exact identity on (k1p, r1, u1, qh):
        u1 = Fraction(3, 5)
        k1p2 = r1_test * r1_test * (1 - u1 * u1)
        z = r1_test * u1 + qh
        t1sq = k1p2 + z * z
        hc = (1 + 2 * a) / (1 + a)
        H1 = hc * t1sq + 1
        wt1_direct = (r1_test * r1_test + EtE) / H1
        wt1_decomp = Fraction(1) / hc + (EtE - Fraction(1) / hc - qh * qh - 2 * qh * r1_test * u1) / H1
        if wt1_direct != wt1_decomp:
            raise AssertionError("wt1 decomposition identity failed")

        # 3. Exact SOS + 1/r1 convex polynomial identities for A - B and A + B
        tau = abs(tz) + Fraction(1, 2)
        A = (1 + a) * (t1sq + tau * tau) + 1
        B = 2 * a * tau * z
        AmB_sos = (1 + a) * k1p2 + z * z + tau * tau + 1 + a * (z - tau) ** 2
        ApB_sos = (1 + a) * k1p2 + z * z + tau * tau + 1 + a * (z + tau) ** 2
        if A - B != AmB_sos or A + B != ApB_sos:
            raise AssertionError("SOS identity for A +- B failed")
        # 1/r1 convex linear decomposition ignoring positive k1p2*(1+a) >= 0:
        AmB_poly = (1 + a) * r1_test * r1_test + (2 * (1 + a) * qh - 2 * a * tau) * u1 * r1_test + (
            qh * qh + tau * tau + a * (qh - tau) ** 2 + 1
        )
        if A - B != AmB_poly:
            raise AssertionError("Convex r1 identity for A - B failed")


def check_slab_tiling(mode: str, slab: dict, expected_x_top: Fraction):
    """Verify exact dyadic binary tree partitions slab['root'] with 0 gaps/overlaps."""
    root = [Fraction(s) for s in slab["root"]]
    al_r, ah_r, q0_r, q1_r, x0_r, x1_r = root
    if q0_r != 0 or x0_r != 0 or x1_r != expected_x_top:
        raise AssertionError(f"Bad slab root bounds: {slab['root']}")
    if q1_r * q1_r * (1 + 2 * ah_r) < ah_r:
        raise AssertionError(f"Root q1={q1_r} does not cover sqrt(a1/(1+2*a1)) for a1={ah_r}")

    leaves = []
    vol_sum = Fraction(0)

    def walk(node, cur_box):
        nonlocal vol_sum
        if "leaf" in node or "pruned" in node:
            nb = [Fraction(s) for s in node["box"]]
            if nb != cur_box:
                raise AssertionError(f"Leaf box mismatch: {nb} != {cur_box}")
            b_al, b_ah, b_q0, b_q1, b_x0, b_x1 = nb
            if b_al >= b_ah or b_q0 >= b_q1 or b_x0 >= b_x1:
                raise AssertionError("Degenerate box")
            vol_sum += (b_ah - b_al) * (b_q1 - b_q0) * (b_x1 - b_x0)
            if node.get("pruned", False):
                if b_q0 * b_q0 * (1 + 2 * b_ah) <= b_ah:
                    raise AssertionError(f"Invalid prune on box {node['box']}")
            else:
                leaves.append((mode, node["box"], node["Ns"], node["Nu"]))
            return
        axis = node["axis"]
        mid = Fraction(node["mid"])
        lo_val = cur_box[2 * axis]
        hi_val = cur_box[2 * axis + 1]
        if not (lo_val < mid < hi_val):
            raise AssertionError(f"Invalid split mid={mid} not in ({lo_val}, {hi_val})")
        c_left = list(cur_box); c_left[2 * axis + 1] = mid
        c_right = list(cur_box); c_right[2 * axis] = mid
        walk(node["left"], c_left)
        walk(node["right"], c_right)

    walk(slab["tree"], root)
    expected_vol = (ah_r - al_r) * (q1_r - q0_r) * (x1_r - x0_r)
    if vol_sum != expected_vol:
        raise AssertionError(f"Volume mismatch: {vol_sum} != {expected_vol}")
    return (al_r, ah_r), leaves


def _worker_eval_chunk(tasks):
    mx = 0
    cells = 0
    fails = 0
    for mode, box_strs, Ns, Nu in tasks:
        cells += (Ns + 6) * Nu
        if mode == "std":
            v = eval_leaf_std_int(box_strs, Ns, Nu)
        else:
            v = eval_leaf_inv_int(box_strs, Ns, Nu)
        if v > mx:
            mx = v
        if v >= S:
            fails += 1
    return mx, cells, fails


def fmt_int_dec(val_s: int, digits: int = 6) -> str:
    scale = 10 ** digits
    n = (val_s * scale + (S // 2)) // S
    return f"{n // scale}.{n % scale:0{digits}d}"


def run_adversarial_controls():
    """Run 5 independent negative/mutation adversarial controls."""
    print("\n--- Adversarial & Mutation Controls ---")

    # Control 1: Physical Efimov failure regime alpha = 15 > alpha_Efimov = 13.6069657 MUST be rejected!
    v_fail = eval_leaf_std_int(["15", "15", "0", "0", "1/2", "3/4"], 24, 12)
    if v_fail < S:
        raise AssertionError(f"Control 1 FAILED: alpha=15 spuriously passed with {fmt_int_dec(v_fail)}")
    print(f"Control 1 PASS: alpha=15 (unstable Efimov regime) rejected (R*_upper = {fmt_int_dec(v_fail)} >= 1)")

    # Control 2: Under-resolved valid 8x2 grid mutation on peak box [7/2, 18/5] MUST fail R* < 1!
    v_coarse = eval_leaf_std_int(["7/2", "18/5", "1/5", "1/4", "1/2", "3/4"], 8, 2)
    if v_coarse < S:
        raise AssertionError(f"Control 2 FAILED: 8x2 mutated grid spuriously passed with {fmt_int_dec(v_coarse)}")
    print(f"Control 2 PASS: Under-resolved 8x2 leaf grid on [7/2, 18/5] rejected (R*_upper = {fmt_int_dec(v_coarse)} >= 1)")

    # Control 3: Incomplete / gapped dyadic tree mutation MUST be rejected!
    gapped_slab = {
        "root": ["0", "5/4", "0", "5/8", "0", "2"],
        "tree": {
            "axis": 0, "mid": "5/8",
            "left": {"leaf": True, "box": ["0", "5/8", "0", "5/8", "0", "2"], "Ns": 16, "Nu": 8},
            "right": {"leaf": True, "box": ["3/4", "5/4", "0", "5/8", "0", "2"], "Ns": 16, "Nu": 8},
        },
    }
    try:
        check_slab_tiling("std", gapped_slab, Fraction(2))
    except AssertionError as exc:
        assert "Leaf box mismatch" in str(exc), f"Control 3 unexpected error: {exc}"
        print(f"Control 3 PASS: Gapped dyadic tree slab [5/8 vs 3/4] rejected ({exc})")
    else:
        raise AssertionError("Control 3 FAILED: gapped tree was accepted!")

    # Control 4: Insufficient physical q_top mutation MUST be rejected!
    bad_q_slab = {
        "root": ["7/2", "18/5", "0", "1/2", "0", "2"],
        "tree": {"leaf": True, "box": ["7/2", "18/5", "0", "1/2", "0", "2"], "Ns": 16, "Nu": 8},
    }
    try:
        check_slab_tiling("std", bad_q_slab, Fraction(2))
    except AssertionError as exc:
        assert "does not cover sqrt" in str(exc), f"Control 4 unexpected error: {exc}"
        print(f"Control 4 PASS: Truncated q_top=1/2 rejected ({exc})")
    else:
        raise AssertionError("Control 4 FAILED: bad q_top=1/2 < sqrt(18/41) was accepted!")

    # Control 5: Invalid grid counts (Nu = -2, Ns = 4 < 8) MUST be rejected before grid construction!
    for bad_ns, bad_nu, expect_sub in [(8, -2, "Nu must be an int > 0"), (4, 2, "Ns must be an int >= 8")]:
        try:
            eval_leaf_std_int(["7/2", "18/5", "1/5", "1/4", "1/2", "3/4"], bad_ns, bad_nu)
        except ValueError as exc:
            assert expect_sub in str(exc), f"Control 5 unexpected ValueError: {exc}"
        else:
            raise AssertionError(f"Control 5 FAILED: invalid grid ({bad_ns}, {bad_nu}) was accepted!")
    print("Control 5 PASS: Invalid grid counts (Nu=-2, Ns=4 < 8) rejected cleanly via ValueError")


def main():
    t_start = time.time()
    print("=== PC-4071 Pure-Integer Zero-Float Verifier ===")
    print(f"Scale: 2^{BITS} | I_PI in [{fmt_int_dec(I_PI[0], 12)}, {fmt_int_dec(I_PI[1], 12)}]")

    verify_exact_algebra()
    print("Step 1 PASS: Exact Rational algebraic identity spot-tests (H_theta, wt1, SOS, 1/r1 convex) verified.")

    cert_path = Path(__file__).resolve().parent / "submission" / "certificate.json"
    with cert_path.open("r", encoding="utf-8") as f:
        cert = json.load(f)

    alpha_cert = Fraction(cert["alpha_cert"])
    if alpha_cert != Fraction(18, 5):
        raise AssertionError(f"Expected alpha_cert == 18/5, got {alpha_cert}")
    tau_split = Fraction(cert["tau_split"])
    sigma_hi = Fraction(cert["sigma_hi"])
    if tau_split * sigma_hi != 1:
        raise AssertionError(f"std/inv domain mismatch: tau_split={tau_split}, sigma_hi={sigma_hi}")

    all_tasks = []
    grid_counts = {}
    for mode, key, x_top in [("std", "std_slabs", tau_split), ("inv", "inv_slabs", sigma_hi)]:
        covered = []
        for slab in cert[key]:
            a_rng, leaves = check_slab_tiling(mode, slab, x_top)
            covered.append(a_rng)
            all_tasks.extend(leaves)
            for _, _, ns, nu in leaves:
                edges = make_s_edges(ns)
                if not (isinstance(nu, int) and not isinstance(nu, bool) and nu > 0):
                    raise AssertionError(f"Invalid Nu={nu!r} in leaf")
                if len(edges) != ns + 7 or edges[0] != Fraction(-29, 5) or edges[-1] != Fraction(19, 5):
                    raise AssertionError(f"Radial grid range/count mismatch for Ns={ns}")
                grid_counts[(ns, nu)] = grid_counts.get((ns, nu), 0) + 1
        covered.sort()
        cur = Fraction(0)
        for al, ah in covered:
            if al != cur:
                raise AssertionError(f"{mode} slab gap at {cur} vs {al}")
            cur = ah
        if cur != alpha_cert:
            raise AssertionError(f"{mode} ends at {cur} != {alpha_cert}")

    expected_grids = {(80, 40): 3288, (96, 48): 1458, (48, 24): 210, (24, 12): 11}
    if len(all_tasks) != 4967 or grid_counts != expected_grids:
        raise AssertionError(f"Unexpected leaf/grid counts: total={len(all_tasks)}, counts={grid_counts}")
    expected_cells = sum((ns + 6) * nu * cnt for (ns, nu), cnt in grid_counts.items())
    if expected_cells != 18725208:
        raise AssertionError(f"Expected 18,725,208 total cells, got {expected_cells}")

    print(f"Step 2 PASS: Exhaustive dyadic tiling verified on [0, {alpha_cert}] x [0, sqrt(a/(1+2a))] x ([0, {tau_split}] U [{tau_split}, inf)) (4,967 leaves, {expected_cells:,} cells).")
    print(f"Step 3 RUNNING: Verifying {len(all_tasks)} active leaves via pure-int 2^64 interval arithmetic on 4 workers...")

    # Interleave tasks across 4 workers for balanced load (heavy 96x48 tasks spread evenly)
    chunks = [all_tasks[i::4] for i in range(4)]
    with mp.Pool(processes=4) as pool:
        results = pool.map(_worker_eval_chunk, chunks)

    global_mx = max(r[0] for r in results)
    total_cells = sum(r[1] for r in results)
    total_fails = sum(r[2] for r in results)

    if total_fails > 0 or global_mx >= S:
        raise AssertionError(f"CERTIFICATION FAILED: {total_fails} leaves >= 1, max={fmt_int_dec(global_mx)}")

    dt = time.time() - t_start
    print(f"Step 3 PASS: ALL {len(all_tasks)} leaves ({total_cells:,} cells) strictly < 1! max_R*_upper = {fmt_int_dec(global_mx)} < 1")

    run_adversarial_controls()
    total_dt = time.time() - t_start
    print(f"\nALL CHECKS PASSED in {total_dt:.2f}s | Certified uniform stability: alpha <= {alpha_cert} (m/M >= {1/alpha_cert})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
