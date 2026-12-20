"""Parallel branch-and-bound adaptive exact prover for Stage 1 (D0 \\ B_aux) and Stage 2 (B_aux cap D0).

Produces compact zero-float replay certificate bundle `submission/cover_cert.json.gz`.
"""
import argparse
from fractions import Fraction as Q
import gzip
import json
from multiprocessing import Pool
from pathlib import Path
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from src.exact_linalg import exact_inertia_upper_bound
from src.lp_dual import (
    check_exact_dual_cert,
    combine_poly_bounds,
    domain_rows,
    find_integer_farkas_dual,
    geq_row,
    leq_row,
    max_box_val,
    min_box_val,
    n35_rows,
    n4_ols_rows,
    valid_n4_orderings,
)
from src.model import (
    ACTIVE_STATES,
    COMPLETE_SPECTRUM_SECTORS,
    D0_CUT_COEFFS,
    D0_HAT_UD_CORNERS,
    SPIN_AUX_SECTORS,
    build_orbit_block,
    d0_hat_cut,
    d0_hat_vertices,
    phys_from_aux,
    uniform_cut,
)
from src.poly_cell import (
    F_SCALE,
    P_SCALE,
    box_cut_F,
    box_params_P,
    build_taylor_trial,
    ceil_div,
    certify_poly_block,
)

# B_aux box in 10^-4 units: u in [-0.37, 0.71], w in [0, 5.0], h in [-0.09, 0.09], j in [-0.09, 0.09]
B_AUX_C = [1700, 25000, 0, 0]
B_AUX_R = [5400, 25000, 900, 900]

# Four disjoint slabs partitioning O_aux \ B_aux cleanly in 10^-4 units (union with B_aux = O_aux >= D0)
STAGE1_SLABS = (
    ([1700, 25000, -5700, 3000], [5400, 25000, 4800, 13500]),  # h in [-1.05, -0.09]
    ([1700, 25000, 8700, 3000],  [5400, 25000, 7800, 13500]),  # h in [ 0.09,  1.65]
    ([1700, 25000, 0, -5700],    [5400, 25000, 900,  4800]),   # h in [-0.09,  0.09], j in [-1.05, -0.09]
    ([1700, 25000, 0,  8700],    [5400, 25000, 900,  7800]),   # h in [-0.09,  0.09], j in [ 0.09,  1.65]
)


def ceil_isqrt(n):
    assert n >= 0
    if n == 0:
        return 0
    from math import isqrt
    r = isqrt(n)
    return r if r * r == n else r + 1


def _verify_sector_worker(arg):
    lbl, N, nu, nd, ugd, cx, cy, cd, csf, mult, pen, mn, domain_name, verts, cuts_N, v_mid, cut_mid_N = arg
    P = 10**6
    blk = build_orbit_block(nu, nd, ugd, cx, cy, cd, csf)
    ls, lv, lmu = None, None, 0
    if mn > 0:
        pP = np.array([int(x * P) for x in v_mid], dtype=np.int64)
        CP = int(cut_mid_N * P)
        A_f = (1000 * blk["T_sym"] + (pen * P * blk["R_sym"] if pen else 0) + sp.diags(blk["m"] * ((pP @ blk["di"]) - CP), format="csr")).astype(float)
        sm = np.sqrt(blk["m"].astype(float))
        S_inv = sp.diags(1.0 / sm, format="csr")
        v0_seed = np.cos(np.arange(1, blk["dim"] + 1, dtype=float))
        v0_seed /= np.linalg.norm(v0_seed)
        _, evecs = spla.eigsh(S_inv @ A_f @ S_inv, k=mn, which="SA", v0=v0_seed, tol=1e-11)
        vecs_full = np.zeros((blk["dim"], mn), dtype=np.int64)
        smask = np.zeros(blk["dim"], dtype=bool)
        top_k = (140 if domain_name == "D0_hat" else 120) if blk["dim"] > 2000 else 100
        for col in range(mn):
            phi = evecs[:, col]
            k_keep = min(top_k, blk["dim"])
            top_idx = np.argpartition(np.abs(phi), -k_keep)[-k_keep:]
            phi_sub = np.zeros(blk["dim"])
            phi_sub[top_idx] = phi[top_idx]
            phi_sub /= np.linalg.norm(phi_sub)
            vi = np.rint((sm * phi_sub) * 128).astype(np.int64)
            smask |= (vi != 0)
            vecs_full[:, col] = vi
        ls = np.nonzero(smask)[0].astype(np.int64)
        lv = vecs_full[ls]
        mu_eV = (12 if N == 4 else 10) if domain_name == "D0_hat" else (8 if N == 4 else 5)
        lmu = max(1, (mu_eV * P) // (128 * 128))
    for vi, vert in enumerate(verts):
        pP = np.array([int(x * P) for x in vert], dtype=np.int64)
        CP = int(cuts_N[vi] * P)
        A = 1000 * blk["T_sym"] + (pen * P * blk["R_sym"] if pen else 0) + sp.diags(blk["m"] * ((pP @ blk["di"]) - CP), format="csr")
        neg = exact_inertia_upper_bound(A, P, ls, lv, lmu)
        assert neg == 0, f"{domain_name} {lbl} vertex {vi} failed: neg={neg}"
    return lbl, ({"supp": ls.tolist(), "vecs": lv.tolist(), "mu_P": int(lmu)} if mn > 0 else None)


def compute_domain_vertex_lifts(domain_name, workers=4):
    """Compute sparse integer subspace lifts and verify all 16 vertices via exact Bareiss inertia."""
    assert domain_name in ("B_aux", "D0_hat")
    if domain_name == "B_aux":
        b_min = [B_AUX_C[k] - B_AUX_R[k] for k in range(4)]
        b_max = [B_AUX_C[k] + B_AUX_R[k] for k in range(4)]
        verts = [
            phys_from_aux(
                Q(b_min[0] if (m & 1) == 0 else b_max[0], 10000),
                Q(b_min[1] if (m & 2) == 0 else b_max[1], 10000),
                Q(b_min[2] if (m & 4) == 0 else b_max[2], 10000),
                Q(b_min[3] if (m & 8) == 0 else b_max[3], 10000),
            )
            for m in range(16)
        ]
        cuts_v = {
            N: [
                uniform_cut(
                    N,
                    Q(b_min[0] if (m & 1) == 0 else b_max[0], 10000),
                    Q(b_min[1] if (m & 2) == 0 else b_max[1], 10000),
                    Q(b_min[2] if (m & 4) == 0 else b_max[2], 10000),
                    Q(b_min[3] if (m & 8) == 0 else b_max[3], 10000),
                )
                for m in range(16)
            ]
            for N in (3, 4, 5)
        }
        v_mid = phys_from_aux(Q(B_AUX_C[0], 10000), Q(B_AUX_C[1], 10000), Q(B_AUX_C[2], 10000), Q(B_AUX_C[3], 10000))
        cut_mid = {N: uniform_cut(N, Q(B_AUX_C[0], 10000), Q(B_AUX_C[1], 10000), Q(B_AUX_C[2], 10000), Q(B_AUX_C[3], 10000)) for N in (3, 4, 5)}
    else:
        verts = d0_hat_vertices()
        cuts_v = {N: [d0_hat_cut(N, *v) for v in verts] for N in (3, 4, 5)}
        v_mid = (Q("-0.1"), Q("6.17"), Q("2.5"), Q("0.75"))
        cut_mid = {N: d0_hat_cut(N, *v_mid) for N in (3, 4, 5)}

    all_sects = list(COMPLETE_SPECTRUM_SECTORS) + list(SPIN_AUX_SECTORS)
    tasks = [
        (lbl, N, nu, nd, ugd, cx, cy, cd, csf, mult, pen, mn, domain_name, verts, cuts_v[N], v_mid, cut_mid[N])
        for (lbl, N, nu, nd, ugd, cx, cy, cd, csf, mult, pen, mn) in all_sects
    ]
    t0 = time.time()
    with Pool(processes=min(workers, len(tasks))) as pool:
        results = pool.map(_verify_sector_worker, tasks)
    lifts = dict(results)
    print(f"Verified {domain_name}: {len(all_sects) * 16} exact inertia checks in {time.time() - t0:.2f}s")
    return lifts


def eval_blocks_for_cell(blocks, c_int, r_int, idx_list, deg_map, use_d0, need_obs):
    """Build exact polynomial bounds and Temple errors for requested block indices."""
    _, _, c_frac, r_frac = box_params_P(c_int, r_int)
    cuts = {N: box_cut_F(N, c_frac, r_frac, use_d0=use_d0) for N in (3, 4, 5)}

    e_polys = [None] * 8
    err_lo = [0] * 8
    err_hi = [0] * 8
    obs_res = None

    for idx in idx_list:
        st = ACTIVE_STATES[idx]
        N = st[1]
        pen = st[10]
        dw, de = deg_map[idx]
        do_obs = need_obs and (idx == 0)
        W = build_taylor_trial(
            blocks[idx], pen, c_int, r_int, deg=dw,
            v_scale=(10**12 if do_obs else None),
            cg_rtol=(1e-10 if do_obs else 1e-7),
        )
        res = certify_poly_block(
            blocks[idx], pen, c_int, r_int, W, deg_W=dw, deg_e=de,
            compute_obs=do_obs, r_mult=(10**4 if do_obs else 1),
        )
        e_p = res["e_poly_F"]
        rem = res["rem_rq_F"]
        b2 = res["b_F2_bound"]

        # Exact gap check for Temple lower bound: C_N(z) - e_upper(z) > 0 everywhere on [-1,1]^4
        cut_5 = cuts[N]
        # e_poly_F[0..4] affine part +/- rad: construct affine enclosure of e_poly_F
        from src.poly_cell import poly_affine_bounds
        _, e_hi5 = poly_affine_bounds(e_p, extra_lo=rem, extra_hi=rem)
        gap_lin = [cut_5[k] - e_hi5[k] for k in range(5)]
        min_gap = min_box_val(gap_lin)
        if min_gap <= 0:
            return None  # Cannot bound ground energy below C_N on this coarse cell!
        temple_err = ceil_div(b2, min_gap)

        e_polys[idx] = e_p
        err_hi[idx] = rem
        err_lo[idx] = rem + temple_err

        if do_obs:
            obs = res["obs"]
            if not obs["norm_o1_ok"]:
                return None
            # Require sin(theta) <= b / min_gap <= 0.05  <=>  400 * b2 <= min_gap^2
            if 400 * b2 > min_gap * min_gap:
                return None
            b_F = ceil_isqrt(b2)
            obs_err_F = ceil_div(2 * b_F * F_SCALE, min_gap)
            obs_res = (obs["o_poly_F"], obs["rem_po_F"] + obs_err_F)

    return e_polys, err_lo, err_hi, obs_res


def _try_cert_cell(blocks, c_int, r_int, use_d0, np_a_min_F, np_b_max_F):
    """Try certifying (c_int, r_int) using cheapest exact polynomial tier first."""
    d_rows = domain_rows(c_int, r_int)

    # Tier 0: Empty intersection with D0 (`code 0`)
    lam0 = find_integer_farkas_dual(d_rows)
    if lam0 is not None:
        return {"c": c_int, "r": r_int, "mode": "empty", "lam": lam0}

    # Try degrees from cheapest to sharpest. Stage 1 tries (1,1) -> (2,2) -> full;
    # Stage 2 skips (1,1) on fine cells and checks n4_only first!
    if use_d0:
        n4_tiers = [
            ("n4", {k: (1, 1) for k in range(5)}),
            ("n4", {k: (2, 2) for k in range(5)}),
            ("n4", {k: (3, 3) for k in range(5)}),
        ]
        all_tiers = [
            ("all", {k: (1, 1) for k in range(8)}, False),
            ("all", {k: (2, 2) for k in range(8)}, False),
            ("all", {0: (3, 3), 1: (3, 3), 2: (3, 3), 3: (3, 3), 4: (3, 3), 5: (3, 3), 6: (2, 2), 7: (2, 2)}, False),
        ]
    else:
        n4_tiers = [
            ("n4", {k: (2, 2) for k in range(5)}),
            ("n4", {k: (3, 3) for k in range(5)}),
        ]
        all_tiers = [
            ("all", {k: (2, 2) for k in range(8)}, False),
            ("all", {0: (3, 3), 1: (3, 3), 2: (3, 3), 3: (3, 3), 4: (3, 3), 5: (3, 3), 6: (2, 2), 7: (2, 2)}, False),
            ("all", {0: (3, 3), 1: (3, 3), 2: (3, 3), 3: (3, 3), 4: (3, 3), 5: (3, 3), 6: (2, 2), 7: (2, 2)}, True),
        ]

    # Step 1: Try n4-only refutation (`code 3` or `code 45`)
    for _, deg_map in n4_tiers:
        res4 = eval_blocks_for_cell(blocks, c_int, r_int, [0, 1, 2, 3, 4], deg_map, use_d0=use_d0, need_obs=False)
        if res4 is None:
            continue
        e_polys, err_lo, err_hi, _ = res4
        perms = valid_n4_orderings(e_polys, err_lo, err_hi)
        if len(perms) == 0:
            # All orderings already impossible by pairwise gaps! Record empty perms?
            # Verify explicitly: pairwise exclusion check in valid_n4_orderings already certifies empty set!
            return {
                "c": c_int, "r": r_int, "mode": "n4_only",
                "degs": [list(deg_map[k]) for k in range(5)],
                "certs": [],
            }
        # Skip huge combinatorial branches (> 16 orderings) on coarse boxes
        if len(perms) > 16:
            continue
        certs = []
        all_closed = True
        for p5, p6 in perms:
            rows = d_rows + n4_ols_rows(e_polys, err_lo, err_hi, p5, p6)
            lam = find_integer_farkas_dual(rows)
            if lam is None:
                all_closed = False
                break
            code = "code3" if (p5[0] not in (0, 2)) else "code45"
            certs.append({"p5": list(p5), "code": code, "lam": lam})
        if all_closed:
            return {
                "c": c_int, "r": r_int, "mode": "n4_only",
                "degs": [list(deg_map[k]) for k in range(5)],
                "certs": certs,
            }

    # Step 2: Try full 8-block refutation (`code 3 / 45 / 1 / 67 / 8(Np)`)
    for _, deg_map, with_obs in all_tiers:
        if with_obs and use_d0:
            continue
        res8 = eval_blocks_for_cell(blocks, c_int, r_int, list(range(8)), deg_map, use_d0=use_d0, need_obs=with_obs)
        if res8 is None:
            continue
        e_polys, err_lo, err_hi, obs_res = res8
        perms = valid_n4_orderings(e_polys, err_lo, err_hi)
        if len(perms) > 16:
            continue
        from src.poly_cell import poly_affine_bounds
        o_lo, o_hi = (None, None)
        if obs_res is not None:
            o_poly, obs_tot_err = obs_res
            o_lo, o_hi = poly_affine_bounds(o_poly, extra_lo=obs_tot_err, extra_hi=obs_tot_err)

        certs = []
        all_closed = True
        for p5, p6 in perms:
            r4 = d_rows + n4_ols_rows(e_polys, err_lo, err_hi, p5, p6)
            lam4 = find_integer_farkas_dual(r4)
            if lam4 is not None:
                certs.append({"p5": list(p5), "code": ("code3" if p5[0] not in (0, 2) else "code45"), "lam": lam4})
                continue
            # Check Class A and Class B refutations separately!
            pair_cert = {"p5": list(p5)}
            ok_pair = True
            for cls_name in ("A", "B"):
                r_cls = r4 + n35_rows(e_polys, err_lo, err_hi, mode=cls_name, gs_idx=p5[0])
                lam_c = find_integer_farkas_dual(r_cls)
                if lam_c is not None:
                    pair_cert[f"code_{cls_name}"] = "code1_67"
                    pair_cert[f"lam_{cls_name}"] = lam_c
                elif with_obs and p5[0] == 0 and np_a_min_F is not None:
                    # Refute complement of objective halfspace!
                    # Class A must have Np > NP_A_MIN => refute Np <= NP_A_MIN (leq_row(o_lo, NP_A_MIN_F))
                    # Class B must have Np < NP_B_MAX => refute Np >= NP_B_MAX (geq_row(o_hi, NP_B_MAX_F))
                    if cls_name == "A":
                        obs_row = ("np_A_cut", leq_row(o_lo, np_a_min_F))
                    else:
                        obs_row = ("np_B_cut", geq_row(o_hi, np_b_max_F))
                    lam_o = find_integer_farkas_dual(r_cls + [obs_row])
                    if lam_o is not None:
                        pair_cert[f"code_{cls_name}"] = "code8_Np"
                        pair_cert[f"lam_{cls_name}"] = lam_o
                    else:
                        ok_pair = False
                        break
                else:
                    ok_pair = False
                    break
            if not ok_pair:
                all_closed = False
                break
            certs.append(pair_cert)

        if all_closed:
            return {
                "c": c_int, "r": r_int, "mode": ("all_obs" if with_obs else "all_feas"),
                "degs": [list(deg_map[k]) for k in range(8)],
                "certs": certs,
            }
    return None


def split_box_int(c_int, r_int, blocks, use_d0):
    """Choose best axis to split `(c_int, r_int)` cleanly preserving exact 10^-4 integers down to r=1."""
    # Never split axis with r == 1 unless all == 1; pick axis maximizing weighted box sensitivity
    cand_axes = [k for k in range(4) if r_int[k] >= 2]
    if not cand_axes:
        cand_axes = [k for k in range(4) if r_int[k] >= 1]
    if len(cand_axes) == 1:
        ax = cand_axes[0]
    else:
        # Weight by relative radius and sensitivity: normalize in aux units, bias slightly against huge w without impact
        # Actually use linear slope heuristic from deg=(1,1) on n4[0] + n5[6] or largest r / scale!
        # Empirically (u, w, h, j) normalized by [200, 1000, 100, 100] balances Stage 1 & Stage 2 very cleanly!
        # Wait: let's measure curvature/variation via quick Taylor slope on c_int, r_int or scaled r!
        scales = [150.0, 500.0, 100.0, 100.0] if use_d0 else [27.0, 125.0, 9.0, 9.0]
        ax = max(cand_axes, key=lambda k: r_int[k] / scales[k])

    lo = c_int[ax] - r_int[ax]
    hi = c_int[ax] + r_int[ax]
    width = hi - lo  # == 2 * r_int[ax] >= 4 whenever r >= 2
    if width >= 4:
        left_w = 2 * (width // 4)  # exact even integer!
    else:
        # width == 2 (r == 1): split with 10^-5 sub-grid not needed if r>=1 resolves; wait cannot split r=1 integer cleanly
        raise RuntimeError(f"Reached unit integer box floor c={c_int}, r={r_int}")
    mid = lo + left_w
    rl = left_w // 2
    rr = (hi - mid) // 2
    cl = (lo + mid) // 2
    cr = (mid + hi) // 2
    c1, r1 = list(c_int), list(r_int)
    c2, r2 = list(c_int), list(r_int)
    c1[ax], r1[ax] = cl, rl
    c2[ax], r2[ax] = cr, rr
    return ax, (c1, r1), (c2, r2)


_WORKER_BLOCKS = None
_WORKER_CFG = None


def _init_worker(cfg):
    global _WORKER_BLOCKS, _WORKER_CFG
    _WORKER_BLOCKS = [
        build_orbit_block(st[2], st[3], st[4], st[5], st[6], st[7], st[8])
        for st in ACTIVE_STATES
    ]
    _WORKER_CFG = cfg


def _process_cell_task(task):
    c_int, r_int, depth = task
    use_d0, np_a_min_F, np_b_max_F, max_depth = _WORKER_CFG
    leaf = _try_cert_cell(_WORKER_BLOCKS, c_int, r_int, use_d0, np_a_min_F, np_b_max_F)
    if leaf is not None:
        return ("LEAF", leaf)
    assert depth < max_depth, f"Exceeded max_depth={max_depth} on c={c_int} r={r_int}"
    ax, b1, b2 = split_box_int(c_int, r_int, _WORKER_BLOCKS, use_d0)
    return ("SPLIT", ax, (b1[0], b1[1], depth + 1), (b2[0], b2[1], depth + 1))


def solve_frontier(init_boxes, use_d0, np_a_min_F, np_b_max_F, workers=4, max_depth=36, label="Stage"):
    """Breadth-first parallel branch-and-bound returning explicit binary tree + leaves."""
    t0 = time.time()
    frontier = [(c, r, 0) for (c, r) in init_boxes]
    leaves = []
    # Map box key tuple(c)+tuple(r) -> node dict to reconstruct full binary tiling tree cleanly
    nodes = {}
    root_keys = [tuple(c) + tuple(r) for (c, r) in init_boxes]

    with Pool(processes=workers, initializer=_init_worker, initargs=((use_d0, np_a_min_F, np_b_max_F, max_depth),)) as pool:
        lvl = 0
        while frontier:
            tl = time.time()
            results = pool.map(_process_cell_task, frontier, chunksize=1)
            next_frontier = []
            n_leaf = 0
            for task, res in zip(frontier, results):
                key = tuple(task[0]) + tuple(task[1])
                if res[0] == "LEAF":
                    n_leaf += 1
                    leaf = res[1]
                    leaves.append(leaf)
                    nodes[key] = leaf
                else:
                    _, ax, t1, t2 = res
                    nodes[key] = {
                        "c": task[0], "r": task[1],
                        "split_axis": ax,
                        "left": tuple(t1[0]) + tuple(t1[1]),
                        "right": tuple(t2[0]) + tuple(t2[1]),
                    }
                    next_frontier.extend([t1, t2])
            print(f"[{label}] lvl={lvl:2d}: tested={len(frontier):4d} -> leaves={n_leaf:3d}, splits={len(next_frontier)//2:3d} ({time.time()-tl:.2f}s)")
            frontier = next_frontier
            lvl += 1

    def export_tree(key):
        nd = nodes[key]
        if "mode" in nd:
            return {"leaf": len(leaves_ordered), "c": nd["c"], "r": nd["r"]}
        return {
            "c": nd["c"], "r": nd["r"], "ax": nd["split_axis"],
            "L": export_tree(nd["left"]), "R": export_tree(nd["right"]),
        }

    # Build canonical pre-order leaves + tree
    leaves_ordered = []

    def flatten(key):
        nd = nodes[key]
        if "mode" in nd:
            idx = len(leaves_ordered)
            leaves_ordered.append(nd)
            return {"leaf": idx, "c": nd["c"], "r": nd["r"]}
        return {
            "c": nd["c"], "r": nd["r"], "ax": nd["split_axis"],
            "L": flatten(nd["left"]), "R": flatten(nd["right"]),
        }

    trees = [flatten(rk) for rk in root_keys]
    print(f"[{label}] CLOSED with {len(leaves_ordered)} leaves in {time.time() - t0:.2f}s")
    return trees, leaves_ordered


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--delta-lo", type=str, default="0.00499350")
    args = parser.parse_args()

    t_start = time.time()
    sub_dir = Path(__file__).resolve().parent.parent / "submission"
    w = json.loads((sub_dir / "witnesses.json").read_text())
    NpA_raw = Q(w["Class_A_witness"]["Np_frac"][0]) / Q(w["Class_A_witness"]["Np_frac"][1])
    NpB_raw = Q(w["Class_B_witness"]["Np_frac"][0]) / Q(w["Class_B_witness"]["Np_frac"][1])
    delta_raw = NpA_raw - NpB_raw
    delta_lo_q = Q(args.delta_lo)
    assert delta_lo_q < delta_raw
    # Center NP_A_MIN and NP_B_MAX symmetrically inside [NpB_raw, NpA_raw] at exact 10^-8 precision:
    slack_half = (delta_raw - delta_lo_q) / 2
    np_b_max_num = int((NpB_raw + slack_half) * (10**8))
    np_b_max_q = Q(np_b_max_num, 10**8)
    np_a_min_q = np_b_max_q + delta_lo_q
    assert np_a_min_q < NpA_raw and np_b_max_q > NpB_raw
    assert (np_a_min_q * F_SCALE).denominator == 1 and (np_b_max_q * F_SCALE).denominator == 1
    np_a_min_F = int(np_a_min_q * F_SCALE)
    np_b_max_F = int(np_b_max_q * F_SCALE)
    print(f"Target delta_lo={float(delta_lo_q):.10f} | NP_B_MAX={float(np_b_max_q):.10f}, NP_A_MIN={float(np_a_min_q):.10f}")
    print(f"Slacks to witnesses: A={float(NpA_raw - np_a_min_q):.3e}, B={float(np_b_max_q - NpB_raw):.3e}")

    # 1. Exact vertex inertia lifts on D0_hat and B_aux
    lifts_d0 = compute_domain_vertex_lifts("D0_hat", workers=args.workers)
    lifts_b = compute_domain_vertex_lifts("B_aux", workers=args.workers)

    # 2. Stage 1: D0 \ B_aux using 4 disjoint slabs + D0_hat global cuts
    s1_init = [([int(x) for x in c], [int(x) for x in r]) for (c, r) in STAGE1_SLABS]
    s1_trees, s1_leaves = solve_frontier(s1_init, True, None, None, workers=args.workers, max_depth=36, label="Stage1")

    # 3. Stage 2: B_aux initial 16 subboxes (or split from B_AUX_C, B_AUX_R directly? Starting at B_AUX_C, B_AUX_R is cleanest binary tree!)
    s2_trees, s2_leaves = solve_frontier([(B_AUX_C, B_AUX_R)], False, np_a_min_F, np_b_max_F, workers=args.workers, max_depth=52, label="Stage2")

    bundle = {
        "delta_lo_str": str(delta_lo_q),
        "delta_lo_frac": [str(delta_lo_q.numerator), str(delta_lo_q.denominator)],
        "np_a_min_frac": [str(np_a_min_q.numerator), str(np_a_min_q.denominator)],
        "np_b_max_frac": [str(np_b_max_q.numerator), str(np_b_max_q.denominator)],
        "b_aux": {"c": B_AUX_C, "r": B_AUX_R},
        "d0_hat_ud": [[str(u.numerator), str(u.denominator), str(d.numerator), str(d.denominator)] for (u, d) in D0_HAT_UD_CORNERS],
        "d0_cut_coeffs": {str(N): [str(x.numerator) for x in c] + ["100"] for N, c in D0_CUT_COEFFS.items()},
        "vertex_lifts": {"D0_hat": lifts_d0, "B_aux": lifts_b},
        "stage1": {"trees": s1_trees, "leaves": s1_leaves},
        "stage2": {"trees": s2_trees, "leaves": s2_leaves},
    }
    out_gz = sub_dir / "cover_cert.json.gz"
    with gzip.open(out_gz, "wt", encoding="utf-8", compresslevel=9) as fh:
        json.dump(bundle, fh, separators=(",", ":"))
    sz_kb = out_gz.stat().st_size / 1024.0
    print(f"Wrote {out_gz} ({sz_kb:.1f} KB) in {time.time() - t_start:.2f}s total!")


if __name__ == "__main__":
    main()
