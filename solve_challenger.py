"""Fast multistart + basin-hopping L-BFGS-B solver with exact analytic gradients for torus-anisotropic-dipoles-v1."""
import argparse
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize


def angles_to_state_and_derivs(z: np.ndarray, N: int, R: float, r: float, eta: float):
    theta, phi, alpha = z[0:N], z[N:2 * N], z[2 * N:3 * N]
    ct, st = np.cos(theta), np.sin(theta)
    cp, sp = np.cos(phi), np.sin(phi)
    ca, sa = np.cos(alpha), np.sin(alpha)
    rad = R + r * cp

    pts = np.stack([rad * ct, rad * st, r * sp], axis=-1)
    dpts_dth = np.stack([-rad * st, rad * ct, np.zeros_like(ct)], axis=-1)
    dpts_dph = np.stack([-r * sp * ct, -r * sp * st, r * cp], axis=-1)

    e_th = np.stack([-st, ct, np.zeros_like(ct)], axis=-1)
    e_ph = np.stack([-sp * ct, -sp * st, cp], axis=-1)
    n_hat = np.stack([cp * ct, cp * st, sp], axis=-1)

    de_th_dth = np.stack([-ct, -st, np.zeros_like(ct)], axis=-1)
    de_ph_dth = np.stack([sp * st, -sp * ct, np.zeros_like(ct)], axis=-1)
    dn_dth = np.stack([-cp * st, cp * ct, np.zeros_like(ct)], axis=-1)

    de_ph_dph = np.stack([-cp * ct, -cp * st, -sp], axis=-1)
    dn_dph = np.stack([-sp * ct, -sp * st, cp], axis=-1)

    scale_t = math.sqrt(max(0.0, 1.0 - eta * eta))
    tang = ca[:, None] * e_th + sa[:, None] * e_ph
    dip = scale_t * tang + eta * n_hat

    ddip_dth = scale_t * (ca[:, None] * de_th_dth + sa[:, None] * de_ph_dth) + eta * dn_dth
    ddip_dph = scale_t * (sa[:, None] * de_ph_dph) + eta * dn_dph
    ddip_dal = scale_t * (-sa[:, None] * e_th + ca[:, None] * e_ph)
    return pts, dip, dpts_dth, dpts_dph, ddip_dth, ddip_dph, ddip_dal


def obj_and_grad(z: np.ndarray, N: int, R: float, r: float, eta: float, min_dist: float, lambda_rep: float, b_scale: float):
    pts, dip, dpts_dth, dpts_dph, ddip_dth, ddip_dph, ddip_dal = angles_to_state_and_derivs(z, N, R, r, eta)
    diff = pts[:, None, :] - pts[None, :, :]
    d2 = np.sum(diff * diff, axis=-1)
    np.fill_diagonal(d2, 1.0)

    eps_d2 = (0.25 * max(min_dist, 1e-4)) ** 2
    d2_safe = np.maximum(d2, eps_d2)
    d = np.sqrt(d2_safe)
    inv_d = 1.0 / d
    inv_d3 = inv_d ** 3
    inv_d5 = inv_d3 * (inv_d ** 2)
    inv_d6 = inv_d3 ** 2
    inv_d8 = inv_d6 * (inv_d ** 2)

    pdot = dip @ dip.T
    # s_ij = p_i . diff_{ij}
    s_i = np.einsum("ik,ijk->ij", dip, diff)
    s_j = np.einsum("jk,ijk->ij", dip, diff)

    e_mat = pdot * inv_d3 - 3.0 * s_i * s_j * inv_d5 + lambda_rep * inv_d6
    np.fill_diagonal(e_mat, 0.0)
    energy = 0.5 * float(np.sum(e_mat))

    # Barrier for separation < 1.02 * min_dist
    d_true = np.sqrt(np.maximum(d2, 1e-24))
    np.fill_diagonal(d_true, 1.0 + min_dist)
    target_d = 1.02 * min_dist
    sf = np.maximum(0.0, target_d - d_true) / max(min_dist, 1e-6)
    bar_mat = b_scale * (sf ** 4) + 0.1 * b_scale * (sf ** 2)
    np.fill_diagonal(bar_mat, 0.0)
    energy += 0.5 * float(np.sum(bar_mat))

    # Gradients w.r.t. pts_i and dip_i
    # dE/d(diff_{ij}) for pair (i,j):
    #   -3 * pdot * inv_d5 * diff - 3 * inv_d5 * (s_j * p_i + s_i * p_j) + 15 * s_i * s_j * inv_d7 * diff - 6 * lambda_rep * inv_d8 * diff
    inv_d7 = inv_d5 * (inv_d ** 2)
    mask_safe = (d2 > eps_d2).astype(np.float64)
    np.fill_diagonal(mask_safe, 0.0)

    c_diff = (-3.0 * pdot * inv_d5 + 15.0 * s_i * s_j * inv_d7 - 6.0 * lambda_rep * inv_d8) * mask_safe
    dbar_dd = -(4.0 * b_scale * (sf ** 3) + 0.2 * b_scale * sf) / (max(min_dist, 1e-6) * d_true)
    np.fill_diagonal(dbar_dd, 0.0)
    c_diff += dbar_dd

    # Force on pts_i from sum_{j!=i}:
    g_pts = (
        np.sum(c_diff[:, :, None] * diff, axis=1)
        - 3.0 * np.sum((s_j * inv_d5 * mask_safe)[:, :, None] * dip[:, None, :], axis=1)
        - 3.0 * np.sum((s_i * inv_d5 * mask_safe)[:, :, None] * dip[None, :, :], axis=1)
    )

    g_dip = (
        np.sum((inv_d3 * mask_safe)[:, :, None] * dip[None, :, :], axis=1)
        - 3.0 * np.sum((s_j * inv_d5 * mask_safe)[:, :, None] * diff, axis=1)
    )

    g_th = np.sum(g_pts * dpts_dth, axis=1) + np.sum(g_dip * ddip_dth, axis=1)
    g_ph = np.sum(g_pts * dpts_dph, axis=1) + np.sum(g_dip * ddip_dph, axis=1)
    g_al = np.sum(g_dip * ddip_dal, axis=1)
    return energy, np.concatenate([g_th, g_ph, g_al])


def pair_min_dist(pts: np.ndarray) -> float:
    diff = pts[:, None, :] - pts[None, :, :]
    iu = np.triu_indices(len(pts), k=1)
    d2 = np.sum(diff * diff, axis=-1)[iu]
    return float(np.sqrt(np.min(d2))) if len(d2) else float("inf")


def solve_one(inst: dict, seeds: int, hops: int, maxiter: int, base_seed: int) -> dict:
    N = int(inst["N"])
    R = float(inst["R"])
    r = float(inst["r"])
    eta = float(inst.get("eta", 0.0))
    md = float(inst.get("min_dist", 0.0))
    lam = float(inst.get("lambda_rep", 0.0))

    best_f, z_f, best_a, z_a = float("inf"), None, float("inf"), None
    for s in range(seeds):
        rng = np.random.default_rng(base_seed + s * 7919)
        z0 = np.concatenate([
            rng.uniform(-np.pi, np.pi, N),
            rng.uniform(-np.pi, np.pi, N),
            rng.uniform(-np.pi, np.pi, N),
        ])
        for scale, iters in [(1e5, maxiter // 2), (1e6, maxiter)]:
            z0 = minimize(
                lambda x: obj_and_grad(x, N, R, r, eta, md, lam, scale),
                z0,
                jac=True,
                method="L-BFGS-B",
                options={"maxiter": iters, "ftol": 1e-13, "gtol": 1e-8},
            ).x
        val, _ = obj_and_grad(z0, N, R, r, eta, md, lam, 0.0)
        pts_c, *_ = angles_to_state_and_derivs(z0, N, R, r, eta)
        dmin = pair_min_dist(pts_c)
        if val < best_a:
            best_a, z_a = val, z0.copy()
        if dmin >= md and val < best_f:
            best_f, z_f = val, z0.copy()

    anchor = z_f if z_f is not None else z_a
    rng_h = np.random.default_rng(base_seed + 424243)
    for h in range(hops):
        zp = anchor + rng_h.normal(0.0, 0.25 / (1.0 + 0.5 * h), size=anchor.shape)
        xh = minimize(
            lambda x: obj_and_grad(x, N, R, r, eta, md, lam, 1e6),
            zp,
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-8},
        ).x
        val, _ = obj_and_grad(xh, N, R, r, eta, md, lam, 0.0)
        pts_c, *_ = angles_to_state_and_derivs(xh, N, R, r, eta)
        dmin = pair_min_dist(pts_c)
        if val < best_a:
            best_a, z_a = val, xh.copy()
        if dmin >= md and val < best_f:
            best_f, z_f = val, xh.copy()
            anchor = z_f

    pts, dip, *_ = angles_to_state_and_derivs(z_f if z_f is not None else z_a, N, R, r, eta)
    return {"positions": pts.tolist(), "dipoles": dip.tolist()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--instances", default="instances.json")
    ap.add_argument("--out", default="submission_challenger.json")
    ap.add_argument("--seeds", type=int, default=16)
    ap.add_argument("--hops", type=int, default=6)
    ap.add_argument("--maxiter", type=int, default=600)
    args = ap.parse_args()

    data = json.loads(Path(args.instances).read_text(encoding="utf-8"))
    insts = data["instances"] if isinstance(data, dict) and "instances" in data else data
    sols, stats = {}, {}
    for idx, inst in enumerate(insts):
        t0 = time.perf_counter()
        sols[inst["id"]] = solve_one(inst, args.seeds, args.hops, args.maxiter, 1000 + idx * 97)
        stats[inst["id"]] = {"wall_time_sec": round(time.perf_counter() - t0, 4)}
        print(f"Done {inst['id']} in {stats[inst['id']]['wall_time_sec']}s", flush=True)
    Path(args.out).write_text(
        json.dumps({"suite": "torus-anisotropic-dipoles-v1", "solver": "challenger-analytic-grad", "solutions": sols, "stats": stats}, indent=2)
    )


if __name__ == "__main__":
    main()
