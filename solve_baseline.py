import argparse
import json
import time
import numpy as np
from scipy.optimize import minimize
from check import verify_suite


SAFETY_MARGIN = 1e-4


def angles_to_state(z: np.ndarray, N: int, R: float, r: float, eta: float):
    angles = z.reshape(N, 3)
    theta, phi, psi = angles[:, 0], angles[:, 1], angles[:, 2]
    ct, st = np.cos(theta), np.sin(theta)
    cp, sp = np.cos(phi), np.sin(phi)
    cpsi, spsi = np.cos(psi), np.sin(psi)

    radial = R + r * cp
    pts = np.column_stack([radial * ct, radial * st, r * sp])
    e_theta = np.column_stack([-st, ct, np.zeros_like(ct)])
    e_phi = np.column_stack([-sp * ct, -sp * st, cp])
    normal = np.column_stack([cp * ct, cp * st, sp])

    t_scale = np.sqrt(max(0.0, 1.0 - eta * eta))
    dipoles = t_scale * (cpsi[:, None] * e_theta + spsi[:, None] * e_phi) + eta * normal
    return pts, dipoles


def penalized_objective(z: np.ndarray, N: int, R: float, r: float, eta: float, min_dist: float, lambda_rep: float) -> float:
    pts, dipoles = angles_to_state(z, N, R, r, eta)
    diff = pts[:, None, :] - pts[None, :, :]
    iu = np.triu_indices(N, k=1)
    d = np.sqrt(np.maximum(np.sum(diff * diff, axis=-1)[iu], 1e-24))

    r_hat = diff[iu] / d[:, None]
    p_i, p_j = dipoles[iu[0]], dipoles[iu[1]]
    p_dot_p = np.sum(p_i * p_j, axis=-1)
    pi_dot_r = np.sum(p_i * r_hat, axis=-1)
    pj_dot_r = np.sum(p_j * r_hat, axis=-1)

    dipole_term = float(np.sum((p_dot_p - 3.0 * pi_dot_r * pj_dot_r) / (d ** 3)))
    rep_term = float(lambda_rep * np.sum(1.0 / (d ** 6)))
    shortfall = np.maximum(0.0, min_dist - d)
    barrier = float(np.sum(1e8 * (shortfall ** 2) + 1e6 * (shortfall / max(min_dist, 1e-6)) ** 8))
    return dipole_term + rep_term + barrier


def repulsion_only_obj(z: np.ndarray, N: int, R: float, r: float, eta: float, min_dist: float) -> float:
    pts, _ = angles_to_state(z, N, R, r, eta)
    diff = pts[:, None, :] - pts[None, :, :]
    iu = np.triu_indices(N, k=1)
    d = np.sqrt(np.maximum(np.sum(diff * diff, axis=-1)[iu], 1e-24))
    shortfall = np.maximum(0.0, min_dist * 1.05 - d)
    return float(np.sum((shortfall / max(min_dist, 1e-6)) ** 4))


def initial_angles(N: int, rng: np.random.Generator) -> np.ndarray:
    idx = np.arange(N, dtype=np.float64) + 0.5
    golden = (1.0 + np.sqrt(5.0)) / 2.0
    theta = (2.0 * np.pi * idx / golden) + rng.normal(0.0, 0.15, size=N)
    phi = np.arccos(np.clip(1.0 - 2.0 * idx / N, -0.999, 0.999)) + rng.normal(0.0, 0.15, size=N)
    psi = rng.uniform(0.0, 2.0 * np.pi, size=N)
    return np.column_stack([theta, phi, psi]).ravel()


def solve_instance(inst: dict, seeds: int, hops: int, maxiter: int, base_seed: int) -> tuple[dict, dict]:
    N, R, r = int(inst["N"]), float(inst["R"]), float(inst["r"])
    eta = float(inst.get("eta", 0.0))
    min_dist = float(inst.get("min_dist", 0.0))
    lambda_rep = float(inst.get("lambda_rep", 0.0))
    min_eff = min_dist + SAFETY_MARGIN if min_dist > 0.0 else min_dist  # penalise against a slightly stricter target

    t0 = time.perf_counter()
    best_feas, best_z_feas = float("inf"), None
    best_any, best_z_any = float("inf"), None
    seed_vals = []

    def pair_min_dist(z_vec):
        pts_c, _ = angles_to_state(z_vec, N, R, r, eta)
        diff_c = pts_c[:, None, :] - pts_c[None, :, :]
        iu_c = np.triu_indices(N, k=1)
        d2_c = np.sum(diff_c * diff_c, axis=-1)[iu_c]
        return float(np.sqrt(np.min(d2_c))) if len(d2_c) else float("inf")

    def consider(z_vec, val):
        nonlocal best_feas, best_z_feas, best_any, best_z_any
        if val < best_any:
            best_any, best_z_any = val, z_vec.copy()
        if pair_min_dist(z_vec) >= min_dist and val < best_feas:
            best_feas, best_z_feas = val, z_vec.copy()

    for s in range(seeds):
        rng = np.random.default_rng(base_seed + s * 1009)
        z_init = initial_angles(N, rng)
        if min_dist > 0.0:
            res_sw = minimize(
                repulsion_only_obj,
                z_init,
                args=(N, R, r, eta, min_eff),
                method="L-BFGS-B",
                options={"maxiter": 140, "ftol": 1e-10, "gtol": 1e-7},
            )
            z_init = res_sw.x
        res = minimize(
            penalized_objective,
            z_init,
            args=(N, R, r, eta, min_eff, lambda_rep),
            method="L-BFGS-B",
            options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-8},
        )
        val = float(res.fun)
        seed_vals.append(val)
        consider(res.x, val)

    anchor_z = best_z_feas if best_z_feas is not None else best_z_any
    rng_hop = np.random.default_rng(base_seed + 99991)
    for h in range(hops):
        z_pert = anchor_z + rng_hop.normal(0.0, 0.25 / (1.0 + 0.5 * h), size=anchor_z.shape)
        if min_dist > 0.0:
            res_w = minimize(
                repulsion_only_obj,
                z_pert,
                args=(N, R, r, eta, min_eff),
                method="L-BFGS-B",
                options={"maxiter": 120, "ftol": 1e-10, "gtol": 1e-7},
            )
            z_pert = res_w.x
        res_h = minimize(
            penalized_objective,
            z_pert,
            args=(N, R, r, eta, min_eff, lambda_rep),
            method="L-BFGS-B",
            options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-8},
        )
        consider(res_h.x, float(res_h.fun))

    best_z = best_z_feas if best_z_feas is not None else best_z_any
    best_val = best_feas if best_z_feas is not None else best_any

    pts, dipoles = angles_to_state(best_z, N, R, r, eta)
    elapsed = time.perf_counter() - t0
    sol = {
        "positions": pts.tolist(),
        "dipoles": dipoles.tolist(),
        "meta": {"solver": "intrinsic-angles-lbfgsb-bh-warmstart", "seeds": seeds, "hops": hops, "maxiter": maxiter, "wall_time_sec": round(elapsed, 4)},
    }
    stats = {"best_penalized_obj": best_val, "median_seed_obj": float(np.median(seed_vals)), "wall_time_sec": round(elapsed, 4)}
    return sol, stats


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--instances", default="instances.json")
    p.add_argument("--out", default="submission.json")
    p.add_argument("--summary", default="benchmark_summary.json")
    p.add_argument("--seeds", type=int, default=4)
    p.add_argument("--hops", type=int, default=2)
    p.add_argument("--maxiter", type=int, default=400)
    p.add_argument("--base-seed", type=int, default=42)
    args = p.parse_args()

    with open(args.instances, "r", encoding="utf-8") as f:
        spec = json.load(f)

    solutions, solver_stats = {}, {}
    for inst in spec["instances"]:
        sol, st = solve_instance(inst, args.seeds, args.hops, args.maxiter, args.base_seed)
        solutions[inst["id"]] = sol
        solver_stats[inst["id"]] = st

    with open(args.out, "w", encoding="utf-8") as f:
        json.dump({"suite": spec["suite"], "solutions": solutions}, f, indent=2)

    summary = {"verification": verify_suite(args.instances, args.out), "solver_stats": solver_stats}
    with open(args.summary, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
