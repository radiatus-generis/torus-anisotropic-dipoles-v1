import argparse, json, time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

def angles_to_state(z, N, R, r, eta):
    theta, phi, alpha = z[0:N], z[N:2*N], z[2*N:3*N]
    ct, st = np.cos(theta), np.sin(theta)
    cp, sp = np.cos(phi), np.sin(phi)
    rad = R + r * cp
    pts = np.stack([rad * ct, rad * st, r * sp], axis=-1)
    e_th = np.stack([-st, ct, np.zeros_like(ct)], axis=-1)
    e_ph = np.stack([-sp * ct, -sp * st, cp], axis=-1)
    n_hat = np.stack([cp * ct, cp * st, sp], axis=-1)
    tang = np.cos(alpha)[:, None] * e_th + np.sin(alpha)[:, None] * e_ph
    scale_t = np.sqrt(max(0.0, 1.0 - eta * eta))
    dip = scale_t * tang + eta * n_hat
    dip /= np.maximum(np.linalg.norm(dip, axis=-1, keepdims=True), 1e-15)
    return pts, dip

def dipole_and_barrier(z, N, R, r, eta, min_dist, lambda_rep, b_scale):
    pts, dip = angles_to_state(z, N, R, r, eta)
    diff = pts[:, None, :] - pts[None, :, :]
    iu = np.triu_indices(N, k=1)
    d2 = np.sum(diff * diff, axis=-1)[iu]
    d_safe = np.sqrt(np.maximum(d2, (0.5 * min_dist) ** 2))
    u_hat = diff[iu] / d_safe[:, None]
    pi, pj = dip[iu[0]], dip[iu[1]]
    e_dip = float(np.sum((np.sum(pi * pj, axis=-1) - 3.0 * np.sum(pi * u_hat, axis=-1) * np.sum(pj * u_hat, axis=-1)) / (d_safe ** 3)))
    e_rep = float(lambda_rep * np.sum(1.0 / (d_safe ** 6)))
    d_true = np.sqrt(np.maximum(d2, 1e-24))
    sf = np.maximum(0.0, 1.02 * min_dist - d_true) / max(min_dist, 1e-6)
    return e_dip + e_rep + float(np.sum(b_scale * (sf ** 4) + 0.1 * b_scale * (sf ** 2))), float(np.min(d_true)) if len(d_true) else float("inf")

def solve_one(inst, seeds, hops, maxiter, base_seed):
    N, R, r = int(inst["N"]), float(inst["R"]), float(inst["r"])
    eta = float(inst.get("eta", 0.0))
    md = float(inst.get("min_dist", 0.0))
    lambda_rep = float(inst.get("lambda_rep", 0.0))
    t0 = time.perf_counter()
    best_f, z_f, best_a, z_a = float("inf"), None, float("inf"), None
    for s in range(seeds):
        rng = np.random.default_rng(base_seed + s * 7919)
        z0 = np.concatenate([rng.uniform(-np.pi, np.pi, N), rng.uniform(-np.pi, np.pi, N), rng.uniform(-np.pi, np.pi, N)])
        for scale, iters in [(1e7, maxiter // 2), (2e6, maxiter)]:
            z0 = minimize(lambda x: dipole_and_barrier(x, N, R, r, eta, md, lambda_rep, scale)[0], z0, method="L-BFGS-B", options={"maxiter": iters, "ftol": 1e-11, "gtol": 1e-7}).x
        val, dmin = dipole_and_barrier(z0, N, R, r, eta, md, lambda_rep, 1e6)
        if val < best_a: best_a, z_a = val, z0.copy()
        if dmin >= md and val < best_f: best_f, z_f = val, z0.copy()
    anchor = z_f if z_f is not None else z_a
    rng_h = np.random.default_rng(base_seed + 424243)
    for h in range(hops):
        zp = anchor + rng_h.normal(0.0, 0.25 / (1.0 + 0.5 * h), size=anchor.shape)
        xh = minimize(lambda x: dipole_and_barrier(x, N, R, r, eta, md, lambda_rep, 5e6)[0], zp, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-11, "gtol": 1e-7}).x
        val, dmin = dipole_and_barrier(xh, N, R, r, eta, md, lambda_rep, 1e6)
        if val < best_a: best_a, z_a = val, xh.copy()
        if dmin >= md and val < best_f: best_f, z_f = val, xh.copy()
    pts, dip = angles_to_state(z_f if z_f is not None else z_a, N, R, r, eta)
    elapsed = round(time.perf_counter() - t0, 4)
    return {
        "positions": pts.tolist(),
        "dipoles": dip.tolist(),
        "meta": {"solver": "challenger-fixed-basis", "seeds": seeds, "hops": hops, "maxiter": maxiter, "wall_time_sec": elapsed},
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--instances", default="instances.json")
    ap.add_argument("--out", default="submission_challenger.json")
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--hops", type=int, default=2)
    ap.add_argument("--maxiter", type=int, default=350)
    args = ap.parse_args()
    data = json.loads(Path(args.instances).read_text())
    suite = data.get("suite", "torus-anisotropic-dipoles-v1") if isinstance(data, dict) else "torus-anisotropic-dipoles-v1"
    insts = data["instances"] if isinstance(data, dict) and "instances" in data else data
    sols = {}
    for idx, inst in enumerate(insts):
        sols[inst["id"]] = solve_one(inst, args.seeds, args.hops, args.maxiter, 1000 + idx * 97)
        print(f"Done {inst['id']} in {sols[inst['id']]['meta']['wall_time_sec']}s", flush=True)
    Path(args.out).write_text(json.dumps({"suite": suite, "solutions": sols}, indent=2))

if __name__ == "__main__":
    main()
