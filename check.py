import json
import math
import sys
import numpy as np


def torus_surface_residual(pts: np.ndarray, R: float, r: float) -> np.ndarray:
    xy_norm = np.hypot(pts[:, 0], pts[:, 1])
    minor_dist = np.hypot(xy_norm - R, pts[:, 2])
    return np.abs(minor_dist - r)


def torus_frame(pts: np.ndarray, R: float, r: float):
    xy_norm = np.hypot(pts[:, 0], pts[:, 1])
    safe_xy = np.where(xy_norm > 1e-15, xy_norm, 1.0)
    cos_t = np.where(xy_norm > 1e-15, pts[:, 0] / safe_xy, 1.0)
    sin_t = np.where(xy_norm > 1e-15, pts[:, 1] / safe_xy, 0.0)

    dx = pts[:, 0] - R * cos_t
    dy = pts[:, 1] - R * sin_t
    dz = pts[:, 2]
    minor_norm = np.sqrt(dx * dx + dy * dy + dz * dz)
    safe_m = np.where(minor_norm > 1e-15, minor_norm, 1.0)

    cos_p = (dx * cos_t + dy * sin_t) / safe_m
    sin_p = dz / safe_m

    e_theta = np.column_stack([-sin_t, cos_t, np.zeros_like(cos_t)])
    normal = np.column_stack([cos_p * cos_t, cos_p * sin_t, sin_p])
    return e_theta, normal, cos_p


def dipolar_energy(pts: np.ndarray, dipoles: np.ndarray, lambda_rep: float) -> tuple[float, float]:
    diff = pts[:, None, :] - pts[None, :, :]
    dist2 = np.sum(diff * diff, axis=-1)
    iu = np.triu_indices(len(pts), k=1)
    d2 = dist2[iu]
    min_dist = float(np.sqrt(np.min(d2))) if len(d2) > 0 else float("inf")
    if min_dist <= 1e-12:
        return float("inf"), min_dist

    d = np.sqrt(d2)
    r_hat = diff[iu] / d[:, None]
    p_i = dipoles[iu[0]]
    p_j = dipoles[iu[1]]

    p_dot_p = np.sum(p_i * p_j, axis=-1)
    pi_dot_r = np.sum(p_i * r_hat, axis=-1)
    pj_dot_r = np.sum(p_j * r_hat, axis=-1)

    dipole_term = float(np.sum((p_dot_p - 3.0 * pi_dot_r * pj_dot_r) / (d ** 3)))
    rep_term = float(lambda_rep * np.sum(1.0 / (d ** 6)))
    return dipole_term + rep_term, min_dist


def verify_instance(inst: dict, sol: dict) -> dict:
    tol = float(inst.get("tol", 1e-7))
    R = float(inst["R"])
    r = float(inst["r"])
    eta = float(inst.get("eta", 0.0))
    min_dist_req = float(inst.get("min_dist", 0.0))
    lambda_rep = float(inst.get("lambda_rep", 0.0))

    if not isinstance(sol, dict) or "positions" not in sol or "dipoles" not in sol:
        return {"valid": False, "reason": "solution must be an object with 'positions' and 'dipoles'"}

    try:
        pts = np.asarray(sol["positions"], dtype=np.float64)
        dipoles = np.asarray(sol["dipoles"], dtype=np.float64)
    except (TypeError, ValueError) as exc:
        return {"valid": False, "reason": f"invalid array data: {exc}"}

    N = int(inst["N"])

    if pts.shape != (N, 3) or dipoles.shape != (N, 3):
        return {"valid": False, "reason": f"expected shape ({N}, 3), got {pts.shape} and {dipoles.shape}"}

    if not (np.all(np.isfinite(pts)) and np.all(np.isfinite(dipoles))):
        return {"valid": False, "reason": "non-finite values in positions or dipoles"}

    surf_err = float(np.max(torus_surface_residual(pts, R, r)))
    norm_err = float(np.max(np.abs(np.linalg.norm(dipoles, axis=1) - 1.0)))

    e_theta, normal, cos_p = torus_frame(pts, R, r)
    tilt_err = float(np.max(np.abs(np.sum(dipoles * normal, axis=1) - eta)))

    energy, min_dist = dipolar_energy(pts, dipoles, lambda_rep)
    sep_violation = max(0.0, min_dist_req - min_dist)
    errs = [surf_err, norm_err, tilt_err, sep_violation]
    max_constraint_err = float("nan") if any(math.isnan(e) for e in errs) else max(errs)

    valid = math.isfinite(energy) and math.isfinite(max_constraint_err) and max_constraint_err <= tol

    outer_mask = cos_p > 0
    inner_mask = cos_p < 0
    toroidal_sq = np.sum(dipoles * e_theta, axis=1) ** 2
    e_poloidal = np.cross(normal, e_theta)
    p_phi = float(np.mean(np.sum(dipoles * e_theta, axis=1)))
    p_theta = float(np.mean(np.sum(dipoles * e_poloidal, axis=1)))
    q_z = float(np.mean(dipoles[:, 2] ** 2))

    return {
        "valid": valid,
        "energy": energy if math.isfinite(energy) else None,
        "min_dist": min_dist if math.isfinite(min_dist) else None,
        "max_constraint_err": max_constraint_err if math.isfinite(max_constraint_err) else None,
        "diagnostics": {
            "surface_err_max": surf_err if math.isfinite(surf_err) else None,
            "dipole_norm_err_max": norm_err if math.isfinite(norm_err) else None,
            "tilt_err_max": tilt_err if math.isfinite(tilt_err) else None,
            "sep_violation": sep_violation if math.isfinite(sep_violation) else None,
            "outer_toroidal_order": float(np.mean(toroidal_sq[outer_mask])) if np.any(outer_mask) else None,
            "inner_toroidal_order": float(np.mean(toroidal_sq[inner_mask])) if np.any(inner_mask) else None,
            "P_phi": p_phi,
            "P_theta": p_theta,
            "Q_z": q_z,
        },
    }


def verify_suite(instances_path: str, submission_path: str) -> dict:
    with open(instances_path, "r", encoding="utf-8") as f:
        suite_spec = json.load(f)
    with open(submission_path, "r", encoding="utf-8") as f:
        sub = json.load(f)

    sols = sub.get("solutions", {}) if isinstance(sub, dict) else {}
    if not isinstance(sols, dict):
        sols = {}
    per_instance = {}
    valid_count = 0

    for inst in suite_spec["instances"]:
        iid = inst["id"]
        if iid not in sols:
            per_instance[iid] = {"valid": False, "reason": "missing solution"}
            continue
        res = verify_instance(inst, sols[iid])
        per_instance[iid] = res
        if res.get("valid"):
            valid_count += 1

    total = len(suite_spec["instances"])
    return {
        "suite": suite_spec["suite"],
        "valid_count": valid_count,
        "total_count": total,
        "all_valid": valid_count == total,
        "instances": per_instance,
    }


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python3 check.py <instances.json> <submission.json>")
        sys.exit(1)
    report = verify_suite(sys.argv[1], sys.argv[2])
    print(json.dumps(report, indent=2, allow_nan=False))
    sys.exit(0 if report["all_valid"] else 1)
