"""Exact outer-equatorial arc benchmark for all instances in torus-anisotropic-dipoles-v1."""
import argparse
import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar

_REPO_DIR = str(Path(__file__).resolve().parent.parent)
if _REPO_DIR not in sys.path:
    sys.path.insert(0, _REPO_DIR)

import check


def equatorial_arc_config(N: int, R: float, r: float, eta: float, dphi: float) -> tuple[np.ndarray, np.ndarray]:
    """Construct N dipoles on the outer equator (z=0, radius R+r) with spacing dphi and normal tilt eta."""
    r_out = R + r
    k = np.arange(N, dtype=np.float64)
    phi = k * dphi
    c, s = np.cos(phi), np.sin(phi)
    pts = np.column_stack([r_out * c, r_out * s, np.zeros(N, dtype=np.float64)])
    e_phi = np.column_stack([-s, c, np.zeros(N, dtype=np.float64)])
    n_hat = np.column_stack([c, s, np.zeros(N, dtype=np.float64)])
    dipoles = math.sqrt(max(0.0, 1.0 - eta * eta)) * e_phi + eta * n_hat
    return pts, dipoles


def analytical_equatorial_energy(N: int, R: float, r: float, eta: float, lambda_rep: float, dphi: float) -> float:
    """Closed-form pairwise energy of an eta-tilted outer-equatorial arc of N dipoles at angular step dphi."""
    r_out = R + r
    total = 0.0
    for m in range(1, N):
        count = N - m
        ang = m * dphi
        sin_half = math.sin(0.5 * ang)
        d = 2.0 * r_out * abs(sin_half)
        if d <= 1e-12:
            return float("inf")
        # For p_k = sqrt(1-eta^2)*e_phi(phi_k) + eta*n_hat(phi_k),
        # p_k . p_{k+m} = cos(m*dphi) and (p_k . r_hat)(p_{k+m} . r_hat) = (1 - eta^2)*cos^2(m*dphi/2) - eta^2*sin^2(m*dphi/2)
        cos_ang = math.cos(ang)
        cos2_half = math.cos(0.5 * ang) ** 2
        sin2_half = sin_half ** 2
        p_dot_p = cos_ang
        prod_r = (1.0 - eta * eta) * cos2_half - (eta * eta) * sin2_half
        e_pair = (p_dot_p - 3.0 * prod_r) / (d ** 3) + lambda_rep / (d ** 6)
        total += count * e_pair
    return float(total)


def solve_equatorial_bound(inst: dict) -> dict:
    N = int(inst["N"])
    R = float(inst["R"])
    r = float(inst["r"])
    eta = float(inst.get("eta", 0.0))
    min_dist = float(inst.get("min_dist", 0.0))
    lambda_rep = float(inst.get("lambda_rep", 0.0))

    r_out = R + r
    dphi_min = 2.0 * math.asin(min_dist / (2.0 * r_out)) if min_dist > 0.0 else 1e-6
    dphi_max = 2.0 * math.pi / N

    grid = np.linspace(dphi_min, dphi_max, 500)
    vals = [analytical_equatorial_energy(N, R, r, eta, lambda_rep, float(dp)) for dp in grid]
    idx = int(np.argmin(vals))
    lo = float(grid[max(0, idx - 1)])
    hi = float(grid[min(len(grid) - 1, idx + 1)])
    res_opt = minimize_scalar(
        lambda dp: analytical_equatorial_energy(N, R, r, eta, lambda_rep, float(dp)),
        bounds=(lo, hi),
        method="bounded",
        options={"xatol": 1e-13},
    )
    dphi_star = float(res_opt.x)
    e_analytical = analytical_equatorial_energy(N, R, r, eta, lambda_rep, dphi_star)

    pts, dipoles = equatorial_arc_config(N, R, r, eta, dphi_star)
    sol = {"positions": pts.tolist(), "dipoles": dipoles.tolist()}
    chk = check.verify_instance(inst, sol)
    if not chk["valid"]:
        raise RuntimeError(f"Equatorial arc failed check.py on {inst['id']}: {chk}")
    diff = abs(e_analytical - float(chk["energy"]))
    rel_diff = diff / max(1.0, abs(float(chk["energy"])))
    if rel_diff >= 1e-12:
        raise RuntimeError(f"Analytical vs checker mismatch on {inst['id']}: abs={diff}, rel={rel_diff}")

    return {
        "id": inst["id"],
        "dphi_min": dphi_min,
        "dphi_max": dphi_max,
        "dphi_star": dphi_star,
        "pair_spacing": 2.0 * r_out * math.sin(0.5 * dphi_star),
        "E_eq_analytical": e_analytical,
        "E_eq_checker": float(chk["energy"]),
        "abs_diff": diff,
        "rel_diff": rel_diff,
        "min_dist": float(chk["min_dist"]),
        "max_constraint_err": float(chk["max_constraint_err"]),
        "valid": bool(chk["valid"]),
        "solution": sol,
    }


def main():
    parser = argparse.ArgumentParser(description="Compute exact outer-equatorial arc bounds.")
    parser.add_argument("--instances", default=str(Path(_REPO_DIR) / "instances.json"))
    parser.add_argument("--submission-out", default=None, help="Optional path to write equatorial submission JSON")
    args = parser.parse_args()

    suite = json.loads(Path(args.instances).read_text(encoding="utf-8"))
    results = []
    solutions = {}
    for inst in suite["instances"]:
        r = solve_equatorial_bound(inst)
        solutions[inst["id"]] = r.pop("solution")
        results.append(r)

    if args.submission_out:
        Path(args.submission_out).write_text(
            json.dumps({"suite": suite["suite"], "solver": "outer-equatorial-arc", "solutions": solutions}, indent=2)
        )

    print(json.dumps({"suite": suite["suite"], "equatorial_arc_bounds": results}, indent=2))


if __name__ == "__main__":
    main()
