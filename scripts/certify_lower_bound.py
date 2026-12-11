"""Deterministic Ewald Fourier-positivity lower bound certification for torus-anisotropic-dipoles-v1."""
import argparse
import json
import math
from pathlib import Path
import numpy as np


def screened_pair_min(r: np.ndarray, alpha: float, lambda_rep: float) -> np.ndarray:
    """Lower bound on U_erfc(i,j; alpha) + lambda_rep / r^6 over all unit dipole orientations."""
    ar = alpha * r
    erfc_ar = np.vectorize(math.erfc, otypes=[np.float64])(ar)
    gauss = (2.0 * alpha / math.sqrt(math.pi)) * np.exp(-ar * ar)
    B = erfc_ar / (r ** 3) + gauss / (r ** 2)
    r2C = 3.0 * erfc_ar / (r ** 3) + gauss * (2.0 * alpha * alpha + 3.0 / (r ** 2))
    return np.minimum(B - r2C, -B) + lambda_rep / (r ** 6)


def certify_ewald_lower_bound(inst: dict, n_grid: int = 40000) -> dict:
    N = int(inst["N"])
    R = float(inst["R"])
    r_minor = float(inst["r"])
    tol = float(inst.get("tol", 1e-7))
    d_min_eff = float(inst["min_dist"]) - tol
    lam = float(inst["lambda_rep"])
    d_max = 2.0 * (R + r_minor + tol)

    # Dense grid concentrated near d_min and r_eq plus full span up to d_max
    r_grid = np.unique(np.concatenate([
        np.linspace(d_min_eff, min(1.0, d_max), n_grid // 2),
        np.linspace(d_min_eff, d_max, n_grid // 2),
    ]))

    # Binary search for minimal alpha > 0 with min_pair >= 0
    lo, hi = 1.0, 10.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if float(np.min(screened_pair_min(r_grid, mid, lam))) >= 0.0:
            hi = mid
        else:
            lo = mid
    alpha_cert = hi + 1e-4  # small safety margin above numerical threshold
    min_pair_val = float(np.min(screened_pair_min(r_grid, alpha_cert, lam)))
    assert min_pair_val >= 0.0, f"Pairwise positivity failed: {min_pair_val}"

    u_lower = -N * (2.0 * (alpha_cert ** 3)) / (3.0 * math.sqrt(math.pi))
    return {
        "instance_id": inst["id"],
        "method": "ewald_fourier_positivity",
        "alpha_cert": alpha_cert,
        "d_min_eff": d_min_eff,
        "d_max_shell": d_max,
        "min_screened_pair_plus_rep": min_pair_val,
        "U_lower": u_lower,
    }


def main():
    parser = argparse.ArgumentParser(description="Certify Ewald Fourier-positivity lower bound.")
    parser.add_argument("--instances", default=str(Path(__file__).resolve().parent.parent / "instances.json"))
    parser.add_argument("--instance-id", default="hard_n64_ar15_tilt04")
    args = parser.parse_args()

    suite = json.loads(Path(args.instances).read_text(encoding="utf-8"))
    inst = next(x for x in suite["instances"] if x["id"] == args.instance_id)
    print(json.dumps(certify_ewald_lower_bound(inst), indent=2))


if __name__ == "__main__":
    main()
