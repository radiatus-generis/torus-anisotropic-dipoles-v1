"""Rigorous continuum-certified lower bound verification using interval arithmetic (mpmath.iv).

Certifies a guaranteed lower bound U_lower_cert on the dipolar + soft-core energy over:
1. The strict continuum domain: r >= d_min and ||m_i||_2 <= 1.
2. The tolerance-based feasible set F_delta: r >= d_min - delta_sep and ||m_i||_2 <= 1 + delta_norm.

Uses the exact R^3 continuous-Fourier Ewald Gaussian-dipole decomposition:
    sum_{i<j} U_erf(i, j; alpha) >= -(2 * alpha^3 / (3 * sqrt(pi))) * sum_i ||m_i||_2^2
with zero periodic-image remainder (Delta_per = 0), together with adaptive mpmath.iv
interval bisection on [r_min, d_max] and a rigorous analytic tail bound on [d_max, inf)
to certify that U_erfc(i, j; alpha) + lambda_rep / r^6 >= 0 for all allowed separations
and dipole norms.
"""
import argparse
import json
import math
from pathlib import Path
from mpmath import iv, mp


def _iv_erfc(x_iv):
    """Rigorous interval enclosure of erfc(x) on real positive interval x_iv = [a, b].

    Uses monotonicity of erfc on [0, inf) with mp.dps = 40 and outward safety margin 1e-32.
    """
    mp.dps = 40
    a_mp = mp.mpf(x_iv.a)
    b_mp = mp.mpf(x_iv.b)
    margin = mp.mpf("1e-32")
    lo = mp.erfc(b_mp) - margin
    hi = mp.erfc(a_mp) + margin
    if lo < 0:
        lo = mp.mpf(0)
    return iv.mpf([lo, hi])


def _iv_min_pair_plus_rep(r_iv, alpha_iv, lam_iv, m_max_iv):
    """Interval enclosure of lambda_min(r; alpha) * M^2 + lambda_rep / r^6."""
    ar = alpha_iv * r_iv
    erfc_ar = _iv_erfc(ar)
    inv_sqrt_pi = iv.mpf(1) / iv.sqrt(iv.pi)
    gauss = iv.mpf(2) * alpha_iv * inv_sqrt_pi * iv.exp(-(ar * ar))

    r2 = r_iv * r_iv
    r3 = r2 * r_iv
    r6 = r3 * r3

    # lambda_min(r; alpha) = B(r) - r^2 C(r) = -2*erfc(ar)/r^3 - (4*alpha/sqrt(pi))*exp(-ar^2)*(alpha^2 + 1/r^2)
    lambda_min = (
        -iv.mpf(2) * erfc_ar / r3
        - iv.mpf(2) * gauss * (alpha_iv * alpha_iv + iv.mpf(1) / r2)
    )
    return lambda_min * (m_max_iv * m_max_iv) + lam_iv / r6


def _iv_tail_bound(d_max_iv, alpha_iv, lam_iv, m_max_iv):
    """Rigorous lower bound on r^6 * (lambda_min(r; alpha)*M^2 + lambda_rep/r^6) for all r >= d_max.

    Uses erfc(x) <= exp(-x^2)/(sqrt(pi)*x) for x > 0 and monotonicity of r^k * exp(-alpha^2 * r^2)
    when alpha^2 * r^2 >= k/2.
    """
    x_min = alpha_iv * d_max_iv
    # Ensure alpha^2 * d_max^2 >= 3 so r^6 * exp(-alpha^2 * r^2) is strictly decreasing on [d_max, inf).
    assert float(x_min.a) ** 2 >= 3.0, "d_max * alpha too small for monotonic tail bound"
    inv_sqrt_pi = iv.mpf(1) / iv.sqrt(iv.pi)
    exp_term = iv.exp(-(x_min * x_min))
    d2 = d_max_iv * d_max_iv
    d6 = d2 * d2 * d2
    # |lambda_min(r)| * r^6 <= (2/(sqrt(pi)*alpha)) * r^2 * exp(-alpha^2 r^2)
    #                          + (4*alpha/sqrt(pi)) * (alpha^2 * r^6 + r^4) * exp(-alpha^2 r^2)
    # All terms r^k * exp(-alpha^2 r^2) for k in {2, 4, 6} are decreasing on [d_max, inf).
    d4 = d2 * d2
    bound_r6_abs_lmin = inv_sqrt_pi * exp_term * (
        (iv.mpf(2) / alpha_iv) * d2
        + iv.mpf(4) * alpha_iv * (alpha_iv * alpha_iv * d6 + d4)
    )
    return lam_iv - (m_max_iv * m_max_iv) * bound_r6_abs_lmin


def certify_continuum_interval(
    r_min: float,
    d_max: float,
    lam: float,
    m_max: float,
    alpha: float,
    max_subdivisions: int = 4000,
) -> tuple[bool, float, int]:
    """Certify via adaptive mpmath.iv bisection that f(r; alpha, m_max) >= 0 on [r_min, inf)."""
    iv.dps = 30
    mp.dps = 40
    alpha_iv = iv.mpf(str(alpha))
    lam_iv = iv.mpf(str(lam))
    m_max_iv = iv.mpf(str(m_max))
    d_max_iv = iv.mpf(str(d_max))

    # 1. Check tail [d_max, inf)
    tail_r6 = _iv_tail_bound(d_max_iv, alpha_iv, lam_iv, m_max_iv)
    if float(tail_r6.a) < 0.0:
        return False, float(tail_r6.a), 0

    # 2. Adaptive bisection on [r_min, d_max]
    stack = [(iv.mpf(str(r_min)).a, d_max_iv.b)]
    min_lo = float("inf")
    evals = 0

    while stack:
        a, b = stack.pop()
        r_box = iv.mpf([a, b])
        val = _iv_min_pair_plus_rep(r_box, alpha_iv, lam_iv, m_max_iv)
        evals += 1
        lo = float(val.a)
        hi = float(val.b)

        if lo >= 0.0:
            if lo < min_lo:
                min_lo = lo
            continue
        if hi < 0.0:
            return False, lo, evals
        if evals >= max_subdivisions or (b - a) <= iv.mpf("1e-30"):
            return False, lo, evals

        mid = (a + b) / iv.mpf(2)
        stack.append((mid, b))
        stack.append((a, mid))

    return True, min_lo, evals


def _float_approx_alpha(r_min: float, d_max: float, lam: float, m_max: float) -> float:
    """Fast float64 estimate of minimal alpha so we can bracket the iv search tightly."""
    import numpy as np
    r_grid = np.unique(np.concatenate([
        np.linspace(r_min, min(1.0, d_max), 5000),
        np.linspace(r_min, d_max, 5000),
    ]))
    inv_sqrt_pi = 1.0 / math.sqrt(math.pi)
    lo, hi = 1.0, 10.0
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        ar = mid * r_grid
        erfc_ar = np.fromiter((math.erfc(float(x)) for x in ar), dtype=np.float64, count=len(ar))
        gauss = 2.0 * mid * inv_sqrt_pi * np.exp(-ar * ar)
        lmin = -2.0 * erfc_ar / (r_grid ** 3) - 2.0 * gauss * (mid * mid + 1.0 / (r_grid ** 2))
        val = lmin * (m_max * m_max) + lam / (r_grid ** 6)
        if float(np.min(val)) >= 0.0:
            hi = mid
        else:
            lo = mid
    return hi


def find_certified_alpha(
    r_min: float,
    d_max: float,
    lam: float,
    m_max: float,
    margin: float = 1e-5,
) -> tuple[float, float, int]:
    """Find a tight alpha certified by mpmath.iv over [r_min, inf) in ~1 pass."""
    alpha_est = _float_approx_alpha(r_min, d_max, lam, m_max)
    step = margin
    for _ in range(10):
        candidate = alpha_est + step
        ok, min_lo, evals = certify_continuum_interval(r_min, d_max, lam, m_max, candidate)
        if ok:
            return candidate, min_lo, evals
        step *= 2.0
    raise RuntimeError("Failed to certify alpha with mpmath.iv")


def certify_instance_bounds(inst: dict, u_upper: float | None = None) -> dict:
    """Compute continuum-certified lower bounds for both strict and tol-relaxed domains."""
    iv.dps = 50
    mp.dps = 50
    N = int(inst["N"])
    R = float(inst["R"])
    r_minor = float(inst["r"])
    tol = float(inst.get("tol", 1e-7))
    d_min = float(inst["min_dist"])
    lam = float(inst["lambda_rep"])

    d_min_eff = d_min - tol
    d_max_strict = 2.0 * (R + r_minor)
    d_max_tol = 2.0 * (R + r_minor + tol)
    m_max_strict = 1.0
    m_max_tol = 1.0 + tol

    alpha_strict, min_pair_strict, evals_strict = find_certified_alpha(
        d_min, d_max_strict, lam, m_max_strict
    )
    alpha_tol, min_pair_tol, evals_tol = find_certified_alpha(
        d_min_eff, d_max_tol, lam, m_max_tol
    )

    def _ewald_lb_iv(alpha_val: float, m_val: float) -> tuple[float, float]:
        a_iv = iv.mpf(str(alpha_val))
        m_iv = iv.mpf(str(m_val))
        n_iv = iv.mpf(N)
        lb_iv = -n_iv * (m_iv * m_iv) * (iv.mpf(2) * a_iv * a_iv * a_iv) / (iv.mpf(3) * iv.sqrt(iv.pi))
        # Outward-rounded float64 lower bound (lb_iv.a) and upper enclosure (lb_iv.b)
        return float(lb_iv.a), float(lb_iv.b)

    u_lb_strict_lo, u_lb_strict_hi = _ewald_lb_iv(alpha_strict, m_max_strict)
    u_lb_tol_lo, u_lb_tol_hi = _ewald_lb_iv(alpha_tol, m_max_tol)

    out = {
        "instance_id": inst["id"],
        "method": "mpmath_iv_continuum_ewald_fourier_positivity",
        "periodic_ewald_remainder_bound": 0.0,
        "strict_continuum": {
            "domain": {"r_min": d_min, "r_max": "inf", "m_norm_max": m_max_strict},
            "alpha_cert": alpha_strict,
            "interval_subdivisions": evals_strict,
            "min_pair_lower_enclosure": min_pair_strict,
            "U_lower_cert": u_lb_strict_lo,
            "U_lower_cert_interval": [u_lb_strict_lo, u_lb_strict_hi],
        },
        "feasible_set_F_delta": {
            "domain": {"r_min": d_min_eff, "r_max": "inf", "m_norm_max": m_max_tol},
            "alpha_cert": alpha_tol,
            "interval_subdivisions": evals_tol,
            "min_pair_lower_enclosure": min_pair_tol,
            "U_lower_cert": u_lb_tol_lo,
            "U_lower_cert_interval": [u_lb_tol_lo, u_lb_tol_hi],
        },
    }

    if u_upper is not None:
        gap_strict = (u_upper - u_lb_strict_lo) / abs(u_upper)
        gap_tol = (u_upper - u_lb_tol_lo) / abs(u_upper)
        out["U_upper"] = u_upper
        out["certified_relative_gap_strict"] = gap_strict
        out["certified_relative_gap_F_delta"] = gap_tol

    return out


def main():
    parser = argparse.ArgumentParser(
        description="Continuum-certified lower bound verification using mpmath.iv."
    )
    parser.add_argument("--instances", default="instances.json")
    parser.add_argument("--submission", default="submission_challenger.json")
    parser.add_argument("--instance-id", default="hard_n64_ar15_tilt04")
    args = parser.parse_args()

    suite = json.loads(Path(args.instances).read_text(encoding="utf-8"))
    inst = next(x for x in suite["instances"] if x["id"] == args.instance_id)

    u_upper = None
    sub_path = Path(args.submission)
    if sub_path.exists():
        import check
        sub = json.loads(sub_path.read_text(encoding="utf-8"))
        sol = sub.get("solutions", {}).get(args.instance_id)
        if sol is not None:
            chk = check.verify_instance(inst, sol)
            if chk.get("valid"):
                u_upper = float(chk["energy"])

    report = certify_instance_bounds(inst, u_upper=u_upper)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
