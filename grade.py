import argparse
import json
import sys
from pathlib import Path

_SCRIPT_DIR = str(Path(__file__).resolve().parent)
if _SCRIPT_DIR not in sys.path:
    sys.path.insert(0, _SCRIPT_DIR)

import check
from certify_bounds import certify_instance_bounds
from scripts.equatorial_arc_bound import solve_equatorial_bound


def main():
    parser = argparse.ArgumentParser(description="Grade a torus-dipoles submission.json")
    parser.add_argument("--instances", default="instances.json")
    parser.add_argument("--submission", default="submission.json")
    parser.add_argument("--spec", default="problem_spec.json")
    parser.add_argument("--out", default="grade_report.json")
    args = parser.parse_args()

    inst_data = json.loads(Path(args.instances).read_text(encoding="utf-8"))
    sub_data = json.loads(Path(args.submission).read_text(encoding="utf-8"))
    spec_data = json.loads(Path(args.spec).read_text(encoding="utf-8"))

    instances = inst_data["instances"] if isinstance(inst_data, dict) and "instances" in inst_data else inst_data
    sub_map = sub_data.get("solutions", sub_data.get("instances", sub_data)) if isinstance(sub_data, dict) else {}
    if not isinstance(sub_map, dict):
        sub_map = {}

    per_instance = {}
    valid_count = 0
    total_energy = 0.0

    for inst in instances:
        iid = inst["id"]
        sol = sub_map.get(iid)
        if sol is None:
            per_instance[iid] = {"valid": False, "reason": "missing solution"}
            continue
        res = check.verify_instance(inst, sol)
        per_instance[iid] = res
        if res.get("valid"):
            valid_count += 1
            total_energy += float(res.get("energy", 0.0))

    target_cfg = spec_data.get("primary_target", {})
    target_id = target_cfg.get("instance_id", "hard_n64_ar15_tilt04")
    target_inst = next(x for x in instances if x["id"] == target_id)
    target_res = per_instance.get(target_id, {})

    eq_info = solve_equatorial_bound(target_inst)
    lb_info = certify_instance_bounds(target_inst)
    e_eq = float(eq_info["E_eq_checker"])
    u_lower = float(lb_info["feasible_set_F_delta"]["U_lower_cert"])
    u_lower_strict = float(lb_info["strict_continuum"]["U_lower_cert"])
    u_target_next = target_cfg.get("certified_energy_target")
    eps_gap = float(target_cfg.get("max_relative_gap", 1.15))
    min_qz = float(target_cfg.get("min_Q_z", 0.1))

    target_valid = bool(target_res.get("valid"))
    u_upper = float(target_res["energy"]) if target_valid and target_res.get("energy") is not None else None
    diag = target_res.get("diagnostics", {}) if target_valid else {}
    p_phi = diag.get("P_phi")
    p_theta = diag.get("P_theta")
    q_z = diag.get("Q_z")

    beats_eq = (u_upper is not None) and (u_upper < e_eq)
    rel_gap = ((u_upper - u_lower) / abs(u_upper)) if (u_upper is not None and abs(u_upper) > 0.0) else None
    gap_ok = (rel_gap is not None) and (rel_gap <= eps_gap)
    qz_ok = (q_z is not None) and (float(q_z) >= min_qz)

    target_passed = bool(target_valid and beats_eq and gap_ok and qz_ok)
    all_valid = valid_count == len(instances)

    report = {
        "problem_id": spec_data["problem_id"],
        "valid_count": valid_count,
        "total_count": len(instances),
        "all_valid": all_valid,
        "total_valid_energy": total_energy,
        "primary_target": {
            "instance_id": target_id,
            "target_valid": target_valid,
            "U_upper": u_upper,
            "U_lower": u_lower,
            "U_lower_strict": u_lower_strict,
            "certified_energy_target": u_target_next,
            "equatorial_arc_ceiling": e_eq,
            "relative_gap": rel_gap,
            "max_relative_gap": eps_gap,
            "beats_equatorial_arc": beats_eq,
            "gap_certified": gap_ok,
            "orientational_invariants": {
                "P_phi": p_phi,
                "P_theta": p_theta,
                "Q_z": q_z,
            },
            "non_equatorial_Q_z_ok": qz_ok,
            "target_passed": target_passed,
        },
        "instances": per_instance,
    }
    Path(args.out).write_text(json.dumps(report, indent=2, allow_nan=False))
    print(json.dumps(report, indent=2, allow_nan=False))
    sys.exit(0 if (all_valid and target_passed) else 1)


if __name__ == "__main__":
    main()
