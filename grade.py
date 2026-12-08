import argparse
import json
import sys
from pathlib import Path

_SCRIPT_DIR = str(Path(__file__).resolve().parent)
if _SCRIPT_DIR not in sys.path:
    sys.path.insert(0, _SCRIPT_DIR)

import check


def main():
    parser = argparse.ArgumentParser(description="Grade a torus-dipoles submission.json")
    parser.add_argument("--instances", default="instances.json")
    parser.add_argument("--submission", default="submission.json")
    parser.add_argument("--spec", default="problem_spec.json")
    parser.add_argument("--out", default="grade_report.json")
    args = parser.parse_args()

    inst_data = json.loads(Path(args.instances).read_text())
    sub_data = json.loads(Path(args.submission).read_text())
    spec_data = json.loads(Path(args.spec).read_text())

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

    report = {
        "problem_id": spec_data["problem_id"],
        "valid_count": valid_count,
        "total_count": len(instances),
        "all_valid": valid_count == len(instances),
        "total_valid_energy": total_energy,
        "instances": per_instance,
    }
    Path(args.out).write_text(json.dumps(report, indent=2, allow_nan=False))
    print(json.dumps(report, indent=2, allow_nan=False))
    sys.exit(0 if report["all_valid"] else 1)


if __name__ == "__main__":
    main()
