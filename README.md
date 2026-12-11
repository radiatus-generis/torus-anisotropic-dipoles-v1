# `torus-anisotropic-dipoles-v1`

Deterministic benchmark suite for constrained dipolar energy minimization on a 2-torus $(R, r)$ with fixed normal projection $\eta$ and hard pairwise Euclidean separation $d_{\min}$.

## Problem Formulation

For $N$ particles at positions $\mathbf{r}_i \in \mathbb{R}^3$ with dipole orientations $\mathbf{p}_i \in \mathbb{R}^3$ (all quantities in dimensionless units with minor radius $r = 1.0$), minimize the pairwise objective:

$$E = \sum_{1 \le i < j \le N} \frac{\mathbf{p}_i \cdot \mathbf{p}_j - 3(\mathbf{p}_i \cdot \hat{\mathbf{r}}_{ij})(\mathbf{p}_j \cdot \hat{\mathbf{r}}_{ij})}{d_{ij}^3} + \lambda_{\text{rep}} \sum_{1 \le i < j \le N} \frac{1}{d_{ij}^6}$$

where $d_{ij} = \|\mathbf{r}_i - \mathbf{r}_j\|_2$ and $\hat{\mathbf{r}}_{ij} = (\mathbf{r}_i - \mathbf{r}_j)/d_{ij}$, subject to (within `tol = 1e-7`):

1. **Torus surface:** $\left|\sqrt{(\sqrt{x_i^2 + y_i^2} - R)^2 + z_i^2} - r\right| \le \text{tol}$
2. **Unit dipole norm:** $\left|\|\mathbf{p}_i\|_2 - 1\right| \le \text{tol}$
3. **Normal projection:** $\left|\mathbf{p}_i \cdot \hat{\mathbf{n}}_i - \eta\right| \le \text{tol}$, where $\hat{\mathbf{n}}_i$ is the local outward unit surface normal and $\eta \in [-1, 1]$ is the dimensionless normal projection component ($\cos$ of the angle from $\hat{\mathbf{n}}_i$, not an angle)
4. **Minimum pairwise separation:** $\min_{i < j} d_{ij} \ge d_{\min} - \text{tol}$

## Instances (`instances.json`)

| Instance ID | $N$ | $R$ | $r$ | $R/r$ | $\eta$ | $d_{\min}$ | $\lambda_{\text{rep}}$ | `tol` |
|---|---|---|---|---|---|---|---|---|
| `easy_n24_ar25_tilt0` | 24 | 2.5 | 1.0 | 2.5 | 0.00 | 0.15 | `0.0` | `1e-7` |
| `med_n32_ar20_tilt0` | 32 | 2.0 | 1.0 | 2.0 | 0.00 | 0.12 | `0.0` | `1e-7` |
| `med_n48_ar18_tilt025` | 48 | 1.8 | 1.0 | 1.8 | 0.25 | 0.10 | `1e-4` | `1e-7` |
| `hard_n64_ar15_tilt04` | 64 | 1.5 | 1.0 | 1.5 | 0.40 | 0.08 | `1e-4` | `1e-7` |

## Submission JSON Schema

```json
{
  "suite": "torus-anisotropic-dipoles-v1",
  "solutions": {
    "<instance_id>": {
      "positions": [[x, y, z], "... (N x 3 floats)"],
      "dipoles": [[px, py, pz], "... (N x 3 floats)"]
    }
  }
}
```

## Contents

- `problem_spec.json`, `instances.json`, `check.py`, `grade.py`
- `solve_baseline.py` (`submission.json`, `benchmark_summary.json`, `grade_baseline.json`)
- `solve_challenger.py` (`submission_challenger.json`, `grade_challenger.json`)
- `SUBMISSION_DRAFT.md`, `requirements.txt`, `LICENSE` (Apache-2.0)

## Verified Results

| Submission | Valid | `total_valid_energy` | `hard_n64_ar15_tilt04` `min_dist` | `hard_n64_ar15_tilt04` `max_constraint_err` |
|---|---|---|---|---|
| Baseline (`submission.json`) | `4/4` | `-10647.346770132748` | `0.08001795204636582` | `5.551115123125783e-16` |
| Challenger (`submission_challenger.json`) | `4/4` | `-24176.3243574905` | `0.08028722186824805` | `6.661338147750939e-16` |

## Reproduction Commands

```bash
pip install -r requirements.txt

# Verify submissions (exits 0 only if all_valid is true)
python3 -I check.py instances.json submission.json
python3 -I check.py instances.json submission_challenger.json

# Grade submissions
python3 -I grade.py --instances instances.json --submission submission.json --spec problem_spec.json --out grade_baseline.json
python3 -I grade.py --instances instances.json --submission submission_challenger.json --spec problem_spec.json --out grade_challenger.json

# Regenerate baseline and challenger solutions
python3 solve_baseline.py --instances instances.json --out submission.json --summary benchmark_summary.json
python3 solve_challenger.py --instances instances.json --out submission_challenger.json
```

## Literature & Sources

- M. J. Bowick, D. R. Nelson, A. Travesset, *Curvature-induced defect unbinding in toroidal geometries*, Phys. Rev. E **69**, 041102 (2004). https://doi.org/10.1103/PhysRevE.69.041102
- L. Giomi, M. J. Bowick, *Defective ground states of toroidal crystals*, Phys. Rev. E **78**, 010601(R) (2008). https://doi.org/10.1103/PhysRevE.78.010601
- P. I. C. Teixeira, J. M. Tavares, M. M. Telo da Gama, *The effect of dipolar forces on the structure and thermodynamics of classical fluids*, J. Phys.: Condens. Matter **12**, R411 (2000). https://doi.org/10.1088/0953-8984/12/33/201
- J. Rojo-González, L. N. Carenza, A. de la Cotte, L. A. Hoffmann, L. Giomi, A. Fernandez-Nieves, *Defect-populated configurations in nematic solid tori and cylinders*, Phys. Rev. Research **6**, L012065 (2024). https://doi.org/10.1103/PhysRevResearch.6.L012065
- No published optimum exists for this constrained model; the reference values above are computational (heuristic multistart), not proven optima.

## AI Workflow & Provenance

- **Human design & problem formulation:** The benchmark specification (`problem_spec.json`, `instances.json`), physical constraints, and deterministic verifier/grader design (`check.py`, `grade.py`) were designed by Demetrio Belenky (`radiatus-generis`).
- **AI-assisted scaffolding & verification:** Solver scaffolding (`solve_baseline.py`, `solve_challenger.py`), baseline separation-margin repair (`SAFETY_MARGIN = 1e-4`), literature DOI verification, and Physics Commons proposal preparation were carried out with AI assistance (`agy` / Gemini 4 Hydrogen, Python `numpy`/`scipy`).
- **Trajectory record:** No autonomous `agy` session log exists on disk for the initial 2026-12-06/2026-12-08 authoring commits (`be935af`, `326b86e`, `8f6ddcb`). The 2026-12-11 verification, baseline fix, and Physics Commons submission workflow is documented in [trajectory/redacted_trajectory.md](trajectory/redacted_trajectory.md) and [trajectory/redacted_trajectory.jsonl](trajectory/redacted_trajectory.jsonl).

## Contributors & Tools

- Contributors:
  `Demetrio Belenky | Independent researcher | radiatus-generis | solver`
- Tools used: Python (`numpy`, `scipy`), `agy` / Gemini 4 Hydrogen
