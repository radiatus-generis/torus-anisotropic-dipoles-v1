# `torus-anisotropic-dipoles-v1`

Deterministic benchmark suite for constrained dipolar energy minimization on a 2-torus $(R, r)$ with fixed conical normal projection $\eta$, soft-core repulsion $\lambda_{\text{rep}}$, and hard pairwise Euclidean separation $d_{\min}$.

## Problem Formulation & Tolerance-Based Feasible Set $\mathcal{F}_\delta$

For $N$ particles at positions $\mathbf{x}_i = (x_i, y_i, z_i) \in \mathbb{R}^3$ with dipole orientations $\mathbf{p}_i \in \mathbb{R}^3$ (dimensionless units, minor radius $r = 1.0$), minimize the pairwise energy:

$$E(\mathbf{x}, \mathbf{p}) = \sum_{1 \le i < j \le N} \left[\frac{\mathbf{p}_i \cdot \mathbf{p}_j - 3(\mathbf{p}_i \cdot \hat{\mathbf{r}}_{ij})(\mathbf{p}_j \cdot \hat{\mathbf{r}}_{ij})}{d_{ij}^3} + \frac{\lambda_{\text{rep}}}{d_{ij}^6}\right]$$

where $d_{ij} = \|\mathbf{x}_i - \mathbf{x}_j\|_2$ and $\hat{\mathbf{r}}_{ij} = (\mathbf{x}_i - \mathbf{x}_j)/d_{ij}$.

The feasible set $\mathcal{F}_\delta$ is explicitly **tolerance-based** with fixed numerical tolerances $\delta_{\text{surf}} = \delta_{\text{norm}} = \delta_{\text{tilt}} = \delta_{\text{sep}} = 10^{-7}$ (matching `check.py` verbatim). Across the entire admissible off-surface tubular shell

$$\mathcal{T}_{\delta_{\text{surf}}} = \left\{\mathbf{x} \in \mathbb{R}^3 : \left|\|\mathbf{x} - \mathbf{c}(\mathbf{x})\|_2 - r\right| \le \delta_{\text{surf}}\right\},$$

the unique $C^\infty$ centerline projection $\mathbf{c}(\mathbf{x})$ and outward unit tubular normal $\hat{\mathbf{n}}(\mathbf{x})$ are defined by:

$$\mathbf{c}(\mathbf{x}) = \frac{R}{\sqrt{x^2 + y^2}}(x, y, 0), \qquad \hat{\mathbf{n}}(\mathbf{x}) = \frac{\mathbf{x} - \mathbf{c}(\mathbf{x})}{\|\mathbf{x} - \mathbf{c}(\mathbf{x})\|_2}.$$

Because every instance satisfies $R > r + \delta_{\text{surf}}$, we have $\sqrt{x^2 + y^2} \ge R - r - \delta_{\text{surf}} > 0$ throughout $\mathcal{T}_{\delta_{\text{surf}}}$, so $\mathbf{c}(\mathbf{x})$ and $\hat{\mathbf{n}}(\mathbf{x})$ are smooth and unambiguous everywhere in the band. The local orthonormal frame is completed by the unit toroidal and poloidal tangents:

$$\hat{\boldsymbol{\phi}}(\mathbf{x}) = \frac{(-y, x, 0)}{\sqrt{x^2 + y^2}}, \qquad \hat{\boldsymbol{\theta}}(\mathbf{x}) = \hat{\mathbf{n}}(\mathbf{x}) \times \hat{\boldsymbol{\phi}}(\mathbf{x}).$$

A configuration $(\mathbf{x}, \mathbf{p}) \in \mathcal{F}_\delta$ must satisfy:
1. **Tubular shell:** $\left|\|\mathbf{x}_i - \mathbf{c}(\mathbf{x}_i)\|_2 - r\right| \le \delta_{\text{surf}}$
2. **Unit dipole norm:** $\left|\|\mathbf{p}_i\|_2 - 1\right| \le \delta_{\text{norm}}$
3. **Conical normal projection:** $\left|\mathbf{p}_i \cdot \hat{\mathbf{n}}(\mathbf{x}_i) - \eta\right| \le \delta_{\text{tilt}}$ (enforced against $\hat{\mathbf{n}}(\mathbf{x}_i)$ throughout $\mathcal{T}_{\delta_{\text{surf}}}$, where $\eta \in [-1, 1]$ is the cosine of the cone angle from $\hat{\mathbf{n}}$)
4. **Hard pairwise separation:** $\min_{1 \le i < j \le N} d_{ij} \ge d_{\min} - \delta_{\text{sep}}$

## Instances (`instances.json`)

The primary benchmark target is **`hard_n64_ar15_tilt04`** ($N = 64, R/r = 1.5, \eta = 0.40, d_{\min} = 0.08, \lambda_{\text{rep}} = 0.05$). With $\lambda_{\text{rep}} = 0.05$, the head-to-tail pair equilibrium sits at $r_{\text{eq}} \approx 0.39$, forcing a genuinely 2D curvature-frustrated ground state rather than a 1D equatorial chain at $d_{\min}$. The remaining three instances serve as auxiliary diagnostic/validation cases in the same soft-core regime.

| Instance ID | Role | $N$ | $R$ | $r$ | $\eta$ | $d_{\min}$ | $\lambda_{\text{rep}}$ | `tol` |
|---|---|---|---|---|---|---|---|---|
| `easy_n24_ar25_tilt0` | Auxiliary | 24 | 2.5 | 1.0 | 0.00 | 0.15 | `0.05` | `1e-7` |
| `med_n32_ar20_tilt0` | Auxiliary | 32 | 2.0 | 1.0 | 0.00 | 0.12 | `0.05` | `1e-7` |
| `med_n48_ar18_tilt025` | Auxiliary | 48 | 1.8 | 1.0 | 0.25 | 0.10 | `0.05` | `1e-7` |
| `hard_n64_ar15_tilt04` | **Primary Target** | 64 | 1.5 | 1.0 | 0.40 | 0.08 | `0.05` | `1e-7` |

## Primary Target (`hard_n64_ar15_tilt04`): Certified Bounds & Orientational Invariants

1. **Outer-Equatorial Arc Ceiling (`scripts/equatorial_arc_bound.py`):**
   An $\eta$-tilted outer-equatorial arc ($\theta_i = 0$, $\phi_k = k\,\Delta\phi$, $\mathbf{p}_k = \sqrt{1-\eta^2}\hat{\boldsymbol{\phi}}_k + \eta\hat{\mathbf{n}}_k$) is feasible under `check.py` for all 4 instances (`abs_diff < 1e-11`, `rel_diff < 1e-15`):
   - `easy_n24_ar25_tilt0`: $E_{\text{eq}}^* = -632.4411899632238$ ($\Delta\phi^* = 0.10010761$)
   - `med_n32_ar20_tilt0`: $E_{\text{eq}}^* = -858.2117192076097$ ($\Delta\phi^* = 0.11667924$)
   - `med_n48_ar18_tilt025`: $E_{\text{eq}}^* = -1110.036860736499$ ($\Delta\phi^* = 0.13089969$)
   - `hard_n64_ar15_tilt04`: $E_{\text{eq}}^* = +7034.021597989158$ ($\Delta\phi^* = 0.09817477$)

2. **Certified Energy Bounds & Gap Target (`scripts/certify_lower_bound.py`, `grade.py`):**
   - **Certified Lower Bound ($U_{\text{lower}} \le E^*$):** By Ewald Gaussian-dipole Fourier positivity ($U_{\text{dd}} = U_{\text{erf}}(\alpha) + U_{\text{erfc}}(\alpha)$ with $\sum_{i<j} U_{\text{erf}}(i,j;\alpha) \ge -N \frac{2\alpha^3}{3\sqrt{\pi}}$ and $\min_{r \ge d_{\min}-\delta_{\text{sep}}} [U_{\text{erfc}}(r;\alpha) + \lambda_{\text{rep}}/r^6] \ge 0$ at $\alpha_{\text{cert}} = 4.40411917543204$), every feasible configuration in $\mathcal{F}_\delta$ satisfies:
     $$U_{\text{lower}} = -2056.321261545878 \le E^*(\text{hard\_n64\_ar15\_tilt04}).$$
   - **Challenger Upper Bound ($U_{\text{upper}}$):** `submission_challenger.json` achieves $U_{\text{upper}} = -972.1775026348291$ (`min_dist = 0.3785506677648195`, `max_constraint_err = 1.998e-15`), beating the outer-equatorial arc ceiling by $8006.20$ units and closing the relative duality gap to:
     $$\frac{U_{\text{upper}} - U_{\text{lower}}}{|U_{\text{upper}}|} = 1.1151705897048274 \le \varepsilon_{\text{gap}} = 1.15.$$
   - **Target Criterion:** A valid submission must pass all 4 instances in `check.py`, beat the equatorial arc ceiling ($U_{\text{upper}} < E_{\text{eq}}^*$), achieve relative gap $\le 1.15$ against the certified lower bound (or improve either $U_{\text{upper}}$ or $U_{\text{lower}}$ to tighten the gap), and satisfy $Q_z \ge 0.1$.

3. **Required Orientational Structure Invariants:**
   `check.py` and `grade.py` deterministically compute and report on `hard_n64_ar15_tilt04`:
   - Toroidal polarization: $P_\phi = \frac{1}{N}\sum_{i=1}^N \mathbf{p}_i \cdot \hat{\boldsymbol{\phi}}(\mathbf{x}_i)$
   - Poloidal polarization: $P_\theta = \frac{1}{N}\sum_{i=1}^N \mathbf{p}_i \cdot \hat{\boldsymbol{\theta}}(\mathbf{x}_i)$
   - Out-of-equator tilt order: $Q_z = \frac{1}{N}\sum_{i=1}^N (\mathbf{p}_i \cdot \hat{\mathbf{z}})^2$ (identically $0$ for equatorial arcs; challenger achieves $P_\phi = -0.08770492$, $P_\theta = 0.24610576$, $Q_z = 0.32436798 \ge 0.1$).

## Verified Results

| Submission | Valid | `hard_n64` $U_{\text{upper}}$ | Relative Gap ($\le 1.15$) | `hard_n64` $(P_\phi, P_\theta, Q_z)$ | `target_passed` |
|---|---|---|---|---|---|
| Equatorial Arc (`scripts/equatorial_arc_bound.py`) | `4/4` | `+7034.021597989158` | `1.2923` | `(0.9165, 0.0000, 0.0000)` | `false` |
| Baseline (`submission.json`) | `4/4` | `-632.4733394093154` | `2.2512` | `(-0.1024, -0.0881, 0.2947)` | `false` |
| Challenger (`submission_challenger.json`) | `4/4` | `-972.1775026348291` | `1.1152` | `(-0.0877, 0.2461, 0.3244)` | **`true`** |

## Contents

- `problem_spec.json`, `instances.json`, `check.py`, `grade.py`
- `scripts/equatorial_arc_bound.py`, `scripts/certify_lower_bound.py`
- `solve_baseline.py` (`submission.json`, `benchmark_summary.json`, `grade_baseline.json`)
- `solve_challenger.py` (`submission_challenger.json`, `grade_challenger.json`)
- `SUBMISSION_DRAFT.md`, `requirements.txt`, `LICENSE` (Apache-2.0)
- `trajectory/redacted_trajectory.md`, `trajectory/redacted_trajectory.jsonl`

## Reproduction Commands

```bash
pip install -r requirements.txt

# Verify outer-equatorial arc bounds & Ewald lower bound
python3 scripts/equatorial_arc_bound.py
python3 scripts/certify_lower_bound.py

# Verify submissions (exits 0 only if all_valid is true)
python3 -I check.py instances.json submission.json
python3 -I check.py instances.json submission_challenger.json

# Grade submissions (exits 0 only if all_valid && target_passed)
python3 -I grade.py --instances instances.json --submission submission_challenger.json --spec problem_spec.json --out grade_challenger.json

# Regenerate challenger solutions
python3 solve_challenger.py --instances instances.json --out submission_challenger.json
```

## Literature & Sources

- M. J. Bowick, D. R. Nelson, A. Travesset, *Curvature-induced defect unbinding in toroidal geometries*, Phys. Rev. E **69**, 041102 (2004). https://doi.org/10.1103/PhysRevE.69.041102
- L. Giomi, M. J. Bowick, *Defective ground states of toroidal crystals*, Phys. Rev. E **78**, 010601(R) (2008). https://doi.org/10.1103/PhysRevE.78.010601
- P. I. C. Teixeira, J. M. Tavares, M. M. Telo da Gama, *The effect of dipolar forces on the structure and thermodynamics of classical fluids*, J. Phys.: Condens. Matter **12**, R411 (2000). https://doi.org/10.1088/0953-8984/12/33/201
- J. Rojo-González, L. N. Carenza, A. de la Cotte, L. A. Hoffmann, L. Giomi, A. Fernandez-Nieves, *Defect-populated configurations in nematic solid tori and cylinders*, Phys. Rev. Research **6**, L012065 (2024). https://doi.org/10.1103/PhysRevResearch.6.L012065
- No published exact optimum exists for this constrained model; the certified interval $[-2056.321261545878,\; -972.1775026348291]$ establishes rigorous bounds for `hard_n64_ar15_tilt04`.

## AI Workflow & Provenance

- **Human design & problem formulation:** The benchmark specification (`problem_spec.json`, `instances.json`), physical constraints, and deterministic verifier/grader design (`check.py`, `grade.py`) were designed by Demetrio Belenky (`radiatus-generis`).
- **AI-assisted scaffolding & verification:** Solver scaffolding (`solve_baseline.py`, `solve_challenger.py`), analytical equatorial-arc and Ewald lower-bound certification scripts (`scripts/equatorial_arc_bound.py`, `scripts/certify_lower_bound.py`), literature DOI verification, and Physics Commons proposal preparation were carried out with AI assistance (`agy` / Gemini 4 Hydrogen, Python `numpy`/`scipy`).
- **Trajectory record:** No autonomous `agy` session log exists on disk for the initial 2026-12-06/2026-12-08 authoring commits (`be935af`, `326b86e`, `8f6ddcb`). The 2026-12-11 verification, baseline fix, and Physics Commons submission workflow is documented in [trajectory/redacted_trajectory.md](trajectory/redacted_trajectory.md) and [trajectory/redacted_trajectory.jsonl](trajectory/redacted_trajectory.jsonl).

## Contributors & Tools

- Contributors:
  `Demetrio Belenky | Independent researcher | radiatus-generis | solver`
- Tools used: Python (`numpy`, `scipy`), `agy` / Gemini 4 Hydrogen
