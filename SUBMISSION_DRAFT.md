# `[New problem]` Draft: `torus-anisotropic-dipoles-v1`

Prepared for `OpenRSI-Foundation/physics-commons` following `join.txt` and `.github/ISSUE_TEMPLATE/submit-problem.yml`. Complete all `[TODO: ...]` fields before posting publicly.

- **Field:** Mathematical physics / Soft condensed matter (Packing & dipolar energy minimization on curved surfaces)
- **Statement:**
  For $N$ unit dipoles $\mathbf{p}_i \in \mathbb{R}^3$ ($\|\mathbf{p}_i\|_2 = 1$) constrained to a 2-torus of major radius $R$ and minor radius $r = 1.0$ ($\left|\sqrt{(\sqrt{x_i^2+y_i^2}-R)^2+z_i^2} - r\right| \le 10^{-7}$), with fixed dimensionless normal projection $\mathbf{p}_i \cdot \hat{\mathbf{n}}_i = \eta \in [-1, 1]$ along the local outward surface normal $\hat{\mathbf{n}}_i$ and hard pairwise Euclidean separation $d_{ij} = \|\mathbf{r}_i - \mathbf{r}_j\|_2 \ge d_{\min}$, find configurations minimizing:
  $$E = \sum_{1 \le i < j \le N} \frac{\mathbf{p}_i \cdot \mathbf{p}_j - 3(\mathbf{p}_i \cdot \hat{\mathbf{r}}_{ij})(\mathbf{p}_j \cdot \hat{\mathbf{r}}_{ij})}{d_{ij}^3} + \lambda_{\text{rep}} \sum_{1 \le i < j \le N} \frac{1}{d_{ij}^6}$$
  across the four benchmark tiers in `instances.json`:
  - `easy_n24_ar25_tilt0`: $N=24$, $R/r=2.5$, $\eta=0.0$, $d_{\min}=0.15$, $\lambda_{\text{rep}}=0.0$
  - `med_n32_ar20_tilt0`: $N=32$, $R/r=2.0$, $\eta=0.0$, $d_{\min}=0.12$, $\lambda_{\text{rep}}=0.0$
  - `med_n48_ar18_tilt025`: $N=48$, $R/r=1.8$, $\eta=0.25$, $d_{\min}=0.10$, $\lambda_{\text{rep}}=10^{-4}$
  - `hard_n64_ar15_tilt04`: $N=64$, $R/r=1.5$, $\eta=0.40$, $d_{\min}=0.08$, $\lambda_{\text{rep}}=10^{-4}$
- **Best known result:**
  - Computational benchmark baseline (`solve_baseline.py` / `submission.json`): `3/4` valid (`total_valid_energy = -5678.084521151901`; fails `d_min = 0.08` on `hard_n64_ar15_tilt04` with `min_dist = 0.07935229729016466`).
  - Computational challenger (`solve_challenger.py` / `submission_challenger.json`): `4/4` valid, `total_valid_energy = -24176.3243574905`, `min_dist = 0.08028722186824805`, `max_constraint_err = 6.661338147750939e-16` on `hard_n64_ar15_tilt04`.
  - [TODO: verified source — add published best known analytical/numerical result with source and date]
- **Why it matters:**
  [TODO: verified source — 1–3 sentences with verified literature sources explaining significance for dipolar colloids / Thomson-type problems on non-spherical geometries]
- **How an answer can be checked:**
  Submit a JSON file mapping each instance ID in `instances.json` under `"solutions"` to `{"positions": N x 3, "dipoles": N x 3}` and run `python3 -I check.py instances.json <submission.json>` (or `grade.py`). `check.py` deterministically verifies all geometric, normal-projection, and separation constraints within `tol = 1e-7` and computes exact `energy`.
- **Sources:**
  - [TODO: verified source — list real URLs / arXiv IDs / DOIs opened and checked, including a recent source stating the problem is open]
- **Tools used:**
  Python (`numpy`, `scipy`), Gemini 4 Hydrogen
- **Contributors:**
  `Demetrio Belenky | [TODO: Affiliation or Independent researcher] | [TODO: ORCID (optional)] | radiatus-generis | proposer`
- **Credit consent:**
  - [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
  - [ ] The website may show contributors' names and affiliations.
