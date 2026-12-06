# Benchmark Candidate: `torus-anisotropic-dipoles-v1`

## Summary
Minimizes pairwise dipolar interaction energy for $N$ unit dipoles on a torus $(R, r)$ with tilt angle $\eta$ along the local surface normal and hard minimum distance $d_{\min}$.

## Tiers (`instances.json`)
- `easy_n24_ar25_tilt0`: $N=24$, $R/r=2.5$, $\eta=0.0$, $d_{\min}=0.15$
- `med_n32_ar20_tilt0`: $N=32$, $R/r=2.0$, $\eta=0.0$, $d_{\min}=0.12$
- `med_n48_ar18_tilt025`: $N=48$, $R/r=1.8$, $\eta=0.25$, $d_{\min}=0.10$
- `hard_n64_ar15_tilt04`: $N=64$, $R/r=1.5$, $\eta=0.40$, $d_{\min}=0.08$

## Verified Results
- `solve_challenger.py` (`4/4` valid at strict `min_dist = 0.08` on `hard_n64_ar15_tilt04`): `min_dist = 0.08010362520457072`, `max_constraint_err = 5.551115123125783e-16`, total valid energy `-23264.35907551404`.

## References & Attribution
- Author: Demetrio Belenky (`radiatus-generis`).
- AI Collaborator: Gemini 4 Hydrogen
