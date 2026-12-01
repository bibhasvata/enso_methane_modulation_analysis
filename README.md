# enso_modulation_of_methane_analysis.py (EMMA)

2box inversion script for simultaneous optimisation of emissions-lifetime-isotopes-KIE. This is the baseline version of the time-varying two-step inversion; the ENSO manuscript version is a corrected refinement of this script.

COMPLETE TWO-BOX CH4 INVERSION WITH TIME-VARYING EMISSIONS AND ISOTOPES

This script implements a full atmospheric CH4 inversion that optimizes:
- Time-varying emissions E(t) for 5 sources × 2 hemispheres (45 years, 1980-2024)
- Time-varying isotopic signatures δ¹³C(t), δD(t) for each source × hemisphere
- Time-varying sink perturbations for OH, stratosphere, and soil (percent anomalies)

State vector per year t:
  x(t) = [E_wet_sh(t), E_wet_nh(t), E_agri_sh(t), E_agri_nh(t), ...,
          δ¹³C_wet_sh(t), δ¹³C_wet_nh(t), ..., δD_wet_sh(t), δD_wet_nh(t), ...,
          sink_OH_sh(t), sink_OH_nh(t), sink_strat_sh(t), ..., sink_soil_nh(t)]

Total state vector: 45 years × (10 emissions + 10 δ¹³C + 10 δD + 6 sinks) = 45 × 36

Cost function: J(x) = (y - F(x))ᵀ S_y⁻¹ (y - F(x)) + (x - x_a)ᵀ S_a⁻¹ (x - x_a) + λ ‖D(x − x_a)‖²

TWO-STEP APPROACH:
  Step 1: Optimize emissions + sinks only with CH4 observations (3 iterations, tight isotope constraints)
  Step 2: Optimize isotopes with full multi-tracer data (up to 5 iterations, tight CH4 constraints)

## Smoothing Methodology

With 45 years of emissions and only sparse observations, the inversion is under-determined: many spiky, physically implausible solutions fit the data equally well. The smoothing constraint prefers solutions where parameters change gradually over time.

### The difference operator D

`build_smoothness_matrix` constructs a matrix D that computes year-to-year differences of the state vector:
- Order 1 (used here, `smoothness_order = 1`): x[year+1] − x[year], penalising jumps between consecutive years.
- Order 2 (available): x[year−1] − 2×x[year] + x[year+1], the discrete second derivative, penalising curvature as well as jumps.

D is built separately for emissions (indices 0-9 per year), δ¹³C (10-19), δD (20-29), and sinks (30-35).

### The smoothness cost term

Smoothness is a separate penalty added to the cost function (the older approach of encoding it as off-diagonal correlations in the prior covariance survives only in the unused `construct_temporal_prior_covariance`):

  J_smooth = Σ_k λ_k × ‖ D_k (x − x_prior) / σ_k ‖²

with x − x_prior the departure from the prior (so prior spikiness is not penalised), σ_k the scale factors that make each term dimensionless, and λ_k the group weights:
- Emissions: λ = 10, δ¹³C: λ = 0.1, δD: λ = 0.01, sinks: λ = 1.0

The gradient ∂J_smooth/∂x = 2λ Dᵀ (D(x − x_prior)) / σ² is computed analytically in `compute_smoothness_penalty` and added to the Gauss-Newton gradient; the Hessian contribution 2λ DᵀD is added to the left-hand side of the normal equations.

## Differences from the ENSO manuscript version

The ENSO version keeps the science identical but fixes three numerical issues in this baseline:

1. Hessian σ² scaling. Here the σ normalisation of the smoothness penalty is computed inline inside `compute_smoothness_penalty` (the emission scale is derived locally as `prior_emission_error × mean positive prior emission`), and the Hessian added to the normal equations is 2λ DᵀD without dividing by σ², while the gradient does divide by σ. The cost, gradient, and Hessian therefore disagree about the strength of the smoothness constraint, and the emission update step is shortened by σ² (about 385 at the baseline prior-emission error). The ENSO version factors the scales into `get_smoothness_scales` and `smoothness_hessian` so all three terms share the same σ.
2. Step 1 line search. Here Step 1 accepts the full Gauss-Newton step unconditionally. The ENSO version adds a backtracking line search to Step 1 as well.
3. Step 2 line search fallback. Here the for/else construct accepts the last (most-halved) trial step even when no trial reduced the cost, so the cost can increase within an iteration. The ENSO version rejects the step outright when the line search fails, guaranteeing monotone cost descent.

Diagnostics, plotting, and outputs are otherwise the same in both versions.

## Inputs

Paths are hard-coded to the author's working directory and must be adjusted before running elsewhere:
- Prior emissions: CAMS inventory files `v2_{source}.txt` (time, SH, NH), interpolated to 1980-2024
- Observations: `SH_ch4.txt`, `NH_ch4.txt`, `SH_d13c-ch4.txt`, `NH_d13c-ch4.txt`, `SH_dd-ch4.txt`, `NH_dd-ch4.txt`, annualised and offset by fixed latitudinal gradients
- MEI v2: `meiv2.data.txt` (used only for the ENSO shading in the plots)

## Outputs (saved to the results directory)

- CSVs: per-source prior/posterior emissions and isotopes, tidy lifetime table, model-data comparison, and the F1/F3 CSV exports
- Figures: `f1_model_data_fit.png`, `f2_emissions_prior_vs_posterior.png`, `f3_hemispheric_emissions.png`, `f5_isotopes.png`, the F4 optimized-timeseries panel, `enso_isotope_diff.png`, `enso_isotope_diff_2.png`, and the SH flux anomaly panels, all with El Niño (red) and La Niña (blue) year shading and grey spin-up/spin-down windows

## Author

Bibhasvata Dasgupta
