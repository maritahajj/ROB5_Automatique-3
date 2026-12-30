
# TP1 - Dynamic Identification of a 2R Robot

## Objective

The objective of this practical session is to identify the dynamic
parameters of a two-degree-of-freedom (2DOF) planar robot using experimental
position, velocity, acceleration, and motor current measurements.

The identification is performed in MATLAB using least-squares estimation.

## Theoretical preparation

- T1: Derivation of the mechanical dynamic model.
- T2: Transformation from relative to absolute angular coordinates.
- T3: Integration of actuator dynamics and friction.
- T4: Least-squares estimation and parameter identifiability.

## Practical work

- M1: Experimental data exploration, sequence detection and data-quality masks.
- M2: Identification of gravity and friction parameters for axis 2.
- M3: Identification of gravity and friction parameters for axis 1.
- M4: Identification of inertia and coupling parameters.
- A1: Residual analysis and model validation.
- A2: Comparison between sequential and joint identification.

## Repository structure

### Experimental data

- `releve_vit_cste_axe1.mat`: Axis 1 constant-velocity measurements.
- `releve_vit_cste_axe2.mat`: Axis 2 constant-velocity measurements.
- `releve_mvts_combines.mat`: Combined-motion measurements.

### MATLAB scripts

| Script | Description |
|---|---|
| `audit_data.m` | Dataset verification and sampling analysis |
| `explore_axe2.m` | Signal exploration, sequence detection and quality mask |
| `ident_axe2_M2.m` | Axis 2 gravity and friction identification |
| `ident_axe1_v_cste.m` | Axis 1 gravity and friction identification |
| `ident_combine_M4.m` | Inertia and coupling identification |
| `analyse_residus.m` | Residual diagnostics and autocorrelation |
| `ident_conjointe.m` | Joint identification and method comparison |

The original scripts provided are also preserved.

### Generated result files

- `audit_axe2.mat`
- `results_axe2.mat`
- `results_friction_gravity.mat`
- `results_sequential.mat`
- `results_joint.mat`

## Execution

Open the repository folder in MATLAB and execute the scripts in
the following order:

1. `audit_data.m`
2. `explore_axe2.m`
3. `ident_axe2_M2.m`
4. `ident_axe1_v_cste.m`
5. `ident_combine_M4.m`
6. `analyse_residus.m`
7. `ident_conjointe.m`

The scripts automatically generate figures and save the identified
parameters required by subsequent steps.

## Results

All eleven dynamic parameters were identified through sequential
identification using filtered measurements.

| Parameter | Axis 1 | Axis 2 |
|---|---:|---:|
| Gravity (Nm) | 0.889581 | 0.085138 |
| Dry friction (Nm) | 0.158301 | 0.069299 |
| Viscous friction (Nm.s/rad) | 0.010520 | 0.001040 |
| Constant offset (Nm) | -0.048118 | -0.011984 |
| Inertia (kg.m²) | 0.025224 | 0.001043 |

Coupling coefficient: h = 0.002395 kg.m².

### Sequential model validation

| Metric | Axis 1 | Axis 2 |
|---|---:|---:|
| RMSE (Nm) | 0.072804 | 0.043024 |
| R² | 0.987027 | 0.842153 |
| Lag-1 residual autocorrelation | 0.9399 | 0.9680 |

The identified inertia matrix is positive definite for all
configurations, and both friction models satisfy the mechanical
dissipation conditions.

## Conclusion

The sequential identification successfully estimates the dynamic
parameters of the robot. Filtering reduces measurement noise and
prediction errors, but structured residuals remain, particularly
near velocity reversals.

Joint identification is also implemented to investigate whether
simultaneous parameter estimation improves prediction performance.

The results highlight the importance of experimental design,
parameter identifiability, physical consistency, and validation
when identifying a robotic system.

## Tools

- MATLAB / MATLAB Online
- LaTeX / Overleaf for the report

## Authors

- Fatoumata DIALLO
- Marita EL HAJJ
