# Missing edges under an iodine ceiling

This extension accompanies Notes 52–56 and Figure 3. The primary result is an exclusion conditional on a Poisson site model, the 24 nm geometry, one acid per activated site at most, and the stated catalytic activity. The unit of analysis is an entire simulated field. All material and image data added here are computed. No wafer measurements were made.

## Reproduction

Use Linux, GNU Make, Python 3.12 and the sibling folder's requirements. Run commands from this directory. Use a disposable working copy because regeneration writes to data, results and figures.

- `make all` computes moments and inverse limits, field summaries, matching tolerances, LP checks, graphics and the 12 regression tests. It reads the included fields and does not compile solvers. Run serially.
- `make check` runs just the regression suite on archived outputs.
- `make replay` compiles the original native solver and generates the 96 direct runs as well as both saturation studies before rebuilding the extension. Set WORKERS to limit CPU use. The default directories assume the original v17 archive is unpacked next to Bridge. Continuous values can differ slightly across compilers and CPUs.
- `make -C ../Kwon_EUV_v17_GitHub all` rebuilds the legacy analyses. To refresh the two fixed LP input snapshots copy count_limits.csv and robust_grid.csv from the sibling results folder into data. They are byte-identical at distribution.

## Data dictionary

| Source | Rows | What a row means |
|---|---:|---|
| data/count_limits.csv | 9 | One reference and optical map, from the archived calculation |
| data/robust_grid.csv | 7,200 | One set of optical constraints. The count ceiling before a requested floor may still be reported when the floor fails. |
| data/raw_direct19.csv | 96 | One recipe, dose and seed. CD and LWR are in nm, missing is a fraction and n_traces counts traces with ten or more paired positions. Undefined widths are NaN. |
| data/raw_envelope19.csv | 2,048 | At maximum population, blocked_right and blocked_either are counts out of 1,200. field_max is the maximum of the time-averaged acid density in nm⁻³. |
| data/raw_sweep19.csv | 28,672 | Seven densities by two activity products by 2,048 shared seeds. Neither the rows nor the positions are 28,672 independent replicates. |

The two field blocks and direct tests use nonoverlapping seed sets. PLAN.md gives the order in which analyses were fixed, including the post hoc sensitivity grid. The field generators share assumptions and software. They are numerical checks, not empirical validation.

| Result | Interpretation |
|---|---|
| lp_check.csv | Row index into robust_grid.csv, free/capped feasibility agreement and absolute ratio errors on comparable rows. |
| kernel_check.csv | Variance factors in nm⁻³ for three density ratios, eight geometries and three readout depths. b11 and b12 are lower bounds as fractions. |
| threshold19.csv, bound_curve.csv | Inversion at the rounded common variance bound. beta and count are ratios, epsilon is a half-range as a fraction. |
| activity.csv | A single map at a time. Zero is a vacuous analytical lower bound. |
| direct19.csv | Mean of field fractions in percent, sample SD in percentage points, total missing positions and contributing fields. No field is discarded for the missing fraction. |
| envelope19.csv | Independent one-sided 95% bound on the mean fraction blocked to the right. |
| sweep19.csv | q and lower are fractions. The family comprises 14 lower limits. beta_025 is the required cap at the tested population if the half-range is 0.25%. |
| allowance19.csv | Shortfall allowed at low density, under a binding high-density iodine budget. The largest positive gap across the maps controls. |
| figures | Revised Figure 3 and graphical abstract in three formats. |

The prime optical term uses 0.27 mmol/g as its loading scale. The conversion to number density uses 1.2 g/cm³ and Avogadro's constant. In the code C denotes the B25S molar loading. The activation parameter phi differs from the weak-acid activity product g. The nonlinear latent response of unquenched saturation need not itself print a pattern. The lower bound uses only the impossibility of crossing where even this envelope cannot reach threshold.
