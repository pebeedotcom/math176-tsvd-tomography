## Truncated SVD for Limited-Angle X-Ray Tomography: Conditioning and Discrepancy Stopping

Reproducible MATLAB and LaTeX files comparing Truncated Singular Value Decomposition (TSVD), Tikhonov regularization, and the unregularized pseudoinverse on a 32 x 32 Modified Shepp--Logan phantom under inverse-crime and non-inverse-crime forward models.

## Overview & Key Findings
- Angular range vs. projection count: Narrowing the angular sweep (180° -> 90° -> 30°) steepens singular value decay and raises reconstruction error much more than reducing projection count within a narrow sweep.
- Regularization vs. pseudoinverse: Both TSVD (at k_opt) and Tikhonov regularization substantially outperform the unregularized pseudoinverse, with oracle Tikhonov slightly ahead via smooth damping.
- Discrepancy principle & inverse crime: Under non-inverse-crime discretization mismatch (8.54% to 9.09%) and low noise (0.1%), the full-rank residual can stay above the discrepancy threshold, setting k_DP = 1024 and inflating error. Inverse-crime data conceal this mismatch.

## Repository Contents
- `run_tsvd_tomography.m`: MATLAB script generating singular value decay plots, angle--range heatmaps, single-trial reconstructions (`seed = 2026`), 10-trial summary statistics (`rng(2026 + t)`), and discrepancy-principle diagnostics.
- `results_tomo.txt`: Numerical summary output and threshold diagnostics.
- `fig1_singular_values.png`, `fig2_heatmap.png`, `fig3_reconstructions.png`: Figures included in the report.
- `tsvd.tex`: IEEE-style LaTeX report source.
- `tsvd.pdf`: Compiled PDF report.

## Reproduction
1. Open MATLAB with the Image Processing Toolbox installed (radon, imrotate, phantom).
2. Run run_tsvd_tomography.m to regenerate results_tomo.txt and the three figures.
