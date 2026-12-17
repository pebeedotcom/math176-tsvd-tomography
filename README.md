## Truncated SVD for Limited-Angle X-Ray Tomography: Conditioning and Discrepancy Stopping

Reproducible MATLAB and LaTeX files comparing Truncated Singular Value Decomposition (TSVD), Tikhonov regularization, and the unregularized pseudoinverse on a 32 x 32 Modified Shepp--Logan phantom under inverse-crime and non-inverse-crime forward models.

## Overview & Key Findings
- Angular sweep vs. angle count: Narrowing the angular range (180° -> 90° -> 30°) steepens singular value decay and increases reconstruction error far more than reducing the number of projection angles within a narrow sweep.
- TSVD and Tikhonov vs. pseudoinverse: TSVD at k_opt and Tikhonov regularization substantially outperform the unregularized pseudoinverse, with oracle Tikhonov achieving slightly lower error via smooth spectral damping.
- Discrepancy principle at low noise: Under non-inverse-crime discretization mismatch (about 8.5% to 9.1%) and low additive noise (delta = 0.1%), the full-rank residual can remain above the discrepancy threshold, pushing k_DP = r and inflating error.

## Repository Contents
- `run_tsvd_tomography.m`: MATLAB script generating singular value decay plots, angle--range heatmaps, single-trial reconstructions (`seed = 2026`), 10-trial summary statistics (`rng(2026 + t)`), and discrepancy-principle diagnostics.
- `results_tomo.txt`: Numerical summary output and threshold diagnostics.
- `fig1_singular_values.png`, `fig2_heatmap.png`, `fig3_reconstructions.png`: Figures included in the report.
- `tsvd.tex`: IEEE-style LaTeX report.

## How to Reproduce
1. Open MATLAB (with the Image Processing Toolbox installed).
2. Run `run_tsvd_tomography.m`. Fixed random seeds (`seed = 2026` and `rng(2026 + t)`) are used so the reported metrics and figures can be reproduced deterministically.
