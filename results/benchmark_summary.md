# Five-controller benchmark summary

Five drones, spread initial layout, 0.05 s sample period, 36 s horizon, and a 2 m/s² applied acceleration limit per drone.

Common weights: Q = diag(200 I, 5 I, 0.15 I), R = 0.4 I.

The final cost integrates the weighted squared position, velocity and integral edge errors plus the weighted squared applied accelerations. Each undirected edge is counted once. State terms use trapezoidal quadrature and applied commands use zero-order hold.

MAS-RLQR and Xu use Q and R directly in their synthesis. Zhang and Capone retain their original LMI constraints and select a scalar gain multiplier using the nominal modal quadratic cost with the common weights. Trindade preserves the relative weights of its published feedback terms and uses the same scalar tuning criterion.

Peak fleet control is the largest 2-norm of the stacked applied accelerations. Peak drone control is the largest applied 2-norm of any individual drone. Peak requested is the fleet 2-norm before clipping. The error is the 2-norm of the stacked relative position errors. Settling requires the error to stay at or below 0.05√5 m, equivalent to 5 cm RMS, through the end of the full run.

A dash in the settling column means the criterion was not met. The dagger marks a run stopped at ground contact. Its final error and accumulated quantities are reported at the stop time and cover a shorter interval.

The final-five-second RMS is the square root of the trapezoidal time average of the squared inter-agent error norm over the last five seconds. It is unavailable for interrupted runs. Control effort and the input term in the cost use the saturated command before external noise is added.

## Time-varying parametric uncertainty and additive acceleration noise

| Method | Final cost | Effort (m²/s³) | Peak applied fleet (m/s²) | Peak requested fleet (m/s²) | Peak applied drone (m/s²) | Peak error (m) | Final error (m) | Final 5 s RMS (m) | Settling (s) | Saturated commands | Min. separation (m) | End (s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MAS-RLQR + I | 29402.5 | 45.9178 | 4.4721 | 33.8061 | 2.0000 | 11.415 | 0.055285 | 0.059611 | 4.80 | 143 | 3.3854 | 36.00 |
| Xu et al. (2016) | 46129.9 | 163.6395 | 4.4721 | 261.7890 | 2.0000 | 11.415 | 0.07461 | 0.081439 | 24.65 | 771 | 0.1962 | 36.00 |
| Zhang et al. (2021) | 40236.6 | 80.1053 | 4.4721 | 56.3019 | 2.0000 | 11.415 | 0.0071357 | 0.0093052 | 10.00 | 353 | 0.8180 | 36.00 |
| Capone et al. (2023) | 45727.9 | 98.7979 | 4.4721 | 96.0428 | 2.0000 | 11.415 | 0.0029845 | 0.0052182 | 11.05 | 443 | 0.7799 | 36.00 |
| Trindade et al. (2020) | 32333.3 | 37.6291 | 4.4721 | 79.1046 | 2.0000 | 11.415 | 0.0074045 | 0.013064 | 21.65 | 129 | 2.5089 | 36.00 |

## Synthesis wall time

One warm-up per method, then 7 measured runs in MATLAB 2025b on PCWIN64. Timings cover Riccati synthesis, LMI construction and solve, or scalar tuning as applicable. They exclude simulation, figure export, graph preprocessing and post-synthesis modal checks. The timing repetitions use the same design settings as the benchmark. The scenario metrics use the saved simulation gains. The Trindade time covers the scalar retuning performed in this benchmark.

| Method | Runs | Median (ms) | Min. (ms) | Max. (ms) |
|---|---:|---:|---:|---:|
| MAS-RLQR + I | 7 | 8.076 | 7.369 | 9.661 |
| Xu et al. (2016) | 7 | 290.372 | 254.710 | 336.818 |
| Zhang et al. (2021) | 7 | 66.451 | 63.426 | 271.972 |
| Capone et al. (2023) | 7 | 97.719 | 87.330 | 112.131 |
| Trindade et al. (2020) | 7 | 13.466 | 10.447 | 16.891 |
