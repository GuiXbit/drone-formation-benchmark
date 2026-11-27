# Five-drone formation benchmark

Five integral consensus controllers guide a dispersed team into a pentagon under time-varying vertical uncertainty and acceleration noise. Each animation uses the same starting positions, ring graph and noise realization. The dotted pentagon marks the target. The trace below the drones shows the RMS formation error across the five edges.

[Open the interactive flight gallery](https://guixbit.github.io/drone-formation-benchmark/)

### MAS-RLQR + I

![MAS-RLQR formation and RMS error over time](results/integral_formation.gif)

### Benchmark animations

<table>
<tr><td width="50%"><strong>Xu et al. (2016)</strong><br><img alt="Xu et al. (2016) formation animation" src="results/xu_formation.gif"></td><td width="50%"><strong>Zhang et al. (2021)</strong><br><img alt="Zhang et al. (2021) formation animation" src="results/zhang_formation.gif"></td></tr>
<tr><td width="50%"><strong>Capone et al. (2023)</strong><br><img alt="Capone et al. (2023) formation animation" src="results/capone_formation.gif"></td><td width="50%"><strong>Trindade et al. (2020)</strong><br><img alt="Trindade et al. (2020) formation animation" src="results/trindade_formation.gif"></td></tr>
</table>

## Results

| Controller | Settling time (s) | Applied effort (m²/s³) | Final cost |
|---|---:|---:|---:|
| MAS-RLQR + I | 4.80 | 45.9178 | 29402.5 |
| Xu et al. (2016) | 24.65 | 163.6395 | 46129.9 |
| Zhang et al. (2021) | 10.00 | 80.1053 | 40236.6 |
| Capone et al. (2023) | 11.05 | 98.7979 | 45727.9 |
| Trindade et al. (2020) | 21.65 | 37.6291 | 32333.3 |

Settling time is the first instant after which the edge RMS error stays within 5 cm through 36 s. Effort integrates the squared norm of the applied acceleration across the fleet. The final cost also accounts for relative position, velocity and integral errors. The values describe this seeded run. [Full benchmark and synthesis times](results/benchmark_summary.md)

[Formation error (PDF)](results/inter_agent_error.pdf) · [Applied acceleration (PDF)](results/control_action.pdf) · [Cumulative effort (PDF)](results/cumulative_control_effort.pdf) · [Formation trajectories (PDF)](results/mas_rlqr_formation_trajectories.pdf)

## Reproduce the experiment

Use MATLAB (tested with R2025b), Control System Toolbox, Image Processing Toolbox, YALMIP and SeDuMi. Add YALMIP and SeDuMi to the MATLAB path. From the repository root, run:

```matlab
results = simulate_drones("results","off");
[metrics,synthesis] = summarize_benchmark();
```

To regenerate only the animations from the archived trajectories:

```matlab
data = load("results/simulation.mat","results");
export_formation_gifs(data.results,"results");
```

The sample period is 0.05 s. Each drone has a 2 m/s² acceleration command limit. The vertical uncertainty varies at 0.37 Hz with amplitude 0.30. Independent vertical acceleration noise (standard deviation 0.10 m/s², seed 42) enters after saturation. Every controller faces the same five noise sequences. The simulation runs for 36 s. The plots emphasize the first 25 s and the error inset shows the final 5 s.

Open `index.html` for the interactive gallery. The page runs directly from a local copy or from the repository root on GitHub Pages.
