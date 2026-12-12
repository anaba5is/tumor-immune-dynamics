# Cell-mediated Immune Response to Tumor Growth

How does the starting tumor burden change the contribution of CD8+ killing in a three-state tumor–immune model? This Wolfram Language study compares the full model of de Pillis, Radunskaya, and Wiseman with the same model after disabling CD8-mediated tumor loss. [Original article](https://doi.org/10.1158/0008-5472.CAN-05-0564)

*Spring 2026 coursework, April 25 to May 11, 2026.*

![Two simulation plots show an initial burden of 0.08 declining with CD8 loss enabled and a sharp change in the full-model endpoint between initial burdens of 0.08 and 0.10.](results/tumor-burden-sweep.png)

With an initial tumor burden of **0.08**, the full model ended at **7.58 × 10⁻⁹** at time 30. Disabling CD8 loss gave **0.347** with the same initial state. At an initial burden of **0.10**, the full model instead reached **0.297**, almost three times its starting value. The sweep shows a sharp change between these sampled settings for one parameter set and one time horizon. The values are continuous model states. A small value at time 30 describes numerical suppression in the simulation.

[Sampled trajectories](results/trajectory.csv) · [Endpoint sweep](results/endpoint-sweep.csv) · [Equations and checks](MODEL.md)

## Design

The model tracks tumor burden, natural killer (NK) activity, and tumor-specific CD8+ T-cell activity. Each run starts with NK activity at its tumor-free baseline $\sigma/f$ and CD8+ activity at $0.04$. The sweep solves both conditions for 40 initial burdens from $0.02$ to $0.80$ in increments of $0.02$. Setting $d=0$ removes direct CD8 loss and the loss-mediated feedback in the CD8 equation. NK dynamics and NK-stimulated CD8 activity stay in the system.

The inputs are illustrative parameters and starting states defined in the source, expressed in model units. The experiment characterizes the mathematical model under these settings.

## Check the results with base R

Run an independent calculation against the published CSV files with no extra packages.

```sh
Rscript --vanilla verify-results.R
```

The [verification script](verify-results.R) solves the equations with a fixed-step Runge–Kutta method at two step sizes. It checks all 80 endpoints, the endpoint ratios and all three state variables at 242 sampled times across the two conditions. The largest relative difference from the exported endpoints was about 1.1 × 10⁻¹⁰. This checks numerical agreement for the stated parameters. It does not establish that the model represents an individual’s outcome.

## Reproduce

Open [ExploreTumorImmune.nb](ExploreTumorImmune.nb) in Mathematica and evaluate the input cells in order. The notebook runs the same sweep as the command-line script.

From the repository root, run the headless checks and regenerate both CSVs with Wolfram Language. The scripts were verified on version 14.3.

```sh
WolframKernel -script test-model.wls
WolframKernel -script simulate.wls
```

With `wolframscript`, use `wolframscript -file test-model.wls` and `wolframscript -file simulate.wls`. To render the README figure from the CSVs, run `Rscript --vanilla plot-figure.R` with a Cairo-enabled base R installation.

## Project timeline

| Date | Milestone |
| --- | --- |
| April 25, 2026 | Dated edit in the original Mathematica notebook |
| May 2, 2026 | Saved notebook draft |
| May 11, 2026 | Last save of the original course notebook |
| November 26, 2026 | Published the revised notebook, verification checks, and sensitivity sweep |
