# Model and verification

The system follows equations (A)–(D) of de Pillis, Radunskaya, and Wiseman (2005). $T$ is tumor burden, $N$ is effective natural killer (NK) activity, and $L$ is effective tumor-specific CD8+ T-cell activity. In the source, the two immune states combine changes in cell number and changes in cytotoxic activity. [Article and DOI](https://doi.org/10.1158/0008-5472.CAN-05-0564) · [Author-hosted PDF, pp. 7951–7952](https://pages.pomona.edu/~aer04747/CancerResearch.pdf)

$$
\begin{aligned}
\dot{T} &= aT(1-bT)-cNT-D(T,L) \\
\dot{N} &= \sigma-fN+g\frac{T^2}{h+T^2}N-pNT \\
\dot{L} &= -mL+j\frac{D(T,L)^2}{k+D(T,L)^2}L-qLT+rNT .
\end{aligned}
$$

For $T>0$, the paper's CD8+ lysis law uses the ratio of effector activity to tumor burden.

$$
D(T,L)=dT\frac{(L/T)^\ell}{s+(L/T)^\ell}.
$$

$D$ is the **total tumor loss rate**. For $T>0$, $D/T$ is the loss rate per unit tumor burden, bounded above by $d$. The CD8+ recruitment term uses the square of the total rate $D$. The code uses `ell` for the exponent to distinguish it from `k`, the half-saturation parameter for squared loss in CD8+ recruitment, and `sigma` for the background NK source.

| Parameter | Model role |
| --- | --- |
| $a$, $b$ | Intrinsic tumor growth and inverse carrying capacity |
| $c$, $d$ | NK killing coefficient and maximum CD8+ loss rate per unit tumor burden |
| $\sigma$, $f$ | Background NK source and NK decay |
| $g$, $h$ | Maximum tumor-driven NK recruitment and its half-saturation in $T^2$ |
| $p$, $q$ | Tumor-associated inactivation of NK and CD8+ activity |
| $m$ | CD8+ decay |
| $j$, $k$ | Maximum CD8+ recruitment and its half-saturation in $D^2$ |
| $r$ | CD8+ stimulation proportional to $NT$ |
| $s$, $\ell$ | Half-saturation in the powered activity-to-tumor ratio and its exponent |

## Behavior at zero tumor burden

For nonnegative states, $0\le D\le dT$. This gives a continuous extension $D(0,L)=0$, including at $(T,L)=(0,0)$. The numeric implementation evaluates ratios bounded by one so it can evaluate the loss term near either axis. It returns zero loss for nonpositive tumor or CD8+ values during solver trial steps.

On the three nonnegative coordinate boundaries, the corresponding derivatives are $\dot{T}=0$ on $T=0$, $\dot{N}=\sigma$ on $N=0$, and $\dot{L}=rNT$ on $L=0$. With positive NK and CD8+ decay rates the tumor-free equilibrium is $(0,\sigma/f,0)$. At this equilibrium, the ratio law depends on the direction of approach in $(T,L)$, so a standard Jacobian linearization of the full model there requires care. Along $L=\rho T$, the ratio $D/T$ is $d\rho^\ell/(s+\rho^\ell)$, while $D$ vanishes on both axes.

## Numerical checks

Run the checks with `wolframscript -file test-model.wls` or `WolframKernel -script test-model.wls`. They verify the two numerical branches against the published ratio form, the bounded loss and tumor-free equilibrium, the CD8+ recruitment term, the logistic solution when both tumor loss terms are disabled, and agreement between two solver precision settings. Solver inputs require nonnegative states and parameters, with $h$, $k$, $s$, and $\ell$ strictly positive.

The implementation uses the Wolfram Language's adaptive differential equation solver. [Wolfram `NDSolveValue` documentation](https://reference.wolfram.com/language/ref/NDSolveValue.html)

### Independent check of the exported tables

[verify-results.R](verify-results.R) implements the equations separately in base R. It uses the direct ratio formula on the positive states of this sweep. Each column of the state matrix represents one of the 80 combinations of starting burden and condition. The solver uses classical fourth-order Runge–Kutta steps of 1/64 and 1/128 time units, landing exactly on the quarter-unit sampling grid.

The script requires the complete ordered grid and finite numeric columns. It checks that ratios match their endpoints and that the two time-30 samples match the corresponding sweep rows within a relative tolerance of 10⁻¹². The step-halving check uses 10⁻⁷ and the comparison of the finer solution to the Wolfram exports uses 10⁻⁸. Relative differences keep the check sensitive to the smallest positive endpoints. The test is specific to this positive-state sweep.

To verify a separate export, run `Rscript --vanilla verify-results.R path/to/results`. The checker only reads the two CSV files.
