# CPEC

MATLAB implementation of *Characteristic Prediction and Regularity-Guided Eulerian Correction for Viscous Conservation Laws on Surfaces*.

## Running the examples

Start MATLAB in the directory containing `setup_paths.m`. The solvers write to `computed/` inside each example. Plots are generated from those files and saved in `figures/`. The repository includes the AP-cp-WENO reference for Figure 5. Run the examples to generate all CPEC solutions and figures.

The build targets MATLAB R2024a on Windows x64 with MSVC 2022 and an AVX2/FMA processor. The ellipse and surface examples require the Advanpix Multiprecision Computing Toolbox. The surface examples also use Statistics and Machine Learning Toolbox.

Select the C++ compiler once, then build the nine CPU kernels.

```matlab
mex -setup C++
build_mex
```

To run the unit circle example and draw Figure 2,

```matlab
run_experiments('Circle')
figure2
```

The other choices are `'Ellipse'`, `'Cap'` and `'Cyclide'`. Calling `run_experiments` without an argument runs all four in sequence. These are full-size experiments. The surface solvers build local operators on their first run and require several GB of free disk space. The cyclide solver resumes from matching checkpoints in `Cyclide/computed/`.

```matlab
run_experiments
plot_all
```

`plot_all` draws the schematic and any figures for which the required outputs exist. It reports missing files and skips those figures. It never starts a solver. Figure 5 uses the supplied reference automatically.

## Individual scripts

Call `setup_paths` before using the individual scripts in a new MATLAB session. Within each row, run the scripts in the order shown.

| Example | Solver and postprocessing scripts | Plot |
| --- | --- | --- |
| Local correction domain | No solver required | `figure1` |
| Unit circle | `circle_rbffd`, `circle_fv`, `circle_cpec` | `figure2` |
| Ellipse | `ellipse_rbffd`, `ellipse_fv`, `ellipse_cpec`, `ellipse_profiles` | `figure3` |
| Ellipsoidal cap | `cap_cpec` | `figure4` |
| Dupin cyclide | `cyclide_cpec` | `figure5`, `figure6` |

The circle scripts use 20,000 cells and 600 main steps per revolution. They sample two points per cell after one and ten revolutions for $\varepsilon=10^{-k}$, $k=2,2.5,\ldots,14$. The heatmaps interpolate the logarithm of the pointwise error in $k$ for display.

The ellipse uses 4,000 cells, $\Delta t=10^{-3}$, $T=6$ and $\varepsilon=10^{-8}$. The script `ellipse_profiles` constructs the Cole–Hopf reference and evaluates the error outside the band of half-width $10h$ around the front.

The cap uses 150,109 vertices, $\Delta t=0.01$, $T=0.5$ and $\varepsilon=10^{-8}$. Figure 4 uses the solution and partition at $t=0,0.2,0.3,0.5$.

The cyclide uses 529,464 vertices, $\Delta t=1/130$ and $T=4$. It saves the traces and cell labels at $t=1,2,3,4$ for $\varepsilon=10^{-2},10^{-5},10^{-10},0$. Figure 6 uses the first and last viscosities. Run `stats = cyclide_metrics;` to compute the mass change and the areas of the correction region and its buffer from your own output. The `work_pct` column includes the buffer.

## Reference for Figure 5

Figure 5 compares the four CPEC solutions with the inviscid AP-cp-WENO solution of [Chu, Don, Ling and Wang, Example 3](https://doi.org/10.13140/RG.2.2.13887.47521). The four reference fields at $t=1,2,3,4$ are stored in `Cyclide/reference/APcpWENO.mat`. They were transferred from the $400\times400$ grid to the 529,464 mesh vertices by bilinear interpolation. After running `cyclide_cpec`, use `figure5` or `plot_all` without arguments.

To use a different reference, pass its MAT file to `plot_all` or as the second argument of `figure5`. Include a vector `time` containing $1,2,3,4$ and one of the following representations.

- `uRef` has one row per vertex in the order of `Cyclide/mesh/surface.mat` and one column per time.
- `Q` has dimensions `numel(theta)` by `numel(phi)` by `numel(time)`. Include the increasing angle vectors `theta` and `phi`, each with both endpoints $0$ and $2\pi$. Use the reference convention with positive $y$ for $0<\theta<\pi$. The plotting code uses bilinear interpolation to the mesh vertices.

```matlab
setup_paths
figure5
```

The plotted quantity is the absolute difference after interpolation on each triangle. The colour scale covers $10^{-4}$ to $1$. The mass is integrated from the unmodified traces.

## Input files

- `Circle/tables/` contains the fixed stencil geometry, interpolation and differentiation weights, and spectral factors for the prescribed circle grid and time step.
- `Cap/mesh/` and `Cyclide/mesh/` contain the vertex coordinates, triangle connectivity and ordered stencil indices. The indices are stored as successive column differences.
- `Cyclide/mesh/projection.mat` contains the initial cellwise projection `q0` of the three patches at $t=0$.

The cyclide detector uses $h=2\pi/20000$ and the radii $R_i$ of the 40-point stencils. Its shape parameter is

$$
\alpha = \frac{0.02\sin(5h)}{\sin(h/2)\,\operatorname{median}_i R_i}.
$$

The search uses the signed discrete curvature on the grid $\nu=0.1,0.2,\ldots,4.1$ and the surface score $s=\nu+1$. The cap uses its own calibration and refines the search near the partition thresholds. The code runs on the CPU. Floating-point differences between CPU and GPU implementations can affect decisions near a threshold.
