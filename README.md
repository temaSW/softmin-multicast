# Softmin Riemannian Optimization for Max–Min Fair Multicast Beamforming

MATLAB code and simulation data for the paper by Artem Shinkevich, Dmitriy Pokamestov, Yakov Kryukov, Georgiy Shalin, Liang Shuangjun, and Rudolf Litvinov.

**Manuscript version** · R3 (24 December 2026) · [SSRN preprint 7135140](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7135140)

The package reproduces **Figures 1–7 and Tables 1, 3, 6, 7, and 8**. It supports two workflows. You can rebuild the paper's results from the included measurements or run new simulations.

## MATLAB code

| Folder | Contents |
|---|---|
| [`matlab/algorithms/softmin/`](matlab/algorithms/softmin/) | Softmin, single and multiple starts, row-space reduction, and the solver used in Table 6 |
| [`matlab/algorithms/baselines/`](matlab/algorithms/baselines/) | LPA-SD, TUAA, MBF, SVD, and the SDR upper bound |
| [`matlab/system/`](matlab/system/) | Channel generation and estimation, multicast gain, ZF precoding, and RSMA sum rate |
| [`matlab/experiments/`](matlab/experiments/) | Simulation settings, method comparisons, and experiments for each figure and numerical table |

Run `build_all`, `simulate`, and the numbered figure and table functions from the repository root. They require no manual path setup. To [call individual solvers](#run-a-solver-on-one-channel), use `addpath(genpath('matlab'))` from the same folder.

## Rebuild the figures and numerical tables

Download the repository or clone it with Git.

```sh
git clone https://github.com/temaSW/softmin-multicast.git
```

Open the repository folder in MATLAB and run

```matlab
build_all
```

[build_all.m](build_all.m) reads the [MAT files](data/) and [table templates](layout/) directly. It computes the plotted statistics and exports a 12-page PDF to `results/R3_all.pdf`, along with individual PDF and editable FIG files, CSV summaries, and LaTeX tables. This step uses base MATLAB and runs no simulations. It requires no CSV input, TeX installation, or solver. Tested in MATLAB R2024a.

## Run new simulations

Start with a small experiment. The argument specifies the number of channel realizations per configuration.

```matlab
folder = fig3(1);                    % One channel for each of 36 (M,K) pairs
sample = load(fullfile(folder, 'F3_M4_K4.mat'));
disp(sample.methods)
disp(sample.gains)
```

The same experiment can be called as `simulate('fig3', 1)`. Omitting the argument in `fig3()` uses the full sample size. Each call writes new MAT files to its own directory under `runs/`. The inputs in `data/` remain unchanged. `build_all` always uses those inputs.

Each row below represents one experiment. Running any entry point in a row generates the data for all items in that row.

| Paper | MATLAB entry points | Channels per configuration | Experiment |
|---|---|---:|---|
| Figures 1–2 | [fig1](fig1.m), [fig2](fig2.m) | 1,000 | [Smoothing factor and number of starts](matlab/experiments/simulate_sensitivity.m) |
| Figure 3 | [fig3](fig3.m) | 1,000 | [Multicast gain over the antenna and user grid](matlab/experiments/simulate_gain.m) |
| Figures 4–6 | [fig4](fig4.m), [fig5](fig5.m), [fig6](fig6.m) | 1,000 | [Mean, 10th percentile, and empirical CDF of the sum rate](matlab/experiments/simulate_rates.m) |
| Figure 7 | [fig7](fig7.m) | 1,000 | [Common rate under imperfect CSIT](matlab/experiments/simulate_csit.m) |
| Tables 1 and 3 | [tab1](tab1.m), [tab3](tab3.m) | 100 | [Continuation and fixed smoothing at matched computational cost](matlab/experiments/simulate_continuation.m) |
| Table 6 | [tab6](tab6.m) | 1,000 | [SDR upper bound and feasible Softmin gain](matlab/experiments/simulate_sdr.m) |
| Tables 7–8 | [tab7](tab7.m), [tab8](tab8.m) | 100 per session | [Runtime, solution quality, and row-space reduction](matlab/experiments/simulate_runtime.m) |

### Requirements for new simulations

- Figures 3–7 use Optimization Toolbox for the LPA-SD baseline (`linprog`).
- Table 6 requires CVX with an SDP solver. Run `cvx_setup` in your CVX installation before calling `tab6`. The included MAT file contains the nine configuration means used in the paper. New runs save individual channel measurements.
- Tables 7–8 use one computational thread. Run the following commands in separate MATLAB sessions from the repository folder. Each run includes a warmup and two measured passes.

```sh
matlab -singleCompThread -batch "tab7(100,1)"
matlab -singleCompThread -batch "tab7(100,2)"
matlab -singleCompThread -batch "tab7(100,3)"
```

Timings depend on the machine and MATLAB version. New runs of Figures 1–2 use a fixed seed because the original parallel random streams were not saved. Use the included samples to recover the reported values.

### Run a solver on one channel

For a complex channel matrix `H` with one row per user, [softmin](matlab/algorithms/softmin/softmin.m) tries an SVD start followed by random starts and selects the largest minimum user gain. Set `numStarts` to 1 for a single SVD start.

```matlab
addpath(genpath('matlab'))
cfg = simulation_config();
rng(1, 'twister')
H = (randn(4, 8) + 1i * randn(4, 8)) / sqrt(2);
[vc, stats] = softmin(H, cfg.softmin);
F = multicast_min_gain(H, vc);

cfg.lpaSd.lpSolver = 'simplex';
vLpa = lpa_sd(H, cfg.lpaSd);

methodNames = {'softmin', 'lpa_sd', 'tuaa', 'mbf', 'svd'};
records = compare_methods(H, methodNames, cfg, 1);
disp([records.minGain])
```

[compare_methods](matlab/experiments/compare_methods.m) evaluates [Softmin](matlab/algorithms/softmin/softmin.m), [LPA-SD](matlab/algorithms/baselines/lpa_sd.m), [TUAA](matlab/algorithms/baselines/tuaa.m), [MBF](matlab/algorithms/baselines/mbf.m), and [SVD](matlab/algorithms/baselines/svd_precoder.m) on the same channel in the order specified by `methodNames`. The last argument sets the random seed. [simulation_config](matlab/experiments/simulation_config.m) defines the default parameters.

[Algorithm 1](matlab/algorithms/softmin/softmin_single_start.m) also accepts an explicit starting vector. The experiments configure the same iteration loop for different studies.

| Study | Setting |
|---|---|
| Figures 1–2 | `numStages = 6` applies the geometric recurrence for six levels at each tested `betaMu`. |
| Table 3 | `fixedMuRatio` sets the constant smoothing level relative to the initial value. `workBudget` counts both iterations and line search trials, including rejected steps. |
| Table 7 | `stageLimit` selects a prefix of the continuation schedule. `cacheProducts` reuses channel products during backtracking. |

[LPA-SD](matlab/algorithms/baselines/lpa_sd.m) uses `linprog` by default for Figures 3–7 and a local simplex solver for Table 7. Both use the same active set and line search. Table 6 compares the [SDR upper bound](matlab/algorithms/baselines/sdr.m) with a [Softmin solver](matlab/algorithms/softmin/softmin_sdr_benchmark.m) that uses six levels, divides the smoothing parameter by three at each transition, and applies its own step acceptance rule.

## Method

The common precoder maximizes the weakest user's effective gain on the complex unit sphere. For a channel matrix $H$ with $K$ users and $M$ transmit antennas, the objective in Eq. (5) is

$$
F(\mathbf v_c) = \min_{1 \le k \le K} |\mathbf h_k \mathbf v_c|^2,
\qquad \|\mathbf v_c\|_2=1.
$$

[Algorithm 1](matlab/algorithms/softmin/softmin_single_start.m) uses a [shifted soft minimum](matlab/algorithms/softmin/softmin_value_weights.m), a [Riemannian gradient](matlab/algorithms/softmin/softmin_gradient.m), and an Armijo line search. [Algorithm 2](matlab/algorithms/softmin/softmin_paired_starts.m) solves the problem in the channel row space and maps the precoder back to the antenna coordinates. The [RSMA evaluation](matlab/system/rsma_sum_rate.m) uses globally normalized [zero-forcing private precoders](matlab/system/zf_precoder.m) and optimizes the common and private power split.

## License and Referencing

This code package is licensed under the [GNU General Public License, version 2 only](LICENSE) (`GPL-2.0-only`).

If you use this code or the simulation data in your research, please cite the paper.

> A. Shinkevich, D. Pokamestov, Y. Kryukov, G. Shalin, L. Shuangjun, and R. Litvinov, “[Softmin Riemannian Optimization for Max–Min Fair Multicast Beamforming](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7135140).” SSRN 7135140, 2026.
