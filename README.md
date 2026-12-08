# Robust CCA via exponential weighting: RCCA and IRCCA

MATLAB and R code for the paper

> W. Yang, A.-K. Seghouane and P. Krupskiy, *Robust Canonical Correlation Analysis via Exponential
> Weighting: Algorithms and Statistical Guarantees*, submitted to the SIAM Journal on Mathematics of
> Data Science.

The repository contains the two estimators, a short demo, the scripts of every experiment in the paper
and its supplementary material, and the saved results from which the figures and tables were made.

## The estimators

| file | method | paper |
|---|---|---|
| `rcca.m` | RCCA. Exponentially weighted (alpha-divergence) scatter matrix, computed as a fixed point from an S start, then CCA of the corrected scatter. | Section 3.1, Algorithm SM2.1 |
| `ircca.m` | IRCCA. Sequential minimization of a bounded loss of the residuals, with robust orthogonality constraints, by exact block majorization-minimization. | Section 3.2, Algorithm 3.1 |
| `common/alpha_ess.m` | Default alpha for RCCA, from a Gaussian effective sample size of 90%. | Section 5.1, eq. (5.1) |

```matlab
addpath common
[A, B, rho, out]  = rcca(X, Y, K);    % X is n x d_x, Y is n x d_y, K pairs
[A, B, rho, info] = ircca(X, Y, K);   % default scatter blocks and start come from RCCA
```

`help rcca` and `help ircca` list the options: alpha, tau (default 0.22), the start, and any robust
scatter estimate for the IRCCA constraints. `demo_rcca_ircca.m` runs both on simulated data with 10%
point-mass contamination in about a minute.

## Requirements

* MATLAB with the Statistics and Machine Learning Toolbox, or GNU Octave 8 with the `statistics`
  package (`pkg load statistics`).
* R with the packages `rrcov` (S and MM estimators, and the default S start of RCCA) and `ccaPP`
  (projection-pursuit CCA). MATLAB calls `r/fit_R.R` through `Rscript`, which must be on the PATH.
  RCCA with `opts.start = 'FMCD'` needs no R.
* In Octave, add `octave_shim` to the path. Octave has no `RandStream`, and the shim seeds
  `rand` and `randn` instead, so Octave and MATLAB runs draw different replicates.

The results in `results/` were computed in GNU Octave 8.4 and R on a shared cloud machine.

## Layout

| folder | contents |
|---|---|
| `common/` | RCCA fixed point (`rcca_fit`), IRCCA iterations (`ircca_v2`, `solve_eq_trs`, `gk_corr`), competitors (`fmcd_scatter`, `rar_lts`, `irmad_fit`, `r_fit`), change-detection protocol (`cd_fit_all`), helpers |
| `r/` | `fit_R.R`: S (Rocke), MM, ccaPP with Spearman and M association |
| `simulation/` | simulations of section 6.1 and section SM11, with their figures |
| `change_detection/` | change detection, section 6.2.1 and section SM12 |
| `digits/` | digits with mismatched pairs, section 6.2.2 and section SM13, including the data file `optdigits_tes.csv` |
| `theory_checks/` | numerical checks of the theory, section SM10 |
| `octave_shim/` | `RandStream` replacement, for GNU Octave only |
| `results/` | saved results used in the paper, one folder per experiment with the same name |

## Reproducing the paper

Run the commands from the repository root unless stated otherwise. A rerun writes to a new folder `out/`,
so the saved results in `results/` are not overwritten. The figure and table scripts read the saved results.
The scripts do not create their output folders, so first create `out/...`, `figures`, `figures/cd` and `tables`.

### Simulations, Figures 1 and 2, Figures SM2 and SM3, Table SM3

`simulation/sim_settings.m` lists the design. The paper uses settings 1 to 12 (d_x = d_y = 10,
n = 500, 2000, 5000), 25 to 28 (two nonzero correlations), 33 to 37 (d_x = d_y = 20) and 38 to 43
(further contamination levels). The remaining settings, with d_x = d_y = 50, were not run.

```matlab
addpath common simulation
% 100 replicates per setting, 10 per task, so setting si is tasks 10*(si-1)+1 to 10*si
for si = [1:12 25:28 33:43]
    for c = 1:10, sim_run(10*(si-1) + c, 'out/simulation', 100, 10); end
end
sim_collect('out/simulation', 'out/simulation/sim_summary.csv')
cd simulation
fig_sim('../results/simulation/sim_summary.csv', '../figures')        % Figures 1 and 2
fig_sim_perk('../results/simulation/sim_summary.csv', '../figures')   % Figures SM2 and SM3
```

`results/simulation/sim_summary.csv` is the summary behind the figures. It was made with this
code. A few replicates were rerun during the original run, after transient failures of ccaPP in R
and after a fix to `rar_lts.m`, so a fresh run reproduces it up to the random-number caveats below.
`simulation/sim_table.m` writes Table SM3 from the same summary.

### Other starts and tuning choices, section SM11.2, Figures SM4 and SM5

```matlab
addpath common simulation
sim_start_cmp(si, 1:100, fn)    % RCCA and IRCCA from the S and the FMCD start
sim_alpha_tau(si, 1:100, fn)    % 95% effective sample size and tau = 0.1
sim_start_cov(si, 1:100, fn)    % RCCA from the sample mean and covariance
sim_start_cov_table('results/sim_start_cov', 'out/startcov_summary.csv')
cd simulation, fig_sim_alt('../results/sim_alpha_tau', '../figures')
```

Results: `results/sim_start_cmp`, `results/sim_alpha_tau`, `results/sim_start_cov`.

### Change detection, section 6.2.1, Figures 3 and 4, Tables SM4 to SM7

The images are not redistributed here. Put them in a folder `data` with this layout:

* `data/Landsat/Taizhou` and `data/Landsat/Nanjing`: the Landsat scenes of Wu, Du and Zhang,
  *IEEE Trans. Geosci. Remote Sens.* 52 (2014), 2858 to 2874.
* `data/Hyperion`: `PreImg_2004.mat`, `PostImg_2007.mat` and `Reference_Map_Binary.mat`, the Hyperion
  scene of Benton County, Oregon, described by Liu et al., *IEEE Geosci. Remote Sens. Mag.* 7 (2019),
  140 to 158.
* `data/zenodo_cd`: the seven `.mat` scenes of the Heterogeneous/Homogeneous Change Detection dataset,
  https://doi.org/10.5281/zenodo.8269855.

The pixels used for fitting are fixed by the index files in `change_detection/cd_subsample_idx`.

```matlab
addpath common change_detection
for s = cd_scenes()
    cd_run(s{1}, 'data', 'out/change_detection');              % all methods except ccaPP
    cd_run_ccapp(s{1}, 'data', 'out/change_detection_ccapp');  % ccaPP
    cd_sub20k(s{1}, 'data', 'out/change_detection_sub20k');    % RCCA and IRCCA on the 20000-pixel subsample
end
cd_tables('results/change_detection', 'results/change_detection_ccapp', 'tables')        % Tables SM5 and SM7
cd_sub20k_table('results/change_detection_sub20k', 'results/change_detection', 'tables')  % Table SM6
cd_figure('Canada_L8', 'data', 'results/change_detection', 'figures/cd', {'CCA','IR-MAD','FMCD','S','MM', ...
          'RAR-LTS','ccaPP-S','ccaPP-M','RCCA','IRCCA'}, [3 2 1], 3, 'results/change_detection_ccapp')   % Figures 3 and 4
```

### Digits with mismatched pairs, section 6.2.2, Figure 5, Table 1, Table SM8

The data are the test set `optdigits.tes` of the UCI Optical Recognition of Handwritten Digits
dataset, https://doi.org/10.24432/C50P49 (CC BY 4.0), included as `digits/optdigits_tes.csv`.

```matlab
addpath common digits
for e = [0 0.1 0.2 0.3], digits_run(e, 100, sprintf('out/digits/digits_eps%.2f.mat', e)); end
digits_tables('results/digits', 'tables')                         % Table 1 and Table SM8
fig_digits_pairs('digits/optdigits_tes.csv', 'figures/digits_pair')  % Figure 5
```

### Numerical checks of the theory, section SM10

These need no toolbox and run in a few minutes. Results are in `results/theory_checks`.

```matlab
addpath theory_checks
counterexample_normalize();                                 % SM10.1
if_check('sc', 0.9, 200000, 'if_sc.mat');                   % SM10.2, sensitivity curves
if_check('var', 5, 2000, 5000, 0.8, 'if_var_p5_a08.mat');   % SM10.2, variance ratios
if_check('var', 5, 2000, 5000, 0.9, 'if_var_p5_a09.mat');
if_check('var', 10, 2000, 5000, [], 'if_var_p10_ess.mat');
if_fig('if_sc.mat', 'if_rho1.pdf');
are_check(0.22, 2000, 4000, 'are_tau0.22.mat');             % SM10.3, also tau = 0.5 and 1.0
mismatch_sim(200, 'mismatch.mat');                          % SM10.4
sm_tables('.');
```

## Random numbers

The simulated data are generated with a fixed seed for each replicate. The S, MM and ccaPP fits in R
draw random subsamples, and `r/fit_R.R` resets the R generator to the seed in the environment variable
`RCCA_R_SEED`, default 20261203, before each fit. Four sets of results were computed before this seed
was added: `results/simulation`, `results/sim_start_cmp`, `results/sim_alpha_tau` and `results/change_detection`.
Rerunning them uses the same data and gives the same estimates in most settings. Where the S estimate
is close to failing, mainly under point-mass contamination at h = 20%, the subsamples can change which
solution S reaches, and with it S, MM, and RCCA and IRCCA started from S. In that setting the mean
angle of RCCA was 31.0, 30.4 and 32.4 degrees in three unseeded runs. All other results were computed
with the seed.
