# ANMKSC: Adaptive Neighborhood Multi-Kernel Subspace Clustering

MATLAB implementation of **ANMKSC**, a cancer subtype identification framework that integrates multi-omics data via PSO-based kernel selection and neighborhood multi-kernel subspace clustering. Subtypes are evaluated by log-rank survival analysis (Kaplan-Meier), which serves directly as the PSO fitness signal.

---

## Method Overview

1. **Kernel generation.** For each omics view (mRNA, methylation, miRNA), a bank of 20 Gaussian (RBF) kernels with geometrically spaced bandwidths is constructed.
2. **PSO-based kernel selection (AOW).** A Particle Swarm Optimizer searches for the combination of one kernel per view that minimizes the log-rank p-value of the resulting clustering.
3. **LGMKC clustering.** Given the selected kernels, the Local Graph Multi-Kernel Clustering (LGMKC) algorithm jointly learns kernel weights and a low-rank subspace representation. Spectral clustering on the recovered representation produces the final subtype labels.
4. **Survival evaluation.** Kaplan-Meier curves and log-rank p-values quantify the clinical significance of the predicted subtypes.

---

## Requirements

- MATLAB R2019b or later
- Optimization Toolbox (`quadprog` — used in kernel weight estimation)
- Statistics and Machine Learning Toolbox (`MatSurv` dependency: `ksdensity`)

---

## Repository Structure

```
.
├── demo.m                        % Entry point: run on BIC dataset
├── AOW.m                         % PSO kernel selection (main algorithm)
├── generate_gaussian_kernels.m   % RBF kernel bank generation
├── MatSurv.m                     % Kaplan-Meier / log-rank test
├── functions/
│   ├── LGMKCNew.m                % LGMKC solver
│   ├── LGMKCPreprocessFinal.m    % Kernel preprocessing
│   ├── ObjCalculation.m          % Objective function
│   ├── MCalculation_New.m        % Gram matrix M
│   ├── M_2Calculation_New.m      % Gram matrix M2
│   ├── MuCulationNew.m           % Kernel weight QP solver
│   ├── RankEstimation.m          % Low-rank approximation rank
│   ├── LocalKernelCalculation.m  % Local kernel sparsification
│   ├── NeighborKernelSH.m        % Neighbor-graph kernel construction
│   ├── KernelGeneration.m        % Kernel from neighborhood index
│   ├── genarateNeighborhood.m    % k-NN neighborhood index
│   ├── NormalizingKernelMatrix_V2.m
│   ├── sumKbeta.m                % Weighted kernel sum
│   ├── mycombFun.m               % Kernel combination
│   ├── kcenter.m                 % Kernel centering
│   ├── knorm.m                   % Kernel normalization
│   ├── baseline_spectral_onkernel.m
│   ├── litekmeans.m
│   ├── mykernelkmeans.m
│   ├── bestMap.m
│   ├── hungarian.m
│   ├── purFuc.m
│   ├── myNMIACC.m
│   ├── ProgressData.m            % Omics data preprocessing
│   ├── Standard_Normalization.m
│   └── standardizeCols.m
└── omic/
    ├── BIC.mat                   % Breast Invasive Carcinoma
    ├── COAD.mat                  % Colon Adenocarcinoma
    ├── GBM.mat                   % Glioblastoma Multiforme
    ├── KRCCC.mat                 % Kidney Renal Clear Cell Carcinoma
    └── LSCC.mat                  % Lung Squamous Cell Carcinoma
```

---


## Datasets

All five datasets are derived from [The Cancer Genome Atlas (TCGA)](https://www.cancer.gov/tcga) and contain three omics views per sample:

| Dataset | Cancer Type | Samples | Subtypes |
|---------|-------------|---------|----------|
| BIC | Breast Invasive Carcinoma | 105 | 5 |
| COAD | Colon Adenocarcinoma | 92 | 4 |
| GBM | Glioblastoma Multiforme | 89 | 3 |
| KRCCC | Kidney Renal Clear Cell Carcinoma | 122 | 4 |
| LSCC | Lung Squamous Cell Carcinoma | 106 | 4 |

Each `.mat` file contains tables `Gene`, `Methy`, `Mirna` (omics views) and `Response` (survival time and censoring status).

---

## Key Parameters

| Parameter | Variable | Default | Description |
|-----------|----------|---------|-------------|
| Number of particles | `num_particles` | 40 | PSO swarm size |
| Max iterations | `max_iterations` | 40 | PSO iteration budget |
| Stagnation patience | `stagnation_threshold` | 5 | Early-stopping criterion |
| Inertia weight | `w` | 0.9 | PSO velocity inertia |
| Cognitive coefficient | `c1` | 2 | Personal-best attraction |
| Social coefficient | `c2` | 2 | Global-best attraction |
| Kernel bank size | `num_kernels` | 20 | RBF kernels per view |
| Neighbor rate | `NNRate` | [0.01, 0.03, 0.11] | Local kernel sparsity levels |
| Graph regularization | `Beta_T` | 2^{-2,2,4} | LGMKC graph term weights |

---

## Outputs of `AOW`

| Output | Size | Description |
|--------|------|-------------|
| `final_Kernel_selection` | 1 × V | Best kernel index per view |
| `all_particle_positions` | (T+1) × P × V | Particle position history |
| `all_global_best_positions` | (T+1) × V | Global best position history |
| `all_global_best_fitness` | T+1 | Global best fitness (log-rank p) |
| `iteration` | scalar | Actual number of iterations run |
| `time` | scalar | Wall-clock time in seconds |

V = number of views, P = number of particles, T = iterations executed.
