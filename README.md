# Same structure, different stability: The lasting legacy of modelling assumptions

The project compares how food-web reconstruction assumptions shape initial network structure, survival under ecological dynamics, realised topology, and equilibrium stability. The analysis is the primary output of this repository; the Quarto manuscript and supplementary document are presentation layers built from these results.

## Study design

The workflow compares seven generative frameworks:

- **Structural/topological:** Niche, Cascade, Random, MaxEnt
- **Trait-informed:** Latent Trait Model (LTM), ATN, ADBM

With the current experiment settings, each model is used to generate 100 networks at each of 10, 20, and 40 species. Generated networks are simulated in a shared bioenergetic framework rather than being treated as independent dynamical models.

## Analysis workflow

Run Julia and R scripts from `code/`; most scripts use relative paths to `networks/`, `outputs/`, and `figures/`.

### 1. Generate initial networks

```bash
cd code
julia --project=. 01_BuildNetworks.jl
```

`01_BuildNetworks.jl` samples model parameters and body-mass/metabolic inputs, then writes `networks/networks.jld2` and `networks/networks.csv`. Ecological filtering is controlled by `verify_web = false` in the script, so the main experiment retains the raw structural output from each generative model.

### 2. Simulate dynamics

```bash
julia --project=. 02_DynamicSimulation.jl
```

`02_DynamicSimulation.jl` performs, for each network:

1. a burn-in simulation under the bioenergetic model;
2. filtering of extinct and biologically meaningless components;
3. a steady-state re-simulation of the surviving network;
4. calculation of persistence, biomass Shannon diversity, flux Gini coefficient, interaction-strength skewness, resilience, and reactivity.

The script writes `networks/networks_END.jld2` and `outputs/stability_metrics.csv`. Network runs that fail the burn-in or equilibrium checks retain an issue label in `run_issues`.

### 3. Extract network structure and realism

```bash
julia --project=. 03_EcologicalRealism.jl
julia --project=. 04_Topology.jl
julia --project=. 09_Robustness.jl
```

- `03_EcologicalRealism.jl` measures connectance, maximum trophic level, intervality, isolated species, and illogical species in initial and realised networks.
- `04_Topology.jl` calculates topology metrics for both states and writes `outputs/topology_initial.csv` and `outputs/topology_END.csv`.
- `09_Robustness.jl` calculates cascade-robustness R50 values for the initial networks.

### 4. Compare topology and ecological realism

```bash
Rscript 05_EcologicalRealismAnalysis.R
Rscript 06_TopologyAnalysis.R
Rscript 08_StabilityAnalysis.R
Rscript 10_MultivariateDistance.R
Rscript 11_SEM.R
```

The R stage is responsible for the statistical comparisons and publication figures:

- `05_EcologicalRealismAnalysis.R` classifies networks as structurally, species-wise, or jointly unrealistic and compares pre/post-dynamics realism.
- `06_TopologyAnalysis.R` performs common-space PCA, PERMANOVA, dispersion tests, individual and centroid trajectories, convergence calculations, failed-network analysis, and topology result-table generation.
- `08_StabilityAnalysis.R` compares the six stability responses across models, separates model effects from equilibrium richness using adjusted linear models, and estimates partial effect sizes.
- `10_MultivariateDistance.R` creates five-axis topology and stability PCA spaces, calculates distances to global centroids, and relates structural and dynamical variation.
- `11_SEM.R` fits multi-group structural equation models that test direct and indirect links among equilibrium richness, topology, biomass distribution, flux inequality, interaction-strength skewness, resilience, and reactivity.

`07_3dPlots.R` contains interactive 3-D topology-space plotting helpers and is not a standalone pipeline stage.

## Key outputs

| Location | Purpose |
| --- | --- |
| `code/networks/networks.jld2` | Initial adjacency matrices, body masses, metabolic classes, and model metadata |
| `code/networks/networks_END.jld2` | Burn-in and post-dynamics matrices for each simulation |
| `code/outputs/stability_metrics.csv` | Persistence and equilibrium stability metrics |
| `code/outputs/topology_initial.csv`, `topology_END.csv` | Topology metrics before and after dynamics |
| `code/outputs/realism_initial.csv`, `realism_END.csv` | Ecological-realism metrics before and after dynamics |
| `code/outputs/robustness.csv` | Initial-network robustness results |
| `code/outputs/distance_*.csv` | Multivariate topology and stability distance summaries |
| `tables/` | PTA convergence, dispersion, loadings, and trajectory tables |
| `figures/` | Manuscript-ready analysis figures |

## Environment

### Julia

The Julia dependencies are declared in `code/Project.toml`. From the repository root:

```bash
cd code
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

### R

Use R with the packages imported by the scripts in `code/`, including `tidyverse`, `vegan`, `here`, `lavaan`, `emmeans`, `effectsize`, `multcomp`, `ggpubr`, `patchwork`, `pairwiseAdonis`, `diy.sem.plot`, `pvclust`, `ggforce`, `ggalluvial`, and `genzplyr`.

The R scripts assume they are launched from `code/`; scripts using `here()` resolve the repository context, but relative output paths such as `../figures/` still depend on the working directory.

## Full reproducible sequence

```bash
cd code
julia --project=. -e 'using Pkg; Pkg.instantiate()'

julia --project=. 01_BuildNetworks.jl
julia --project=. 02_DynamicSimulation.jl
julia --project=. 03_EcologicalRealism.jl
julia --project=. 04_Topology.jl
julia --project=. 09_Robustness.jl

Rscript 05_EcologicalRealismAnalysis.R
Rscript 06_TopologyAnalysis.R
Rscript 08_StabilityAnalysis.R
Rscript 10_MultivariateDistance.R
Rscript 11_SEM.R
```

## Manuscript rendering

The Quarto component is secondary to the analysis pipeline. `_quarto.yml` renders `index.qmd`, while `supplement/` contains the separate supplementary project.

To render the manuscript locally:

```bash
quarto render
```

The GitHub Actions workflow at `.github/workflows/publish.yml` renders and publishes the project to GitHub Pages on pushes to `main` and by manual dispatch.

## License

See the project `LICENSE` file for licensing information.
