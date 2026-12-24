# How Do We Estimate Ancestral States? Investigating the Influence of Fossil Preservation Bias

## Project Overview

Ancestral state estimation (ASE) is a method used in evolutionary biology to infer the characteristics of ancestral organisms from the traits observed in their descendants and the evolutionary relationships represented by a phylogenetic tree.

Fossil evidence can provide additional information about evolutionary history. However, fossil preservation is not uniform: organisms with different characteristics may have different probabilities of being preserved in the fossil record.

This project uses evolutionary simulations to investigate how **state-dependent fossil preservation bias influences the accuracy of ancestral state estimation** for a binary character.

By using simulated evolutionary histories, the true ancestral states are known, allowing estimated states to be compared directly against the simulated evolutionary history.

## Research Question

**How does variation in fossil preservation between two character states influence the accuracy of ancestral state estimation?**

The project investigates the effects of:
- Preservation heterogeneity between character states.
- Overall fossil preservation intensity.
- Phylogenetic tree characteristics.
- The number of character-state transitions during evolution.

## Methodology

The project uses an R-based simulation and analysis workflow.

### 1. Phylogenetic tree simulation

Phylogenetic trees are generated under a birth–death evolutionary process to represent the relationships between living and ancestral lineages.

### 2. Binary character evolution

A binary character, represented by states **A** and **B**, is simulated across the phylogenetic tree using a random-switching model.

### 3. Fossil preservation simulation

Fossil occurrences are simulated using state-dependent preservation rates:

- `psi_A`: preservation rate for state A.
- `psi_B`: preservation rate for state B.

Changing the relationship between these rates allows different levels of preservation heterogeneity to be investigated.

### 4. Fossil-inclusive phylogenetic reconstruction

The simulated fossil occurrences are incorporated into the phylogenetic tree to create a fossil-inclusive dataset.

### 5. Ancestral state estimation

Ancestral states are estimated using the equal-rates (ER) discrete-character model implemented through `ape::ace()` in R.

### 6. Estimation accuracy assessment

The estimated ancestral states are compared with the known simulated character history to evaluate reconstruction error.

Because the simulations provide a known evolutionary history, estimation accuracy can be assessed directly.

## Simulation Design

The simulation design investigates different combinations of preservation heterogeneity and overall preservation intensity, alongside a no-fossil control.

The original experimental design specifies:

- Five levels of preservation heterogeneity.
- Three levels of overall preservation intensity.
- One no-fossil control condition.
- A target of 500 simulation replicates per scenario.

This gives 16 experimental scenarios and a planned total of 8,000 simulation replicates.

## Results and Visualisations

The repository includes four figures from the research analysis.

### Figure 1 — Ancestral state estimation error and preservation heterogeneity

![Figure 1](results/figures/Figure1_ASE_error_preservation_heterogeneity.png)

### Figure 2 — Tree height and ancestral state estimation error

![Figure 2](results/figures/Figure2_Tree_height_vs_ASE_error.png)

### Figure 3 — Tree shape and ancestral state estimation error

![Figure 3](results/figures/Figure3_Tree_shape_vs_ASE_error.png)

### Figure 4 — Character-state transitions and ancestral state estimation error

![Figure 4](results/figures/Figure4_State_transitions_vs_ASE_error.png)

These visualisations examine the relationship between preservation conditions, phylogenetic characteristics and ancestral state estimation error.

## Statistical Analysis

The analysis workflow includes comparisons of preservation heterogeneity and preservation intensity, together with post-hoc pairwise comparisons.

The analysis script also produces visualisations for examining relationships between estimation error and simulated evolutionary characteristics.

## Repository Structure

```text
ASE-Fossil-Simulation/
├── README.md
├── .gitignore
├── R/
│   ├── 01_simulate_fossils.R
│   └── 02_analyze_results.R
└── results/
    └── figures/
        ├── Figure1_ASE_error_preservation_heterogeneity.png
        ├── Figure2_Tree_height_vs_ASE_error.png
        ├── Figure3_Tree_shape_vs_ASE_error.png
        └── Figure4_State_transitions_vs_ASE_error.png
```

## Technologies and Packages

- **R** — simulation and statistical analysis.
- **ape** — phylogenetic analysis and ancestral state estimation.
- **TreeSim, FossilSim and paleotree** — evolutionary and fossil simulation workflows.
- **phytools and phangorn** — phylogenetic methods.
- **dplyr and tidyr** — data manipulation.
- **ggplot2** — data visualisation.
- **emmeans** — post-hoc comparisons.

## Running the Project

The scripts are organised into two stages.

**Step 1 — Run the simulations**

```r
source("R/01_simulate_fossils.R")
```

**Step 2 — Analyse the results**

```r
source("R/02_analyze_results.R")
```

The analysis script requires the corresponding simulation results CSV file. Raw simulation output is not included in this repository.

## Limitations

This is a simulation-based investigation using a binary character and an equal-rates evolutionary model. The findings should therefore be interpreted within the assumptions of the simulation framework rather than treated as a universal description of fossil preservation or ancestral state estimation.

## Acknowledgements

This project was completed as part of the MSc Bioinformatics programme at the University of Bristol.

**Academic Supervisor:** Dr Joseph Keating

## Author

**Karthika Harikumar Sangeetha**

MSc Bioinformatics | University of Bristol

[GitHub Profile](https://github.com/KarthikaHSang)
