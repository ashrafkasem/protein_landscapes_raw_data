# Thylakoid Membrane Protein Packing Analysis

This repository contains scripts and data for analyzing and simulating protein packing in thylakoid membranes. The work involves Monte Carlo simulations with simulated annealing to optimize protein positions, and analysis of experimental data to understand protein organization patterns.

## Repository Structure

```
.
├── data/
│   ├── EXP/                          # Experimental data
│   │   ├── Dark_original/            # Original experimental membrane data
│   │   ├── no_swapping_assume_c2s2/  # annealed membranes without swapping, assuming C2S2
│   │   ├── no_swapping_assume_c2s2m2/# annealed membranes without swapping, assuming C2S2M2
│   │   ├── size_dependent_swapping_biochem_loopcytb6f_first_annealing/  # Size-dependent swapping with biochemical loop for cytb6f, first annealing membranes out of 5 iterations 
│   │   ├── swap_noc2_cytb6floop_first_annealing/  # Swapping without C2, cytb6f loop, first annealing out of 5 iterations
│   │   ├── swapping_biochem_loopc2/  # Simulations with biochemical loop over c2 percentages and with swapping
│   │   └── swap_size_dependent50perc/# Size-dependent swapping simulations assuming cytb6f is 50% of the overall proteins
│   └── SIM/                          # Pure simulation data
│       ├── merged_scratch_350nm_c2s2/
│       ├── merged_scratch_350nm_c2s2m2/
│       └── merged_scratch_350nm_c2s2m2_c2s2_c2/
└── scripts/
    ├── anneal_WT_data_swapping_cytb6floop.py
    ├── rdf_nndf_nnadf.py
    └── simulate_membrane.py
```

## Data Description

### Experimental Data (EXP/)

The experimental data consists of membrane images analyzed to extract protein positions and boundaries:

- **Dark_original/**: Contains original experimental data from dark-adapted samples
  - `WDS_*.tifFinalResults.txt`: Boundary coordinates for each membrane region
  - `WDS_*Results.npz`: Protein positions, orientations, and types stored as NumPy arrays
  - `summary_df.csv`: Summary statistics (membrane dimensions, area, PSII counts)
  - `summary_plot_dark.png`: Visualization of summary data

- **Other EXP subdirectories**: Contain results from various simulation conditions:
  - `no_swapping_assume_c2s2/`: Simulations without protein swapping, assuming all PSII are C2S2
  - `no_swapping_assume_c2s2m2/`: Simulations without protein swapping, assuming all PSII are C2S2M2
  - `size_dependent_swapping_biochem_loopcytb6f_first_annealing/`: Size-dependent swapping with biochemical loop constraints for cytb6f, first annealing iteration
  - `swap_noc2_cytb6floop_first_annealing/`: Swapping simulations excluding C2, with cytb6f loop constraints, first annealing iteration
  - `swapping_biochem_loopc2/`: Simulations with biochemical loop constraints over C2 percentages and with protein swapping
  - `swap_size_dependent50perc/`: Size-dependent swapping simulations assuming cytb6f represents 50% of total proteins

### Simulation Data (SIM/)

Pure simulation data generated from scratch with specified protein compositions:
- Membrane size: 350 nm × 350 nm
- Different protein type configurations (C2S2, C2S2M2, mixed)

### Data File Formats

- **`.npz` files**: NumPy compressed arrays containing:
  - `list_pos`: Protein center positions (x, y coordinates)
  - `list_R2_orient`: Protein rotation matrices
  - `list_protein_type`: Protein type identifiers (e.g., 'c2s2m2', 'cytb6f', 'lhcii', 'c2', 'c2s2')
  - `list_protein_area`: Protein areas
  - `membrane_size`: Membrane dimensions
  - `U_tot`: Total potential energy (for annealed membranes)
  - Additional annealing monitoring data

- **`.txt` files**: Boundary coordinates (x, y pairs) defining membrane region perimeters

## Scripts

### 1. `simulate_membrane.py`

Creates initial membrane configurations and performs simulated annealing.

**Purpose**: Generate synthetic membrane configurations with specified protein compositions and optimize them through simulated annealing.

**Key Features**:
- Creates membranes with configurable protein type ratios (C2S2M2, C2S2, LHCII, Cytb6f)
- Random initial placement of proteins
- Simulated annealing with temperature, translation, and rotation schedules
- Saves final membrane configuration and annealing history

**Usage**:
```bash
python scripts/simulate_membrane.py
```

**Output**: 
- `*_annealing.npz`: Annealing history and monitoring data
- `*_membrane.npz`: Final optimized membrane configuration

### 2. `anneal_WT_data_swapping_cytb6floop.py`

Performs simulated annealing on experimental membrane data with protein type swapping.

**Purpose**: Take experimental membrane data, swap protein types according to specified rules, and optimize through simulated annealing.

**Key Features**:
- Loads experimental membrane data from `.npz` files
- Swaps protein types based on biochemical constraints:
  - C2S2M2 can swap with Cytb6f, C2S2, or C2
  - C2S2 can swap with C2 or Cytb6f
  - C2 can swap with Cytb6f
- Maintains specified Cytb6f percentage
- Uses experimental boundary constraints
- Performs simulated annealing with adaptive temperature control

**Usage**:
```bash
python scripts/anneal_WT_data_swapping_cytb6floop.py \
    --outputdir <output_directory> \
    --membrane_file <path_to_membrane.npz> \
    --cytb6f_percentage <percentage_value>
```

**Arguments**:
- `--outputdir`: Directory to save results
- `--membrane_file`: Path to input membrane `.npz` file
- `--cytb6f_percentage`: Desired percentage of Cytb6f proteins (0.0-1.0)

**Output**:
- `*_annealing.npz`: Annealing history
- `*_membrane.npz`: Optimized membrane configuration
- `*_monitoring.npz`: Monitoring statistics

### 3. `rdf_nndf_nnadf.py`

Computes radial distribution functions (RDF) and nearest neighbor distribution functions (NNDF).

**Purpose**: Analyze spatial organization of proteins in membranes by computing pair correlation functions.

**Key Features**:
- Computes RDF for specified protein types
- Supports paired NNDF (between different protein types) and standard NNDF
- Edge correction for finite membrane boundaries
- Aggregates results across multiple membrane configurations

**Usage**:
Modify the script to specify:
- `membrane_file_list`: List of membrane `.npz` files to analyze
- `boundary`: Boundary type ('square' or path to boundary file)
- `protein_types`: Protein types to analyze
- `r`, `delta_r`: RDF parameters (maximum distance and bin size)

**Output**:
- Mean and standard deviation of RDF/NNDF across all analyzed membranes

## Dependencies

The scripts require the following Python packages:

- `numpy`: Numerical computations
- `pymembrane`: Coarse-grained membrane simulation package
  - `pymembrane.structure.cg_particle.CGProtein`
  - `pymembrane.structure.membrane.Membrane`, `MonteCarloMembrane`
  - `pymembrane.parameters.thylakoid.protein_default`
  - `pymembrane.parameters.thylakoid.plants.forcefields.ff_atomclash`
- `Bio`: Biopython (for protein structure handling)
- `pathlib`: Path handling
- `argparse`: Command-line argument parsing

## Protein Types

The simulations work with the following protein complexes:

- **LHCII**: Light-harvesting complex II
- **C2S2**: PSII supercomplex with 2 copies of CP47 and 2 copies of CP43
- **C2S2M2**: PSII supercomplex with 2 copies of CP47, 2 copies of CP43, and 2 LHCII trimers
- **C2**: PSII dimer core
- **Cytb6f**: Cytochrome b6f complex

## Simulation Parameters

### Simulated Annealing Schedule

The annealing process uses:
- **Temperature range**: Typically 400,000 → 0.1 (arbitrary units)
- **Translation range**: Maximum displacement decreases from 50 → 0.5 Å
- **Rotation range**: Maximum rotation decreases from 40° → 5°
- **Annealing steps**: 20 steps per temperature level
- **Force field**: Atom clash detection (`forcefield_atomclash`)

### Membrane Parameters

- **Membrane size**: 350 nm × 350 nm (3500 Å) for simulations
- **Monte Carlo parameters**:
  - `kBT`: 200,000
  - `r_max`: 200 Å
  - `phi_max`: 120°

## Analysis Workflow

1. **Experimental Data Processing**:
   - Load experimental membrane boundaries and protein positions
   - Use `anneal_WT_data_swapping_cytb6floop.py` to optimize with swapping

2. **Pure Simulations**:
   - Use `simulate_membrane.py` to generate synthetic membranes
   - Compare with experimental data

3. **Analysis**:
   - Use `rdf_nndf_nnadf.py` to compute spatial correlation functions
   - Compare RDF/NNDF between experimental and simulated membranes

## Notes

- The experimental boundary files (`.tifFinalResults.txt`) contain x-y coordinate pairs defining membrane perimeters
- Protein positions are stored in 2D (x, y) coordinates with rotation matrices for 3D orientation
- The swapping rules in `anneal_WT_data_swapping_cytb6floop.py` reflect biochemical constraints on which protein types can interconvert
- Multiple annealing iterations may be required for convergence, especially for large membranes

## Citation

If you use this code or data in your research, please cite the associated manuscript.

## Contact

For questions about the code or data, please contact the corresponding author.

