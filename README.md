# SUMMA Python Wrapper

A lightweight Python optimization interface for [SUMMA](https://github.com/CH-Earth/summa), including coupled SUMMA–mizuRoute calibration and two-level parallelization for large-scale calibration experiments.

**SUMMA is the main hydrological modelling code.** This optional wrapper connects Python optimizers to SUMMA through the compiled `libsumma.so` library. It uses SUMMA's native TOML configuration, parameter definitions, physical constraints, model simulations, objective calculations and NetCDF outputs without changing their scientific implementation. Python manages candidate generation, optimization and parallel evaluation.

## Supported optimization algorithms

| Algorithm | Implementation | Parameter-level parallelization |
|---|---|---|
| Dynamically Dimensioned Search (DDS) | Custom Python implementation | Asynchronous evaluation and search updates |
| DDS | SPOTPY | Sequential within each calibration |
| Genetic Algorithm (GA) | pymoo | Parallel population evaluation |
| Differential Evolution (DE) | SciPy | Parallel population evaluation; deferred updating |
| SHADE | Custom NumPy implementation | Parallel population evaluation |
| L-SHADE | Custom NumPy implementation | Parallel population evaluation with population reduction |
| Adaptive Differential Evolution (ADE) | DetPy | — |
| CMA-ES | cma | Parallel population evaluation through the ask–tell interface |
| SCE-UA | SPOTPY | Parallel complex evolution |
| Enhanced SCE-UA | sceua-based adapter (Latin Hypercube Sampling and PCA-based population recovery) | Parallel evaluation during complex evolution |

**Python dependencies:** Python 3.11+, `numpy`, `scipy`, `pymoo`, `cma`, `spotpy`, `sceua==0.1.0`; `mpi4py` (tested with version 4.0.0) is required for MPI-enabled Python calibration. Native dependencies include MPI, NetCDF, SUNDIALS and mizuRoute for the tested coupled SUMMA configuration.

## Two-level parallel calibration

The wrapper extends the two-level model-instance parallelization concept used in native SUMMA calibration to a common Python optimization framework. Computational resources can be distributed between independent calibrations and concurrent parameter evaluations within each calibration.

![Two-level parallelization framework: dynamic calibration scheduler, independent calibration groups and parallel SUMMA model workers](figures/two_level_parallelisation_600dpi.webp)

*Level 1 distributes independent calibration tasks; Level 2 distributes candidate parameter sets within each calibration.*

### Level 1 — Calibration-level parallelization

A dynamic calibration scheduler assigns independent calibration tasks (different catchments or independent runs of the same catchment) to available calibration groups. Each group contains an optimization controller and its own model workers. When a group completes a calibration, the scheduler assigns the next pending task, reducing idle capacity across the allocated resources.

In the FIR pooled workflow, Slurm allocates compute resources and launches independent MPI calibration groups. Model inputs are staged into node-local scratch once per node to reduce shared-filesystem I/O.

### Level 2 — Parameter-level parallelization

Within each MPI calibration group, rank 0 coordinates the optimization and the remaining ranks evaluate candidate parameter sets using independent SUMMA–mizuRoute model instances. Workers access the shared library through `ctypes`, remain initialized during the calibration, and return objective function values to the controller. Each worker has an isolated runtime environment.

For GA, DE, CMA-ES, SHADE and L-SHADE, parameter evaluations are dispatched dynamically within each generation, but optimization updates are synchronous: the full batch must finish before the next population is generated. Custom DDS instead updates its search asynchronously as evaluation results arrive. The SCE-UA adapters exploit parallelism during complex evolution, with synchronization as required by their respective implementations.

### Implementation

The common MPI evaluation infrastructure resides in `python_wrapper/optimization_core.py`. The `setup_mpi()` function establishes communication through `mpi4py` using `MPI.COMM_WORLD` within each calibration group. Batch and asynchronous evaluation routines distribute parameter sets and collect results; worker-serving logic executes the simulations and returns objective values. The wrapper also records evaluation timing and worker assignments in calibration outputs for performance analysis.

Algorithm-specific adapters connect the optimizers to this common infrastructure. The installed external optimization packages are not modified, nor are the underlying SUMMA–mizuRoute modelling equations changed for this parallelization effort. Parallel adapters can nevertheless change the search trajectory (for example, deferred DE updates, asynchronous DDS and adapted SCE-UA evolution); identical results to sequential optimization are not guaranteed for every algorithm.

### Computational resource allocation

For a pooled MPI allocation with one controller rank per calibration group, the number of concurrently available calibration groups depends on the number of allocated CPUs and the number of model workers per group. Group sizes are selected according to optimizer characteristics, population size and synchronization requirements, subject to per-node CPU and memory constraints.

For example, the GA4 experiment uses 112 CENTURY catchments, two independent runs per catchment and 5,000 evaluations per calibration (25 candidates × 200 evaluated populations, including the initial population). On two FIR nodes with 192 allocated CPUs each, the configuration supports 48 concurrent calibration groups, each containing one controller and seven model workers: 48 × (1 + 7) = 384 ranks. Each group processes one calibration at a time, and the scheduler refills groups until all 224 calibration tasks are completed.

With seven workers, a population of 25 requires four idealized evaluation waves, leaving three unused worker slots in the final wave. Eight workers would still require four waves, but leave seven unused slots in the final wave. Actual evaluations are dynamically dispatched rather than synchronized into fixed waves. This illustrates why increasing workers per group does not necessarily improve overall throughput.

### HPC execution strategies

- **Option A — Pooled Slurm (preferred for the tested MPI workflow):** Runs independent calibrations in one multi-node allocation with dynamic calibration scheduling and, for MPI-enabled adapters, parallel parameter evaluation within each group.
- **Option B — Slurm arrays:** Runs one calibration per array task, with private scratch and shared-filesystem model inputs. The original single-calibration execution workflow remains available.

Both strategies preserve SUMMA's native calculations, independent run seeds, NetCDF outputs and completion verification. The pooled launchers are FIR-specific research examples rather than portable, general-purpose HPC launchers.

## Documentation

- [User guide](USER_GUIDE.md) — installation, configuration, optimization and Slurm execution
- [Development notes](DEVELOPMENT.md) — architecture, source files, native API and integration details


