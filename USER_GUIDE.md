# SUMMA Python Wrapper — User Guide

> **Status:** Documentation draft based on the FIR-tested PR675-compatible implementation, including two-level MPI parallelization (December 2026). Replace the example repository URL and verify installation on a clean checkout before treating this as a release guide.

## 1. Purpose

The SUMMA Python wrapper provides a **simple, lightweight interface** that connects Python optimization algorithms to coupled SUMMA–mizuRoute through the compiled `libsumma.so` library. **It uses SUMMA's existing simulation and calibration routines without modifying the underlying model calculations or introducing a new executable launch for each parameter evaluation.** It also uses SUMMA's native TOML configuration files, ensuring consistency with the original model setup.

**SUMMA** handles parameter definitions, transformations, physical constraints, simulations, and objective calculations, while **Python** generates candidate parameter sets and manages the optimization process. The wrapper avoids launching a new SUMMA executable for each trial, and retains initialized model instances across trials. Independent calibrations can run concurrently, and MPI-enabled calibrations distribute parameter evaluations among separate model-worker processes.

## 2. Requirements

- A compatible **SUMMA calibration source** containing the native modules called by `fortran_api/summa_python_api.f90` (the FIR implementation is associated with commit `98b8450423b6b4558c855363772f5b3c6b315cd7`). The wrapper does **not** supply or replace SUMMA itself.
- CMake, C/Fortran compiler, MPI, NetCDF C/Fortran; SUNDIALS and mizuRoute for the tested coupled configuration.
- Python **3.11 or newer** (`tomllib` is used), plus `numpy`; algorithm-specific packages: `pymoo` (GA), `scipy` (DE), `cma` (CMA-ES), `spotpy` (SPOTPY DDS/SCE-UA), and `sceua==0.1.0` (enhanced SCE-UA). Custom DDS, SHADE and L-SHADE use NumPy.
- `mpi4py` (tested version 4.0.0) for parameter-level MPI parallelization; `netCDF4` and `matplotlib` for verification and analysis. Slurm with PMIx support and node-local scratch (`SLURM_TMPDIR`) for the supplied HPC workflow.
- Working model input data and observations for the selected basin.

**Verified FIR software environment:** `StdEnv/2023`, `gcc/12.3`, `openmpi/4.1.5`, `netcdf/4.9.2`, `netcdf-fortran/4.6.1`, `cmake/3.31.0`, `openblas/0.3.24`, locally built SUNDIALS 7.3.0. Adapt module names to your system.


## 3. Download SUMMA and the Python wrapper

The Python wrapper is installed alongside SUMMA. You need to download two repositories:

1. **SUMMA:** The hydrological model and its native calibration routines.
2. **SUMMA Python Wrapper:** The Python interface, optimization algorithms, and installation script.

First, create a working directory:

```bash
mkdir -p ~/summa_workspace
cd ~/summa_workspace
```

Clone SUMMA and select the compatible development branch:

```bash
git clone https://github.com/CH-Earth/summa.git summa
cd summa
git checkout develop
cd ..
```

Clone the Python wrapper:

```bash
git clone https://github.com/Armanhd/hydro-python-wrapper.git summa_python_wrapper
```

**Note:** The wrapper repository URL is proposed and should be updated once the repository is published. Use a verified compatible SUMMA revision; the latest `develop` commit is not automatically guaranteed to work.

Create a separate directory for compiling SUMMA:

```bash
mkdir -p build/summa_python
```

Your directory structure should now look like this:

```text
summa_workspace/
├── summa/                 # SUMMA source code
├── summa_python_wrapper/  # Python wrapper source code
└── build/
    └── summa_python/      # Compilation directory
```

Finally, define the paths used throughout this guide:

```bash
export SUMMA="$HOME/summa_workspace/summa"
export WRAPPER="$HOME/summa_workspace/summa_python_wrapper"
export BUILD="$HOME/summa_workspace/build/summa_python"
```

These paths will be used in the following steps to install the Python interface, compile `libsumma.so`, and run calibration.

**Do not compile SUMMA yet.** The next section explains how to install the Fortran API into the SUMMA source tree before building the shared library.


## 4. Load model libraries and Python environment

For the validated FIR environment:

```bash
source /path/to/summa/load_model_env_fir.sh
module load scipy-stack/2024b
module load mpi4py/4.0.0
```

On a different system, load matching compiler/MPI/NetCDF/SUNDIALS modules and install Python dependencies in a dedicated environment:

```bash
python3 -m venv /path/to/venv
source /path/to/venv/bin/activate
python -m pip install -r "$WRAPPER/requirements.txt"
python --version
```

The requirements include `sceua==0.1.0`. Install or load `mpi4py` against the same MPI implementation used by `libsumma.so`; on FIR prefer the compatible site module rather than installing a conflicting MPI runtime. Check that the selected Python environment can import the required packages, including `netCDF4` and `mpi4py`.

The enhanced SCE-UA runner includes a compatibility adjustment for the Latin Hypercube Sampling interface in SciPy versions earlier than 1.15.

Use a Python runtime and shared libraries compatible with the compiled Fortran library. The **environment loader** sets software/library paths; the **scientific TOML** below does not load software modules.

## 5. Install the Fortran API and compile `libsumma.so`

The installer copies one Fortran file and updates SUMMA's two CMake files. It is dry-run by default; it does **not** compile the model or install Python packages.

```bash
python "$WRAPPER/install_wrapper.py" --summa-source "$SUMMA"
python "$WRAPPER/install_wrapper.py" --summa-source "$SUMMA" --apply
```

For the tested coupled MPI/SUNDIALS/TOML configuration, the relevant CMake options were:

```bash
mkdir -p "$BUILD"
cmake -S "$SUMMA/build" -B "$BUILD" \
  -DCMAKE_Fortran_COMPILER="$(command -v gfortran)" \
  -DCMAKE_C_COMPILER="$(command -v gcc)" \
  -DCMAKE_CXX_COMPILER="$(command -v g++)" \
  -DCMAKE_Fortran_FLAGS='-ffree-line-length-none' \
  -DUSE_MPI=ON -DUSE_SUNDIALS=ON \
  -DUSE_MIZUROUTE=ON -DUSE_TOML=ON \
  -DSUNDIALS_DIR="$SUNDIALS_DIR" \
  -DCMAKE_PREFIX_PATH="$SUNDIALS_ROOT" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_POSITION_INDEPENDENT_CODE=ON
cmake --build "$BUILD" --target summa --parallel 8
nm -D "$BUILD/libsumma.so" | grep summa_py_
```

The tested FIR build had `BUILD_SHARED_LIBS=OFF`, yet produced `libsumma.so` as its `summa` target. Do not assume that setting `BUILD_SHARED_LIBS=ON` is required. If reusing a prior CMake build directory, confirm that the Python API source was discovered and compiled.

## 6. Prepare and validate a basin

Prepare ordinary SUMMA/mizuRoute inputs first: forcings, attributes, model decisions and parameter tables, cold-state file, mizuRoute routing/topology and HRU-to-reach mapping, streamflow observations, and a valid SUMMA calibration TOML. Check forcing/attribute HRU IDs and the routed outlet. Run and validate a normal coupled model simulation before debugging the Python optimizer.

For calibration, `write_timeseries = false` reduces repeated trial output. Do not confuse this switch with native **calibration NetCDF**, which is recorded separately.

## 7. Configure scientific calibration (SUMMA TOML)

The SUMMA TOML specifies the case, simulation and spin-up periods, file paths, mizuRoute coupling, observations, calibration targets/weights, and native parameter definitions. The current `pymoo_calibration/calibration_config.py` *reads* this file; it does **not** define parameter bounds. SUMMA supplies physical parameter names, bounds, log transforms, ratios and feasibility checks.

Important: **`state_path` must be writable for restart output**. In the tested Slurm launcher, the cold-state input is symlinked into a private node-local `summa_state` directory and the rendered TOML points there; the trial `output_path` is also redirected to scratch. Do not point multiple tasks at one writable restart directory.

## 8. Verify one Python evaluation

Before running a calibration, verify that the compiled SUMMA library exposes the required Python API functions:

```bash
nm -D "$BUILD/libsumma.so" | grep -E 'summa_py_(init|evaluate|get_parameter)'
```

After checking the exported symbols, perform a short calibration using one of the supported optimizer scripts. A passing end-to-end evaluation must load the library, initialize SUMMA, obtain parameters, check feasibility, and return finite objective values from coupled SUMMA–mizuRoute.

## 9. Run one calibration

The current drivers accept `--config`, `--library`, `--output-prefix`, `--n-evaluations`, `--run-index`, `--seed` and `--dry-run`. Use a **concrete, fully resolved** model TOML (not the placeholder template). An example:

```bash
export PYWRAP="$WRAPPER/python_wrapper"
export CONFIG=/path/to/resolved_summa_config.toml
export LIB="$BUILD/libsumma.so"
mkdir -p /path/to/results

python "$PYWRAP/pymoo_calibration/run_calibration.py" \
  --config "$CONFIG" --library "$LIB" \
  --output-prefix /path/to/results/GA_test \
  --n-evaluations 20 --population-size 10 \
  --seed 42 --run-index 1 --dry-run
```

Remove `--dry-run` **only after** the one-evaluation test and writable-path checks pass. Use unique output prefixes for each run.

| Algorithm | Python package / implementation | Current entry-point | Main options in addition to common options |
|---|---|---|---|
| Custom DDS | Custom NumPy | `algorithms/custom_dds.py` | `--perturbation-scale`, `--boundary-method reflect\|reject`, `--max-attempts` |
| SPOTPY DDS | `spotpy` | `algorithms/spotpy_dds.py` | `--perturbation-scale` |
| GA (pymoo) | `pymoo` | `pymoo_calibration/run_calibration.py` | `--population-size`, `--crossover-prob`, `--crossover-eta`, `--mutation-prob`, `--mutation-eta` |
| Differential Evolution (SciPy) | `scipy` | `run_de_calibration.py` | `--population-size`, `--strategy`, `--mutation`, `--crossover` |
| CMA-ES | `cma` | `run_cmaes_calibration.py` | `--population-size`, `--sigma` |
| SCE-UA (SPOTPY) | `spotpy` | `algorithms/sceua.py` | `--ngs`, `--kstop`, `--peps`, `--pcento` |
| Enhanced SCE-UA (sceua) | `sceua==0.1.0` + wrapper adapter | `run_sceua_calibration.py` | `--ngs` |
| SHADE | Custom NumPy | `run_adaptive_de_calibration.py` | `--algorithm shade`, `--population-size`, `--memory-size`, `--p-best-rate` |
| L-SHADE | Custom NumPy | `run_adaptive_de_calibration.py` | `--algorithm lshade`, `--population-size`, `--memory-size`, `--p-best-rate` |
| Adaptive DE (DetPy) | `detpy` | `run_detpy_calibration.py` | — |

All supported MPI adapters use the common `mpi4py` evaluation infrastructure; SPOTPY DDS supports sequential parameter evaluation only.

**Currently unavailable:** NSGA-II is not supported. For initial tests, use an evaluation budget divisible by the population size for GA and CMA-ES. The pooled launcher assigns seeds as `seed_base + run_index - 1`; when running drivers directly, check their seed handling and record the effective seed. Failed trials count towards the evaluation budget; SCE-UA can terminate early under its convergence criteria.

### Adaptive Differential Evolution: SHADE and L-SHADE

The wrapper supports two adaptive Differential Evolution algorithms implemented directly in NumPy:

- **SHADE:** Adapts mutation and crossover parameters based on successful candidate solutions.
- **L-SHADE:** Extends SHADE by gradually reducing the population size during optimization.

Both algorithms use SUMMA's existing parameter definitions, physical feasibility constraints, objective functions, and NetCDF output interface. They are independent of the SciPy Differential Evolution implementation.

**Available settings:**

| Option | Description |
|---|---|
| `--algorithm` | `shade` or `lshade` |
| `--population-size` | Initial population size (minimum 4) |
| `--memory-size` | Number of adaptation memory entries |
| `--p-best-rate` | Fraction of the best-ranked population used for p-best selection |
| `--n-evaluations` | Total evaluation budget, including failed trials |
| `--seed` | Random seed |

**Example: Running L-SHADE**

```bash
python "$PYWRAP/run_adaptive_de_calibration.py" \
  --config "$CONFIG" \
  --library "$LIB" \
  --output-prefix /path/to/results/LSHADE_test \
  --algorithm lshade \
  --n-evaluations 5000 \
  --population-size 50 \
  --memory-size 5 \
  --p-best-rate 0.11 \
  --seed 42 \
  --run-index 1 \
  --dry-run
```

Remove `--dry-run` after validating the model configuration and writable output directories.

**Tested FIR configurations:**

| Scenario | Algorithm | Population | Memory | p-best rate |
|---|---|---:|---:|---:|
| ADE1 | SHADE | 50 | 5 | 0.11 |
| ADE2 | L-SHADE | 50 | 5 | 0.11 |
| ADE3 | L-SHADE | 30 | 5 | 0.11 |
| ADE4 | L-SHADE | 100 | 5 | 0.20 |

Both algorithms successfully completed initial 100-evaluation integration tests, including output verification. The SHADE (ADE1_MPI) and L-SHADE (ADE3_MPI) production configurations subsequently completed 224 calibrations each across 112 CENTURY basins, with 5,000 evaluations per run.

The initial tests confirm that SHADE and L-SHADE work with the SUMMA Python interface. They do not demonstrate improved calibration performance compared with other algorithms.

For FIR MPI multi-basin experiments, SHADE and L-SHADE use the common pooled MPI launcher with `ALGORITHM=shade` or `ALGORITHM=lshade`. The worker selects `verify_calibration_ADE.py` automatically.

### SCE-UA: selecting the standard or enhanced implementation

Two SCE-UA implementations are available. They share SUMMA's native scientific configuration and objective calculations but differ in their search implementation.

| Feature | Standard SCE-UA | Enhanced SCE-UA |
|---|---|---|
| Python package | `spotpy` | `sceua==0.1.0` |
| Direct Python entry point | `algorithms/sceua.py` | `run_sceua_calibration.py` |
| Slurm algorithm selector | `ALGORITHM=sceua` | `ALGORITHM=sceua` |
| Implementation selector | `SCEUA_IMPLEMENTATION=spotpy` (default) | `SCEUA_IMPLEMENTATION=enhanced` |
| Main scenario settings | `ngs`, `kstop`, `peps`, `pcento` | `ngs` (other enhanced settings use runner defaults in the current launcher) |
| Search approach | Standard shuffled complex evolution | LHS initialization, PCA recovery and enhanced evolution |

For pooled Slurm execution, put the following exports in your own submission script, before calling `run_production_pool_MPI.sh`. Do not edit the common scheduler or worker to select the implementation.

**Standard SCE-UA (SCE1_MPI production example):**

```bash
export ALGORITHM=sceua
export SCEUA_IMPLEMENTATION=spotpy
export SCENARIO_CONFIG="$EXP/settings/scenario_SCE1_MPI.toml"
export MODEL_WORKERS=2
```

The corresponding scenario contains:

```toml
[sceua]
ngs = 2
kstop = 10
peps = 0.001
pcento = 0.1
```

**Enhanced SCE-UA (SCE8_MPI production example):**

```bash
export ALGORITHM=sceua
export SCEUA_IMPLEMENTATION=enhanced
export SCENARIO_CONFIG="$EXP/settings/scenario_SCE8_MPI.toml"
export MODEL_WORKERS=5
```

The enhanced launcher reads `ngs = 4` from the `[sceua]` section. The tested enhanced configuration uses alpha = 1.0 and beta = 0.5; the current pooled launcher passes only `--ngs`, not arbitrary enhanced search settings from the scenario. These example scenario filenames refer to the FIR production experiments and are not bundled with the minimal repository example. Create or adapt your own scenario, including `sceua` in the selected algorithms, and give each implementation a distinct scenario ID to avoid output collisions. The worker counts are tested allocations, not mandatory defaults or proven optima.

Both submission scripts then call:

```bash
exec bash "$EXP/settings/run_production_pool_MPI.sh" --run
```

For direct sequential execution, select the appropriate Python entry point instead of setting `SCEUA_IMPLEMENTATION`. For example, standard SCE-UA:

```bash
python "$PYWRAP/algorithms/sceua.py" \
  --config "$CONFIG" --library "$LIB" \
  --output-prefix /path/to/results/SCEUA_standard_test \
  --n-evaluations 5000 --ngs 2 --kstop 10 \
  --peps 0.001 --pcento 0.1 \
  --seed 42 --run-index 1 --dry-run
```

#### Enhanced SCE-UA direct execution

The wrapper supports an alternative SCE-UA implementation through the `sceua` package (v0.1.0). It uses Latin Hypercube Sampling (LHS), PCA-based population recovery and enhanced complex evolution. It preserves the existing SUMMA parameter definitions, physical constraints, objective functions and native NetCDF outputs.

Example:

```bash
python "$PYWRAP/run_sceua_calibration.py" \
  --config "$CONFIG" \
  --library "$LIB" \
  --output-prefix /path/to/results/SCEUA_test \
  --n-evaluations 5000 \
  --ngs 2 \
  --seed 42 \
  --run-index 1 \
  --dry-run
```

The initial population contains `ngs × (2D + 1)` candidates, where `D` is the number of calibration parameters. The runner enforces the evaluation-budget upper limit independently of the optimizer.

The enhanced parallel adapter uses package helpers and wrapper-managed evolution; its trial sequence need not match the sequential package implementation. Both implementations have a maximum evaluation budget; convergence or algorithm-specific stopping may result in fewer evaluations.


## 10. Run multiple basins with Slurm and MPI

### 10.1 Two-level parallelization

![Two-level parallelization framework](figures/two_level_parallelisation_600dpi.webp)

The wrapper uses Slurm for resource allocation and calibration-level scheduling, and `mpi4py` for communication within each calibration group. The shared evaluation framework is implemented in `python_wrapper/optimization_core.py`; algorithm-specific adapters connect the optimizers to this framework. No changes to the installed external optimizer packages or underlying SUMMA–mizuRoute modelling equations are required for this parallelization.

- **Level 1 — Calibration-level parallelization:** A dynamic scheduler assigns independent basin/run tasks to available calibration groups. When a group finishes, another task is assigned to the released resources.
- **Level 2 — Parameter-level parallelization:** Each MPI group contains one Python optimizer controller (rank 0) and multiple SUMMA model workers. Each worker executes a complete coupled model instance for one candidate parameter set, including all HRUs and routing. This is trial parallelization, not spatial domain decomposition.

| Algorithm | Parameter-level execution strategy |
|---|---|
| GA, SciPy DE, CMA-ES, SHADE, L-SHADE | Dynamic, asynchronous candidate evaluation within a generation; synchronous population updates after the candidate batch finishes. |
| Custom DDS | Asynchronous candidate evaluations and optimization updates as results become available. |
| SPOTPY SCE-UA | Parallel complex evolution with synchronization and shuffling. |
| Enhanced SCE-UA | Wrapper-managed parallel candidate evaluation and complex evolution, with synchronization at evolution stages. |
| SPOTPY DDS | Sequential parameter evaluations; independent calibrations can still run concurrently. |

For population-based algorithms, a free worker receives the next available candidate without waiting for other workers. The optimizer waits for the entire candidate batch before updating its population. MPI execution can change the search trajectory of asynchronous DDS, deferred-update DE and SCE-UA; identical seeds do not guarantee identical serial and parallel results.

### 10.2 Files and user-configurable settings

The supplied `examples/settings/` scripts are copies of the FIR-tested `exp57/settings/` implementation. They currently retain FIR/CENTURY paths and assumptions. They are **reference implementations, not yet portable launchers**. Adapt the experiment directory, dataset layout, Python environment, library path and Slurm account to your system before running them. The repository example scenario is not automatically a complete runnable dataset.

| File | Role | User action |
|---|---|---|
| `summa_config_template.toml` | Scientific configuration, model files, objectives and parameter definitions | Configure the model and calibration targets. |
| `manifest.toml` | Basin inventory | Select cases. |
| `scenario_*.toml` | Optimizer settings, evaluation budget, independent runs, seed base and memory setting | Configure the experiment; use a unique scenario ID. |
| `submit_*.sh` | User-created Slurm submission script | Set node/CPU/memory allocation, algorithm, scenario and `MODEL_WORKERS`. |
| `run_production_pool_MPI.sh` | Common dynamic scheduler | Reuse after adapting site paths. |
| `run_production_pool_worker_MPI.sh` | Prepares and executes each calibration group | Reuse after adapting site paths. |
| `verify_calibration.py`, `verify_calibration_ADE.py` | Output verification | Selected automatically by the MPI worker. |

The scheduler derives the number of tasks from the manifest and `optimization.independent_runs`, not from the native manifest's `cases_per_node`. The current staging code requires 112 basins and its preview checks task indices 0 and 223; adapt these checks when using a different inventory or run count (or preview individual valid indices through the worker script). The scenario's `execution.mpi_processes` must remain 1: each model instance is independent, and the group size is controlled separately by `MODEL_WORKERS`.

### 10.3 Select node and CPU allocation

**Where does the user specify `MODEL_WORKERS`?** In their own Slurm submission script, for example `submit_exp57_GA4_MPI_whole_node.sh`. It is a shell environment variable, not a `#SBATCH` directive or scientific TOML option. The common scheduler reads it automatically. Users can alternatively export it in the shell before submitting a job, as long as the variable is exported to the allocation.

For GA4 (population 25, 200 evaluated populations, 5,000 trials), the tested FIR allocation was:

```bash
#SBATCH --nodes=2
#SBATCH --ntasks=384
#SBATCH --ntasks-per-node=192
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=3G

export MODEL_WORKERS=7
```

Slurm determines the total allocated resources. `MODEL_WORKERS` determines how those resources are divided between the two levels. The scheduler adds one controller rank for MPI groups. For `MODEL_WORKERS=1`, it instead uses one sequential process per calibration, without a separate controller rank.

Inside `run_production_pool_MPI.sh`, the scheduler calculates:

```python
workers = int(os.environ["MODEL_WORKERS"])
ranks = 1 if workers == 1 else workers + 1
```

It calculates the group memory requirement from `MODEL_MEMORY_MB` (if supplied), otherwise from `execution.memory_gb` in the scenario, converted to MiB per rank. It uses the allocated node memory reported by Slurm and calculates:

```python
memory_per_group_mb = ranks * memory_per_rank_mb

groups_per_node = min(
    cpus_per_node // ranks,
    node_memory_mb // memory_per_group_mb,
)
```

For GA4, assuming 3 GiB per rank and sufficient node memory:

| Resource | Allocation |
|---|---:|
| Nodes | 2 |
| Allocated CPUs per node | 192 |
| Total allocated CPUs | 384 |
| SUMMA model workers per calibration | 7 |
| Optimizer controllers per calibration | 1 |
| Ranks per calibration group | 8 |
| Calibration groups per node | 24 |
| Concurrent calibration groups | 48 |
| Total model-worker ranks | 336 |

Each group stays on one node. The scheduler launches groups using exclusive Slurm job steps and refills available group capacity dynamically. With 112 basins and two runs per basin there are 224 tasks, not necessarily 224 different catchments. The allocation permits up to 48 simultaneous calibration tasks.

**Worker selection is manual; group allocation is automatic.** For a batch of P candidates and W workers, assuming equal evaluation durations, the illustrative idle worker fraction is `(W * ceil(P/W) - P) / (W * ceil(P/W))`. For GA4, seven workers evaluate 25 candidates in four illustrative waves, leaving three unused worker slots (10.7%); eight workers also need four waves, leaving seven unused slots (21.9%). These are theoretical worker-capacity estimates, not measured utilization. Actual workers are refilled dynamically; there is no barrier between illustrative waves. Consider population size, controller overhead, memory, node packing and the number of independent calibrations. DDS and SCE-UA require different considerations; L-SHADE also reduces its population during optimization.

Tested 5,000-evaluation production allocations (two nodes, 384 CPUs):

| Scenario | Population / strategy | `MODEL_WORKERS` | Ranks/group | Groups/node | Concurrent groups |
|---|---|---:|---:|---:|---:|
| DDS_MPI | Asynchronous DDS | 47 | 48 | 4 | 8 |
| GA4_MPI | 25 | 7 | 8 | 24 | 48 |
| DE6_MPI | 50 | 11 | 12 | 16 | 32 |
| SCE1_MPI | 2 complexes | 2 | 3 | 64 | 128 |
| SCE8_MPI | 4 complexes, 156 candidates | 5 | 6 | 32 | 64 |
| CMA3_MPI | 20 | 7 | 8 | 24 | 48 |
| ADE1_MPI | SHADE, 50 | 11 | 12 | 16 | 32 |
| ADE3_MPI | L-SHADE, 30 to 4 | 7 | 8 | 24 | 48 |

These configurations were selected using algorithm characteristics and resource packing, not proven to be globally optimal. Memory requirements can reduce actual group capacity. SCE production recovery was still ongoing at the time of this update.

### 10.4 Submit a pooled MPI calibration (recommended)

The following is a FIR example for the existing experiment layout. Adjust the account, partition, paths, memory and walltime for your allocation. Do not resubmit an existing production scenario merely to test the guide.

First, copy an existing compatible scenario to a new unique ID and review its configuration:

```bash
EXP="/home/armanhad/projects/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57"
cd "$EXP/settings"
cp -n scenario_GA4_MPI.toml scenario_GA_example_MPI.toml
# Edit scenario_id to GA_example_MPI; review all settings before submission.
nano scenario_GA_example_MPI.toml
```

Confirm `production_enabled = true` only when ready, `ga` is selected, the manifest and expected basin count agree, and the result directory is unused. For the resource allocation below, set `execution.memory_gb = 3` or explicitly export `MODEL_MEMORY_MB=3072` after confirming that this is enough for each rank.

Preview (the current pooled preview assumes 112 basins and two runs):

```bash
export ALGORITHM=ga
export SCENARIO_CONFIG="$EXP/settings/scenario_GA_example_MPI.toml"
export MODEL_WORKERS=7
bash "$EXP/settings/run_production_pool_MPI.sh" --preview
```

Create your own submission file, for example `submit_GA_example_MPI.sh` in `exp57/settings/`:

```bash
#!/bin/bash
#SBATCH --job-name=GA_example_MPI
#SBATCH --account=rrg-mclark
#SBATCH --nodes=2
#SBATCH --ntasks=384
#SBATCH --ntasks-per-node=192
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=3G
#SBATCH --time=24:00:00

set -euo pipefail
EXP="/home/armanhad/projects/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57"
export ALGORITHM=ga
export SCENARIO_CONFIG="$EXP/settings/scenario_GA_example_MPI.toml"
export MODEL_WORKERS=7
export UCX_VFS_ENABLE=n

exec bash "$EXP/settings/run_production_pool_MPI.sh" --run
```

Submit from a location with access to the experiment and create the log directory first:

```bash
mkdir -p "$EXP/logs"
sbatch --output="$EXP/logs/GA_example_MPI_%j.out" \
  --error="$EXP/logs/GA_example_MPI_%j.err" \
  "$EXP/settings/submit_GA_example_MPI.sh"
squeue -u "$USER"
```

For another optimizer, change `ALGORITHM`, `SCENARIO_CONFIG` and `MODEL_WORKERS` in the submission script. Valid algorithm selectors are `ga`, `de`, `cmaes`, `custom_dds`, `spotpy_dds`, `sceua`, `shade` and `lshade`. For enhanced SCE-UA also export `SCEUA_IMPLEMENTATION=enhanced`; use `spotpy` for standard SCE-UA. Use `MODEL_WORKERS=1` for SPOTPY DDS.

The pooled workflow stages shared inputs once per node and isolates writable restart, output, temporary and routing directories for individual calibrations and MPI workers. The controller records objectives and native outputs, and completion is marked only after verification. Each calibration group runs in a fresh Slurm job step.

### 10.5 Slurm array execution (alternative)

The existing `run_production_array.sh` is a separate sequential-parameter workflow: one independent calibration per array task. It reads model inputs from shared storage and prepares private scratch. Its algorithm coverage and verification settings should be reviewed before use; the common MPI pool is preferred for the new production configurations.

```bash
sbatch --array=0-223%64 \
  --export="ALL,SCENARIO_CONFIG=$EXP/settings/scenario_GA_example_MPI.toml,ALGORITHM=ga" \
  "$EXP/settings/run_production_array.sh" --run
```

Here `%64` limits simultaneous array tasks. Adjust the index range to match the scenario. The supplied array script retains site-specific settings and does not provide the second level of MPI parallelization.

| Feature | MPI pool | Sequential array |
|---|---|---|
| Calibration-level scheduling | Dynamic refill within allocation | Slurm array scheduling |
| Parameter-level evaluation | MPI or sequential | Sequential |
| Shared inputs | Staged once per node | Shared filesystem |
| Resource selection | Slurm allocation and `MODEL_WORKERS` | Array concurrency and per-task resources |
| Results | Native NetCDF and completion marker | Native NetCDF and completion marker |

### 10.6 Monitor, verify and recover

```bash
sacct -X -j JOB_ID --format=JobID,JobName,State,Elapsed,AllocNodes,AllocCPUS,ExitCode
find "$EXP/results/production/GA_example_MPI/ga" -name completion.json -type f | wc -l
```

For 112 basins and two runs, expect 224 completion markers, subject to the configured output path. Review scheduler events in `logs/<scenario_id>_<job_id>_scheduler_events.csv`, per-rank logs, and verification results. A job disappearing from `squeue` does not establish successful completion. The scheduler records task indices, basin, run, node, rank count, launch/completion timestamps and exit code.

Completed runs are skipped only when their fingerprints match and verification passes. Incomplete outputs and stale locks are deliberately not overwritten. Before retrying, confirm the previous allocation is terminal and inspect or safely move incomplete outputs and stale locks. The pooled scheduler accepts `MPI_TEST_CASES` as a comma-separated list of zero-based task indices for selected-task execution or recovery; the index order is basin-major, then run. Use the same configuration and worker count for recovery. Never remove outputs from a running job.

### 10.7 Assess scaling and load balancing

For a fixed workload, strong-scaling efficiency is `100 * T1 / (N * TN)`, where `T1` is one-node wall-clock time and `TN` is the time on N nodes. Keep CPUs per node, model workers per group, optimizer settings, basins and evaluation budget fixed when varying node count. Include staging in total wall-clock time; scheduler processing time can be reported separately. Scaling efficiency is not the same as CPU utilization or calibration-group occupancy. Apparent efficiency above 100% can result from workload distribution or system variability; repeat tests before attributing it to a specific cause.

The T4 node-level tests use 112 basins, one run per basin, 300 evaluations, seed 42, and 1, 2, 4 or 8 nodes with 48 allocated CPUs per node (four groups of 11 model workers plus one controller each). ADE and CMA-ES completed all four allocations; GA four- and eight-node startup failures were being retried at the time of writing. These tests are distinct from the 5,000-evaluation production allocations.


## 11. Results and verification

A successful individual optimizer run normally creates:

- `<prefix>_calibration.nc` — native trial-by-trial parameter/objective history (including failed trial flags).
- `<prefix>_sample<N>_trialParams.nc` — best accepted **physical** parameter fields.
- Logs — progress, trial counts, failed/infeasible trials, best score, and errors.

The tested multi-basin Slurm workflow additionally records `resolved_config.toml`, `run_metadata.json` and, **only after NetCDF verification**, `completion.json`. These metadata files belong to the experiment launcher, not the core model API.

MPI calibration histories additionally record `worker_rank`, `dispatch_time`, `completion_time` and parallelization metadata. These support evaluation timing and load-balancing analysis. Scheduler timestamps measure calibration-group occupancy, not hardware CPU utilization.

The shared optimization score is the weighted mean of `(1 - KGE)` or `(1 - NSE)` for positively weighted targets; zero-weight diagnostics remain in native outputs. Some failed/infeasible candidates are expected in an optimizer and are not synonymous with a failed Slurm job. After calibration, replay the best physical parameters in a normal model run and review streamflow and diagnostics.

## 12. Troubleshooting

| Symptom | Check |
|---|---|
| Missing `summa_py_*` symbols | Installer application, CMake driver source list, clean/reconfigured build |
| `libsumma.so` load error | Matching MPI/NetCDF/SUNDIALS environment and `LD_LIBRARY_PATH` |
| Initialization fails | TOML, input paths, cold state, native model setup, correct outlet/remapping |
| `Permission denied` in `summa_writeOutputFiles` | Writable `state_path` and separate per-task scratch; do not write restarts to shared inputs |
| Excessive trial NetCDF/time-series I/O | `write_timeseries=false`; private model output path |
| Optimizer budget error | Check population/budget compatibility, including the initial SCE-UA population; distinguish convergence-based early stopping from a failed run |
| Existing output blocks rerun | Drivers deliberately refuse overwriting existing NetCDF; inspect/backup before rerun |
| Failed trial count is high | Feasibility constraints, bounds, objective coverage, model errors and penalty logic |
| SCE-UA `LatinHypercube` rejects `rng` | Check SciPy compatibility and the adjustment in `run_sceua_calibration.py` |
| `No module named mpi4py` | Load the compatible MPI Python module (FIR: `module load mpi4py/4.0.0`); even the installed `netCDF4` may require it. |
| MPI group fails to start | Check PMIx support, matching MPI libraries, `MODEL_WORKERS`, rank allocation and per-rank memory. |
| UCX startup failure | On FIR, `export UCX_VFS_ENABLE=n` avoids the previously observed UCX VFS startup issue. |
| Staging fails or transport endpoint shuts down | Inspect Slurm and filesystem errors before retrying; do not treat startup failures as optimizer failures. |
| Low scaling efficiency | Check final calibration drain, per-worker evaluation timing, staging cost and shared-node contention. |

**Release check:** Clean-install and smoke-test this guide on an independent computer/HPC environment before publication. The supplied HPC launchers still require portability work; the standalone repository URL and compatible SUMMA revision must be confirmed. The MPI production tests do not establish that every configuration or algorithm is equally reproducible or efficient.
