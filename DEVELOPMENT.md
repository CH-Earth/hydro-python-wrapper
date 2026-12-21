# SUMMA Python Wrapper — Development and Integration Notes

> **Status:** Updated 11 December 2026, based on the FIR source inventory, MPI implementation discussions, supplied launcher code and recorded experiment results. This documents what the standalone wrapper **currently contains**, what the installer changes in a compatible SUMMA checkout, and what must be verified before proposing an upstream PR. Older v4.5 documentation is not an authoritative description of the current code.

## 1. Architecture and responsibility

```text
Python optimizer (DDS / GA / DE / SHADE / L-SHADE / CMA-ES / SCE-UA)
  -> common ParameterSpace and SummaEvaluator (including GA)
  -> python_wrapper/summa_ctypes.py
  -> libsumma.so : C ABI defined by fortran_api/summa_python_api.f90
  -> native SUMMA calibration, coupled SUMMA-mizuRoute evaluation, native NetCDF
```

**SUMMA owns** configuration, parameter names/bounds and log transformations, parameter dependencies/ratios/spatial multipliers, physical feasibility, spin-up, model evaluation, objective calculations, NetCDF calibration output and export of best physical parameter fields. **Python owns** candidate generation, algorithms, run seeds, scores for algorithm consumption, trial bookkeeping and scheduling. Each Python process owns one initialized SUMMA worker; SUMMA global state is not assumed thread-safe.

The Fortran API uses `MPI_COMM_SELF` for each independent model instance. The Python MPI communicator serves a different purpose: it distributes candidate parameter sets, not spatial partitions of a catchment. Each model worker evaluates a complete coupled SUMMA–mizuRoute simulation. The controller owns the optimizer and authoritative calibration history; it is not an additional model-evaluation worker in multi-rank mode.

### Two-level parallelization

![Two-level parallelization framework](figures/two_level_parallelisation_600dpi.webp)

- **Level 1 — calibration-level:** A Python scheduler embedded in the Slurm pool launcher dynamically assigns independent basin/run tasks to available calibration groups. A group resides within one compute node. The scheduler replenishes groups as tasks finish, without waiting for all groups to finish a batch.
- **Level 2 — parameter-level:** `mpi4py` communicates between a Python optimizer controller (rank 0) and independent SUMMA model workers (ranks 1 through W) within each calibration group. Each worker retains its initialized model for repeated evaluations within that calibration. A fresh process is used for the next calibration.

Slurm provides allocations and job steps; it does not generate candidate parameters. The shared-library interface is `ctypes`. The parallelization changes are at the Python wrapper and launcher levels; no changes to the underlying scientific equations or installed external optimizer package source are required for this parallelization effort. Algorithm-specific adapters do change how candidates are dispatched and, for some algorithms, how search updates are performed.

## 2. Current source files and roles

| Repository path | Status / purpose |
|---|---|
| `fortran_api/summa_python_api.f90` | **Required.** Thin C ABI to SUMMA calibration implementation |
| `install_wrapper.py` | **Required.** Install that API into compatible SUMMA tree and modify two CMake files; default dry-run |
| `python_wrapper/summa_ctypes.py` | **Required.** Python ctypes signatures and `SummaModel` lifecycle/output operations |
| `python_wrapper/parameter_space.py` | **Required.** Convert search, physical, and normalized parameter coordinates; bounds from SUMMA |
| `python_wrapper/optimization_core.py` | **Required for all supported runners.** Common evaluator, MPI setup and dispatch, weighting, failed-trial handling, timing and native NetCDF recording |
| `python_wrapper/pymoo_calibration/calibration_config.py` | **Required.** Parse scientific calibration TOML and multibasin manifest |
| `python_wrapper/pymoo_calibration/run_calibration.py` | **Required for GA.** pymoo GA runner using the common evaluator and batched MPI dispatch |
| `python_wrapper/algorithms/custom_dds.py` | **Required for custom DDS.** Uses `dds_optimiser.py` candidate generator |
| `python_wrapper/dds_optimiser.py` | **Required for custom DDS.** Existing DDS sampling logic; also supports older workflows |
| `python_wrapper/algorithms/spotpy_dds.py` | **Required for SPOTPY DDS and SCE-UA.** Shared adapter, selection via `run()` |
| `python_wrapper/algorithms/sceua.py` | **Required for SPOTPY SCE-UA.** Small forwarding entry point into `spotpy_dds.run("sceua")` |
| `python_wrapper/run_sceua_calibration.py` | **Required for enhanced SCE-UA.** Standalone `sceua` package runner with Latin Hypercube Sampling, PCA-based population recovery and external evaluation-budget control |
| `python_wrapper/run_de_calibration.py` | **Required for DE.** SciPy differential evolution runner |
| `python_wrapper/run_adaptive_de_calibration.py` | **Required for SHADE/L-SHADE.** NumPy-based adaptive DE implementation with success-history adaptation and optional linear population reduction |
| `python_wrapper/run_detpy_calibration.py` | DetPy adaptive DE calibration runner |
| `python_wrapper/run_cmaes_calibration.py` | **Required for CMA-ES.** CMA package runner |
| `examples/settings/run_production_pool_MPI.sh` | Level 1 scheduler, node-local staging, resource accounting and job-step launch. |
| `examples/settings/run_production_pool_worker_MPI.sh` | Per-calibration preparation, rank coordination, runner selection and verification. |
| `examples/settings/run_production_array.sh` | Retained legacy sequential Slurm array alternative; not the common MPI pool. |
| `examples/settings/verify_calibration.py` | Standard output verification, including MPI metadata where applicable. |
| `examples/settings/verify_calibration_ADE.py` | SHADE/L-SHADE output verification. |
| `examples/settings/{manifest,scenario_example,summa_config_template}.toml` | Reference configuration files; adapt to the data and execution environment. |
| `requirements.txt` | Python dependencies, including mpi4py and sceua. |
| `tests/test_cmaes_partial_generation.py` | Existing regression test for partial final generations. |
| `figures/two_level_parallelisation_600dpi.webp` | Architecture figure used by documentation. |

The active `pymoo_calibration/` directory is deliberately retained to avoid breaking imports and validated runner paths. Ray/hybrid MPI, older DDS benchmarks, the former `parallel/` helpers and the unimplemented NSGA-II placeholder are excluded from both synchronized repository copies. The working source archive is retained separately. The standalone repository does not contain the complete SUMMA source tree.

Old `.before_*` files, caches, Slurm logs, generated experiment results, per-task resolved configs, installed third-party `vendor/` trees, binaries and scratch files are not source deliverables.

## 3. Fortran API: exposed functions

`summa_python_api.f90` exports these 14 C-bindable functions:

| C symbol | Purpose |
|---|---|
| `summa_py_api_version` | Report wrapper API revision (`675` in current source) |
| `summa_py_set_run_index` | Select independent run index before initialization |
| `summa_py_init` | Initialize MPI context, parse SUMMA TOML, full-domain run mode, spin-up and native calibration adapter |
| `summa_py_nparameters` | Number of sampled parameters |
| `summa_py_get_parameter` | Parameter name, transform, physical and search bounds |
| `summa_py_check_feasibility` | Native parameter constraints |
| `summa_py_evaluate` | Native coupled simulation and objective evaluation |
| `summa_py_get_defaults` | Get physical initial/default candidate values |
| `summa_py_set_optimizer` | Set optimizer name in native output |
| `summa_py_output_open` | Create native calibration NetCDF |
| `summa_py_output_write` | Append attempted candidate, objectives, failure flag and timestamps |
| `summa_py_output_close` | Close calibration NetCDF |
| `summa_py_export_best` | Export best feasible physical parameter fields |
| `summa_py_finalize` | Finalize MPI if owned by the wrapper |

Count the individual `public ::` declarations rather than relying on old inventories. Note that `summa_py_finalize` currently handles MPI finalization, not a demonstrated full reset of all saved Fortran module state; assume one initialization per worker process.

## 4. Exact SUMMA changes made by `install_wrapper.py`

On a **compatible SUMMA calibration checkout** (not an arbitrary SUMMA release), `python install_wrapper.py --summa-source "$SUMMA" --apply` performs:

1. **New file:** `SUMMA/build/source/driver/python_api/summa_python_api.f90` — copied from wrapper `fortran_api/`.
2. **Edit:** `SUMMA/build/source/CMakeLists.txt` — adds `${DRIVER_DIR}/python_api/summa_python_api.f90` immediately before the known `summa_spinup.f90` anchor.
3. **Edit:** `SUMMA/build/CMakeLists.txt` — adds conditional MPI linkage `target_link_libraries(summa PRIVATE PARALLEL_UTILS MPI::MPI_Fortran)` under `if (USE_MPI)` at a verified anchor.

The installer checks the marker `SUMMA_PY_API_PR675`, requires both CMake anchors, avoids duplicate entries and supports a dry-run. It **does not** build SUMMA, install Python packages, or install the native calibration implementation on which this API depends.

**Important upstream integration boundary:** `summa_python_api.f90` calls calibration modules and procedures such as `initialize_parameter_search`, `initialize_summa_calibration_adapter`, `evaluate_objectives`, and `write_physical_trial_parameters`. Before a PR, confirm that all of them exist in the selected `CH-Earth/summa` target branch. If not, those upstream dependencies need their own documented integration or an agreed base commit. The three-file installer change alone is not evidence that stock `develop` can compile the wrapper.

## 5. Verified FIR build details

Environment loader `summa_vpr675_python/load_model_env_fir.sh` uses `StdEnv/2023`, `gcc/12.3`, `openmpi/4.1.5`, `netcdf/4.9.2`, `netcdf-fortran/4.6.1`, `cmake/3.31.0`, `openblas/0.3.24`, plus local SUNDIALS `7.3.0` (`SUNDIALS_ROOT` and `SUNDIALS_DIR`). It fixes numerical thread counts to 1. The MPI production launchers additionally load `scipy-stack/2024b` and `mpi4py/4.0.0` as required. The tested Python packages include NumPy 2.1.1, SciPy 1.14.1, netCDF4 1.7.4, pymoo 0.6.2, cma 4.6, SPOTPY 1.6.7 and sceua 0.1.0. The MPI-enabled netCDF4 build also requires mpi4py for plotting and verification. Ensure mpi4py and libsumma.so use compatible native MPI libraries (tested Open MPI 4.1.5 / PMIx 4.2.4).

The verified `builds/summa_vpr675_python/build_summa.sh` compiles with `-DUSE_MPI=ON`, `-DUSE_SUNDIALS=ON`, `-DUSE_MIZUROUTE=ON`, `-DUSE_TOML=ON`, `-DCMAKE_POSITION_INDEPENDENT_CODE=ON`, `-DCMAKE_BUILD_TYPE=Release`, and `-ffree-line-length-none`; then executes `cmake --build "$BUILD" --target summa --parallel 8`. CMake cache shows `BUILD_SHARED_LIBS=OFF`, but the target produces `libsumma.so`. The inspected shared library was present at `builds/summa_vpr675_python/libsumma.so`; test its exported symbols with `nm -D`.

**Reproducibility note:** FIR module versions and absolute compiler paths should be retained as an example, not hardcoded into the published installer. Document the compatible SUMMA source commit, SUNDIALS, compiler/MPI and linkage as a tested combination.

## 6. Calibration configuration and execution

The exp57 workflow separates scientific configuration, optimizer settings, execution, and output verification:

- **SUMMA scientific TOML:** Defines model inputs, simulation periods, calibration targets, parameter metadata and objectives. `calibration_config.py` only parses metadata; it does not replace native parameter definitions.
- **Optimizer scenario TOML:** Defines algorithm settings, evaluation budget, independent runs and seeds.
- **Manifest TOML:** Maps basin/run combinations to 224 independent calibration tasks in the current CENTURY experiment.
- **Verifier:** Checks native calibration and best-parameter NetCDF files before writing `completion.json`.

### Option A — Pooled Slurm MPI execution (preferred)

The current shared launchers are `run_production_pool_MPI.sh` and `run_production_pool_worker_MPI.sh`. Both are maintained in `exp57/settings/` and synchronized to `examples/settings/`. They replace the older algorithm-specific pooled launchers in the repository. The user sets `ALGORITHM`, `SCENARIO_CONFIG`, `MODEL_WORKERS` and, for SCE-UA, `SCEUA_IMPLEMENTATION` in the submission script or exported environment.

#### 6.1 Resource allocation and scheduling (Level 1)

For GA4 (25 candidates per population, 200 evaluated populations, 5,000 evaluations), the submission script `submit_exp57_GA4_MPI_whole_node.sh` uses:

```bash
#SBATCH --nodes=2
#SBATCH --ntasks=384
#SBATCH --ntasks-per-node=192
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=3G

export MODEL_WORKERS=7
```

The user chooses the worker count; Slurm allocates total resources and the scheduler computes the number of concurrent groups. No change to the Python optimizer or common worker script is required. `MODEL_WORKERS=1` is a special sequential mode: one rank performs both optimization and evaluation. For W > 1 the group contains W workers and one controller.

The actual scheduler logic is:

```python
workers = int(os.environ["MODEL_WORKERS"])
ranks = 1 if workers == 1 else workers + 1
memory_per_group_mb = ranks * memory_per_rank_mb
groups_per_node = min(
    cpus_per_node // ranks,
    node_memory_mb // memory_per_group_mb,
)
```

`memory_per_rank_mb` comes from `MODEL_MEMORY_MB` if provided, otherwise scenario `execution.memory_gb` converted to MiB. Node memory is obtained from `SLURM_MEM_PER_NODE` or `SLURM_MEM_PER_CPU` multiplied by allocated CPUs per node. The scheduler assumes uniform node allocation and one CPU per rank; it rejects a group that cannot fit. Memory and CPU settings must be consistent. `execution.mpi_processes = 1` refers to a complete independent model instance, not the number of ranks in the calibration group.

The manifest and `optimization.independent_runs` define the basin-major task queue: task index `i` selects basin `i // runs`, run `i % runs + 1`. `MPI_TEST_CASES` optionally selects unique task indices for tests or recovery. The scheduler obtains hostnames with `scontrol show hostnames`, stages inputs once per node using `srun`, and launches a separate `srun --mpi=pmix --exclusive --exact --nodes=1` step for each group, with explicit rank and memory requests. It polls active steps at roughly 0.5-second intervals, refills freed slots, records launch/completion events, and reports failed task indices at the end. It does not automatically retry failed tasks.

**Tested 5,000-evaluation resource configurations (two FIR nodes, 192 allocated CPUs per node):**

| Scenario | Population / search | Model workers/group | Ranks/group | Groups/node | Concurrent groups |
|---|---|---:|---:|---:|---:|
| DDS_MPI | Asynchronous DDS | 47 | 48 | 4 | 8 |
| GA4_MPI | 25 | 7 | 8 | 24 | 48 |
| DE6_MPI | 50 | 11 | 12 | 16 | 32 |
| SCE1_MPI | 2 complexes | 2 | 3 | 64 | 128 |
| SCE8_MPI | 4 complexes | 5 | 6 | 32 | 64 |
| CMA3_MPI | 20 | 7 | 8 | 24 | 48 |
| ADE1_MPI | SHADE, 50 | 11 | 12 | 16 | 32 |
| ADE3_MPI | L-SHADE, 30 to 4 | 7 | 8 | 24 | 48 |

These are capacity-based selections, not automatically optimized or proven optimal. Groups execute independent calibrations, not necessarily distinct basins. For a population P and W equal-duration workers, the idealized worker idle fraction due to the last wave is `(W * ceil(P/W) - P)/(W * ceil(P/W))`. For GA4, seven workers require four illustrative waves with three unused slots (10.7%); eight workers still require four waves with seven unused slots (21.9%). Seven workers plus one controller also divide 192 CPUs evenly. Actual dispatch is dynamic, not synchronized at each illustrative wave, and real runtimes differ among candidates. DDS and SCE-UA do not follow this simple fixed-population formula; L-SHADE changes population size during the run.

#### 6.2 Calibration preparation and isolation

The scheduler stages the common inputs and basin-specific forcing, attributes, routing, cold-state and observation files into `SLURM_TMPDIR` once per node, using `rsync -aL`. A staging-complete marker is checked before group launch. The worker script uses rank 0 to resolve the scientific TOML, set `n_samples` from the scenario budget, prepare private writable state, output, temporary and routing directories, and create the output lock. Read-only cold-state and routing inputs are linked from the staged data. Other ranks wait for an atomically published ready JSON containing the launch command and paths (or a skip flag). All ranks then run the selected Python entry point. The Python MPI setup further isolates worker state, output and routing paths by rank. Neither the model nor Python global state is assumed thread-safe.

Completed outputs are skipped only after fingerprint matching and NetCDF verification. Incomplete results are not overwritten; stale locks and partial directories require explicit inspection after a job has terminated. A fingerprint includes scenario, template, runner, launcher, verifier, shared-library size and modification time and, for MPI, worker count and selected core source files. It is a useful consistency check, not a complete cryptographic provenance record of every dependency or input dataset. Do not change active source or launchers while production or recovery jobs still depend on them.

#### 6.3 Common MPI evaluation framework (Level 2)

The common implementation is in `python_wrapper/optimization_core.py`. `setup_mpi()` obtains the Python group communicator (`MPI.COMM_WORLD`), validates the expected rank count and coordinates runtime preparation (`prepare_mpi_runtime()`). This communicator is separate from the native model's `MPI_COMM_SELF`. The worker ranks enter a service loop rather than independently running the optimizer. The controller dispatches candidate parameter sets with trial identifiers and receives results from whichever worker finishes first. The model worker performs the native feasibility and coupled evaluation calls, and returns objective values, status and timing information. The controller records results in the common evaluator and writes the authoritative native calibration history; the best physical fields are exported through the native API. Workers are stopped after the search, and fatal rank failures must terminate the group rather than leave peers waiting indefinitely.

The principal shared operations are `evaluate_batch()` for generation-based search, `evaluate_async()` for completion-driven DDS search, worker-service/termination functions, and `write_parallel_metadata()` for rank and timing metadata. `run_mpi_safe()` provides group-level error handling. The common configuration/parameter-space and ctypes interfaces remain shared across algorithms.

**Algorithm-specific adapters and update semantics:**

| Implementation | Package | Entry point under `python_wrapper/` | MPI behavior |
|---|---|---|---|
| Custom DDS | NumPy / custom | `algorithms/custom_dds.py` | Completion-driven asynchronous evaluations and best-solution updates; refill with current best. |
| SPOTPY DDS | spotpy | `algorithms/spotpy_dds.py` | Sequential parameter evaluation only; independent calibrations can still run concurrently. |
| GA | pymoo | `pymoo_calibration/run_calibration.py` | Vectorized problem evaluation through shared batch evaluator. |
| DE | SciPy | `run_de_calibration.py` | Map-style batch evaluation with deferred population updates in MPI mode. |
| CMA-ES | cma | `run_cmaes_calibration.py` | Ask, evaluate batch, tell in proposal order. |
| SHADE | NumPy / custom | `run_adaptive_de_calibration.py` | Frozen generation proposals, batch evaluation, then selection and adaptation. |
| L-SHADE | NumPy / custom | `run_adaptive_de_calibration.py` | Same, with population reduction. |
| Adaptive DE | DetPy | `run_detpy_calibration.py` | — |
| Standard SCE-UA | spotpy | `algorithms/sceua.py` forwarding to `spotpy_dds.py` | Parallel complex evolution with coordinated evaluation budget and synchronization. |
| Enhanced SCE-UA | sceua 0.1.0 / adapter | `run_sceua_calibration.py` | Batched complex evolution and recovery operations; synchronized population updates. |

GA, DE, CMA-ES, SHADE and L-SHADE use **asynchronous evaluation within a generation but synchronous optimization updates**: a free worker receives another pending candidate immediately; the optimizer waits for the complete proposed batch before selection/adaptation. The batch interface preserves proposal order for optimizer consumption even when completion order differs. This is distinct from asynchronous DDS, which can update the best solution and generate another candidate on each result. MPI DE uses deferred updates rather than the original sequential immediate-update behavior; DDS and parallel SCE-UA may also follow different search trajectories. Exact equivalence to sequential search is not a universal requirement or claim.

#### 6.4 SCE-UA implementation selection

Both SCE-UA implementations use the same scheduler and worker launcher. Set the following in the user's submission script:

```bash
# Standard SPOTPY SCE-UA (default)
export ALGORITHM=sceua
export SCEUA_IMPLEMENTATION=spotpy
export SCENARIO_CONFIG="$EXP/settings/scenario_SCE1_MPI.toml"
export MODEL_WORKERS=2
```

```bash
# Enhanced SCE-UA
export ALGORITHM=sceua
export SCEUA_IMPLEMENTATION=enhanced
export SCENARIO_CONFIG="$EXP/settings/scenario_SCE8_MPI.toml"
export MODEL_WORKERS=5
```

The worker routes standard SCE-UA to `algorithms/sceua.py` and passes `ngs`, `kstop`, `peps` and `pcento`. Enhanced mode routes to `run_sceua_calibration.py` and currently passes only `ngs` as the algorithm-specific option; other enhanced controls use runner defaults. Both receive the common budget, seed and configuration arguments. SHADE/L-SHADE select the ADE verifier; other algorithms select the standard verifier. The enhanced MPI adapter uses package helpers but implements parallel search coordination in the wrapper; do not describe it as an unchanged serial package algorithm.

### Option B — Slurm array execution (legacy alternative)

The retained `run_production_array.sh` runs one independent calibration per array task with sequential model evaluation and private scratch, reading inputs from the shared filesystem. This is distinct from pooled mode with `MODEL_WORKERS=1`, which still dynamically schedules independent tasks and stages inputs once per node. The common MPI pool is preferred for new production experiments. The legacy array runner and its supported options require separate compatibility checks before release.

**Portability:** The synchronized launchers are the original FIR/CENTURY research scripts, not yet general-purpose examples. Hard-coded paths, modules, data layout, staging basin count (112), preview indices (0 and 223), memory and Slurm defaults must be adapted. The copied example TOML files are reference inputs, not a self-contained runnable standalone dataset. See [USER_GUIDE.md](USER_GUIDE.md) for user-facing configuration and submission instructions.

## 7. Objective values and output

`optimization_core.py` maps each positive-weight KGE/NSE target to `1 - metric`; it takes their weighted mean for single-objective optimizers. Zero-weight targets are excluded from the search score but retained in native output. Infeasible/failed trials are penalized (`1e6`), recorded and counted separately from attempted SUMMA simulations. GA now uses the shared evaluator. Failed attempts count toward the requested budget; distinguish native feasibility rejection from an actual failed simulation when interpreting throughput.

Current primary outputs: `<prefix>_calibration.nc` (native calibration history) and `<prefix>_sample<N>_trialParams.nc` (best physical parameter fields). Experiment launcher outputs additionally include resolved scientific TOML, metadata, completion marker and Slurm logs. Old v4.5 JSON/CSV output claims do not describe this production implementation.

### Calibration output files and completion tracking

Both the pooled and array production launchers generate additional metadata files alongside the native SUMMA NetCDF outputs. The pooled workflow uses `run_production_pool_worker_MPI.sh`; the legacy array alternative uses `run_production_array.sh`.

| Output file | Generated by | Purpose |
|---|---|---|
| `<prefix>_calibration.nc` | Optimizer runner via SUMMA native API | Records calibration trials, objective values, parameters, failures, and timestamps. |
| `<prefix>_sample<N>_trialParams.nc` | Optimizer runner via `model.export_best()` | Exports the best calibrated physical parameter fields. |
| `resolved_config.toml` | Production launcher | Preserves the resolved basin-specific SUMMA configuration for reproducibility. May contain temporary execution paths. |
| `run_metadata.json` | Production launcher | Records algorithm, basin, seed, evaluation budget, configuration fingerprint, and Slurm execution metadata. |
| `completion.json` | Production launcher | Written atomically only after NetCDF verification succeeds. Identifies verified runs and prevents unsafe reruns or configuration mismatches. |

**Assessment:** The NetCDF files contain the information required for calibration performance analysis, including KGE, convergence, and failure rates. The JSON and TOML files are not required for these calculations but support reproducibility, auditing, and workflow management. In particular, `completion.json` is required by the current production launcher's completion and restart checks.

The small metadata files introduce negligible overhead compared with model evaluations and should be retained. Slurm logs provide additional execution diagnostics. Older v4.5 JSON/CSV output descriptions do not represent the current production implementation.

### MPI metadata and diagnostics

The MPI calibration history includes `worker_rank(sample)` and trial `dispatch_time` and `completion_time` (eight date/time components, including UTC offset). Global attributes include `mpi_workers`, `node_index`, `global_case_group`, `algorithm` and `python_parallelization`. Group identifiers are task identifiers, not persistent physical slot numbers. Trial histories retain sample order and failure flags; timestamps describe dispatch/completion intervals rather than direct CPU busy measurements. The scheduler writes `<scenario>_<jobid>_scheduler_events.csv` in the experiment `logs/` directory with task index, basin, run, node, rank and worker counts, UTC event times, elapsed seconds and exit codes. Rank-specific stdout/stderr logs use the task index and `%t`. The launcher saves MPI worker/rank counts in run metadata. The standard and ADE verifiers check output integrity before completion markers are written.

### Adaptive Differential Evolution: SHADE and L-SHADE

The wrapper includes two custom adaptive Differential Evolution algorithms implemented in `python_wrapper/run_adaptive_de_calibration.py` using NumPy:

- **SHADE (Success-History based Adaptive Differential Evolution):** Uses `current-to-pbest/1/bin` mutation, binomial crossover, an archive of replaced solutions, and success-history adaptation of mutation factor (F) and crossover rate (CR).
- **L-SHADE (Linear Population Size Reduction SHADE):** Extends SHADE by progressively reducing the population size from its initial value towards four individuals.

Both algorithms use the existing `ParameterSpace`, `SummaEvaluator`, and `SummaModel` interfaces. Candidate generation and adaptation occur in Python, while SUMMA handles parameter feasibility, coupled simulations, objective calculations, and native NetCDF output. Unlike the standard DE implementation (`run_de_calibration.py`), SHADE and L-SHADE do not use SciPy's Differential Evolution implementation.

The native optimizer identifier is set to `differential_evolution` for compatibility with SUMMA. The specific SHADE or L-SHADE algorithm is identified in the Python configuration and experiment metadata.

**FIR experimental configurations (exp57):**

| Scenario | Algorithm | Initial population | Memory size | p-best rate |
|---|---|---:|---:|---:|
| ADE1 | SHADE | 50 | 5 | 0.11 |
| ADE2 | L-SHADE | 50 | 5 | 0.11 |
| ADE3 | L-SHADE | 30 | 5 | 0.11 |
| ADE4 | L-SHADE | 100 | 5 | 0.20 |
| ADE5 | L-SHADE | 20 | 5 | 0.11 |
| ADE6 | L-SHADE | 30 | 5 | 0.20 |

Each scenario uses 5,000 evaluations for two independent runs across 112 CENTURY basins (224 runs per scenario).

Both algorithms passed initial 100-evaluation integration tests, including native NetCDF verification, best-parameter export, and completion tracking. The tests recorded 30 successful evaluations and 70 failed evaluations per algorithm. The initial four-scenario experiment was submitted on FIR on November 30, 2026. Results from ADE1–ADE4 are available, and additional ADE5 and ADE6 experiments are under execution as of December 5, 2026.

For current MPI production, both algorithms use the common MPI pool and worker, with `ALGORITHM=shade` or `lshade` and `verify_calibration_ADE.py`. ADE1_MPI and ADE3_MPI have completed all 224 calibrations. The older dedicated launchers remain historical experiment files, not active repository deliverables.

**Current limitations:** The implementation has been verified operationally but has not yet been established as equivalent to reference SHADE/L-SHADE implementations. Its convergence, handling of infeasible parameter combinations, and performance relative to DDS, SciPy DE, and other optimization methods require further evaluation.

### Enhanced SCE-UA

The wrapper supports two independent implementations of Shuffled Complex Evolution (SCE-UA):

- **SPOTPY SCE-UA:** Implemented through `python_wrapper/algorithms/sceua.py` and the shared `spotpy_dds.py` adapter.
- **Enhanced SCE-UA:** Implemented through `python_wrapper/run_sceua_calibration.py` using the standalone `sceua` package (v0.1.0).

The enhanced implementation introduces Latin Hypercube Sampling (LHS), PCA-based population recovery and enhanced complex evolution. It uses the existing `ParameterSpace`, `SummaEvaluator`, and `SummaModel` interfaces without modifying the Fortran API or SUMMA's scientific calculations.

The native optimizer identifier remains `sceua` for compatibility with the existing NetCDF outputs. The specific implementation is distinguished by the experiment scenario, configuration, and selected Python runner.

**Implementation comparison:**

| Feature | SPOTPY SCE-UA | Enhanced SCE-UA |
|---|---|---|
| Python package | `spotpy` | `sceua==0.1.0` |
| Initialization | Uniform random sampling | Latin Hypercube Sampling |
| Complex evolution | Conventional | Enhanced |
| PCA-based population recovery | No | Yes |
| Search coordinates | Normalized [0, 1] | Normalized [0, 1] |
| Evaluation-budget upper limit | External evaluator | External objective-call counter and evaluator |
| Internal convergence | SPOTPY convergence criteria | Relaxed convergence thresholds |
| SUMMA evaluation interface | Shared | Shared |
| Native NetCDF output | Identical interface | Identical interface |

The enhanced runner includes a compatibility adjustment for SciPy versions earlier than 1.15, translating the `LatinHypercube` constructor's `rng` argument to `seed` when required. This avoids modifying the existing SciPy installation.

**FIR experimental configurations (exp57):**

| Scenario | Implementation | Complexes | Initial population (19 parameters) |
|---|---|---:|---:|
| SCE1 | SPOTPY | 2 | 78 |
| SCE2 | SPOTPY | 4 | 156 |
| SCE3 | SPOTPY | 4 | 156 |
| SCE4 | SPOTPY | 1 | 39 |
| SCE5 | SPOTPY | 2 | 78 |
| SCE6 | SPOTPY | 3 | 117 |
| SCE7 | Enhanced sceua | 2 | 78 |
| SCE8 | Enhanced sceua | 4 | 156 |

Each scenario uses a nominal budget of 5,000 evaluations for two independent runs across 112 CENTURY basins, with seeds 42 and 43.

The initial population size is calculated as `ngs × (2D + 1)`, where `D` is the number of calibration parameters.

SCE7 and SCE8 use reflection coefficient 1.0, contraction coefficient 0.5, PCA frequency 1, and PCA tolerance 0.001. These settings are currently defined within the enhanced Python runner. The scenario TOML records the implementation settings and controls the number of complexes, evaluation budget, and seeds.

The SPOTPY experiments (SCE1–SCE6) utilized approximately 49–62% of their nominal evaluation budget. The enhanced implementation was introduced to investigate whether improved population initialization, search mechanisms and evaluation-budget utilization can improve SCE-UA calibration performance.

All four mathematical benchmark tests for the enhanced implementation (two complex configurations and two seeds) achieved exactly 5,000 objective evaluations. The external budget guard prevents additional SUMMA evaluations beyond the requested limit. Early optimizer termination remains possible and must be checked from actual trial counts.

The original SCE7/SCE8 experiments used dedicated pooled scripts in December 2026. The current MPI implementation uses the common scheduler and worker with the enhanced selector.

**Current limitations:** The enhanced implementation has passed mathematical benchmarks and end-to-end MPI calibration tests. The SCE8_MPI original production allocation timed out after 141/224 verified runs; recovery is ongoing in the last reported status. Standard SCE1_MPI also timed out (220/224). Neither original allocation is a completed 224-run performance benchmark. Any improvement relative to SPOTPY cannot be attributed exclusively to LHS because several algorithmic mechanisms differ.

## 8. Testing, known constraints and release checks

### 8.1 MPI verification and scientific consistency

The development tests were designed to separate communication correctness, parameter-level parallelism, calibration-level scheduling and node-level scaling. Results below are recorded FIR experiment observations, not guarantees for every model setup.

| Test | Design | Recorded outcome |
|---|---|---|
| T1 | Batch and asynchronous dispatch with 2, 4 and 8 workers | Six communication tests passed. |
| T2 | One basin, seed 42, 200 evaluations (400 for SCE-UA), sequential/MPI comparisons | 18 verified outputs; CMA-ES worker scaling tested at 1, 2, 4 and 8 workers. |
| T3 | Four basins, two runs, 80 evaluations, six allocated CPUs over two nodes | 64 verified calibrations; improved group occupancy in MPI cases, but not shorter overall runtime at this small fixed allocation. |
| T4 | 112 basins, one run, 300 evaluations, seed 42, GA/SHADE/CMA-ES, 1/2/4/8 nodes | Ten of twelve scenarios verified at last reported check; GA 4/8-node startup failures require reruns. |

T2 CMA-ES wall times for 1, 2, 4 and 8 workers were 1839, 961, 508 and 279 seconds. Eight-worker speedup was 6.59 and worker-based efficiency 82.4%; accounting for the additional controller rank gives a different allocated-resource efficiency. T2 and T3 comparisons found matching GA, CMA-ES and adaptive-DE search results in the tested cases. MPI DE, DDS and SCE-UA can differ from their sequential counterparts because the search-update order or parallel adapter differs.

### 8.2 Production MPI experiments (5,000 evaluations)

All scenarios use the same 112 CENTURY basins and two independent runs per basin, with nominal 5,000-evaluation budgets. The original allocation results, before SCE recovery, were:

| Scenario | Completed runs / 224 | Slurm elapsed | Status |
|---|---:|---|---|
| Native DDS reference | 224 | 08:55:58 | Completed |
| DDS_MPI | 224 | 08:40:07 | Completed |
| GA4_MPI | 224 | 11:08:47 | Completed |
| DE6_MPI | 224 | 09:18:51 | Completed |
| CMA3_MPI | 224 | 11:23:14 | Completed |
| ADE1_MPI | 224 | 08:50:11 | Completed |
| ADE3_MPI | 224 | 11:58:34 | Completed |
| SCE1_MPI | 220 | 12:00:16 | Timeout |
| SCE8_MPI | 141 | 12:00:15 | Timeout |

The matched production best-of-two KGE comparisons showed ties at the analysis tolerance for GA4, CMA3, ADE1 and ADE3 across all 112 basins. DDS and DE exhibited small differences, consistent with their altered search-update semantics. These comparisons establish agreement of the reported best scores, not proof of identical trial histories in every production case. Native DDS is a separate baseline, not an implementation of the Python controller-worker interface. Its internal rank split should not be inferred from the Python grouping formula.

SCE recoveries (jobs 9931858 and 9931859) and the 10,000-evaluation GA12, DE12 and SCE12 MPI jobs were still running at the last supplied queue check. Do not combine recovery completions with original allocation runtimes as though all were achieved in a single job. An earlier plotting override of 11:46 for SCE1 is not verified as a complete 224-run wall time; use the actual timeout and clearly labeled processing intervals instead.

### 8.3 T4 node-level strong scaling

The experiment holds workload, algorithm settings and inner group size constant while increasing allocated nodes. Each group has 11 model workers and one controller; four groups use 48 CPUs on each physical 192-CPU FIR node. The full planned design has 12 jobs, 1,344 calibrations and 403,200 attempted evaluations. This is node-level scaling of independent calibration tasks, not spatial decomposition or a parameter-level worker scaling experiment.

| Nodes | Allocated CPUs | Groups | Model workers | Mean basins/group |
|---:|---:|---:|---:|---:|
| 1 | 48 | 4 | 44 | 28 |
| 2 | 96 | 8 | 88 | 14 |
| 4 | 192 | 16 | 176 | 7 |
| 8 | 384 | 32 | 352 | 3.5 |

| Nodes | GA walltime | SHADE walltime | CMA-ES walltime | GA efficiency | SHADE efficiency | CMA-ES efficiency |
|---:|---|---|---|---:|---:|---:|
| 1 | 02:24:55 | 01:32:29 | 02:39:12 | 100% | 100% | 100% |
| 2 | 01:06:27 | 00:43:59 | 01:15:12 | 109.0% | 105.1% | 105.9% |
| 4 | Failed | 00:24:49 | 00:41:20 | — | 93.2% | 96.3% |
| 8 | Failed | 00:14:50 | 00:24:42 | — | 77.9% | 80.6% |

All ten successful scenarios contain 112 completion markers. GA four-node job 9945147 failed during shared-filesystem staging; eight-node job 9945148 failed before logs were available. Later rerun results have not been supplied. Speedup is `T1/TN`; strong-scaling efficiency is `100*T1/(N*TN)` using Slurm elapsed time (including staging). Apparent superlinear two-node results should be interpreted cautiously: only one allocation per configuration was recorded and shared-node contention, filesystem performance and load imbalance may vary. At eight nodes SHADE and CMA-ES achieve 6.23x and 6.45x speedup. Scaling efficiency is not CPU utilization.

The experimental plotting script is maintained outside the wrapper repository at `exp57/results/mpi_testing/parallelisation_analysis/scripts/make_parallelisation_plots.py`. The `--only scaling_T4 --dpi 600` option generates combined and individual optimizer figures and a scaling summary CSV. Keep experiment scripts and results separate from the minimal distributable wrapper.

### 8.4 Remaining technical and release checks

- **Budget handling:** GA and CMA-ES population requirements must be checked against the current runners; CMA-ES supports a reduced final population. MPI SciPy DE suppresses normal convergence stopping (`tol=0`, `atol=-1`) to enforce the fixed budget in the tested adapter. SCE-UA may terminate early and requires sufficient initial sampling. Enhanced SCE-UA guards the maximum budget and re-evaluates changed candidates as needed. Verify actual recorded counts, not just allocated NetCDF dimensions.
- **Seeds:** The launcher assigns `seed_base + run - 1`. Older custom DDS code added the run offset again; verify the current runner before making exact seed-equivalence claims. Parallel stochastic update order may affect reproducibility even with fixed seeds.
- **I/O:** Staging reduces shared-filesystem traffic; it does not eliminate all model I/O. Native spin-up and trial execution may still involve substantial computation and I/O. Use private writable state/routing/output paths, and never assume native module state can be safely reset for a different basin.
- **MPI startup:** Load matching MPI, PMIx and mpi4py; verify rank count, memory requests and thread limits. FIR startup failures involving UCX VFS were addressed in production submissions using `UCX_VFS_ENABLE=n`. Shared-filesystem failures during staging are distinct from optimizer/model failures. Inspect Slurm accounting and rank logs before retrying.
- **Portability:** Generalize both MPI launchers and their reference TOML paths, remove fixed basin/preview assumptions, validate the legacy array launcher, and test against a clean compatible SUMMA checkout. The installer does not provide native calibration modules absent from the target branch.
- **Verification:** Test the installer dry run and application, exported symbols, serial and MPI evaluation, fixed and partial budgets, seeds, native outputs, rank isolation, worker termination and failure propagation. Confirm both SCE selectors, completion fingerprints and recovery behavior. A successful synchronized copy is not a functional integration test.
- **Repository hygiene and licensing:** Exclude experiments, archives, vendored packages, generated outputs, caches, shared libraries and virtual environments. Confirm upstream license obligations and include required notices before public release. Update nested Python documentation to remove obsolete Ray/NSGA-II references. The development source inventory here is based on supplied code and sync logs, not a fresh live audit of every source file.

## 9. Git integration and synchronization

Two local Git repositories have now been prepared and verified to have identical wrapper contents (`diff -qr` excluding `.git` returned no differences after removing empty legacy directories). The main working wrapper remains outside those repository copies.

```text
hydro_models/
    summa_python_wrapper/                 # Authoritative working source and documentation
    summa_python_wrapper_git/             # Standalone wrapper, local main branch
    summa_python_wrapper_with_summa_git/  # Original SUMMA fork and wrapper
        summa_python_wrapper/             # Wrapper copy
    experiments/century/MM/exp57/settings/ # Authoritative MPI launchers and verifiers
    sync_summa_python_wrapper.sh          # Synchronize both copies
```

The existing combined repository retains `feature/python-wrapper` and its original `Armanhd/summa` remote. The standalone repository was initialized locally; no initial commit, public remote or push was reported. Modify documentation and Python/Fortran source in the main working wrapper, and launcher/verification scripts in the experiment settings directory. The sync script copies the explicit active-file inventory, accepts uppercase or lowercase source README (not both), validates required files, removes explicitly obsolete repository copies and reports Git status separately. It does not commit or push. The source archive and active production paths remain untouched. If new required files are introduced, update the sync allowlist; files not listed are not automatically synchronized.

```bash
bash /home/armanhad/projects/rrg-mclark/armanhad/hydro_models/sync_summa_python_wrapper.sh
```

Before publishing:

1. Complete documentation and portable execution examples in their authoritative source locations, then synchronize both copies.
2. Confirm licensing, dependency completeness and clean standalone installation; have a colleague reproduce small serial and MPI calibrations.
3. Review Git status/diffs, stage only intended files, and establish the standalone GitHub repository after approval.
4. Discuss the Python C ABI and native calibration dependencies with SUMMA maintainers; agree on the base revision for upstream integration.
5. Prepare the combined fork branch against that base, including the required API/CMake additions and any agreed native dependencies. Review the generated PR diff; preserve the native scientific implementation and independent production experiments.

The current repository synchronization is verified, but external clean-install reproducibility and final performance comparisons remain release tasks.
