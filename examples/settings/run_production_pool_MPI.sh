#!/usr/bin/env bash
#SBATCH --job-name=exp57_python_MPI
#SBATCH --account=rrg-mclark
#SBATCH --nodes=2
#SBATCH --ntasks=384
#SBATCH --ntasks-per-node=192
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=3G
#SBATCH --time=24:00:00
#SBATCH --output=/home/armanhad/projects/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57/logs/pool_%j.out
#SBATCH --error=/home/armanhad/projects/rrg-mclark/armanhad/hydro_models/experiments/century/MM/exp57/logs/pool_%j.err

set -euo pipefail

ROOT="/home/armanhad/projects/rrg-mclark/armanhad/hydro_models"
EXP="$ROOT/experiments/century/MM/exp57"
DATA="/home/armanhad/projects/rrg-mclark/datasets/nawm/century"

WORKER="$EXP/settings/run_production_pool_worker_MPI.sh"

MODE="${1:---preview}"
ALGORITHM="${ALGORITHM:?Set ALGORITHM}"
SCENARIO_CONFIG="${SCENARIO_CONFIG:?Set SCENARIO_CONFIG}"

export ALGORITHM SCENARIO_CONFIG

# ---------------------------------------------------------
# Preview: no model execution, staging or job submission
# ---------------------------------------------------------

if [[ "$MODE" == "--preview" ]]; then
    echo "Checking first and last manifest tasks"

    bash "$WORKER" --preview 0
    bash "$WORKER" --preview 223

    echo "POOL PREVIEW PASS"
    exit 0
fi

# ---------------------------------------------------------
# Stage mode: called once per allocated node
# ---------------------------------------------------------

if [[ "$MODE" == "stage" ]]; then

    : "${SLURM_TMPDIR:?Missing node-local scratch}"

    LOCAL_HOME="$SLURM_TMPDIR/rrg-mclark"
    LOCAL_DATA="$LOCAL_HOME/datasets/nawm/century"
    LOCAL_EXP="$LOCAL_HOME/armanhad/hydro_models/experiments/century/MM/exp57"

    mkdir -p "$LOCAL_EXP/common_inputs"
    mkdir -p "$LOCAL_DATA/domain"
    mkdir -p "$LOCAL_DATA/observations/obs-daily"

    echo "[$(hostname)] Staging common inputs"

    rsync -aL \
        "$EXP/common_inputs/" \
        "$LOCAL_EXP/common_inputs/"

    echo "[$(hostname)] Staging CENTURY basins"

    # Read the basin list from the existing scenario manifest.
    mapfile -t BASINS < <(
        python3 - "$EXP" "$SCENARIO_CONFIG" <<'PY'
import sys
import tomllib
from pathlib import Path

exp = Path(sys.argv[1])
scenario = Path(sys.argv[2])

with scenario.open("rb") as f:
    cfg = tomllib.load(f)

manifest_path = exp / cfg["dataset"]["manifest"]

with manifest_path.open("rb") as f:
    manifest = tomllib.load(f)

basins = manifest["multi_case"]["case_names"]
expected = cfg["dataset"]["expected_basins"]

if len(basins) != expected or len(basins) != len(set(basins)):
    raise SystemExit("Invalid basin manifest")

for basin in basins:
    print(basin)
PY
    )

    if [[ "${#BASINS[@]}" -ne 112 ]]; then
        echo "ERROR: Expected 112 basins"
        exit 1
    fi

    for BASIN in "${BASINS[@]}"; do

        SRC="$DATA/domain/$BASIN"
        DST="$LOCAL_DATA/domain/$BASIN"

        for SUBDIR in \
            summa_inputs \
            summa_forcing \
            summa_state \
            mizuroute_inputs
        do
            mkdir -p "$DST/$SUBDIR"

            rsync -aL \
                "$SRC/$SUBDIR/" \
                "$DST/$SUBDIR/"
        done

        rsync -aL \
            "$DATA/observations/obs-daily/${BASIN}_daily_flow_observations.nc" \
            "$LOCAL_DATA/observations/obs-daily/"
    done

    touch "$LOCAL_EXP/STAGING_COMPLETE"

    echo "[$(hostname)] Staging complete: ${#BASINS[@]} basins"
    exit 0
fi

# ---------------------------------------------------------
# Run mode: Slurm allocation required
# ---------------------------------------------------------

if [[ "$MODE" != "--run" ]]; then
    echo "Usage: $0 --preview|--run"
    exit 2
fi

: "${SLURM_JOB_ID:?Slurm job required}"
: "${SLURM_TMPDIR:?Node-local scratch required}"

source "$ROOT/summa_vpr675_python/load_model_env_fir.sh"

module load scipy-stack/2024b

if [[ "$ALGORITHM" == "cmaes" || "$ALGORITHM" == "sceua" || -n "${MODEL_WORKERS:-}" ]]; then
    module load mpi4py/4.0.0
fi

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export OMP_DYNAMIC=FALSE

mkdir -p "$EXP/logs"

echo "===================================="
echo "Python pooled calibration"
echo "Job:       $SLURM_JOB_ID"
echo "Nodes:     $SLURM_JOB_NUM_NODES"
echo "Workers:   $SLURM_NTASKS"
echo "Algorithm: $ALGORITHM"
echo "Scenario:  $SCENARIO_CONFIG"
echo "===================================="

echo "Checking node-local scratch paths"

mapfile -t NODE_SCRATCH < <(
    srun -N "$SLURM_JOB_NUM_NODES" \
        -n "$SLURM_JOB_NUM_NODES" \
        --ntasks-per-node=1 \
        bash -c 'echo "${SLURM_TMPDIR:-MISSING}"' |
        sort -u
)

if [[ "${#NODE_SCRATCH[@]}" -ne 1 ]] ||
   [[ "${NODE_SCRATCH[0]}" != "$SLURM_TMPDIR" ]]; then

    echo "ERROR: Node-local scratch paths differ"
    exit 1
fi

# Stage once per node.
srun -N "$SLURM_JOB_NUM_NODES" \
    -n "$SLURM_JOB_NUM_NODES" --ntasks-per-node=1 \
    bash "$EXP/settings/run_production_pool_MPI.sh" stage

echo "Node-local staging completed"

# Optional second level of MPI parallelisation.
if [[ -n "${MODEL_WORKERS:-}" ]]; then

    export MODEL_WORKERS
    export SCENARIO_CONFIG
    export ALGORITHM
    if [[ "$MODEL_WORKERS" == "1" ]]; then
        export POOL_MPI_GROUP=0
    else
        export POOL_MPI_GROUP=1
    fi

    python3 - "$EXP" "$WORKER" <<'PY_MPI'
import os
import subprocess
import sys
import time
import tomllib
from collections import deque
from datetime import datetime, timezone
import csv
from pathlib import Path

exp = Path(sys.argv[1])
worker_script = sys.argv[2]

workers = int(os.environ["MODEL_WORKERS"])
ranks = 1 if workers == 1 else workers + 1

if workers < 1:
    raise RuntimeError("MODEL_WORKERS must be positive")

with open(os.environ["SCENARIO_CONFIG"], "rb") as f:
    cfg = tomllib.load(f)

with (exp / cfg["dataset"]["manifest"]).open("rb") as f:
    manifest = tomllib.load(f)

basins = manifest["multi_case"]["case_names"]
runs = int(cfg["optimization"]["independent_runs"])

n_cases = len(basins) * runs

selected = os.environ.get("MPI_TEST_CASES")

if selected:
    indices = [int(x) for x in selected.split(",")]

    if len(indices) != len(set(indices)):
        raise RuntimeError("Duplicate calibration task indices")

    if any(i < 0 or i >= n_cases for i in indices):
        raise RuntimeError("Invalid calibration task index")

    pending = deque(indices)
else:
    pending = deque(range(n_cases))

nodes = subprocess.check_output(
    [
        "scontrol", "show", "hostnames",
        os.environ["SLURM_JOB_NODELIST"],
    ],
    text=True,
).splitlines()

total = int(os.environ["SLURM_NTASKS"])

if total % len(nodes):
    raise RuntimeError("Uniform node allocation required")

cpus_per_node = total // len(nodes)
# CPU and memory constraints must both be satisfied.
memory_per_rank_mb = int(os.environ.get(
    "MODEL_MEMORY_MB",
    str(int(float(cfg["execution"]["memory_gb"]) * 1024))
))

if memory_per_rank_mb < 1:
    raise RuntimeError("Invalid memory per rank")

memory_per_group_mb = ranks * memory_per_rank_mb

node_memory_mb = int(os.environ.get(
    "SLURM_MEM_PER_NODE",
    str(int(os.environ.get("SLURM_MEM_PER_CPU", "0"))
        * cpus_per_node)
))

if node_memory_mb <= 0:
    raise RuntimeError("Cannot determine allocated node memory")

groups_per_node = min(
    cpus_per_node // ranks,
    node_memory_mb // memory_per_group_mb,
)

if groups_per_node < 1:
    raise RuntimeError("Calibration group exceeds node CPU or memory allocation")

job_id = os.environ["SLURM_JOB_ID"]

active = {}

scenario_id = cfg["experiment"]["scenario_id"]
log_dir = exp / "logs"

event_file = (
    log_dir /
    f"{scenario_id}_{job_id}_scheduler_events.csv"
)

fields = [
    "event", "task_index", "basin", "run",
    "node", "mpi_ranks", "model_workers",
    "utc", "elapsed_seconds", "exit_code",
]

with event_file.open("w", newline="") as f:
    csv.DictWriter(f, fieldnames=fields).writeheader()

def log_event(event, index, node, elapsed="", exit_code=""):

    row = {
        "event": event,
        "task_index": index,
        "basin": basins[index // runs],
        "run": index % runs + 1,
        "node": node,
        "mpi_ranks": ranks,
        "model_workers": workers,
        "utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": elapsed,
        "exit_code": exit_code,
    }

    with event_file.open("a", newline="") as f:
        csv.DictWriter(f, fieldnames=fields).writerow(row)

failures = []

print(
    f"Nodes={len(nodes)} "
    f"ranks_per_calibration={ranks} "
    f"model_workers={workers} "
    f"groups_per_node={groups_per_node} "
    f"memory_per_group_mb={memory_per_group_mb}",
    flush=True,
)

while pending or active:

    for node in nodes:

        occupied = sum(
            item[0] == node for item in active.values()
        )

        while pending and occupied < groups_per_node:

            index = pending.popleft()

            command = [
                "srun",
                "--mpi=pmix",
                "--exclusive",
                "--exact",
                "--nodes=1",
                f"--nodelist={node}",
                f"--ntasks={ranks}",
                f"--ntasks-per-node={ranks}",
                "--cpus-per-task=1",
                f"--mem={memory_per_group_mb}M",
                "--kill-on-bad-exit=1",
                f"--output={log_dir}/{scenario_id}_{job_id}_{index}_%t.out",
                f"--error={log_dir}/{scenario_id}_{job_id}_{index}_%t.err",
                "bash", "-c",
                (
                    'export POOL_LOCAL_HOME="$SLURM_TMPDIR/rrg-mclark"; '
                    'export POOL_LOCAL_DATA="$POOL_LOCAL_HOME/datasets/nawm/century"; '
                    'test -f "$POOL_LOCAL_HOME/armanhad/hydro_models/experiments/century/MM/exp57/STAGING_COMPLETE" && '
                    'exec bash "$1" --run "$2"'
                ),
                "_", worker_script, str(index),
            ]

            env = os.environ.copy()

            env["MPI_NODE_INDEX"] = str(
                nodes.index(node) + 1
            )

            env["MPI_CASE_GROUP"] = str(index + 1)

            process = subprocess.Popen(
                command, env=env
            )

            active[process] = (
                node, index, time.monotonic()
            )

            occupied += 1
            log_event("LAUNCH", index, node)

            print(
                f"LAUNCH case={index} node={node} ranks={ranks}",
                flush=True,
            )

    for process, item in list(active.items()):

        code = process.poll()

        if code is None:
            continue

        node, index, start = item
        del active[process]

        seconds = time.monotonic() - start

        log_event(
            "COMPLETE", index, node,
            elapsed=seconds, exit_code=code
        )

        print(
            f"FINISHED case={index} node={node} "
            f"seconds={seconds:.2f} exit={code}",
            flush=True,
        )

        if code != 0:
            failures.append(index)

    if active:
        time.sleep(0.5)

if failures:
    raise RuntimeError(f"Failed calibrations: {failures}")

print("MPI CALIBRATION POOL: COMPLETE", flush=True)
PY_MPI

    exit 0
fi


echo "ERROR: MODEL_WORKERS required"
exit 2
