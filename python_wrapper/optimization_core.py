#!/usr/bin/env python3
"""
This is ashared evaluation layer between Python optimisers and SUMMA. 

Provides:
- Native parameter feasibility checking
- SUMMA model evaluation
- Single- and multiobjective fitness conversion
- Native NetCDF trial recording
- Evaluation and simulation counters
- Best-solution tracking

No optimizer-specific or basin-specific settings.

Packge = mpi4opy is used for parallel evaluation of candidates on multiple SUMMA workers.
"""

from datetime import datetime
import math

import numpy as np


FAILURE_PENALTY = 1.0e6

# SUMMA efficiency metrics: larger is better.
EFFICIENCY_METRICS = {"kge", "nse"}


def objective_losses(objectives, targets): # Convert native SUMMA objectives to minimization losses.
    """
    Returns one loss for each positive-weight target.
    Zero-weight diagnostics are excluded from optimization,
    but remain in the native output.
    """
    if len(objectives) != len(targets):
        raise ValueError("Objective/target count mismatch")

    losses = []

    for value, target in zip(objectives, targets):
        weight = float(target.get("weight", 1.0))

        if weight <= 0:
            continue

        metric = str(target["metric"]).lower()

        if metric not in EFFICIENCY_METRICS:
            raise ValueError(f"Unsupported objective metric: {metric}")

        value = float(value)

        if not math.isfinite(value):
            raise ValueError("Non-finite active objective")

        losses.append(1.0 - value)

    if not losses:
        raise ValueError("No positive-weight objectives")

    return np.asarray(losses, dtype=float)


def weighted_score(objectives, targets): # calculates Weighted average loss for single-objective optimizers.
    
    losses = objective_losses(objectives, targets)

    weights = np.asarray([
            float(target.get("weight", 1.0))
            for target in targets
            if float(target.get("weight", 1.0)) > 0],
        dtype=float,)

    return float(np.average(losses, weights=weights))


class SummaEvaluator: # Inititates evaluatin of candidates using one SUMMA worker.
    

    def __init__(self, model, space, targets, budget, comm=None):
        self.model = model
        self.comm = comm
        self.space = space
        self.targets = list(targets)
        self.budget = int(budget)

        if self.budget < 1:
            raise ValueError("budget must be positive")

        self.n_active = sum(
            float(t.get("weight", 1.0)) > 0
            for t in self.targets)

        if self.n_active == 0:
            raise ValueError("No active optimization targets")

        self.trial_count = 0
        self.simulation_count = 0
        self.failed_count = 0
        self.worker_ranks = {}

        self.best_score = float("inf")
        self.best_trial = None
        self.best_physical = None

    # MPI message tags, local to each calibration communicator.
    TAG_WORK = 101
    TAG_RESULT = 102
    TAG_STOP = 103

    def _evaluate_physical(self, physical):
        """Evaluate one candidate without modifying the trial history."""

        objectives = [float("nan")] * len(self.targets)
        failed = True

        feasible = self.model.feasible(physical)

        if not isinstance(feasible, (bool, np.bool_)):
            raise TypeError("Expected Boolean native feasibility result")

        if feasible:
            result = self.model.evaluate(physical)
            values = result.get("objectives", [])

            if (
                result.get("success", False)
                and not result.get("trial_failed", True)
                and len(values) == len(self.targets)
            ):
                objectives = [float(v) for v in values]
                failed = False

        return {
            "objectives": objectives,
            "failed": failed,
            "feasible": bool(feasible),
        }

    def _record_trial(
        self, physical, result, start, end, worker_rank=0, trial_id=None
    ):
        """Controller-only trial recording and best-solution tracking."""

        if self.trial_count >= self.budget:
            raise RuntimeError("Evaluation budget exceeded")

        trial = (
            self.trial_count + 1
            if trial_id is None else int(trial_id)
        )

        if not 1 <= trial <= self.budget:
            raise RuntimeError("Invalid trial ID")

        if trial in self.worker_ranks:
            raise RuntimeError("Duplicate trial ID")

        objectives = result["objectives"]
        feasible = result["feasible"]
        failed = result["failed"]

        if feasible:
            self.simulation_count += 1

        if not failed:
            try:
                scalar = weighted_score(objectives, self.targets)
                vector = objective_losses(objectives, self.targets)
            except ValueError:
                failed = True

        if failed:
            scalar = FAILURE_PENALTY
            vector = np.full(self.n_active, FAILURE_PENALTY)
            self.failed_count += 1

        self.model.output_write(
            trial=trial,
            values=physical,
            objectives=objectives,
            failed=failed,
            start_time=start,
            end_time=end,
        )

        self.trial_count += 1
        self.worker_ranks[trial] = int(worker_rank)

        if not failed and scalar < self.best_score:
            self.best_score = scalar
            self.best_trial = trial
            self.best_physical = np.asarray(
                physical, dtype=float
            ).copy()

        return {
            "trial": trial,
            "scalar": float(scalar),
            "vector": vector,
            "objectives": objectives,
            "failed": failed,
            "feasible": bool(feasible),
            "worker_rank": worker_rank,
        }

    def evaluate_search(self, search_values):
        """Backward-compatible single-candidate evaluation."""

        return self.evaluate_batch([search_values])[0]

    def evaluate_batch(self, search_population):
        """Evaluate candidates and return results in their original order."""

        population = list(search_population)

        if self.trial_count + len(population) > self.budget:
            raise RuntimeError("Evaluation budget exceeded")

        if not population:
            return []

        if self.comm is not None and self.comm.Get_size() > 1:
            return self._evaluate_mpi(population)

        # Existing sequential behaviour.
        results = []

        for candidate in population:
            physical = self.space.search_to_physical(candidate)

            start = datetime.now().astimezone()
            result = self._evaluate_physical(physical)
            end = datetime.now().astimezone()

            results.append(
                self._record_trial(
                    physical, result, start, end
                )
            )

        return results

    def _evaluate_mpi(self, population):
        """Dynamically schedule a batch on persistent MPI workers."""

        from mpi4py import MPI

        comm = self.comm

        if comm.Get_rank() != 0:
            raise RuntimeError("Only rank 0 can dispatch trials")

        physical = [
            self.space.search_to_physical(candidate)
            for candidate in population
        ]

        n = len(physical)

        completed = [None] * n
        starts = [None] * n
        ends = [None] * n
        workers = [None] * n

        active = {}
        next_candidate = 0

        def dispatch(worker, index):
            starts[index] = datetime.now().astimezone()

            comm.send(
                (index, physical[index]),
                dest=worker,
                tag=self.TAG_WORK,
            )

            active[worker] = index

        # Initially assign one candidate to each available worker.
        for worker in range(1, comm.Get_size()):
            if next_candidate >= n:
                break

            dispatch(worker, next_candidate)
            next_candidate += 1

        # Immediately refill workers as results arrive.
        while active:
            status = MPI.Status()

            index, result, error = comm.recv(
                source=MPI.ANY_SOURCE,
                tag=self.TAG_RESULT,
                status=status,
            )

            worker = status.Get_source()
            expected = active.pop(worker, None)

            if expected != index:
                raise RuntimeError("MPI candidate identity mismatch")

            if error is not None:
                raise RuntimeError(
                    f"Worker {worker} failed: {error}"
                )

            ends[index] = datetime.now().astimezone()
            workers[index] = worker
            completed[index] = result

            if next_candidate < n:
                dispatch(worker, next_candidate)
                next_candidate += 1

        # Record in proposal order, not completion order.
        # This preserves candidate/fitness associations and tie-breaking.
        return [
            self._record_trial(
                physical[i],
                completed[i],
                starts[i],
                ends[i],
                workers[i],
            )
            for i in range(n)
        ]

    def evaluate_async(self, propose, on_complete):
        """Native-style asynchronous optimization dispatch."""

        from mpi4py import MPI

        comm = self.comm

        if comm is None or comm.Get_rank() != 0:
            raise RuntimeError("MPI controller required")

        active = {}
        next_trial = self.trial_count + 1

        def dispatch(worker, trial):
            # Propose using the latest completed search state.
            search, context = propose(
                trial, self.trial_count
            )

            physical = self.space.search_to_physical(search)
            start = datetime.now().astimezone()

            comm.send(
                (trial, physical),
                dest=worker,
                tag=self.TAG_WORK,
            )

            active[worker] = (
                trial, physical, context, start
            )

        # Initial independent proposals.
        for worker in range(1, comm.Get_size()):
            if next_trial > self.budget:
                break

            dispatch(worker, next_trial)
            next_trial += 1

        while active:
            status = MPI.Status()

            trial, result, error = comm.recv(
                source=MPI.ANY_SOURCE,
                tag=self.TAG_RESULT,
                status=status,
            )

            end = datetime.now().astimezone()
            worker = status.Get_source()

            expected, physical, context, start = active.pop(worker)

            if expected != trial:
                raise RuntimeError("MPI trial identity mismatch")

            if error is not None:
                raise RuntimeError(
                    f"Worker {worker} failed: {error}"
                )

            recorded = self._record_trial(
                physical, result, start, end,
                worker_rank=worker,
                trial_id=trial,
            )

            # Update optimizer before proposing another trial.
            on_complete(recorded, context)

            if next_trial <= self.budget:
                dispatch(worker, next_trial)
                next_trial += 1

        if self.trial_count != self.budget:
            raise RuntimeError("Incomplete asynchronous calibration")


    def serve_trials(self):
        """Persistent worker loop for one calibration."""

        from mpi4py import MPI

        comm = self.comm

        if comm is None or comm.Get_rank() == 0:
            raise RuntimeError("serve_trials requires a worker rank")

        while True:
            status = MPI.Status()

            payload = comm.recv(
                source=0,
                tag=MPI.ANY_TAG,
                status=status,
            )

            tag = status.Get_tag()

            if tag == self.TAG_STOP:
                break

            if tag != self.TAG_WORK:
                raise RuntimeError("Unexpected MPI message")

            index, physical = payload

            try:
                result = self._evaluate_physical(physical)
                error = None

            except Exception as exc:
                result = None
                error = repr(exc)

            comm.send(
                (index, result, error),
                dest=0,
                tag=self.TAG_RESULT,
            )

    def stop_workers(self):
        """Release all workers after successful calibration."""

        if self.comm is None:
            return

        if self.comm.Get_rank() != 0:
            raise RuntimeError("Only rank 0 can stop workers")

        for worker in range(1, self.comm.Get_size()):
            self.comm.send(
                None,
                dest=worker,
                tag=self.TAG_STOP,
            )


    def write_parallel_metadata(self, output_path):
        """Update MPI worker information after native output is closed."""

        if self.comm is None:
            return

        import os
        from netCDF4 import Dataset

        if len(self.worker_ranks) != self.trial_count:
            raise RuntimeError("Incomplete worker-rank history")

        with Dataset(str(output_path), "r+") as ds:


            ds.setncattr(
                "node_index",
                np.int32(os.environ.get("MPI_NODE_INDEX", "1")),
            )

            ds.setncattr(
                "global_case_group",
                np.int32(os.environ.get("MPI_CASE_GROUP", "1")),
            )

            ds["worker_rank"][:self.trial_count] = np.asarray(
                [self.worker_ranks[i]
                 for i in range(1, self.trial_count + 1)],
                dtype=np.int32
            )

            ds.setncattr(
                "mpi_workers",
                self.comm.Get_size() - 1
            )

            algorithm = str(ds.getncattr("algorithm"))

            mode = {
                "custom_dds": "dynamic_mpi_async",
                "sceua": "mpi_complex_evolution",
            }.get(algorithm, "dynamic_mpi_batch")

            ds.setncattr(
                "python_parallelization",
                mode
            )


# Common MPI setup shared by all optimization algorithms.

def add_mpi_arguments(parser):
    from pathlib import Path

    parser.add_argument(
        "--workers-per-calibration",
        type=int,
        default=1,
    )

    parser.add_argument(
        "--mpi-worker-config-dir",
        type=Path,
        default=None,
    )


def setup_mpi(args):
    import os

    args.config = args.config.resolve()
    args.library = args.library.resolve()
    args.output_prefix = args.output_prefix.resolve()

    if args.workers_per_calibration < 1:
        raise ValueError("Invalid number of model workers")

    if args.mpi_worker_config_dir is None:
        if args.workers_per_calibration != 1:
            raise ValueError("MPI worker configurations required")
        return None, 0

    if args.dry_run:
        return None, 0

    from mpi4py import MPI

    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()

    expected = args.workers_per_calibration + 1

    if comm.Get_size() != expected:
        raise RuntimeError(
            f"Expected {expected} MPI ranks; got {comm.Get_size()}"
        )

    # Rank 0 prepares all worker configurations.
    if rank == 0:
        prepare_mpi_runtime(
            args.config,
            args.mpi_worker_config_dir,
            args.workers_per_calibration,
        )

    comm.Barrier()

    if rank != 0:
        runtime = (
            args.mpi_worker_config_dir.resolve()
            / f"rank{rank:04d}"
        )

        args.config = runtime / "summa_config.toml"

        if not args.config.is_file():
            raise FileNotFoundError(args.config)

        os.chdir(runtime)
        os.environ["PWD"] = str(runtime)
        os.environ["TMPDIR"] = str(runtime / "tmp")

    return comm, rank


def serve_if_worker(evaluator):
    comm = evaluator.comm

    if comm is None:
        return False

    model = evaluator.model
    rank = comm.Get_rank()

    definitions = comm.bcast(
        model.parameters if rank == 0 else None,
        root=0,
    )

    if model.parameters != definitions:
        raise RuntimeError("Inconsistent MPI parameter definitions")

    if rank != 0:
        evaluator.serve_trials()
        return True

    return False


def run_mpi_safe(main):
    import sys
    import traceback

    try:
        main()

    except BaseException:
        traceback.print_exc()

        if any(
            a == "--mpi-worker-config-dir"
            or a.startswith("--mpi-worker-config-dir=")
            for a in sys.argv
        ):
            from mpi4py import MPI

            if MPI.Is_initialized() and not MPI.Is_finalized():
                MPI.COMM_WORLD.Abort(1)

        raise


def prepare_mpi_runtime(config_path, runtime_root, n_workers):
    """Prepare private runtime directories for SUMMA MPI workers."""

    import re
    import tomllib
    from pathlib import Path

    config_path = Path(config_path).resolve()
    runtime_root = Path(runtime_root).resolve()

    text = config_path.read_text()
    cfg = tomllib.loads(text)

    cold_state = (
        Path(cfg["summa_files"]["state_path"])
        / cfg["summa_files"]["init_condition"]
    ).resolve()

    routing_source = Path(
        cfg["mizuRoute"]["namelist_path"]
    ).resolve()

    if not cold_state.is_file():
        raise FileNotFoundError(cold_state)

    if not routing_source.is_dir():
        raise FileNotFoundError(routing_source)

    for rank in range(1, n_workers + 1):

        runtime = runtime_root / f"rank{rank:04d}"
        runtime.mkdir(parents=True, exist_ok=False)

        state = runtime / "summa_state"
        output = runtime / "summa_work"
        routing = runtime / "mizuroute_inputs"
        tmp = runtime / "tmp"

        for directory in (state, output, routing, tmp):
            directory.mkdir()

        (state / cold_state.name).symlink_to(cold_state)

        # Share routing input files, but isolate writable work.
        for source in routing_source.iterdir():
            if source.is_file():
                (routing / source.name).symlink_to(
                    source.resolve()
                )

        (routing / "work").mkdir()

        worker_text = text

        for key, value in {
            "state_path": str(state) + "/",
            "output_path": str(output) + "/",
            "namelist_path": str(routing) + "/",
        }.items():

            worker_text, count = re.subn(
                rf'(?m)^(\s*{key}\s*=\s*)"[^"]*"',
                lambda m: m.group(1) + '"' + value + '"',
                worker_text,
            )

            if count != 1:
                raise RuntimeError(
                    f"Cannot isolate runtime path: {key}"
                )

        tomllib.loads(worker_text)

        (runtime / "summa_config.toml").write_text(
            worker_text
        )
