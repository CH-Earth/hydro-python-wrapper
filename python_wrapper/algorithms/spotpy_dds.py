#!/usr/bin/env python3
"""SPOTPY DDS and SCE-UA adapters for native SUMMA calibration."""

import argparse
import random
import sys
from pathlib import Path

import numpy as np
import spotpy

WRAPPER = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(WRAPPER))
sys.path.insert(0, str(WRAPPER / "pymoo_calibration"))

from calibration_config import load_calibration_config
from optimization_core import (
    SummaEvaluator, FAILURE_PENALTY,
    add_mpi_arguments, setup_mpi, run_mpi_safe,
)
from datetime import datetime
from parameter_space import ParameterSpace
from summa_ctypes import SummaModel



class WorkerFinished(Exception):
    pass


class SceuaMPI:
    """MPI dispatcher for SPOTPY burn-in and complex evolution."""

    JOB = 201
    DONE = 202
    REQUEST = 203
    GRANT = 204
    RESULT = 205
    SCORE = 206
    STOP = 207

    def __init__(self, process, evaluator):
        from mpi4py import MPI

        self.MPI = MPI
        self.process = process
        self.evaluator = evaluator
        self.comm = evaluator.comm
        self.rank = self.comm.Get_rank()
        self.size = self.comm.Get_size()
        self.phase = None
        self.next_trial = 1
        self.active = set()
        self.pending = {}

    def is_master(self):
        return self.rank == 0

    def is_worker(self):
        return self.rank != 0

    def is_idle(self):
        return not self.active

    def setphase(self, phase):
        self.phase = phase

    def start(self):
        if self.is_master():
            return

        while True:
            status = self.MPI.Status()

            payload = self.comm.recv(
                source=0,
                tag=self.MPI.ANY_TAG,
                status=status,
            )

            if status.Get_tag() == self.STOP:
                raise WorkerFinished()

            if status.Get_tag() != self.JOB:
                raise RuntimeError("Unexpected SCE-UA message")

            self.phase, job = payload
            result = self.process(job)

            self.comm.send(
                result, dest=0, tag=self.DONE
            )

    def evaluate(self, search):
        """Request a centrally allocated evaluation ID."""

        physical = self.evaluator.space.search_to_physical(
            search
        )

        self.comm.send(
            physical, dest=0, tag=self.REQUEST
        )

        trial = self.comm.recv(
            source=0, tag=self.GRANT
        )

        if trial is None:
            return FAILURE_PENALTY

        result = self.evaluator._evaluate_physical(
            physical
        )

        self.comm.send(
            (trial, result),
            dest=0,
            tag=self.RESULT,
        )

        return self.comm.recv(
            source=0, tag=self.SCORE
        )

    def __call__(self, jobs):
        jobs = iter(jobs)

        def dispatch(worker):
            try:
                job = next(jobs)
            except StopIteration:
                return

            self.comm.send(
                (self.phase, job),
                dest=worker,
                tag=self.JOB,
            )

            self.active.add(worker)

        for worker in range(1, self.size):
            dispatch(worker)

        while self.active:
            status = self.MPI.Status()

            payload = self.comm.recv(
                source=self.MPI.ANY_SOURCE,
                tag=self.MPI.ANY_TAG,
                status=status,
            )

            worker = status.Get_source()
            tag = status.Get_tag()

            if tag == self.REQUEST:
                if worker in self.pending:
                    raise RuntimeError(
                        "Worker already has an active trial"
                    )

                if self.next_trial > self.evaluator.budget:
                    trial = None
                else:
                    trial = self.next_trial
                    self.next_trial += 1

                    self.pending[worker] = (
                        trial,
                        payload,
                        datetime.now().astimezone(),
                    )

                self.comm.send(
                    trial, dest=worker, tag=self.GRANT
                )

            elif tag == self.RESULT:
                trial, result = payload

                expected, physical, start = (
                    self.pending.pop(worker)
                )

                if trial != expected:
                    raise RuntimeError(
                        "SCE-UA trial identity mismatch"
                    )

                recorded = self.evaluator._record_trial(
                    physical,
                    result,
                    start,
                    datetime.now().astimezone(),
                    worker_rank=worker,
                    trial_id=trial,
                )

                self.comm.send(
                    recorded["scalar"],
                    dest=worker,
                    tag=self.SCORE,
                )

            elif tag == self.DONE:
                if worker in self.pending:
                    raise RuntimeError(
                        "Complex finished with active trial"
                    )

                self.active.remove(worker)

                yield payload

                dispatch(worker)

            else:
                raise RuntimeError(
                    "Unexpected SCE-UA dispatcher message"
                )

    def terminate(self):
        if self.active or self.pending:
            raise RuntimeError(
                "Cannot terminate with active complexes"
            )

        for worker in range(1, self.size):
            self.comm.send(
                None, dest=worker, tag=self.STOP
            )


def run(algorithm="spotpy_dds"):
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--output-prefix", type=Path, required=True)
    parser.add_argument("--n-evaluations", type=int, default=None)
    parser.add_argument("--run-index", type=int, default=1)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--ngs", type=int, default=1)
    parser.add_argument("--kstop", type=int, default=100)
    parser.add_argument("--peps", type=float, default=0.001)
    parser.add_argument("--pcento", type=float, default=0.1)
    parser.add_argument("--perturbation-scale", type=float, default=0.2)
    parser.add_argument("--dry-run", action="store_true")
    add_mpi_arguments(parser)
    args = parser.parse_args()
    comm, rank = setup_mpi(args)

    if comm is not None and algorithm != "sceua":
        raise ValueError(
            "MPI adapter currently supports SCE-UA only"
        )

    config = load_calibration_config(args.config)
    budget = args.n_evaluations or config["n_samples"]
    seed = args.seed

    if budget < 5 or args.run_index < 1:
        parser.error("Invalid evaluation budget or run index")
    if args.ngs < 1 or args.kstop < 1:
        parser.error("ngs and kstop must be positive")
    if args.peps <= 0 or args.pcento <= 0:
        parser.error("peps and pcento must be positive")
    if not 0 < args.perturbation_scale <= 1:
        parser.error("Perturbation scale must be in (0, 1]")

    prefix = args.output_prefix.resolve()
    output = Path(str(prefix) + "_calibration.nc")

    print("Algorithm:", algorithm)
    print("Basin:", config["case_name"])
    print("Evaluations:", budget)
    print("Seed:", seed)
    if algorithm == "sceua":
        print("Complexes:", args.ngs)
        print("kstop:", args.kstop)
        print("peps:", args.peps)
        print("pcento:", args.pcento)
    print("Output:", output, flush=True)

    if args.dry_run:
        print("SPOTPY CONFIGURATION: PASS")
        return

    if rank == 0 and output.exists():
        raise FileExistsError(output)

    if not args.library.is_file():
        raise FileNotFoundError(args.library)

    prefix.parent.mkdir(parents=True, exist_ok=True)

    random.seed(seed)
    np.random.seed(seed)

    model = None
    opened = False

    try:
        model = SummaModel(
            library_path=str(args.library.resolve()),
            config_path=str(config["config_path"]),
            run_index=args.run_index,
        )
        model.set_optimizer(algorithm)

        space = ParameterSpace(model.get_parameters())
        evaluator = SummaEvaluator(
            model, space, config["targets"], budget, comm=comm
        )

        if comm is not None:
            definitions = comm.bcast(
                model.parameters if rank == 0 else None,
                root=0,
            )

            if model.parameters != definitions:
                raise RuntimeError(
                    "Inconsistent MPI parameter definitions"
                )

        lower, upper = map(np.asarray, space.bounds())

        dispatcher = None

        if algorithm == "sceua":
            minimum = (2 * space.n_parameters + 1) * args.ngs
            if budget < minimum:
                raise ValueError(
                    f"SCE-UA requires at least {minimum} "
                    "evaluations for its initial population"
                )

        class Setup:
            def __init__(self):
                self.params = [
                    spotpy.parameter.Uniform(
                        f"z{i:03d}", 0.0, 1.0
                    )
                    for i in range(space.n_parameters)
                ]

            def parameters(self):
                return spotpy.parameter.generate(self.params)

            def simulation(self, vector):

                if comm is not None:
                    z = np.asarray(vector, dtype=float)
                    search = lower + z * (upper - lower)

                    return [
                        float(dispatcher.evaluate(search))
                    ]

                if evaluator.trial_count >= budget:
                    # Never run SUMMA beyond the requested budget.
                    # DDS maximizes, whereas SCE-UA minimizes.
                    penalty = (
                        -FAILURE_PENALTY
                        if algorithm == "spotpy_dds"
                        else FAILURE_PENALTY
                    )
                    return [penalty]

                z = np.asarray(vector, dtype=float)
                search = lower + z * (upper - lower)

                result = evaluator.evaluate_search(search)

                if evaluator.trial_count == 1 or \
                   evaluator.trial_count % 10 == 0:
                    print(
                        f"trial={evaluator.trial_count}/{budget} "
                        f"failed={result['failed']} "
                        f"best={evaluator.best_score:.8g}",
                        flush=True,
                    )

                # DDS maximizes; SCE-UA minimizes.
                value = result["scalar"]
                if algorithm == "spotpy_dds":
                    value = -value
                return [float(value)]

            def evaluation(self):
                return [0.0]

            def objectivefunction(self, simulation, evaluation):
                return float(simulation[0])

        setup = Setup()

        if rank == 0:
            model.output_open(
                path=str(output), n_trials=budget
            )
            opened = True

        if algorithm == "spotpy_dds":
            sampler = spotpy.algorithms.dds(
                setup,
                dbformat="ram",
                save_sim=False,
                r=args.perturbation_scale,
            )
            sampler.sample(budget)
        else:
            sampler = spotpy.algorithms.sceua(
                setup,
                dbformat="ram",
                save_sim=False,
            )
            if comm is not None:
                dispatcher = SceuaMPI(
                    sampler.simulate, evaluator
                )

                sampler.repeat = dispatcher

                if rank != 0:
                    # Independent random streams for complex workers.
                    random.seed(seed + rank)
                    np.random.seed(seed + rank)

            try:
                sampler.sample(
                    budget,
                    ngs=args.ngs,
                    kstop=args.kstop,
                    peps=args.peps,
                    pcento=args.pcento,
                )

            except WorkerFinished:
                return

        model.output_close()
        opened = False
        evaluator.write_parallel_metadata(output)

        if evaluator.best_physical is None:
            raise RuntimeError(
                "No successful SUMMA trial"
            )

        best_path = Path(
            str(prefix)
            + f"_sample{evaluator.best_trial}_trialParams.nc"
        )

        model.export_best(
            path=str(best_path),
            trial=evaluator.best_trial,
            values=evaluator.best_physical,
        )

        print("Completed native trials:", evaluator.trial_count)
        print("SUMMA simulations:", evaluator.simulation_count)
        print("Failed trials:", evaluator.failed_count)
        print("Best score:", evaluator.best_score)
        print("Calibration NetCDF:", output)
        print("Best parameters:", best_path)
        print(algorithm.upper(), "COMPLETE")

    finally:
        if model is not None:
            try:
                if opened:
                    model.output_close()
            finally:
                model.finalize()


if __name__ == "__main__":
    run_mpi_safe(lambda: run("spotpy_dds"))
