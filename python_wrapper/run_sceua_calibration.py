#!/usr/bin/env python3
"""
Enhanced SCE-UA optimization using SUMMA's native Python/Fortran API.
Package: sceua 0.1.0

Features:
- Latin Hypercube initialization
- Complex evolution and PCA-based population recovery
- Native SUMMA parameter feasibility checking
- Strict evaluation budget control
- Native calibration NetCDF and best-parameter export
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import sceua
import inspect
from scipy.stats import qmc

# Compatibility with SciPy versions earlier than 1.15.
if "rng" not in inspect.signature(qmc.LatinHypercube).parameters:
    _OriginalLatinHypercube = qmc.LatinHypercube

    def _compatible_lhs(*args, rng=None, **kwargs):
        if rng is not None:
            kwargs["seed"] = rng
        return _OriginalLatinHypercube(*args, **kwargs)

    qmc.LatinHypercube = _compatible_lhs

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "pymoo_calibration"))

from calibration_config import load_calibration_config
from optimization_core import (
    SummaEvaluator, add_mpi_arguments, setup_mpi,
    serve_if_worker, run_mpi_safe,
)
from parameter_space import ParameterSpace
from summa_ctypes import SummaModel


class BudgetReached(Exception):
    """Stop optimization at the actual evaluation budget."""


def optimize_parallel(
    batch_objective, dimension, budget, complexes, seed
):
    """MPI-batched enhanced SCE-UA with frozen complex populations."""

    namespace = sceua.minimize.__globals__
    generate_population = namespace["_generate_population"]
    pca_recovery = namespace["_pca_recovery"]

    rng = np.random.default_rng(seed)

    lower = np.zeros(dimension)
    upper = np.ones(dimension)

    if complexes < 2:
        complexes = min(
            max(2, int(np.log2(dimension)) + 5), 15
        )

    points = 2 * dimension + 1
    n_pop = points * complexes

    if budget < n_pop:
        raise ValueError(
            f"Initial population requires {n_pop} evaluations"
        )

    pop = generate_population(
        lower, upper, n_pop, None, rng
    )

    calls = 0
    generation = 0

    def evaluate(candidates):
        nonlocal calls

        candidates = np.asarray(candidates, dtype=float)

        if calls + len(candidates) > budget:
            raise RuntimeError("Evaluation budget exceeded")

        scores = np.asarray(
            batch_objective(candidates), dtype=float
        )

        if len(scores) != len(candidates):
            raise RuntimeError("Objective count mismatch")

        calls += len(scores)
        return scores

    scores = evaluate(pop)

    # Existing enhanced SCE-UA smoothing formulation.
    theta = np.interp(
        np.log10((upper - lower).max()),
        (2, 5), (0.2, 0.5)
    )

    while calls < budget:

        generation += 1

        order = np.argsort(scores)
        pop = pop[order]
        scores = scores[order]

        snapshot = pop.copy()
        old_scores = scores.copy()

        reflections = []
        contractions = []
        worst_indices = []

        # Each complex sees the same beginning-of-shuffle
        # population and shared best member.
        count = min(complexes, budget - calls)

        for k in range(count):

            idx = np.hstack((
                0, np.arange(k, n_pop, complexes)
            ))

            members = snapshot[idx]
            centroid = members[:-1].mean(axis=0)
            worst = members[-1]
            best = members[0]

            reflection = centroid + (centroid - worst)
            reflection = (
                (1 - theta) * reflection + theta * best
            )

            contraction = worst + 0.5 * (centroid - worst)
            contraction = (
                (1 - theta) * contraction + theta * best
            )

            reflections.append(
                np.clip(reflection, lower, upper)
            )

            contractions.append(
                np.clip(contraction, lower, upper)
            )

            worst_indices.append(int(idx[-1]))

        values = evaluate(reflections)
        retry = []

        for i, value in enumerate(values):
            j = worst_indices[i]

            if value < old_scores[j]:
                pop[j] = reflections[i]
                scores[j] = value
            else:
                retry.append(i)

        retry = retry[:budget - calls]
        random_retry = []

        if retry:
            values = evaluate([
                contractions[i] for i in retry
            ])

            for i, value in zip(retry, values):
                j = worst_indices[i]

                if value < old_scores[j]:
                    pop[j] = contractions[i]
                    scores[j] = value
                else:
                    random_retry.append(i)

        random_retry = random_retry[:budget - calls]

        if random_retry:
            candidates = rng.uniform(
                lower, upper,
                size=(len(random_retry), dimension)
            )

            values = evaluate(candidates)

            for i, candidate, value in zip(
                random_retry, candidates, values
            ):
                j = worst_indices[i]
                pop[j] = candidate
                scores[j] = value

        # Preserve PCA recovery, but reevaluate changed
        # parameter vectors before assigning fitness values.
        if calls < budget:

            recovered = pop.copy()

            pca_recovery(
                recovered, lower, upper, 0.001, rng
            )

            changed = np.flatnonzero(
                np.any(recovered != pop, axis=1)
            )

            changed = changed[:budget - calls]

            if len(changed):
                values = evaluate(recovered[changed])
                pop[changed] = recovered[changed]
                scores[changed] = values

        print(
            f"generation={generation} "
            f"evaluations={calls}/{budget} "
            f"population={n_pop} "
            f"population_best={scores.min():.8g}",
            flush=True,
        )

    return calls, None


def optimize(objective, dimension, budget, complexes, seed,
             batch_objective=None):

    points = 2 * dimension + 1
    minimum = complexes * points

    if budget < minimum:
        raise ValueError(
            f"Initial population requires {minimum} evaluations"
        )

    calls = 0

    def bounded_objective(z):
        nonlocal calls

        if calls >= budget:
            raise BudgetReached

        score = objective(z)
        calls += 1

        return float(score)

    result = None

    if batch_objective is not None:
        return optimize_parallel(
            batch_objective, dimension,
            budget, complexes, seed
        )

    try:
        result = sceua.minimize(
            bounded_objective,
            bounds=[(0.0, 1.0)] * dimension,
            n_complexes=complexes,
            n_points_complex=points,
            alpha=1.0,
            beta=0.5,
            max_evals=budget,
            max_iter=budget,
            max_tolerant_iter=budget,
            tolerance=0.0,
            x_tolerance=0.0,
            pca_freq=1,
            pca_tol=0.001,
            seed=seed,
            max_workers=1,
        )

        print("Optimizer result:", result, flush=True)

    except BudgetReached:
        print("Strict evaluation budget reached", flush=True)

    print(f"Actual objective calls: {calls}/{budget}", flush=True)

    return calls, result


def main():

    parser = argparse.ArgumentParser(
        description="Enhanced SCE-UA SUMMA calibration"
    )

    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--output-prefix", type=Path, required=True)
    parser.add_argument("--n-evaluations", type=int, default=None)
    parser.add_argument("--run-index", type=int, default=1)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--ngs", type=int, default=2)
    parser.add_argument("--dry-run", action="store_true")

    add_mpi_arguments(parser)
    args = parser.parse_args()
    comm, rank = setup_mpi(args)

    config = load_calibration_config(args.config)

    budget = (
        args.n_evaluations
        if args.n_evaluations is not None
        else config["n_samples"]
    )

    if budget < 1 or args.ngs < 1 or args.run_index < 1:
        parser.error("Invalid budget, complexes or run index")

    prefix = args.output_prefix.resolve()
    output = Path(str(prefix) + "_calibration.nc")

    print("Algorithm: enhanced_sceua")
    print("Basin:", config["case_name"])
    print("Complexes:", args.ngs)
    print("Evaluations:", budget)
    print("Seed:", args.seed)
    print("Output:", output, flush=True)

    if not args.library.is_file():
        raise FileNotFoundError(args.library)

    if args.dry_run:
        print("ENHANCED SCE-UA CONFIGURATION: PASS")
        return

    if rank == 0 and output.exists():
        raise FileExistsError(output)

    prefix.parent.mkdir(parents=True, exist_ok=True)

    model = None
    opened = False

    try:

        model = SummaModel(
            library_path=str(args.library.resolve()),
            config_path=str(config["config_path"]),
            run_index=args.run_index,
        )

        # Preserve the existing native optimizer identifier.
        model.set_optimizer("sceua")

        space = ParameterSpace(model.get_parameters())

        evaluator = SummaEvaluator(
            model=model,
            space=space,
            targets=config["targets"],
            budget=budget,
            comm=comm,
        )

        if serve_if_worker(evaluator):
            return

        lower, upper = map(np.asarray, space.bounds())
        span = upper - lower

        model.output_open(
            path=str(output),
            n_trials=budget,
        )

        opened = True

        def objective(candidate):

            z = np.asarray(candidate, dtype=float)

            if not np.isfinite(z).all():
                raise ValueError("Non-finite SCE-UA candidate")

            if np.any(z < -1e-10) or np.any(z > 1.0 + 1e-10):
                raise ValueError("SCE-UA candidate outside bounds")

            z = np.clip(z, 0.0, 1.0)

            search = lower + z * span

            result = evaluator.evaluate_search(search)

            if (
                evaluator.trial_count == 1
                or evaluator.trial_count % 10 == 0
            ):
                print(
                    f"trial={evaluator.trial_count}/{budget} "
                    f"failed={result['failed']} "
                    f"best={evaluator.best_score:.8g}",
                    flush=True,
                )

            return result["scalar"]

        def batch_objective(candidates):
            population = np.asarray(candidates, dtype=float)

            if not np.isfinite(population).all():
                raise ValueError("Non-finite SCE-UA candidate")

            if np.any(population < -1e-10) or np.any(
                population > 1.0 + 1e-10
            ):
                raise ValueError("SCE-UA candidate outside bounds")

            population = np.clip(population, 0.0, 1.0)
            search = lower + population * span

            return [
                r["scalar"]
                for r in evaluator.evaluate_batch(search)
            ]

        calls, result = optimize(
            objective=objective,
            dimension=space.n_parameters,
            budget=budget,
            complexes=args.ngs,
            seed=args.seed,
            batch_objective=(
                batch_objective if comm is not None else None
            ),
        )

        if calls != evaluator.trial_count:
            raise RuntimeError("Evaluation counter mismatch")

        model.output_close()
        opened = False
        evaluator.write_parallel_metadata(output)

        if evaluator.best_physical is None:
            raise RuntimeError("No successful SUMMA evaluation")

        best_path = Path(
            str(prefix)
            + f"_sample{evaluator.best_trial}_trialParams.nc"
        )

        model.export_best(
            path=str(best_path),
            trial=evaluator.best_trial,
            values=evaluator.best_physical,
        )

        evaluator.stop_workers()
        print("========== ENHANCED SCE-UA COMPLETE ==========")
        print("Evaluations:", evaluator.trial_count)
        print("SUMMA simulations:", evaluator.simulation_count)
        print("Failed trials:", evaluator.failed_count)
        print("Unused evaluations:", budget - evaluator.trial_count)
        print("Best score:", evaluator.best_score)
        print("Calibration NetCDF:", output)
        print("Best parameters:", best_path)

    finally:

        if model is not None:
            try:
                if opened:
                    model.output_close()
            finally:
                model.finalize()


if __name__ == "__main__":
    run_mpi_safe(main)
