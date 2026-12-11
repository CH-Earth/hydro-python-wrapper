#!/usr/bin/env python3
"""SPOTPY SCE-UA adapter for SUMMA."""

from spotpy_dds import run, run_mpi_safe

if __name__ == "__main__":
    run_mpi_safe(lambda: run("sceua"))
