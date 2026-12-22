#!/usr/bin/env python3
"""Are the runs that must not change (ordinary MD and controls) identical with both versions?
usage: check_unchanged_runs.py <output folder 1> <output folder 2>

Compared are all ordinary MD runs and all controls: energies (without the column of the used time), positions, velocities, forces and the
total energies in the output.
"""
import sys
from pathlib import Path

from make_table import read_lines


def numbers(folder, name):
    lines = read_lines(folder / name)
    if name.endswith("ener"):
        return [line.split()[:6] for line in lines]
    return [line for line in lines if "ENERGY| Total" in line] if name == "run.out" else lines


first, second = (Path(argument) for argument in sys.argv[1:3])
files = ("run-1.ener", "run-pos-1.xyz", "run-vel-1.xyz", "run-frc-1.xyz", "run.out")
runs = [folder.name for folder in sorted(first.iterdir()) if folder.name.startswith("control") or folder.name.endswith("ordinary_md")]
different = [run for run in runs if not numbers(first / run, "run.out") or not numbers(first / run, "run-pos-1.xyz")
             or any(numbers(first / run, name) != numbers(second / run, name) for name in files)]
print(f"{first.name} and {second.name}: {len(runs) - len(different)} of {len(runs)} runs identical", *different)
