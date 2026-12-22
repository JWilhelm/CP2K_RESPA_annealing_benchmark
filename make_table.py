#!/usr/bin/env python3
"""Table of all test cases.  usage: make_table.py <output folder> [<output folder> ...]

For every run the temperature averaged over the second half of the run (MD steps 101 to 200), compared with ordinary MD.
A run counts as wrong when it aborts or when this temperature differs from ordinary MD by more than 20 %.
Second table: rate of change of the constrained distance at the end of the run, from positions and velocities, for the case with a moving
distance constraint (it should be DISTANCE_GROWTH).
Third table: how often TEMP_TOL, COMVEL_TOL and ANGVEL_TOL changed the velocities in the 200 MD steps.
"""
import lzma
import sys
from pathlib import Path

from make_inputs import CASES, CONTROLS, DISTANCE_GROWTH, INNER_STEPS, N_STEPS

WRONG_ABOVE = 0.20  # relative difference of the averaged temperature from ordinary MD
WATER_CELL = 9.865  # Angstrom
VELOCITY_CONTROLS = {"control_water_temp_tol": "MD_VEL| Temperature scaled to requested temperature",
                     "control_water_comvel_tol": "MD_VEL| Old VCOM", "control_xtb_dimer_angvel_zero_and_tol": "MD_VEL| Old VANG"}


def read_lines(path):
    """Lines of an output file, which may be compressed (.xz)"""
    zipped = path.with_name(path.name + ".xz")
    if not zipped.exists() and not path.exists():
        return []
    return (lzma.decompress(zipped.read_bytes()).decode() if zipped.exists() else path.read_text()).splitlines()


def temperature(folder):
    """Average over the second half of the run; None when the run did not finish"""
    values = [float(line.split()[3]) for line in read_lines(folder / "run-1.ener")[1:]]
    return sum(values[-N_STEPS//2:])/(N_STEPS//2) if len(values) == N_STEPS + 1 else None


def number_of_lines(folder, text):
    return sum(text in line for line in read_lines(folder / "run.out"))


def distance_growth(folder):
    """Rate of change of the distance between atoms 1 and 16 (bohr per atomic unit of time) in the last printed step"""
    position, velocity = ([[float(x) for x in line.split()[1:4]] for line in read_lines(folder / name)[-96:]]
                          for name in ("run-pos-1.xyz", "run-vel-1.xyz"))
    r, v = ([a - b for a, b in zip(vectors[15], vectors[0])] for vectors in (position, velocity))
    r = [x - WATER_CELL*round(x/WATER_CELL) for x in r]  # nearest periodic image
    return sum(a*b for a, b in zip(r, v))/sum(a*a for a in r)**0.5


def main():
    for folder in (Path(argument) for argument in sys.argv[1:]):
        print(f"## {folder.name}\n\nAverage temperature in K, MD steps {N_STEPS//2 + 1} to {N_STEPS}\n")
        print("| system | ordinary MD | " + " | ".join(f"RESPA, N = {n}" for n in INNER_STEPS) + " |\n|---|" + "---|"*(1 + len(INNER_STEPS)))
        wrong = []
        for name in (*CASES, *CONTROLS):
            reference = temperature(folder / f"{name}__ordinary_md")
            row = [name, "aborted" if reference is None else f"{reference:.2f}"]
            for n in INNER_STEPS:
                value = temperature(folder / f"{name}__respa_{n:02d}")
                is_wrong = None in (value, reference) or not abs(value - reference) <= WRONG_ABOVE*reference
                if is_wrong:
                    wrong.append(f"{name}__respa_{n:02d}")
                row.append(("aborted" if value is None else f"{value:.2f}") + (" **wrong**" if is_wrong else ""))
            print("| " + " | ".join(row) + " |")
        print(f"\nRate of change of the constrained distance / {DISTANCE_GROWTH:.1E} bohr per atomic unit of time\n")
        print("| system | ordinary MD | " + " | ".join(f"RESPA, N = {n}" for n in INNER_STEPS) + " |\n|---|" + "---|"*(1 + len(INNER_STEPS)))
        name = "water_moving_distance_constraint_cooling_0.99"
        rates = [distance_growth(folder / f"{name}__{run}")/DISTANCE_GROWTH for run in ("ordinary_md", *(f"respa_{n:02d}" for n in INNER_STEPS))]
        print(f"| {name} | " + " | ".join(f"{rate:.5f}" for rate in rates) + " |")
        print("\nNumber of changes of the velocities in 200 MD steps\n")
        print("| system | ordinary MD | " + " | ".join(f"RESPA, N = {n}" for n in INNER_STEPS) + " |\n|---|" + "---|"*(1 + len(INNER_STEPS)))
        for name, text in VELOCITY_CONTROLS.items():
            counts = [number_of_lines(folder / f"{name}__{run}", text) for run in ("ordinary_md", *(f"respa_{n:02d}" for n in INNER_STEPS))]
            print(f"| {name} | " + " | ".join(str(count) for count in counts) + " |")
        controls = sum(run.startswith("control") for run in wrong)
        print(f"\n{folder.name}: annealing wrong {len(wrong) - controls} of {len(CASES)*len(INNER_STEPS)}, "
              f"controls wrong {controls} of {len(CONTROLS)*len(INNER_STEPS)}\n")


if __name__ == "__main__":
    main()
