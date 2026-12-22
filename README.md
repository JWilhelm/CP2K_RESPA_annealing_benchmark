# Velocity annealing with multiple time stepping (RESPA)

## What is wrong

`&MOTION &MD ANNEALING f` multiplies all velocities by `f` after every MD step. With multiple time stepping (`&MD &RESPA`, N = `FREQUENCY` inner
steps with the fast force in every MD step) the current CP2K master multiplies them after every inner step, that is N times per MD step.
The system is cooled or heated much too fast.

The pull request multiplies once per MD step, after the last forces were added to the velocities (routine `nve_respa` in
`src/motion/integrator.F`). The velocity constraints (RATTLE) that follow for moving constraints then still give the right rate.

## Test set

17 annealing cases and 6 controls, each as ordinary MD and with RESPA for N = 1, 2, 5 and 10; 200 MD steps of 0.5 fs. This gives 68 annealing
runs and 24 controls with RESPA.

- Systems: argon gas without and with forces, 32 water molecules (flexible, rigid with G3X3 constraints, and flexible
  with one O-O distance that grows at a constant rate, `TARGET_GROWTH`), 64 ammonia molecules, one ion pair, a water dimer with GFN1-xTB, and a
  water dimer with QM/MM.
- Factors: 0.99, 0.999 and 1.002 (argon, water, ammonia), 0.99 for the others.
- Controls without annealing: argon, water, ammonia; `TEMP_TOL` and `COMVEL_TOL` (water); `ANGVEL_ZERO` with `ANGVEL_TOL` (water dimer). These
  keywords also change velocities.

A run counts as wrong when it aborts or when its temperature, averaged over MD steps 101 to 200, differs from ordinary MD by more than 20 %.

After first runs with the current CP2K master the three controls with `_tol` were changed to print more (`PRINT_LEVEL MEDIUM`), so that the
velocity changes can be counted, and the case with the growing distance was added.

## Result (the same counts with 1 and 2 MPI ranks)

| | annealing wrong | controls wrong |
|---|---|---|
| the current CP2K master | 49 of 68 | 0 of 24 |
| pull request | 0 of 68 | 0 of 24 |

- With N = 1 the pull request gives the temperature of ordinary MD to all digits of the table, except for the rigid water molecules
  (59.60 instead of 58.49 K; RESPA applies no RATTLE to them after the slow force, a separate problem). The current CP2K master differs slightly
  also for N = 1 (water: 87.76 instead of 87.39 K), because it multiplies the velocities before the last forces are added.
- Argon gas without forces, factor 0.99, 300 K at the start: 17.14 K in ordinary MD; the current CP2K master gives 1.29 K for N = 2 and 0.00 K
  for N = 5; the pull request gives 17.14 K for every N.
- Growing distance: with RESPA its rate of change is right with both versions (second table). In ordinary MD it is 1 % too small, because there
  the velocities are multiplied after the RATTLE step; this is not changed.
- `TEMP_TOL`, `COMVEL_TOL` and `ANGVEL_TOL` are checked once per MD step with both versions; `ANGVEL_ZERO` acts only at the start.
- All runs that must not change, ordinary MD and the controls, are identical in every printed digit with both versions
  (`check_unchanged_runs.py`, 47 of 47 runs): energies, positions, velocities and forces.

The tables of all test cases are in `table_all_cases.md`.

## Rerun

    python3 make_inputs.py
    ./run_all.sh <cp2k.psmp> <output folder> <MPI ranks> <runs at the same time> [pattern]
    python3 make_table.py <output folder> ... > table_all_cases.md
    python3 check_unchanged_runs.py <output folder 1> <output folder 2>

The larger outputs are compressed with `xz`; the scripts read them as they are. In all outputs the account name and the scratch path are replaced by
`user` and `/scratch/...` (`neutral_paths.py`). Wavefunction files are not included. Versions: `versions.txt`.
