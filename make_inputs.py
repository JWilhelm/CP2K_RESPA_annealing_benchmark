#!/usr/bin/env python3
"""Write all CP2K inputs of the test set: velocity annealing (MOTION%MD%ANNEALING) with multiple time stepping (RESPA).

Every system is run for 200 MD steps with the same MD time step
 - as ordinary MD (reference),
 - with RESPA, 1, 2, 5 and 10 inner steps in every MD step (the inner time step is the MD time step divided by this number).
Force evaluation 1 is the full force, force evaluation 2 the fast part, a force field without electrostatics (ion pair:
with 49 % of the Coulomb force). Only force evaluation 1 has a SUBSYS section.
"""
from pathlib import Path

HERE = Path(__file__).parent
INNER_STEPS = (1, 2, 5, 10)
N_STEPS = 200
TIME_STEP = 0.5  # fs

WATER = (HERE / "start_structures/water32.coord").read_text()
AMMONIA = (HERE / "start_structures/ammonia64.coord").read_text()


def charges(values):
    return "".join(f"      &CHARGE\n        ATOM {a}\n        CHARGE {q}\n      &END CHARGE\n" for a, q in values)


def lennard_jones(pairs, rcut):
    text = "      &NONBONDED\n"
    for a, b, eps, sigma in pairs:
        text += (f"        &LENNARD-JONES\n          ATOMS {a} {b}\n          EPSILON [kcalmol] {eps}\n"
                 f"          SIGMA [angstrom] {sigma}\n          RCUT [angstrom] {rcut}\n        &END LENNARD-JONES\n")
    return text + "      &END NONBONDED\n"


def bond(a, b, k, r0):
    return (f"      &BOND\n        ATOMS {a} {b}\n        K [kcalmol*angstrom^-2] {k}\n"
            f"        R0 [angstrom] {r0}\n      &END BOND\n")


def bend(a, b, c, k, theta0):
    return (f"      &BEND\n        ATOMS {a} {b} {c}\n        K [kcalmol*rad^-2] {k}\n"
            f"        THETA0 [deg] {theta0}\n      &END BEND\n")


def mm(force_field, ewald):
    return (f"  &MM\n    &FORCEFIELD\n{force_field}    &END FORCEFIELD\n"
            f"    &POISSON\n      &EWALD\n{ewald}      &END EWALD\n    &END POISSON\n  &END MM\n")


def force_eval(force_field, ewald, subsys=""):
    return f"&FORCE_EVAL\n  METHOD FIST\n{mm(force_field, ewald)}{subsys}&END FORCE_EVAL\n"


def subsys(cell, coordinates, colvars="", extra=""):
    coord = f"    &COORD\n{coordinates}    &END COORD\n" if coordinates else ""
    return (f"  &SUBSYS\n    &CELL\n      ABC {cell} {cell} {cell}\n    &END CELL\n{colvars}{coord}{extra}"
            f"  &END SUBSYS\n")


NO_EWALD = "        EWALD_TYPE NONE\n"


def spme(gmax, alpha=0.5):
    return f"        ALPHA {alpha}\n        EWALD_TYPE SPME\n        GMAX {gmax}\n        O_SPLINE 6\n"


# --- force fields: bonded and Lennard-Jones terms are the same in both force evaluations ---
WATER_FF = (bend("H", "O", "H", 37.95, 113.24) + bond("O", "H", 529.581, 1.012)
            + lennard_jones([("O", "O", 0.1554253, 3.165492), ("O", "H", 0.0, 3.0), ("H", "H", 0.0, 3.0)], 6.0))
AMMONIA_FF = (bend("HC", "NH3", "HC", 44.0, 109.5) + bond("NH3", "HC", 403.0, 1.04)
              + lennard_jones([("NH3", "NH3", 0.2, 3.296), ("NH3", "HC", 0.0959, 1.848), ("HC", "HC", 0.046, 0.400)], 6.9))
ION_FF = (lennard_jones([("Na", "Na", 0.0, 1.0), ("Na", "Cl", 1.0, 2.6), ("Cl", "Cl", 0.0, 1.0)], 20.0)
          + "      &SPLINE\n        RCUT_NB [angstrom] 20.0\n      &END SPLINE\n")
WATER_CHARGES = [("O", -0.82), ("H", 0.41)]
NO_WATER_CHARGES = [("O", 0.0), ("H", 0.0)]


def water(colvars=""):
    return (force_eval(charges(WATER_CHARGES) + WATER_FF, spme(25), subsys(9.865, WATER, colvars)),
            force_eval(charges(NO_WATER_CHARGES) + WATER_FF, NO_EWALD))


def ammonia():
    kinds = "    &KIND NH3\n      ELEMENT N\n    &END KIND\n    &KIND HC\n      ELEMENT H\n    &END KIND\n"
    return (force_eval(charges([("NH3", -1.14), ("HC", 0.38)]) + AMMONIA_FF, spme(27),
                       subsys(13.858, AMMONIA, extra=kinds)),
            force_eval(charges([("NH3", 0.0), ("HC", 0.0)]) + AMMONIA_FF, NO_EWALD))


def ion_pair():
    """Na-Cl at 2.8 Angstrom"""
    topology = "    &TOPOLOGY\n      CONN_FILE_FORMAT OFF\n    &END TOPOLOGY\n"
    return (force_eval(charges([("Na", 1.0), ("Cl", -1.0)]) + ION_FF, NO_EWALD,
                       subsys(40.0, "      Na 0.0 0.0 0.0\n      Cl 2.8 0.0 0.0\n", extra=topology)),
            force_eval(charges([("Na", 0.7), ("Cl", -0.7)]) + ION_FF, NO_EWALD))


WATER_DIMER = """      O  3.000  3.000  3.000   H2O
      H  3.957  3.000  3.000   H2O
      H  2.760  3.927  3.000   H2O
      O  5.850  3.100  3.000   H2O
      H  6.150  2.650  3.790   H2O
      H  6.150  2.650  2.210   H2O
"""


def xtb_water_dimer():
    """Full force: GFN1-xTB (electronic structure); fast force: water force field without electrostatics"""
    text = ("&FORCE_EVAL\n  METHOD QUICKSTEP\n  &DFT\n    &QS\n      EPS_DEFAULT 1.0E-12\n      METHOD XTB\n      &XTB\n"
            "        DO_EWALD T\n      &END XTB\n    &END QS\n    &SCF\n      EPS_SCF 1.0E-8\n      MAX_SCF 100\n"
            "      SCF_GUESS MOPAC\n    &END SCF\n  &END DFT\n" + subsys(12.0, WATER_DIMER) + "&END FORCE_EVAL\n")
    return text, force_eval(charges(NO_WATER_CHARGES) + WATER_FF, NO_EWALD)


def qmmm_water_dimer():
    """Full force: first molecule AM1 (QM), second molecule force field (MM); fast force: force field for both"""
    dft = "  &DFT\n    &QS\n      METHOD AM1\n      &SE\n      &END SE\n    &END QS\n    &SCF\n      EPS_SCF 1.0E-8\n"
    dft += "      MAX_SCF 100\n      SCF_GUESS ATOMIC\n    &END SCF\n  &END DFT\n"
    qmmm = "  &QMMM\n    CENTER NEVER\n    ECOUPL NONE\n    &CELL\n      ABC 6.0 6.0 6.0\n    &END CELL\n    &QM_KIND H\n      MM_INDEX 2 3\n"
    qmmm += "    &END QM_KIND\n    &QM_KIND O\n      MM_INDEX 1\n    &END QM_KIND\n  &END QMMM\n"
    text = ("&FORCE_EVAL\n  METHOD QMMM\n" + dft + mm(charges(WATER_CHARGES) + WATER_FF, spme(40, 0.44)) + qmmm
            + subsys(20.0, WATER_DIMER) + "&END FORCE_EVAL\n")
    return text, force_eval(charges(NO_WATER_CHARGES) + WATER_FF, NO_EWALD)


def argon_gas(epsilon):
    """27 argon atoms 9 Angstrom apart, with Lennard-Jones forces of this strength (kcal/mol) in both force evaluations"""
    coordinates = "".join(f"      Ar {9.0*i:.3f} {9.0*j:.3f} {9.0*k:.3f}\n" for i in range(3) for j in range(3) for k in range(3))
    force_field = charges([("Ar", 0.0)]) + lennard_jones([("Ar", "Ar", epsilon, 3.4)], 12.0)
    return force_eval(force_field, NO_EWALD, subsys(27.0, coordinates)), force_eval(force_field, NO_EWALD)


G3X3 = "    &G3X3\n      ATOMS 1 2 3\n      DISTANCES [angstrom] 1.0 1.0 1.633\n      MOLECULE 1\n    &END G3X3\n"
COLVAR_1_16 = "    &COLVAR\n      &DISTANCE\n        ATOMS 1 16\n      &END DISTANCE\n    &END COLVAR\n"
DISTANCE_GROWTH = 2.0E-5  # bohr per atomic unit of time
MOVING_DISTANCE = f"    &COLLECTIVE\n      COLVAR 1\n      INTERMOLECULAR\n      TARGET [angstrom] 3.61853631\n      TARGET_GROWTH {DISTANCE_GROWTH}\n    &END COLLECTIVE\n"
MD_OPTIONS = {"cooling_0.99": "    ANNEALING 0.99\n", "cooling_0.999": "    ANNEALING 0.999\n", "heating_1.002": "    ANNEALING 1.002\n"}
# name: (force evaluations, constraints, start temperature in K, annealing factors)
SYSTEMS = {
    "argon_gas_without_forces": (argon_gas(0.0), "", 300, tuple(MD_OPTIONS)),
    "argon_gas": (argon_gas(0.238), "", 300, tuple(MD_OPTIONS)),
    "water": (water(), "", 300, tuple(MD_OPTIONS)),
    "ammonia": (ammonia(), "", 300, tuple(MD_OPTIONS)),
    "water_rigid_molecules": (water(), G3X3, 300, ("cooling_0.99",)),
    "water_moving_distance_constraint": (water(COLVAR_1_16), MOVING_DISTANCE, 300, ("cooling_0.99",)),
    "ion_pair": (ion_pair(), "", 300, ("cooling_0.99",)),
    "xtb_dimer": (xtb_water_dimer(), "", 300, ("cooling_0.99",)),
    "qmmm_dimer": (qmmm_water_dimer(), "", 300, ("cooling_0.99",)),
}
CASES = {f"{name}_{option}": (evaluations, constraints, temperature, MD_OPTIONS[option])
         for name, (evaluations, constraints, temperature, options) in SYSTEMS.items() for option in options}
# no annealing: nothing may change. The last three do something else with the velocities once in every MD step.
CONTROLS = {
    "control_argon_gas_without_forces": (argon_gas(0.0), "", 300, ""),
    "control_water": (water(), "", 300, ""),
    "control_ammonia": (ammonia(), "", 300, ""),
    "control_water_temp_tol": (water(), "", 300, "    TEMP_TOL 20.0\n"),
    "control_water_comvel_tol": (water(), "", 300, "    COMVEL_TOL 1.0E-30\n"),
    "control_xtb_dimer_angvel_zero_and_tol": (xtb_water_dimer(), "", 300, "    ANGVEL_TOL 1.0E-30\n    ANGVEL_ZERO T\n"),
}


def motion(constraints, temperature, respa, options):
    text = "&MOTION\n"
    if constraints:
        text += f"  &CONSTRAINT\n    SHAKE_TOLERANCE 1.0E-10\n{constraints}  &END CONSTRAINT\n"
    text += (f"  &MD\n{options}    ENSEMBLE NVE\n    STEPS {N_STEPS}\n    TEMPERATURE {temperature}\n    TIMESTEP {TIME_STEP}\n")
    if respa:
        text += f"    &RESPA\n      FREQUENCY {respa}\n    &END RESPA\n"
    each = f"      &EACH\n        MD {N_STEPS//10}\n      &END EACH\n"
    text += "  &END MD\n  &PRINT\n    &RESTART OFF\n    &END RESTART\n    &RESTART_HISTORY OFF\n    &END RESTART_HISTORY\n"
    for name in ("TRAJECTORY", "VELOCITIES", "FORCES"):
        text += f"    &{name} ON\n      FORMAT XYZ\n{each}    &END {name}\n"
    return text + "  &END PRINT\n&END MOTION\n"


def main():
    for name, ((full, fast), constraints, temperature, options) in {**CASES, **CONTROLS}.items():
        if "angvel" in name:
            full = full.replace("      ABC 12.0 12.0 12.0\n", "      ABC 12.0 12.0 12.0\n      PERIODIC NONE\n")
            full = full.replace("DO_EWALD T", "DO_EWALD F")
            full = full.replace("    &SCF\n", "    &POISSON\n      PERIODIC NONE\n      PSOLVER WAVELET\n    &END POISSON\n    &SCF\n")
        for respa in (None, *INNER_STEPS):
            print_level = "MEDIUM" if "_tol" in name else "LOW"  # MEDIUM prints every scaling of the velocities
            text = f"&GLOBAL\n  PRINT_LEVEL {print_level}\n  PROJECT run\n  RUN_TYPE MD\n&END GLOBAL\n\n"
            text += motion(constraints, temperature, respa, options) + "\n"
            if respa:
                text += "&MULTIPLE_FORCE_EVALS\n  FORCE_EVAL_ORDER 1 2\n&END MULTIPLE_FORCE_EVALS\n\n"
            text += full + ("\n" + fast if respa else "")
            folder = HERE / "inputs" / (f"{name}__respa_{respa:02d}" if respa else f"{name}__ordinary_md")
            folder.mkdir(parents=True, exist_ok=True)
            (folder / "run.inp").write_text(text)


if __name__ == "__main__":
    main()
