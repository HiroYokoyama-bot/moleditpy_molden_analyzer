# MoleditPy Molden Analyzer Plugin

[![Tests](https://github.com/HiroYokoyama/moleditpy_molden_analyzer/actions/workflows/tests.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_molden_analyzer/actions/workflows/tests.yml)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)

A plugin for MoleditPy that reads Molden files (`.molden`, `.molden.input`, `.mold`)
and shows them beside the MoleditPy window: molecular orbitals as isosurfaces,
vibrational modes as arrows and animation, and optimization geometries step by step.

Molden files are written by many programs: ORCA (`orca_2mkl name -molden`), Psi4,
PySCF, Molpro, xtb, Turbomole and others.

## What it reads

| Section | Used for |
|---|---|
| `[Atoms]` (Angs or AU) | Structure in the 3D view |
| `[GTO]`, `[5D]` `[5D7F]` `[5D10F]` `[7F]` `[9G]` | Basis set, spherical or Cartesian, s to g |
| `[MO]` | Orbital list, energy diagram, cube generation and isosurfaces |
| `[FREQ]`, `[FR-COORD]`, `[FR-NORM-COORD]`, `[INT]` | Normal modes and IR spectrum |
| `[GEOCONV]`, `[GEOMETRIES]` (XYZ) | Optimization steps and energy profile |

Orbitals are evaluated from the basis set and coefficients in the file and checked
against cube files that ORCA wrote for the same orbitals (restricted and
unrestricted, def2-TZVP and def2-QZVP up to g functions): they agree to the
precision the cube is printed at. Two writer conventions are handled
automatically: contraction coefficients given for normalized primitives or with
the primitive norm folded in (as `orca_2mkl` writes them), and the inverted signs
`orca_2mkl` uses for the f(±3) and g(±3, ±4) components.

A Molden file records neither the charge nor the multiplicity. The plugin derives
them from the nuclear charges and orbital occupations; with an ECP the charge is
reported as unknown.

## Install

Install from MoleditPy's Plugin Installer, or download the release ZIP and extract
the `molden_analyzer` folder into your MoleditPy plugins directory.

Open a Molden file with **File > Open**, by dropping it on the window, or from
**Extensions > Molden Analyzer**.

## Command line

```bash
moleditpy -r molden_analyzer parse file.molden          # summary
moleditpy -r molden_analyzer parse file.molden --json   # the parsed data
moleditpy -r molden_analyzer xyz file.molden --all      # every geometry step
```

## License

LGPL-3.0-or-later. See [LICENSE](LICENSE), [COPYING](COPYING) and [LICENSING.md](LICENSING.md).

The plugin started as a copy of the
[ORCA Result Analyzer](https://github.com/HiroYokoyama/moleditpy_orca_result_analyzer_plugin)
and shares its orbital engine and analysis windows.
