#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""KST48 frequency utilities.

Two modes
---------
1. Make frequency input files for the converged MECP geometry.
   Gaussian -> freq_A.gjf / freq_B.gjf
   ORCA     -> freq_A.inp / freq_B.inp
   Only input files are written; no calculation is executed.

2. Post-process two frequency calculations of state A and B.
   The effective MECP Hessian is built from the two Cartesian Hessians,
   projected onto the 3N-7 (or 3N-6 for linear molecules) vibrational
   subspace, and written as a complete Gaussian log or ORCA output file.
   No user-supplied frequency output template is required.

The output files are intended to be read by Shermo, GoodVibes and
GaussView (Gaussian format) or Shermo (ORCA format).
"""

import math
import os
import re
import sys

import numpy

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------
BOHR_TO_ANG = 0.529177210903
ANG_TO_BOHR = 1.0 / BOHR_TO_ANG
AMU_KG = 1.66053906660e-27
HARTREE_J = 4.3597447222071e-18
KB_J = 1.380649e-23
H_J_S = 6.62607015e-34
C_CM_S = 2.99792458e10
R_J_MOL_K = 8.31446261815324
NA = 6.02214076e23
CM_TO_HARTREE = H_J_S * C_CM_S / HARTREE_J   # 4.556335e-6
# sqrt(Eh / (Bohr^2 amu)) -> cm^-1
FREQ_FACTOR = 5140.4845
# k [mDyne/A] = K_FORCE * mu[amu] * nu[cm^-1]^2
K_FORCE = 5.8929e-7
ATM_PA = 101325.0

# ---------------------------------------------------------------------------
# Periodic table (symbol -> (Z, standard atomic mass))
# Masses are only used when the output file does not provide them.
# ---------------------------------------------------------------------------
_ELEMENTS = [
    ("H", 1, 1.008), ("He", 2, 4.002602), ("Li", 3, 6.94),
    ("Be", 4, 9.0121831), ("B", 5, 10.81), ("C", 6, 12.011),
    ("N", 7, 14.007), ("O", 8, 15.999), ("F", 9, 18.998403163),
    ("Ne", 10, 20.1797), ("Na", 11, 22.98976928), ("Mg", 12, 24.305),
    ("Al", 13, 26.9815385), ("Si", 14, 28.085), ("P", 15, 30.973761998),
    ("S", 16, 32.06), ("Cl", 17, 35.45), ("Ar", 18, 39.948),
    ("K", 19, 39.0983), ("Ca", 20, 40.078), ("Sc", 21, 44.955908),
    ("Ti", 22, 47.867), ("V", 23, 50.9415), ("Cr", 24, 51.9961),
    ("Mn", 25, 54.938044), ("Fe", 26, 55.845), ("Co", 27, 58.933194),
    ("Ni", 28, 58.6934), ("Cu", 29, 63.546), ("Zn", 30, 65.38),
    ("Ga", 31, 69.723), ("Ge", 32, 72.630), ("As", 33, 74.921595),
    ("Se", 34, 78.971), ("Br", 35, 79.904), ("Kr", 36, 83.798),
    ("Rb", 37, 85.4678), ("Sr", 38, 87.62), ("Y", 39, 88.90584),
    ("Zr", 40, 91.224), ("Nb", 41, 92.90637), ("Mo", 42, 95.95),
    ("Tc", 43, 98.0), ("Ru", 44, 101.07), ("Rh", 45, 102.90550),
    ("Pd", 46, 106.42), ("Ag", 47, 107.8682), ("Cd", 48, 112.414),
    ("In", 49, 114.818), ("Sn", 50, 118.710), ("Sb", 51, 121.760),
    ("Te", 52, 127.60), ("I", 53, 126.90447), ("Xe", 54, 131.293),
    ("Cs", 55, 132.90545196), ("Ba", 56, 137.327), ("La", 57, 138.90547),
    ("Ce", 58, 140.116), ("Pr", 59, 140.90766), ("Nd", 60, 144.242),
    ("Pm", 61, 145.0), ("Sm", 62, 150.36), ("Eu", 63, 151.964),
    ("Gd", 64, 157.25), ("Tb", 65, 158.92535), ("Dy", 66, 162.500),
    ("Ho", 67, 164.93033), ("Er", 68, 167.259), ("Tm", 69, 168.93422),
    ("Yb", 70, 173.045), ("Lu", 71, 174.9668), ("Hf", 72, 178.49),
    ("Ta", 73, 180.94788), ("W", 74, 183.84), ("Re", 75, 186.207),
    ("Os", 76, 190.23), ("Ir", 77, 192.217), ("Pt", 78, 195.084),
    ("Au", 79, 196.966569), ("Hg", 80, 200.592), ("Tl", 81, 204.38),
    ("Pb", 82, 207.2), ("Bi", 83, 208.98040), ("Po", 84, 209.0),
    ("At", 85, 210.0), ("Rn", 86, 222.0), ("Fr", 87, 223.0),
    ("Ra", 88, 226.0), ("Ac", 89, 227.0), ("Th", 90, 232.0377),
    ("Pa", 91, 231.03588), ("U", 92, 238.02891),
]
ATOMIC_NUMBER = {s.upper(): z for s, z, m in _ELEMENTS}
ATOMIC_MASS = {s.upper(): m for s, z, m in _ELEMENTS}
SYMBOL_BY_Z = {z: s for s, z, m in _ELEMENTS}


def norm_symbol(sym):
    s = sym.strip()
    if s.isdigit():
        return SYMBOL_BY_Z.get(int(s), s)
    if s.upper() in ATOMIC_NUMBER:
        return SYMBOL_BY_Z[ATOMIC_NUMBER[s.upper()]]
    return s.capitalize()


def mass_of(sym):
    return ATOMIC_MASS.get(sym.upper(), 12.011)


def number_of(sym):
    return ATOMIC_NUMBER.get(sym.upper(), 0)


# ---------------------------------------------------------------------------
# Small input/output helpers
# ---------------------------------------------------------------------------
def read_xyz(path):
    """Read a standard XYZ file; if it contains several frames, use the last."""
    with open(path) as f:
        lines = f.read().splitlines()
    frames = []
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if not s or not s.isdigit():
            i += 1
            continue
        n = int(s)
        if i + 1 + n >= len(lines):
            break
        elements = []
        coords = []
        for line in lines[i + 2:i + 2 + n]:
            parts = line.split()
            if len(parts) < 4:
                raise ValueError(f"bad xyz line in {path}: {line!r}")
            elements.append(norm_symbol(parts[0]))
            coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
        if len(elements) == n:
            frames.append((elements, numpy.array(coords, dtype=float)))
        i += 2 + n
    if not frames:
        raise ValueError(f"no XYZ frame found in {path}")
    return frames[-1]


def read_orca_geometry(path):
    """Read the first CARTESIAN COORDINATES (ANGSTROEM) block of an ORCA output."""
    with open(path) as f:
        lines = f.read().splitlines()
    for i, line in enumerate(lines):
        if "CARTESIAN COORDINATES (ANGSTROEM)" in line:
            j = i + 1
            while j < len(lines) and not lines[j].strip().startswith("---"):
                j += 1
            j += 1
            elements = []
            coords = []
            while j < len(lines):
                s = lines[j].strip()
                if not s or s.startswith("---"):
                    break
                p = s.split()
                if len(p) >= 4:
                    elements.append(norm_symbol(p[0]))
                    coords.append([float(p[1]), float(p[2]), float(p[3])])
                j += 1
            if elements:
                return elements, numpy.array(coords, dtype=float)
    raise ValueError(f"no Cartesian coordinates found in {path}")


def read_geometry_file(path):
    """Read a geometry in any format supported by the KST48 main program.

    Supported: .xyz (last frame), Gaussian .log/.out (last orientation),
    Gaussian .gjf, and ORCA .out/.log (CARTESIAN COORDINATES block).
    """
    import kst48

    low = path.lower()
    if low.endswith(".xyz"):
        return read_xyz(path)
    if low.endswith(".gjf"):
        geomArr, elementArr = kst48.readGeomFromGjf(path)
        if not geomArr:
            raise ValueError(f"no geometry found in {path}")
        coords = numpy.array(geomArr, dtype=float).reshape(-1, 3)
        elements = [norm_symbol(e) for e in elementArr]
        return elements, coords
    if low.endswith(".log") or low.endswith(".out"):
        with open(path, errors="replace") as f:
            head = f.read(20000)
        if "CARTESIAN COORDINATES (ANGSTROEM)" in head or "* O   R   C   A *" in head:
            return read_orca_geometry(path)
        geomArr, elementArr = kst48.readGeomFromLog(path)
        if not geomArr:
            raise ValueError(f"no geometry found in {path}")
        coords = numpy.array(geomArr, dtype=float).reshape(-1, 3)
        elements = [norm_symbol(e) for e in elementArr]
        return elements, coords
    raise ValueError(
        f"unsupported geometry format: {path}.  Use .xyz, .log, .gjf or .out.")


def write_xyz_atoms(fh, elements, coords, indent=" "):
    for e, xyz in zip(elements, coords):
        fh.write(f"{indent}{e:<2s} {xyz[0]:16.8f} {xyz[1]:16.8f} {xyz[2]:16.8f}\n")


def read_kst48_input(path):
    """Use the real KST48 input parser so that all keywords stay in sync."""
    import kst48
    # inputParser appends to these globals; reset them for repeated calls.
    kst48.NUM_ATOM = 0
    kst48.GEOM = []
    kst48.LIST_ELEMENT = []
    kst48.CONSTRAINTS = []
    kst48.SCANS = []
    kst48.TAIL1 = ""
    kst48.TAIL2 = ""
    vals = kst48.inputParser(path)
    return {
        "nprocs": vals[0],
        "mem": vals[1],
        "charge": vals[2],
        "charge2": vals[3],
        "mult1": vals[4],
        "mult2": vals[5],
        "method": vals[6],
        "runmode": vals[7],
        "state1": vals[8],
        "state2": vals[9],
        "program": kst48.PROG,
        "td1": kst48.TD1,
        "td2": kst48.TD2,
        "tail1": kst48.TAIL1,
        "tail2": kst48.TAIL2,
        "isoniom": kst48.ISONIOM,
        "num_atom": kst48.NUM_ATOM,
        "geom": numpy.array(kst48.GEOM).reshape(-1),
        "elements": list(kst48.LIST_ELEMENT),
    }


# ---------------------------------------------------------------------------
# Mode 1: write frequency input files
# ---------------------------------------------------------------------------
def _format_mem(mem):
    s = str(mem).strip()
    # Gaussian is case-insensitive but uppercase is conventional.
    return s.upper() if re.search(r"[a-zA-Z]", s) else s


def build_gaussian_freq_header(cfg, mult, chk, td):
    method = cfg["method"].strip()
    td = (td or "").strip()
    route = f"#p {method} {td} freq nosymm guess=read"
    return (
        f"%chk={chk}\n"
        f"%nprocshared={cfg['nprocs']}\n"
        f"%mem={_format_mem(cfg['mem'])}\n"
        f"{route}\n\n"
        f"KST48 MECP frequency job\n\n"
        f"{cfg['charge']} {mult}\n"
    )


def build_orca_freq_header(cfg, mult, gbw, tail):
    method = cfg["method"].strip()
    return (
        f"%pal nprocs {cfg['nprocs']} end\n"
        f"%maxcore {cfg['mem']}\n"
        f"! {method} freq engrad moread\n"
        f"%moinp \"{gbw}\"\n\n"
        f"*xyz {cfg['charge']} {mult}\n"
    )


def make_freq_inputs():
    inp_path = input("KST48 input file [inp]: ").strip() or "inp"
    geom_path = input(
        "Converged CP geometry (.xyz/.log/.gjf/.out) [converged_cp.xyz]: "
    ).strip() or "converged_cp.xyz"
    if not os.path.exists(inp_path):
        raise FileNotFoundError(inp_path)

    cfg = read_kst48_input(inp_path)
    if not os.path.exists(geom_path):
        print(f"\nError: {geom_path} not found.  Please give the converged MECP "
              "geometry (.xyz/.log/.gjf/.out); the geometry inside the KST48 "
              "input is not used because it is usually not converged.")
        return
    try:
        elements, coords = read_geometry_file(geom_path)
    except Exception as exc:
        print(f"\nError while reading the geometry: {exc}")
        return

    if cfg["num_atom"] and len(elements) != cfg["num_atom"]:
        raise ValueError(
            f"{geom_path} contains {len(elements)} atoms, but {inp_path} "
            f"contains {cfg['num_atom']} atoms")
    if cfg["isoniom"]:
        raise NotImplementedError(
            "ONIOM frequency input generation is not supported yet. "
            "Please add the layer information and connectivity manually.")

    prog = cfg["program"]
    if prog == "gaussian":
        td1 = cfg["td1"]
        td2 = cfg["td2"]
        for state, mult, td, chk in (
                ("A", cfg["mult1"], td1, "a.chk"),
                ("B", cfg["mult2"], td2, "b.chk")):
            name = f"freq_{state}.gjf"
            with open(name, "w") as f:
                f.write(build_gaussian_freq_header(cfg, mult, chk, td))
                write_xyz_atoms(f, elements, coords)
                f.write("\n")
                tail = cfg["tail1"] if state == "A" else cfg["tail2"]
                if tail.strip():
                    f.write(tail)
                    if not tail.endswith("\n"):
                        f.write("\n")
            print(f"Wrote {name}")
        if not os.path.exists("a.chk") or not os.path.exists("b.chk"):
            print("Warning: a.chk and/or b.chk not found in the current directory.")
            print("         The generated jobs use guess=read; copy the converged "
                  "Gaussian checkpoints here before running them.")
        print("After both frequency jobs finish, convert the frequency checkpoints:")
        print("  formchk a.chk freq_A.fchk")
        print("  formchk b.chk freq_B.fchk")
        print("Pass freq_A.fchk and freq_B.fchk to mode 2 (not old a.fchk/b.fchk).")
    elif prog == "orca":
        for state, mult, gbw in (
                ("A", cfg["mult1"], "a.gbw"),
                ("B", cfg["mult2"], "b.gbw")):
            name = f"freq_{state}.inp"
            with open(name, "w") as f:
                f.write(build_orca_freq_header(cfg, mult, gbw, None))
                write_xyz_atoms(f, elements, coords)
                f.write("*\n")
                tail = cfg["tail1"] if state == "A" else cfg["tail2"]
                if tail.strip():
                    f.write(tail)
                    if not tail.endswith("\n"):
                        f.write("\n")
            print(f"Wrote {name}")
        if not os.path.exists("a.gbw") or not os.path.exists("b.gbw"):
            print("Warning: a.gbw and/or b.gbw not found in the current directory.")
            print("         The generated jobs use moread; copy the converged "
                  "ORCA gbw files here before running them.")
    else:
        raise NotImplementedError(f"Frequency input generation for {prog} is not supported.")

    print("\nOnly input files were written. No calculation was executed.")
    print("Run them with the same program and keywords as the MECP calculation.")


# ---------------------------------------------------------------------------
# Reading frequency data
# ---------------------------------------------------------------------------
def _read_fchk_array(lines, label):
    """Read a Fortran namelist-style array from a formatted checkpoint file."""
    for i, line in enumerate(lines):
        if line.strip().startswith(label):
            values = []
            for j in range(i + 1, len(lines)):
                s = lines[j].strip()
                if not s:
                    break
                parts = s.split()
                ok = all(re.match(r"^[+-]?(\d+\.?\d*|\.\d+)([EeDd][+-]?\d+)?$", p)
                         for p in parts)
                if not ok:
                    break
                values.extend(float(p.replace("D", "E").replace("d", "e"))
                              for p in parts)
            return values
    raise KeyError(f"field {label!r} not found")


def _read_fchk_scalar(lines, label):
    for line in lines:
        if line.strip().startswith(label):
            parts = line.split()
            for p in reversed(parts):
                try:
                    return float(p.replace("D", "E"))
                except ValueError:
                    continue
    raise KeyError(f"field {label!r} not found")


def _read_fchk_string(lines, label):
    """Read a one-line character field (e.g. the Route line) from an fchk."""
    for i, line in enumerate(lines):
        if line.strip().startswith(label):
            if i + 1 < len(lines):
                return lines[i + 1].strip()
            return ""
    return ""


def read_fchk(path):
    with open(path) as f:
        lines = f.read().splitlines()
    n = int(re.search(r"Number of atoms\s+I\s+(\d+)",
                      "\n".join(lines)).group(1))
    numbers = [int(x) for x in _read_fchk_array(lines, "Atomic numbers")]
    elements = [SYMBOL_BY_Z.get(z, str(z)) for z in numbers]
    coords_bohr = _read_fchk_array(lines, "Current cartesian coordinates")
    try:
        gradient = _read_fchk_array(lines, "Cartesian Gradient")
    except KeyError:
        raise ValueError(
            f"{path} does not contain 'Cartesian Gradient'.  This is not a "
            "frequency/single-point fchk suitable for MECP post-processing.") from None
    try:
        masses = _read_fchk_array(lines, "Vib-AtMass")
    except KeyError:
        # Some fchk files have no vibrational mass block (e.g. a non-freq
        # checkpoint); use standard masses as a fallback.
        masses = [mass_of(e) for e in elements]
    # Packed lower triangle -> full symmetric matrix.
    try:
        packed = _read_fchk_array(lines, "Cartesian Force Constants")
    except KeyError:
        raise ValueError(
            f"{path} does not contain 'Cartesian Force Constants'.  This is "
            "not a frequency fchk.  Run a frequency job for this state and use "
            "formchk on its checkpoint before post-processing.") from None
    hessian = numpy.zeros((3 * n, 3 * n))
    k = 0
    for i in range(3 * n):
        for j in range(i + 1):
            hessian[i, j] = packed[k]
            hessian[j, i] = packed[k]
            k += 1
    try:
        scf_energy = _read_fchk_scalar(lines, "SCF Energy")
    except KeyError:
        scf_energy = None
    try:
        energy = _read_fchk_scalar(lines, "Total Energy")
    except KeyError:
        energy = scf_energy if scf_energy is not None else 0.0
    if scf_energy is None:
        scf_energy = energy
    try:
        charge = int(round(_read_fchk_scalar(lines, "Charge")))
    except KeyError:
        charge = None
    try:
        mult = int(round(_read_fchk_scalar(lines, "Multiplicity")))
    except KeyError:
        mult = None
    route = _read_fchk_string(lines, "Route")
    return {
        "program": "gaussian",
        "path": path,
        "elements": elements,
        "numbers": numbers,
        "masses": masses,
        "geom": numpy.array(coords_bohr).reshape(-1, 3) * BOHR_TO_ANG,
        "gradient": numpy.array(gradient),
        "hessian": hessian,
        "energy": energy,
        "scf_energy": scf_energy,
        "charge": charge,
        "mult": mult,
        "route": route,
        "version": "",
    }


def read_gaussian_log(path):
    with open(path) as f:
        lines = f.read().splitlines()

    def last_orientation():
        geom = None
        numbers = None
        for i, line in enumerate(lines):
            if "Standard orientation:" in line or "Input orientation:" in line:
                j = i + 1
                while j < len(lines) and not lines[j].startswith(" ----"):
                    j += 1
                j += 1
                # Skip the column headers and the second dashed separator.
                while j < len(lines):
                    s = lines[j].strip()
                    if re.match(r"^\d+\s+\d+\s+\d+", s):
                        break
                    if s.startswith("---"):
                        j += 1
                        continue
                    if not s:
                        break
                    j += 1
                this_geom = []
                this_numbers = []
                while j < len(lines):
                    s = lines[j].strip()
                    if not s or s.startswith("---"):
                        break
                    p = s.split()
                    if len(p) >= 6 and p[0].isdigit():
                        this_numbers.append(int(p[1]))
                        this_geom.append([float(p[3]), float(p[4]), float(p[5])])
                    j += 1
                if this_geom:
                    geom = this_geom
                    numbers = this_numbers
        return geom, numbers

    geom, numbers = last_orientation()
    if geom is None:
        raise ValueError(f"no orientation block found in {path}")

    # Gradient from the last Forces block (Gaussian prints forces = -gradient).
    gradient = None
    for i, line in enumerate(lines):
        if "Forces (Hartrees/Bohr)" in line:
            grad = []
            j = i + 1
            while j < len(lines):
                s = lines[j].strip()
                if "Cartesian Forces" in s:
                    break
                p = s.split()
                if len(p) >= 5 and p[0].isdigit() and p[1].isdigit():
                    grad.extend([-float(p[2]), -float(p[3]), -float(p[4])])
                j += 1
            if grad:
                gradient = grad

    # Hessian from the printed Cartesian force constants.
    hessian = None
    for i, line in enumerate(lines):
        if "Force constants in Cartesian coordinates" in line:
            hessian = parse_gaussian_hessian(lines, i + 1)
            break

    masses = []
    for line in lines:
        m = re.search(r"Atom\s+\d+\s+has atomic number\s+\d+\s+and mass\s+([0-9.]+)", line)
        if m:
            masses.append(float(m.group(1)))
    if len(masses) != len(geom):
        masses = [mass_of(SYMBOL_BY_Z.get(z, "C")) for z in numbers]

    scf_energy = None
    td_energy = None
    for line in lines:
        m = re.search(r"E\(TD-HF/TD-DFT\)\s*=\s*(-?[0-9.]+)", line)
        if m:
            td_energy = float(m.group(1))
        m = re.search(r"SCF Done:\s+E\([^)]+\)\s*=\s*(-?[0-9.]+)", line)
        if m:
            scf_energy = float(m.group(1))
    if td_energy is not None:
        energy = td_energy
    elif scf_energy is not None:
        energy = scf_energy
    else:
        energy = 0.0
    if scf_energy is None:
        scf_energy = energy

    route = ""
    charge = None
    mult = None
    for line in lines:
        s = line.strip()
        if not route and s.startswith("#") and len(s) > 1:
            route = s
        m = re.search(r"Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", line)
        if m:
            charge = int(m.group(1))
            mult = int(m.group(2))

    return {
        "program": "gaussian",
        "path": path,
        "elements": [SYMBOL_BY_Z.get(z, str(z)) for z in numbers],
        "numbers": numbers,
        "masses": masses,
        "geom": numpy.array(geom, dtype=float),
        "gradient": numpy.array(gradient if gradient is not None else []),
        "hessian": hessian,
        "energy": energy,
        "scf_energy": scf_energy,
        "charge": charge,
        "mult": mult,
        "route": route,
        "version": "",
    }


def parse_gaussian_hessian(lines, start):
    """Parse the 'Force constants in Cartesian coordinates' table."""
    data = {}
    block_cols = []
    last_row = None
    j = start
    while j < len(lines):
        line = lines[j]
        s = line.strip()
        if not s:
            j += 1
            continue
        if s.startswith("Leave Link") or s.startswith("Optimization") or s.startswith("FormGI"):
            break
        parts = s.split()
        # Header line: only integers, no decimal point.
        if all(p.isdigit() for p in parts):
            block_cols = [int(p) - 1 for p in parts]
            last_row = None
            j += 1
            continue
        if not block_cols:
            j += 1
            continue
        # Data line: row index followed by values.  Continuation lines have no
        # row index and are appended to the current row.
        if parts[0].isdigit() and not any(c in parts[0] for c in ".DEde"):
            last_row = int(parts[0]) - 1
            vals = parts[1:]
            col_start = 0
        else:
            vals = parts
            col_start = None
        if last_row is None:
            j += 1
            continue
        if col_start is None:
            # continuation: fill the next unused column of this row
            used = [c for (r, c) in data if r == last_row]
            col_start = (max(used) + 1) if used else 0
        for k, val in enumerate(vals):
            if col_start + k >= len(block_cols):
                break
            try:
                v = float(val.replace("D", "E").replace("d", "e"))
            except ValueError:
                break
            data[(last_row, block_cols[col_start + k])] = v
        j += 1
    if not data:
        raise ValueError("empty Gaussian force-constant table")
    n = max(max(r, c) for r, c in data) + 1
    hessian = numpy.zeros((n, n))
    for (r, c), v in data.items():
        hessian[r, c] = v
        hessian[c, r] = v
    return hessian


def _parse_orca_hessian(lines, start):
    # $hessian block: a header line of column indices, then rows of values.
    n = int(lines[start].strip())
    hessian = numpy.zeros((n, n))
    block_cols = []
    j = start + 1
    while j < len(lines):
        s = lines[j].strip()
        if not s or s.startswith("$"):
            break
        parts = s.split()
        if all(p.isdigit() for p in parts):
            block_cols = [int(p) for p in parts]
            j += 1
            continue
        if parts and parts[0].isdigit() and not block_cols:
            # first block header may be missing
            block_cols = list(range(len(parts) - 1))
        if parts and parts[0].isdigit():
            row = int(parts[0])
            vals = parts[1:]
            for k, val in enumerate(vals):
                if k < len(block_cols):
                    hessian[row, block_cols[k]] = float(val.replace("D", "E"))
        j += 1
    hessian = 0.5 * (hessian + hessian.T)
    return hessian


def parse_orca_out(path):
    with open(path) as f:
        lines = f.read().splitlines()
    geom = None
    elements = None
    numbers = None
    for i, line in enumerate(lines):
        if "CARTESIAN COORDINATES (ANGSTROEM)" in line:
            j = i + 1
            while j < len(lines) and not lines[j].strip().startswith("---"):
                j += 1
            j += 1
            this_geom = []
            this_elements = []
            this_numbers = []
            while j < len(lines):
                s = lines[j].strip()
                if not s or s.startswith("---"):
                    break
                p = s.split()
                if len(p) >= 4:
                    e = norm_symbol(p[0])
                    this_elements.append(e)
                    this_numbers.append(number_of(e))
                    this_geom.append([float(p[1]), float(p[2]), float(p[3])])
                j += 1
            if this_geom:
                geom = this_geom
                elements = this_elements
                numbers = this_numbers
    if geom is None:
        raise ValueError(f"no Cartesian coordinates found in {path}")

    energy = 0.0
    for line in lines:
        m = re.search(r"FINAL SINGLE POINT ENERGY\s+(-?[0-9.]+)", line)
        if m:
            energy = float(m.group(1))

    gradient = None
    for i, line in enumerate(lines):
        if "CARTESIAN GRADIENT" in line and "---" not in line:
            grad = []
            j = i + 1
            while j < len(lines):
                s = lines[j].strip()
                if not s:
                    j += 1
                    continue
                if s.startswith("---") or "Difference to" in s:
                    if grad:
                        break
                    j += 1
                    continue
                m = re.match(
                    r"^\s*(\d+)\s+[A-Za-z]+\s*:\s*"
                    r"(-?[0-9.EeDd+-]+)\s+(-?[0-9.EeDd+-]+)\s+(-?[0-9.EeDd+-]+)", lines[j])
                if m:
                    grad.extend([float(m.group(2)), float(m.group(3)), float(m.group(4))])
                elif grad:
                    break
                j += 1
            if grad:
                gradient = grad
    if gradient is None:
        # Fall back to the companion .engrad file.
        engrad = os.path.splitext(path)[0] + ".engrad"
        if os.path.exists(engrad):
            gradient = read_orca_engrad_gradient(engrad)
    if gradient is None:
        raise ValueError(
            f"no Cartesian gradient found in {path}.  Run the ORCA frequency "
            "job with the 'engrad' keyword (KST48 writes it automatically in "
            "mode 1), or provide the corresponding .engrad file.")

    charge = 0
    mult = 1
    for line in lines:
        m = re.search(r"Total Charge\s+Charge\s+\.\.\.\s+(-?\d+)", line)
        if m:
            charge = int(m.group(1))
        m = re.search(r"Multiplicity\s+Mult\s+\.\.\.\s+(\d+)", line)
        if m:
            mult = int(m.group(1))

    route = ""
    version = ""
    for line in lines:
        s = line.strip()
        m = re.match(r"^\|\s*\d+>\s*!\s*(.+)$", s)
        if m and not route:
            route = m.group(1).strip()
        m = re.search(r"Program Version\s+(\S+)", s)
        if m:
            version = m.group(1)
    return {
        "program": "orca",
        "path": path,
        "elements": elements,
        "numbers": numbers,
        "masses": None,
        "geom": numpy.array(geom, dtype=float),
        "gradient": numpy.array(gradient),
        "hessian": None,
        "energy": energy,
        "scf_energy": energy,
        "charge": charge,
        "mult": mult,
        "route": route,
        "version": version,
    }


def read_orca_engrad_gradient(path):
    with open(path) as f:
        lines = f.read().splitlines()
    grad = []
    in_grad = False
    for line in lines:
        s = line.strip()
        if "current gradient" in s.lower():
            in_grad = True
            continue
        if in_grad:
            if s.startswith("#"):
                break
            try:
                grad.append(float(s))
            except ValueError:
                continue
    if not grad:
        raise ValueError(f"no gradient found in {path}")
    return grad


def parse_orca_hess(path):
    with open(path) as f:
        lines = f.read().splitlines()
    hessian = None
    masses = None
    elements = None
    for i, line in enumerate(lines):
        s = line.strip()
        if s == "$hessian":
            hessian = _parse_orca_hessian(lines, i + 1)
        elif s == "$atoms":
            n = int(lines[i + 1].strip())
            masses = []
            elements = []
            for j in range(i + 2, i + 2 + n):
                p = lines[j].split()
                elements.append(norm_symbol(p[0]))
                masses.append(float(p[1]))
    if hessian is None:
        raise ValueError(f"no $hessian block found in {path}")
    return hessian, masses, elements


def _norm_route(route):
    s = (route or "").strip().lower()
    s = re.sub(r"^#p?\s*", "", s)
    return re.sub(r"\s+", " ", s)


def _routes_compatible(r1, r2):
    # An fchk Route field can be truncated after ~50 characters, so compare
    # the common prefix rather than requiring identical strings.
    a = _norm_route(r1)
    b = _norm_route(r2)
    if not a or not b:
        return True
    return a.startswith(b) or b.startswith(a)


def _compare_fchk_and_log(fchk, log):
    issues = []
    if (len(fchk["elements"]) != len(log["elements"]) or
            any(a.upper() != b.upper()
                for a, b in zip(fchk["elements"], log["elements"]))):
        issues.append("different atoms")
        return issues
    geom_f = numpy.asarray(fchk["geom"], dtype=float)
    geom_l = numpy.asarray(log["geom"], dtype=float)
    if geom_f.shape != geom_l.shape:
        issues.append("different geometry dimensions")
    else:
        rmsd = math.sqrt(float(numpy.mean(numpy.sum(
            (geom_f - geom_l) ** 2, axis=1))))
        if rmsd > 0.02:
            issues.append(f"geometry RMSD {rmsd:.4f} Angstrom")
    e_f = fchk.get("energy", 0.0)
    e_l = log.get("energy", 0.0)
    if e_f and e_l and abs(e_f - e_l) > 2e-5:
        issues.append(f"electronic energy fchk {e_f:.10f} vs log {e_l:.10f}")
    s_f = fchk.get("scf_energy")
    s_l = log.get("scf_energy")
    if s_f is not None and s_l is not None and abs(s_f - s_l) > 2e-5:
        issues.append(f"SCF energy fchk {s_f:.10f} vs log {s_l:.10f}")
    if not _routes_compatible(fchk.get("route", ""), log.get("route", "")):
        issues.append(f"route fchk {fchk.get('route', '')!r} vs "
                      f"log {log.get('route', '')!r}")
    return issues


def _gaussian_log_candidates(path, role=None):
    base = os.path.abspath(path)
    dirn = os.path.dirname(base)
    stem = os.path.splitext(os.path.basename(base))[0]
    names = []
    for ext in (".log", ".out"):
        names.append(stem + ext)
    if role:
        r = str(role).upper()
        for ext in (".log", ".out"):
            names.append(f"freq_{r}{ext}")
    result = []
    for name in names:
        cand = os.path.join(dirn, name)
        if os.path.exists(cand) and cand not in result:
            result.append(cand)
    return result


def load_frequency_data(path, role=None):
    low = path.lower()
    if low.endswith(".fchk"):
        data = read_fchk(path)
        # Companion Gaussian log gives the exact TD-DFT energy, SCF energy,
        # route and charge/multiplicity.  Also look for the conventional
        # freq_A.log/freq_B.log names when the fchk was called a.fchk/b.fchk.
        mismatch = None
        matched = False
        for cand in _gaussian_log_candidates(path, role):
            try:
                logdata = read_gaussian_log(cand)
            except Exception:
                continue
            issues = _compare_fchk_and_log(data, logdata)
            if issues:
                if mismatch is None:
                    mismatch = (cand, issues)
                continue
            if logdata["energy"]:
                data["energy"] = logdata["energy"]
            if logdata.get("scf_energy") is not None:
                data["scf_energy"] = logdata["scf_energy"]
            if logdata["route"]:
                data["route"] = logdata["route"]
            if data.get("charge") is None and logdata.get("charge") is not None:
                data["charge"] = logdata["charge"]
            if data.get("mult") is None and logdata.get("mult") is not None:
                data["mult"] = logdata["mult"]
            matched = True
            break
        if not matched and mismatch is not None:
            cand, issues = mismatch
            raise ValueError(
                f"{path} does not match the companion Gaussian log {cand}: "
                + "; ".join(issues)
                + ".  The fchk is probably from a different calculation.  "
                  "Generate it from the checkpoint written by the frequency "
                  "job (e.g. formchk a.chk freq_A.fchk) and pass "
                  "freq_A.fchk/freq_B.fchk to mode 2.")
        return data
    if low.endswith(".hess"):
        out_path = os.path.splitext(path)[0] + ".out"
        if not os.path.exists(out_path):
            raise FileNotFoundError(
                f"{out_path} is required for geometry, energy and gradient")
        data = parse_orca_out(out_path)
        hessian, masses, elements = parse_orca_hess(path)
        data["hessian"] = hessian
        if masses:
            data["masses"] = masses
            data["elements"] = elements
            data["numbers"] = [number_of(e) for e in elements]
        return data
    if low.endswith(".out"):
        data = parse_orca_out(path)
        hess_path = os.path.splitext(path)[0] + ".hess"
        if not os.path.exists(hess_path):
            raise FileNotFoundError(
                f"{hess_path} is required for the ORCA Cartesian Hessian")
        hessian, masses, elements = parse_orca_hess(hess_path)
        data["hessian"] = hessian
        if masses:
            data["masses"] = masses
        return data
    if low.endswith(".log"):
        return read_gaussian_log(path)
    raise ValueError(f"unsupported frequency file type: {path}")


# ---------------------------------------------------------------------------
# Effective MECP Hessian and normal modes
# ---------------------------------------------------------------------------
def _is_linear(geom, masses):
    if len(geom) <= 2:
        return True
    com = numpy.average(geom, axis=0, weights=masses)
    r = geom - com
    # Inertia tensor
    inertia = numpy.zeros((3, 3))
    for m, xyz in zip(masses, r):
        x, y, z = xyz
        inertia += m * numpy.array([
            [y * y + z * z, -x * y, -x * z],
            [-x * y, x * x + z * z, -y * z],
            [-x * z, -y * z, x * x + y * y],
        ])
    eig = numpy.linalg.eigvalsh(inertia)
    return eig[0] < 1e-6 * max(eig[-1], 1.0)


def _rigid_vectors(geom, masses):
    """Return the mass-weighted translation/rotation vectors and linear flag."""
    n = len(masses)
    com = numpy.average(geom, axis=0, weights=masses)
    r = geom - com
    linear = _is_linear(geom, masses)
    if n == 1:
        nrigid = 3
    elif linear:
        nrigid = 5
    else:
        nrigid = 6
    D = numpy.zeros((3 * n, nrigid))
    for i, m in enumerate(masses):
        sm = math.sqrt(m)
        for k in range(3):
            D[3 * i + k, k] = sm
    if n > 1:
        if linear:
            axis = r[-1] - r[0]
            axis = axis / numpy.linalg.norm(axis)
            trial = numpy.array([1.0, 0.0, 0.0])
            if abs(numpy.dot(trial, axis)) > 0.9:
                trial = numpy.array([0.0, 1.0, 0.0])
            e1 = numpy.cross(axis, trial)
            e1 /= numpy.linalg.norm(e1)
            e2 = numpy.cross(axis, e1)
            rot_axes = [e1, e2]
        else:
            rot_axes = [numpy.array([1.0, 0.0, 0.0]),
                        numpy.array([0.0, 1.0, 0.0]),
                        numpy.array([0.0, 0.0, 1.0])]
        for k, e in enumerate(rot_axes):
            start = 3 + k
            for i, m in enumerate(masses):
                sm = math.sqrt(m)
                u = numpy.cross(e, r[i])
                D[3 * i:3 * i + 3, start] = sm * u
    return D, linear


def _projector_from_vectors(D):
    """Orthogonal projector onto the orthogonal complement of span(D)."""
    U, s, Vt = numpy.linalg.svd(D, full_matrices=False)
    keep = s > 1e-8 * max(s[0], 1.0) if len(s) else []
    Q = U[:, keep]
    return numpy.eye(D.shape[0]) - Q @ Q.T, Q.shape[1]


def _rigid_projection(geom, masses):
    D, linear = _rigid_vectors(geom, masses)
    P, _ = _projector_from_vectors(D)
    return P


def build_effective_hessian(dataA, dataB):
    g1 = numpy.asarray(dataA["gradient"], dtype=float).reshape(-1)
    g2 = numpy.asarray(dataB["gradient"], dtype=float).reshape(-1)
    n = len(dataA["masses"])
    if len(g1) != 3 * n or len(g2) != 3 * n:
        raise ValueError("gradient dimension does not match the number of atoms")
    norm1 = numpy.linalg.norm(g1)
    norm2 = numpy.linalg.norm(g2)
    diff = g1 - g2
    normdiff = numpy.linalg.norm(diff)
    if norm1 == 0 or norm2 == 0 or normdiff == 0:
        raise ValueError("zero gradient; the geometry is not an MECP")
    cosine = float(numpy.dot(g1, g2) / (norm1 * norm2))
    print(f"Cosine between the two gradients: {cosine:.8f}")
    if abs(abs(cosine) - 1.0) > 0.05:
        print("Warning: g1 and g2 are not collinear; this may not be a true MECP.")
    lam = norm1 / normdiff
    print(f"Effective Hessian mixing factor lambda = {lam:.6f}")
    H = (1.0 - lam) * numpy.asarray(dataA["hessian"], dtype=float) \
        + lam * numpy.asarray(dataB["hessian"], dtype=float)
    H = 0.5 * (H + H.T)

    masses = numpy.asarray(dataA["masses"], dtype=float)
    msqrt = numpy.repeat(numpy.sqrt(masses), 3)
    Hmw = H / numpy.outer(msqrt, msqrt)

    # Mass-weighted crossing direction: q = M^(1/2) x.
    v = numpy.repeat(numpy.sqrt(masses), 3) * (diff / normdiff)
    v = v / numpy.linalg.norm(v)

    geom = 0.5 * (numpy.asarray(dataA["geom"], dtype=float)
                  + numpy.asarray(dataB["geom"], dtype=float))
    Drigid, linear = _rigid_vectors(geom, masses)
    # Project the crossing direction and the rigid modes out simultaneously.
    # Sequential projectors do not commute and can leave a spurious non-zero
    # mode when the crossing direction is not exactly orthogonal to the rigid
    # subspace.
    D = numpy.column_stack([Drigid, v])
    P, rankD = _projector_from_vectors(D)
    Hmw = P @ Hmw @ P
    Hmw = 0.5 * (Hmw + Hmw.T)

    eigval, eigvec = numpy.linalg.eigh(Hmw)
    freqs = numpy.sign(eigval) * numpy.sqrt(numpy.abs(eigval)) * FREQ_FACTOR
    order = numpy.argsort(freqs)
    freqs = freqs[order]
    eigvec = eigvec[:, order]
    eigval = eigval[order]
    print("All projected frequencies (cm**-1):")
    print("  " + " ".join(f"{f:10.4f}" for f in freqs))

    nzero = int(rankD)
    absfreq = numpy.abs(freqs)
    zero_indices = numpy.argsort(absfreq)[:nzero]
    zero_indices = set(int(i) for i in zero_indices)
    kept = [i for i in range(3 * n) if i not in zero_indices]
    print(f"Dropped {nzero} projected zero modes:")
    print("  " + " ".join(f"{freqs[i]:10.4f}" for i in sorted(zero_indices)))
    dropped_large = [freqs[i] for i in sorted(zero_indices) if abs(freqs[i]) > 10]
    if dropped_large:
        print("Warning: some dropped modes have |frequency| > 10 cm^-1; "
              "please check whether the geometry is a well-converged MECP.")

    cart_modes = []
    mw_modes = []
    red_masses = []
    frc_consts = []
    for idx in kept:
        L = eigvec[:, idx]
        u = L / numpy.repeat(numpy.sqrt(masses), 3)
        norm = numpy.linalg.norm(u)
        if norm == 0:
            u = L
            norm = numpy.linalg.norm(u)
        u = u / norm
        mu = 1.0 / numpy.sum(L * L / numpy.repeat(masses, 3))
        cart_modes.append(u.reshape(n, 3))
        mw_modes.append(L)
        red_masses.append(mu)
        frc_consts.append(K_FORCE * mu * freqs[idx] * abs(freqs[idx]))
    return {
        "program": dataA["program"],
        "elements": dataA["elements"],
        "numbers": dataA["numbers"],
        "masses": list(masses),
        "geom": geom,
        "freqs": [float(freqs[i]) for i in kept],
        "modes": cart_modes,
        "mw_modes": mw_modes,
        "red_masses": red_masses,
        "frc_consts": frc_consts,
        "energy": dataA["energy"],
        "scf_energy": dataA.get("scf_energy", dataA["energy"]),
        "charge": dataA["charge"] if dataA["charge"] is not None else 0,
        "mult": dataA["mult"] if dataA["mult"] is not None else 1,
        "route": dataA["route"],
        "linear": linear,
        "nzero": nzero,
    }


# ---------------------------------------------------------------------------
# Thermochemistry (RRHO, symmetry number 1)
# ---------------------------------------------------------------------------
def _inertia(geom, masses):
    com = numpy.average(geom, axis=0, weights=masses)
    r = geom - com
    inertia = numpy.zeros((3, 3))
    for m, xyz in zip(masses, r):
        x, y, z = xyz
        inertia += m * numpy.array([
            [y * y + z * z, -x * y, -x * z],
            [-x * y, x * x + z * z, -y * z],
            [-x * z, -y * z, x * x + y * y],
        ])
    return inertia


def compute_thermo(result, temperature=298.15, pressure=ATM_PA):
    geom = numpy.asarray(result["geom"], dtype=float)
    masses = numpy.asarray(result["masses"], dtype=float)
    freqs = numpy.asarray([f for f in result["freqs"] if abs(f) > 0.0], dtype=float)
    n = len(masses)
    total_mass_amu = float(numpy.sum(masses))
    total_mass_kg = total_mass_amu * AMU_KG
    T = temperature
    kT = KB_J * T
    beta = 1.0 / kT

    # Vibrational terms: use |nu| for imaginary modes but warn.
    x = H_J_S * C_CM_S * numpy.abs(freqs) * beta
    xc = numpy.minimum(x, 700.0)  # avoid overflow for absurd/non-MECP modes
    zpe = 0.5 * numpy.sum(H_J_S * C_CM_S * numpy.abs(freqs))
    if len(xc):
        u_vib = numpy.sum(H_J_S * C_CM_S * numpy.abs(freqs) / numpy.expm1(xc))
        s_vib = R_J_MOL_K * numpy.sum(xc / numpy.expm1(xc)
                                     - numpy.log1p(-numpy.exp(-xc)))
        cv_vib = R_J_MOL_K * numpy.sum(
            xc * xc * numpy.exp(xc) / numpy.expm1(xc) ** 2)
    else:
        u_vib = s_vib = cv_vib = 0.0

    # Translation
    volume = kT / pressure
    q_trans = (2.0 * math.pi * total_mass_kg * kT / H_J_S ** 2) ** 1.5 * volume
    # volume = kT / pressure is the volume per particle, so q_trans already
    # contains the 1/N_A factor of the Sackur-Tetrode formula.  Do not divide
    # by N_A again here.
    s_trans = R_J_MOL_K * (math.log(q_trans) + 2.5)
    u_trans = 1.5 * R_J_MOL_K * T
    cv_trans = 1.5 * R_J_MOL_K

    # Rotation
    inertia = _inertia(geom, masses)
    inertia_eig_amu_A2 = numpy.linalg.eigvalsh(inertia)
    inertia_kg = inertia * AMU_KG * 1e-20  # amu*A^2 -> kg*m^2
    eig = numpy.linalg.eigvalsh(inertia_kg)
    eig = numpy.maximum(eig, 1e-50)
    linear = result.get("linear", False)
    sigma = 1.0  # no point-group detection; conservative default
    if linear:
        I = eig[-1]
        q_rot = (1.0 / sigma) * (8.0 * math.pi ** 2 * I * kT / H_J_S ** 2)
        s_rot = R_J_MOL_K * (math.log(q_rot) + 1.0)
        u_rot = R_J_MOL_K * T
        cv_rot = R_J_MOL_K
    else:
        q_rot = (math.sqrt(math.pi) / sigma) * \
            (8.0 * math.pi ** 2 * kT / H_J_S ** 2) ** 1.5 * \
            math.sqrt(eig[0] * eig[1] * eig[2])
        s_rot = R_J_MOL_K * (math.log(q_rot) + 1.5)
        u_rot = 1.5 * R_J_MOL_K * T
        cv_rot = 1.5 * R_J_MOL_K

    s_total = s_vib + s_trans + s_rot
    u_total = u_vib + u_trans + u_rot
    zpe_h = zpe / HARTREE_J
    u_vib_h = u_vib / HARTREE_J
    u_trans_h = u_trans / (NA * HARTREE_J)
    u_rot_h = u_rot / (NA * HARTREE_J)
    thermo_energy = zpe_h + u_vib_h + u_trans_h + u_rot_h
    thermo_enthalpy = thermo_energy + R_J_MOL_K * T / (NA * HARTREE_J)
    thermo_gibbs = thermo_enthalpy - T * s_total / (NA * HARTREE_J)
    # Rotational constants in GHz for display
    rot_ghz = []
    for I in eig[::-1]:
        rot_ghz.append(H_J_S / (8.0 * math.pi ** 2 * I) / 1e9)
    return {
        "temperature": T,
        "total_mass_amu": total_mass_amu,
        "zpe": zpe_h,
        "u_vib": u_vib_h,
        "u_trans": u_trans_h,
        "u_rot": u_rot_h,
        "s_vib": s_vib,
        "s_trans": s_trans,
        "s_rot": s_rot,
        "s_total": s_total,
        "cv_vib": cv_vib,
        "cv_trans": cv_trans,
        "cv_rot": cv_rot,
        "thermal_energy": thermo_energy,
        "thermal_enthalpy": thermo_enthalpy,
        "thermal_gibbs": thermo_gibbs,
        "rot_ghz": rot_ghz,
        "inertia_amu_A2": numpy.diag(inertia),
        "inertia_eig_amu_A2": inertia_eig_amu_A2,
        "linear": linear,
    }


# ---------------------------------------------------------------------------
# Gaussian output writer
# ---------------------------------------------------------------------------
def _gaussian_thermo_lines(result, thermo):
    e = result["energy"]
    lines = []
    lines.append(" -------------------")
    lines.append(" - Thermochemistry -")
    lines.append(" -------------------")
    lines.append(f" Temperature   {thermo['temperature']:.3f} Kelvin.  "
                 f"Pressure   1.00000 Atm.")
    for i, (z, m) in enumerate(zip(result["numbers"], result["masses"]), start=1):
        lines.append(f" Atom     {i} has atomic number {z:3d} and mass  {m:11.5f}")
    lines.append(f" Molecular mass: {thermo['total_mass_amu']:12.5f} amu.")
    lines.append(" Principal axes and moments of inertia in atomic units:")
    lines.append("                           1         2         3")
    inert = thermo["inertia_eig_amu_A2"]
    lines.append(f"     Eigenvalues --  {inert[0]:12.5f} {inert[1]:10.5f} {inert[2]:10.5f}")
    lines.append(" This molecule is an asymmetric top.")
    lines.append(" Rotational symmetry number  1.")
    lines.append(f" Rotational constants (GHZ): "
                 f"{thermo['rot_ghz'][0]:12.5f} {thermo['rot_ghz'][1]:12.5f} "
                 f"{thermo['rot_ghz'][2]:12.5f}")
    lines.append(f" Zero-point vibrational energy      {thermo['zpe'] * HARTREE_J * NA / 1000.0:10.1f} (KJoules/Mol)")
    lines.append(f"                                   {thermo['zpe'] * HARTREE_J * NA / 4184.0:10.5f} (Kcal/Mol)")
    lines.append("")
    lines.append(f" Zero-point correction=                           "
                 f"{thermo['zpe']:12.6f} (Hartree/Particle)")
    lines.append(f" Thermal correction to Energy=                    "
                 f"{thermo['thermal_energy']:12.6f}")
    lines.append(f" Thermal correction to Enthalpy=                  "
                 f"{thermo['thermal_enthalpy']:12.6f}")
    lines.append(f" Thermal correction to Gibbs Free Energy=         "
                 f"{thermo['thermal_gibbs']:12.6f}")
    lines.append(f" Sum of electronic and zero-point Energies=       "
                 f"{e + thermo['zpe']:16.6f}")
    lines.append(f" Sum of electronic and thermal Energies=          "
                 f"{e + thermo['thermal_energy']:16.6f}")
    lines.append(f" Sum of electronic and thermal Enthalpies=        "
                 f"{e + thermo['thermal_enthalpy']:16.6f}")
    lines.append(f" Sum of electronic and thermal Free Energies=     "
                 f"{e + thermo['thermal_gibbs']:16.6f}")
    lines.append("")
    return lines


def _gaussian_freq_batch(freqs, modes, red_masses, frc_consts, start_index):
    lines = []
    header = ["", "", " Frequencies --   ", " Red. masses --   ",
              " Frc consts  --   ", " IR Inten    --   ", "  Atom  AN      "]
    for i in range(len(freqs)):
        header[0] += "                      " + str(start_index + i + 1)
        header[1] += "                      A"
        header[2] += f"{freqs[i]:9.4f}              "
        header[3] += f"{red_masses[i]:9.4f}              "
        header[4] += f"{frc_consts[i]:9.4f}              "
        header[5] += "   0.0000              "
        header[6] += "X      Y      Z        "
    lines.extend(header)
    natoms = len(modes[0])
    for n in range(natoms):
        row = f"{n + 1:6d}   1  "
        for i in range(len(freqs)):
            row += f"{modes[i][n][0]:7.2f}{modes[i][n][1]:7.2f}{modes[i][n][2]:7.2f}  "
        lines.append(row)
    lines.append("")
    return lines


def write_gaussian_output(path, result):
    thermo = compute_thermo(result)
    lines = []
    lines.append(" Entering Gaussian System, Link 0=g16")
    lines.append(" Initial command:")
    lines.append(" /home/kst48/g16/l1.exe \"/tmp/Gau-kst48.inp\" -scrdir=\"/tmp/\"")
    lines.append(" Entering Link 1 = /home/kst48/g16/l1.exe PID=     1.")
    lines.append("")
    lines.append(" This file was generated by kst48_freq.py (Python 3)")
    lines.append(" Copyright (c) 1988-2019, Gaussian, Inc.  All Rights Reserved.")
    lines.append(" KST48 effective-Hessian frequency analysis for an MECP")
    lines.append("")
    lines.append(" ******************************************")
    lines.append(" Gaussian 16:  ES64L-G16RevC.01 24-Jan-2017")
    lines.append(" Gaussian 16, Revision C.01, 1-Jan-2026")
    lines.append("                 1-Jan-2026")
    lines.append(" ******************************************")
    lines.append("")
    lines.append(f"%nprocshared=1")
    lines.append(f"%mem=1GB")
    route = result.get("route") or "freq"
    route = re.sub(r"^#+\s*", "", route.strip())
    route = re.sub(r"\bforce\b", "", route, flags=re.I)
    route = re.sub(r"\bguess\s*=\s*\S+", "", route, flags=re.I)
    route = re.sub(r"\bnosymm\b", "", route, flags=re.I)
    if "freq" not in route.lower():
        route += " freq"
    route = re.sub(r"\s+", " ", route).strip()
    lines.append(" ----------------------------------------------------------------------")
    lines.append(f" #p {route}")
    lines.append(" ----------------------------------------------------------------------")
    lines.append(" 1/38=1,158=3,167=1,172=1/1;")
    lines.append(" 2/12=2,17=6,18=5,40=1/2;")
    lines.append(" 3/5=7,11=2,16=1,17=8,25=1,27=10,30=1,70=32201,72=2,74=-58,75=-4,116=1,158=3/1,2,3;")
    lines.append(" 4/60=-1/1;")
    lines.append(" 5/5=2,7=64,8=3,13=1,38=5,53=2,87=10/2,8;")
    lines.append(" 6/7=2,8=2,9=2,10=2,28=1,87=10/1;")
    lines.append(" 99/5=1,9=1/99;")
    lines.append(" ----------")
    lines.append(" Title Card")
    lines.append(" ----------")
    lines.append(" Symbolic Z-matrix:")
    lines.append(f" Charge = {result['charge']:3d} Multiplicity = {result['mult']:3d}")
    for e, xyz in zip(result["elements"], result["geom"]):
        lines.append(f" {e:<2s} {xyz[0]:14.8f} {xyz[1]:14.8f} {xyz[2]:14.8f}")
    lines.append("")
    lines.append("                         Standard orientation:                         ")
    lines.append(" ---------------------------------------------------------------------")
    lines.append(" Center     Atomic      Atomic             Coordinates (Angstroms)")
    lines.append(" Number     Number       Type             X           Y           Z")
    lines.append(" ---------------------------------------------------------------------")
    for i, (z, xyz) in enumerate(zip(result["numbers"], result["geom"]), start=1):
        lines.append(f" {i:6d}{z:11d}{0:12d}{xyz[0]:16.6f}{xyz[1]:12.6f}{xyz[2]:12.6f}")
    lines.append(" ---------------------------------------------------------------------")
    lines.append("")
    # SCF Done is the ground-state SCF energy, while the thermochemistry uses
    # the target-state electronic energy (E(TD-HF/TD-DFT) for a TD-DFT job),
    # matching Gaussian's own frequency output.
    scf_label = "UKS" if result["mult"] > 1 else "RKS"
    scf_energy = result.get("scf_energy", result["energy"])
    lines.append(f" SCF Done:  E({scf_label}) =  {scf_energy:.10f}     A.U. after    1 cycles")
    if "td" in route.lower():
        lines.append(f" Total Energy, E(TD-HF/TD-DFT) =  {result['energy']:.10f}")
    lines.append("")
    lines.append(" Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering")
    lines.append(" activities (A**4/AMU), depolarization ratios for plane and unpolarized")
    lines.append(" incident light, reduced masses (AMU), force constants (mDyne/A),")
    lines.append(" and normal coordinates:")
    for start in range(0, len(result["freqs"]), 3):
        end = min(start + 3, len(result["freqs"]))
        lines.extend(_gaussian_freq_batch(
            result["freqs"][start:end],
            result["modes"][start:end],
            result["red_masses"][start:end],
            result["frc_consts"][start:end],
            start))
    lines.extend(_gaussian_thermo_lines(result, thermo))
    lines.append(" Normal termination of Gaussian 16 at Sun Jan  1 00:00:00 2026.")
    lines.append("")
    text = "\n".join(lines) + "\n"
    with open(path, "w") as f:
        f.write(text)
    return text


# ---------------------------------------------------------------------------
# ORCA output writer
# ---------------------------------------------------------------------------
def _orca_thermo_lines(result, thermo):
    e = result["energy"]
    lines = []
    lines.append("--------------------------")
    lines.append("THERMOCHEMISTRY AT 298.15K")
    lines.append("--------------------------")
    lines.append("")
    lines.append(f"Temperature         ...   {thermo['temperature']:7.2f} K")
    lines.append("Pressure            ...     1.00 atm")
    lines.append(f"Total Mass          ...  {thermo['total_mass_amu']:8.2f} AMU")
    lines.append("")
    lines.append(f"Electronic energy                ...  {e:18.8f} Eh")
    lines.append(f"Zero point energy                ...  {thermo['zpe']:18.8f} Eh")
    lines.append(f"Total thermal energy             ...  {e + thermo['thermal_energy']:18.8f} Eh")
    lines.append(f"Total Enthalpy                   ...  {e + thermo['thermal_enthalpy']:18.8f} Eh")
    lines.append(f"Final Gibbs free energy          ...  {e + thermo['thermal_gibbs']:18.8f} Eh")
    lines.append("")
    return lines


def _orca_normal_mode_lines(result, nzero):
    n = len(result["masses"])
    nmodes = 3 * n
    # ORCA stores one row per Cartesian component, one column per mode.
    all_L = numpy.zeros((nmodes, nmodes))
    for j, L in enumerate(result["mw_modes"]):
        all_L[:, nzero + j] = L
    lines = []
    for start in range(0, nmodes, 6):
        end = min(start + 6, nmodes)
        lines.append("".join(f"{i:11d}" for i in range(start, end)))
        for comp in range(nmodes):
            row = f"{comp:6d}"
            for i in range(start, end):
                row += f"{all_L[comp, i]:11.6f}"
            lines.append(row)
        lines.append("")
    return lines


def write_orca_output(path, result):
    thermo = compute_thermo(result)
    n = len(result["masses"])
    lines = []
    lines.append("* O   R   C   A *")
    lines.append("Program Version 6.0.0")
    lines.append("")
    lines.append("----------------")
    lines.append("CARTESIAN COORDINATES (ANGSTROEM)")
    lines.append("---------------------------------")
    for e, xyz in zip(result["elements"], result["geom"]):
        lines.append(f" {e:<2s} {xyz[0]:16.8f} {xyz[1]:16.8f} {xyz[2]:16.8f}")
    lines.append("")
    lines.append("----------------------------")
    lines.append("CARTESIAN COORDINATES (A.U.)")
    lines.append("----------------------------")
    lines.append("NO LB      ZA    FRAG     MASS         X           Y           Z")
    for i, (e, z, m, xyz) in enumerate(zip(
            result["elements"], result["numbers"], result["masses"], result["geom"])):
        lines.append(f"{i:<2d} {e:<2s}{z:9.4f}{0:5d}{m:11.3f}"
                     f"{xyz[0] * ANG_TO_BOHR:13.6f}{xyz[1] * ANG_TO_BOHR:12.6f}"
                     f"{xyz[2] * ANG_TO_BOHR:12.6f}")
    lines.append("")
    lines.append(f"Number of atoms                         ...{len(result['masses']):8d}")
    lines.append(f"Total Charge           Charge          .... {result['charge']:5d}")
    lines.append(f"Multiplicity           Mult            .... {result['mult']:5d}")
    lines.append("")
    lines.append(f"FINAL SINGLE POINT ENERGY       {result['energy']:.12f}")
    lines.append("")
    lines.append("-----------------------")
    lines.append("VIBRATIONAL FREQUENCIES")
    lines.append("-----------------------")
    lines.append("")
    lines.append("Scaling factor for frequencies =  1.000000000  (already applied!)")
    lines.append("")
    # nzero zero modes first, then the retained vibrational modes.
    for i in range(result["nzero"]):
        lines.append(f"{i:6d}:   {0.0:8.2f} cm**-1")
    for j, f in enumerate(result["freqs"]):
        lines.append(f"{result['nzero'] + j:6d}:   {f:8.2f} cm**-1")
    lines.append("")
    lines.append("")
    lines.append("------------")
    lines.append("NORMAL MODES")
    lines.append("------------")
    lines.append("")
    lines.append("These modes are the Cartesian displacements weighted by the diagonal matrix")
    lines.append("M(i,i)=1/sqrt(m[i]) where m[i] is the mass of the displaced atom")
    lines.append("Thus, these vectors are normalized but *not* orthogonal")
    lines.append("")
    lines.extend(_orca_normal_mode_lines(result, result["nzero"]))
    lines.extend(_orca_thermo_lines(result, thermo))
    lines.append("                             ****ORCA TERMINATED NORMALLY****")
    lines.append("")
    text = "\n".join(lines) + "\n"
    with open(path, "w") as f:
        f.write(text)
    return text


# ---------------------------------------------------------------------------
# Mode 2: post-processing
# ---------------------------------------------------------------------------
def check_consistency(dataA, dataB):
    if len(dataA["elements"]) != len(dataB["elements"]):
        raise ValueError("state A and B have different numbers of atoms")
    for a, b in zip(dataA["elements"], dataB["elements"]):
        if a.upper() != b.upper():
            raise ValueError(f"element mismatch: {a} vs {b}")
    n = len(dataA["elements"])
    for data in (dataA, dataB):
        if data["masses"] is None:
            data["masses"] = [mass_of(e) for e in data["elements"]]
        if data["numbers"] is None:
            data["numbers"] = [number_of(e) for e in data["elements"]]
    rmsd = math.sqrt(numpy.mean(numpy.sum(
        (numpy.asarray(dataA["geom"]) - numpy.asarray(dataB["geom"])) ** 2, axis=1)))
    print(f"RMSD between the A and B geometries: {rmsd:.6f} Angstrom")
    if rmsd > 0.1:
        print("Warning: the two frequency calculations are not at the same geometry.")
    return rmsd


def post_process():
    pathA = input("Frequency output for state A (.fchk/.log/.out/.hess): ").strip()
    pathB = input("Frequency output for state B (.fchk/.log/.out/.hess): ").strip()
    if not pathA or not pathB:
        raise ValueError("two frequency files are required")
    try:
        dataA = load_frequency_data(pathA, role="A")
        dataB = load_frequency_data(pathB, role="B")
    except Exception as exc:
        print(f"\nError while reading the frequency files: {exc}")
        return
    if dataA["program"] != dataB["program"]:
        raise ValueError("state A and B must come from the same program")
    if dataA["hessian"] is None or dataB["hessian"] is None:
        raise ValueError("could not read the Cartesian Hessian from both files")
    check_consistency(dataA, dataB)
    result = build_effective_hessian(dataA, dataB)

    if result["program"] == "gaussian":
        write_gaussian_output("kst48_freq.log", result)
        # Also keep the historical .out name; the content is a Gaussian log.
        with open("kst48_freq.log") as f:
            text = f.read()
        with open("kst48_freq.out", "w") as f:
            f.write(text)
        print("Wrote kst48_freq.log and kst48_freq.out (Gaussian format)")
    elif result["program"] == "orca":
        write_orca_output("kst48_freq.out", result)
        print("Wrote kst48_freq.out (ORCA format)")
    else:
        raise ValueError(f"unknown program: {result['program']}")
    print(f"Number of vibrational modes written: {len(result['freqs'])}")
    print("You can now run Shermo/GoodVibes (Gaussian) or Shermo (ORCA).")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------
def main():
    print("****KST48 Frequency Module****")
    print("1 = make frequency input files (freq_A/freq_B)")
    print("2 = post-process frequency outputs (effective MECP Hessian)")
    if len(sys.argv) > 1 and sys.argv[1] in ("1", "2"):
        choice = sys.argv[1]
    else:
        choice = input("Your choice [1/2]: ").strip()
    if choice == "1":
        make_freq_inputs()
    elif choice == "2":
        post_process()
    else:
        raise ValueError("please choose 1 or 2")


if __name__ == "__main__":
    main()
