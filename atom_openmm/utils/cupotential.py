"""Helpers for optional NVIDIA cuPotential (nv_openmm_plugin) integration.

Supported configuration keywords (all optional):
- USE_CUPOTENTIAL (bool, default True): enable cuPotential on CUDA when installed.
- CUPOTENTIAL_METHOD (str, default None -> 'Prolate'): 'Prolate' or 'PME'.
- CUPOTENTIAL_BOX_SAFETY_FACTOR (float, default None): cell-grid headroom factor
  (defaults to DefaultNPTBoxSafety inside ATMForce and AutoBoxSafety otherwise).
- CUPOTENTIAL_ATM_CAP_MODE (str, default 'both'): capping mode for NonbondedForce
  inside ATMForce ('both', 'lj', or 'none').
- CUPOTENTIAL_CAP_LJ_FACTOR (float, default 0.63): dimensionless join factor c_LJ
  for the C1-capped 12-6 LJ core at r0 = max(c_LJ * sigma, 1e-4 nm).
- CUPOTENTIAL_CAP_COULOMB_RADIUS (float, default 0.08): join radius r_q (nm) for
  the C1-capped uniform-sphere Coulomb core (used when cap mode is 'both').

Capped pair potential forms (r0 = max(c_LJ * sigma, 1e-4 nm), s6 = c_LJ^-6, s12 = s6^2):
- LJ:      4*eps*((sigma/r)^12 - (sigma/r)^6)                                    for r >= r0
           4*eps*(s12 - s6) + 12*eps*(2*s12 - s6)*(1 - (r/r0)^2)                 for r <  r0
- Coulomb: k_e*q1*q2 / r                                                         for r >= r_q
           k_e*q1*q2 / r_q * (1.5 - 0.5*(r/r_q)^2)                               for r <  r_q
"""

import math
import os
import numpy as np
import openmm as mm
from openmm import unit


# cuPotential currently supports only OpenMM's default Ewald error tolerance.
CUPO_EWALD_TOLERANCE = 5e-4
# Periodic COM motion removal frequency recommended by cuPotential's
# LangevinMiddleIntegrator when replacing stock CMMotionRemover.
CUPO_DEFAULT_COM_FREQUENCY = 100
# Coulomb constant k_e = 1/(4*pi*eps0) in kJ*nm/(mol*e^2), matching
# nv_openmm_plugin.CoulombRadialKernel() default coupling.
CUPO_ONE_4PI_EPS0 = 138.93545764498
# Default C1-capped pair potential parameters used for NonbondedForce inside
# ATMForce to prevent libcupo's int32 direct-space overflow/wrap on overlapping
# alchemical states and r -> 0 Coulomb collapse on zero-LJ hydrogens.
CUPO_DEFAULT_ATM_CAP_MODE = "both"
CUPO_DEFAULT_CAP_LJ_FACTOR = 0.63
CUPO_DEFAULT_CAP_COULOMB_RADIUS = 0.08


def parse_bool_keyword(value, default=True):
    """Interpret a config keyword (bool, int, or yes/no/true/false string)."""
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return bool(value)
    if isinstance(value, str):
        normalized = value.strip().lower()
        if normalized in ("yes", "true", "1", "on"):
            return True
        if normalized in ("no", "false", "0", "off"):
            return False
    return default


def load_cupotential(logger=None):
    """Return the nv_openmm_plugin module if installed and loadable, else None."""
    try:
        import nv_openmm_plugin as nv
        # nv_openmm_plugin defers native library load failures until attribute access.
        _ = nv.NonbondedForce
        return nv
    except Exception as exc:
        if logger is not None:
            logger.debug("cuPotential (nv_openmm_plugin) is not available: %s", exc)
        return None


def is_cupotential_enabled(keywords, platform_name=None):
    """Return True if cuPotential should be attempted for the given config and platform."""
    if not parse_bool_keyword(keywords.get("USE_CUPOTENTIAL"), default=True):
        return False
    effective_platform = (
        platform_name if platform_name is not None else keywords.get("OPENMM_PLATFORM")
    )
    if effective_platform is not None and str(effective_platform).upper() != "CUDA":
        return False
    return True


def _scalar_in_unit(value, target_unit):
    if unit.is_quantity(value):
        return float(value.value_in_unit(target_unit))
    return float(value)


def _is_valid_fp32_positive(value):
    if not math.isfinite(value) or value <= 0.0:
        return False
    value32 = float(np.float32(value))
    return math.isfinite(value32) and value32 > 0.0


def _is_valid_switching_interval(switching_distance, cutoff_distance):
    if not (
        math.isfinite(switching_distance)
        and math.isfinite(cutoff_distance)
        and 0.0 <= switching_distance < cutoff_distance
    ):
        return False
    start32 = float(np.float32(switching_distance))
    cutoff32 = float(np.float32(cutoff_distance))
    if not (math.isfinite(start32) and math.isfinite(cutoff32) and start32 < cutoff32):
        return False
    inv_span = float(np.float32(1.0) / np.float32(cutoff32 - start32))
    return math.isfinite(inv_span)


def is_nonbonded_compatible(force):
    """Check whether a stock openmm.NonbondedForce can be converted to cuPotential."""
    if not isinstance(force, mm.NonbondedForce):
        return False, "force is not an openmm.NonbondedForce"

    method = force.getNonbondedMethod()
    if method not in (mm.NonbondedForce.PME, mm.NonbondedForce.LJPME):
        return False, f"nonbonded method {method} is not PME or LJPME"

    cutoff = _scalar_in_unit(force.getCutoffDistance(), unit.nanometer)
    if not _is_valid_fp32_positive(cutoff):
        return False, f"cutoff distance {cutoff} nm is not positive and finite in FP32"

    ewald_tol = float(force.getEwaldErrorTolerance())
    if ewald_tol != CUPO_EWALD_TOLERANCE:
        return (
            False,
            f"Ewald error tolerance {ewald_tol} is not supported (cuPotential requires {CUPO_EWALD_TOLERANCE})",
        )

    derived_alpha = (1.0 / cutoff) * math.sqrt(-math.log(2.0 * CUPO_EWALD_TOLERANCE))
    alpha, nx, ny, nz = force.getPMEParameters()
    alpha_val = _scalar_in_unit(alpha, unit.nanometer**-1)
    if nx != 0 or ny != 0 or nz != 0:
        return False, f"explicit PME mesh ({nx}, {ny}, {nz}) is not supported"
    if alpha_val != 0.0 and (
        not math.isfinite(alpha_val)
        or abs(alpha_val - derived_alpha) > 1e-9 * derived_alpha
    ):
        return False, f"pinned PME alpha ({alpha_val} nm^-1) does not match cuPotential default"

    if method == mm.NonbondedForce.LJPME:
        lj_alpha, lj_nx, lj_ny, lj_nz = force.getLJPMEParameters()
        lj_alpha_val = _scalar_in_unit(lj_alpha, unit.nanometer**-1)
        if lj_nx != 0 or lj_ny != 0 or lj_nz != 0:
            return False, f"explicit LJPME mesh ({lj_nx}, {lj_ny}, {lj_nz}) is not supported"
        if not math.isfinite(lj_alpha_val) or (
            lj_alpha_val != 0.0
            and abs(lj_alpha_val - derived_alpha) > 1e-9 * derived_alpha
        ):
            return False, f"pinned LJPME alpha ({lj_alpha_val} nm^-1) is not supported"
        if force.getUseSwitchingFunction():
            return False, "LJPME with switching function is not supported by cuPotential"

    if force.getUseSwitchingFunction():
        sw = _scalar_in_unit(force.getSwitchingDistance(), unit.nanometer)
        if not _is_valid_switching_interval(sw, cutoff):
            return False, f"invalid switching interval [{sw}, {cutoff}) nm"
        if force.getUseDispersionCorrection() and sw <= 0.0:
            return False, "switched LJ dispersion correction requires switchingDistance > 0"

    if hasattr(force, "getIncludeDirectSpace") and not force.getIncludeDirectSpace():
        return False, "direct space is disabled"

    if (
        hasattr(force, "getReciprocalSpaceForceGroup")
        and force.getReciprocalSpaceForceGroup() != -1
    ):
        return False, "separate reciprocal-space force group is not supported"

    return True, ""


def is_custom_nonbonded_compatible(force):
    """Check whether a stock openmm.CustomNonbondedForce can be converted to cuPotential."""
    if not isinstance(force, mm.CustomNonbondedForce):
        return False, "force is not an openmm.CustomNonbondedForce"

    if force.getNonbondedMethod() != mm.CustomNonbondedForce.CutoffPeriodic:
        return False, "CustomNonbondedForce must use CutoffPeriodic"

    cutoff = _scalar_in_unit(force.getCutoffDistance(), unit.nanometer)
    if not _is_valid_fp32_positive(cutoff):
        return False, f"cutoff distance {cutoff} nm is not positive and finite in FP32"

    if force.getNumInteractionGroups() > 0:
        return False, "interaction groups are not supported by cuPotential"

    if force.getNumTabulatedFunctions() > 0:
        return False, "tabulated functions are not supported by cuPotential"

    if hasattr(force, "getNumComputedValues") and force.getNumComputedValues() > 0:
        return False, "computed values are not supported by cuPotential"

    if force.getNumEnergyParameterDerivatives() > 0:
        return False, "energy parameter derivatives are not supported by cuPotential"

    if force.getUseSwitchingFunction():
        sw = _scalar_in_unit(force.getSwitchingDistance(), unit.nanometer)
        if not _is_valid_switching_interval(sw, cutoff):
            return False, f"invalid switching interval [{sw}, {cutoff}) nm"

    return True, ""


def _differs_relatively(value, reference):
    if math.isinf(value) and math.isinf(reference):
        return False
    if math.isinf(value) or math.isinf(reference) or reference == 0.0:
        return True
    return abs(value - reference) / abs(reference) > 1e-8


def is_langevin_integrator_compatible(system):
    """Check whether system constraints are supported by cuPotential's LangevinMiddleIntegrator.

    cuPotential implements SETTLE (rigid 3-site water triangles) and SHAKE
    (star clusters of 1 central atom and 1..3 equal-mass, equal-length outer atoms).
    Coupled constraints that require CCMA are rejected at Context creation.
    """
    num_atoms = system.getNumParticles()
    num_constraints = system.getNumConstraints()
    if num_atoms <= 0 or num_constraints <= 0:
        return True, ""

    masses = [
        _scalar_in_unit(system.getParticleMass(i), unit.dalton)
        for i in range(num_atoms)
    ]

    edges = []
    for i in range(num_constraints):
        p1, p2, dist = system.getConstraintParameters(i)
        if masses[p1] == 0.0 and masses[p2] == 0.0:
            continue
        edges.append((p1, p2, _scalar_in_unit(dist, unit.nanometer)))

    if not edges:
        return True, ""

    degree = [0] * num_atoms
    edges_of_atom = [[] for _ in range(num_atoms)]
    for k, (a, b, _) in enumerate(edges):
        degree[a] += 1
        degree[b] += 1
        edges_of_atom[a].append(k)
        edges_of_atom[b].append(k)

    taken = [False] * num_atoms

    def other_end(edge_idx, atom):
        a, b, _ = edges[edge_idx]
        return b if a == atom else a

    # Step 1: rigid triangles (SETTLE)
    for p in range(num_atoms):
        if degree[p] != 2:
            continue
        e1, e2 = edges_of_atom[p]
        q = other_end(e1, p)
        r = other_end(e2, p)
        length_pq = edges[e1][2]
        length_pr = edges[e2][2]
        if q == r or q == p or r == p or q < p or r < p:
            continue
        if degree[q] != 2 or degree[r] != 2:
            continue
        edge_qr = -1
        for e in edges_of_atom[q]:
            if e != e1 and other_end(e, q) == r:
                edge_qr = e
                break
        if edge_qr < 0:
            continue
        if q > r:
            q, r = r, q
            length_pq, length_pr = length_pr, length_pq
        f_pq = float(np.float32(length_pq))
        f_pr = float(np.float32(length_pr))
        f_qr = float(np.float32(edges[edge_qr][2]))
        if f_pq == f_pr or f_pq == f_qr or f_pr == f_qr:
            taken[p] = taken[q] = taken[r] = True

    # Step 2: star clusters (SHAKE)
    stars = {}
    spoiled = [False] * num_atoms

    def abandon_star(central):
        stars[central]["usable"] = False
        pending = [central]
        while pending:
            key = pending.pop()
            star = stars[key]
            spoiled[key] = True
            for atom in star["outer"]:
                spoiled[atom] = True
            for atom in star["outer"]:
                other = stars.get(atom)
                if other is not None and other["usable"]:
                    other["usable"] = False
                    pending.append(atom)

    for a, b, length in edges:
        if taken[a]:
            continue
        if degree[a] > 1:
            central, outer = a, b
        elif degree[b] > 1:
            central, outer = b, a
        elif a < b:
            central, outer = a, b
        else:
            central, outer = b, a

        star = stars.get(central)
        if star is None:
            star = {
                "usable": True,
                "outer": [],
                "last_length": 0.0,
                "last_outer_inv_mass": 0.0,
            }
            stars[central] = star

        outer_inv_mass = math.inf if masses[outer] == 0.0 else 1.0 / masses[outer]
        full = len(star["outer"]) >= 3
        mismatch = bool(star["outer"]) and (
            _differs_relatively(length, star["last_length"])
            or _differs_relatively(outer_inv_mass, star["last_outer_inv_mass"])
        )
        if full or mismatch:
            star["usable"] = False
        else:
            star["outer"].append(outer)
            star["last_length"] = length
            star["last_outer_inv_mass"] = outer_inv_mass

        if degree[outer] != 1 or spoiled[a] or spoiled[b]:
            abandon_star(central)
            other_star = stars.get(outer)
            if other_star is not None and other_star["usable"]:
                abandon_star(outer)

    for central, star in stars.items():
        if not star["usable"] or spoiled[central]:
            continue
        if len(star["outer"]) != degree[central]:
            continue
        if any(spoiled[atom] for atom in star["outer"]):
            continue
        taken[central] = True
        for atom in star["outer"]:
            taken[atom] = True

    leftover = sum(1 for a, _, _ in edges if not taken[a])
    if leftover > 0:
        return (
            False,
            f"system has {leftover} constraint(s) requiring CCMA (cuPotential supports only SETTLE and SHAKE)",
        )
    return True, ""


def _resolve_cupo_method(method, nv, logger=None):
    """Return (nv.NonbondedForce.Method, nv.LatticeSumInteraction.Splitting) for method."""
    if method is not None:
        method_str = str(method).strip().lower()
        if method_str == "pme":
            return nv.NonbondedForce.PME, nv.LatticeSumInteraction.Ewald
        if method_str == "prolate":
            return nv.NonbondedForce.Prolate, nv.LatticeSumInteraction.Prolate
        if logger is not None:
            logger.warning(
                "Unrecognized CUPOTENTIAL_METHOD '%s'; using cuPotential default.",
                method,
            )
    return nv.NonbondedForce.Prolate, nv.LatticeSumInteraction.Prolate


def _resolve_box_safety(box_safety_factor, nv, for_atmforce=False):
    if box_safety_factor is not None:
        return float(box_safety_factor)
    if for_atmforce:
        # ATMForce inner contexts do not include the outer barostat, and
        # loadState() may supply periodic box vectors that differ from
        # the system XML defaults. Reserve NPT headroom so the cell grid
        # envelope accommodates box changes.
        return float(nv.NonbondedForce.DefaultNPTBoxSafety)
    return float(nv.NonbondedForce.AutoBoxSafety)


def build_capped_lj_expression(c_lj=CUPO_DEFAULT_CAP_LJ_FACTOR):
    """Build a C1-smooth capped 12-6 Lennard-Jones pair expression.

    - For r >= c_lj * sigma: exact 12-6 LJ.
    - For r <  c_lj * sigma: C1-continuous quadratic core with force -> 0 as r -> 0.
    """
    c_lj = float(c_lj)
    if not (math.isfinite(c_lj) and 0.0 < c_lj < 1.0):
        raise ValueError(f"c_lj must be finite and in (0, 1), got {c_lj}")
    s6 = (1.0 / c_lj) ** 6
    s12 = s6 * s6
    return (
        f"select(step(r - r0), 4*eps*(sr12 - sr6), "
        f"4*eps*({s12:.17g} - {s6:.17g}) + 12*eps*({2.0 * s12 - s6:.17g})*(1 - (r/r0)^2)); "
        f"sr12 = sr6*sr6; "
        f"sr6 = (sig/r_lj)^6; "
        f"r_lj = max(r, r0); "
        f"r0 = max({c_lj:.17g}*sig, 1e-4); "
        f"sig = 0.5*(sigma1 + sigma2); "
        f"eps = sqrt(epsilon1 * epsilon2)"
    )


def build_capped_pair_expressions(
    c_lj=CUPO_DEFAULT_CAP_LJ_FACTOR,
    r_q=CUPO_DEFAULT_CAP_COULOMB_RADIUS,
    use_switching=False,
    switch_distance_nm=0.0,
    cutoff_nm=0.9,
):
    """Build C1-smooth capped full pair expression (Coulomb + LJ) and LJ-only tail expression.

    - For r >= c_lj * sigma: exact 12-6 LJ (with optional OpenMM quintic switch).
    - For r <  c_lj * sigma: C1-continuous quadratic core, force -> 0 at r -> 0.
    - For r >= r_q:          exact k_e * q1 * q2 / r.
    - For r <  r_q:          C1-continuous uniform-sphere core, force -> 0 at r -> 0.
    """
    c_lj = float(c_lj)
    r_q = float(r_q)
    if not (math.isfinite(c_lj) and 0.0 < c_lj < 1.0):
        raise ValueError(f"c_lj must be finite and in (0, 1), got {c_lj}")
    if not (math.isfinite(r_q) and 0.0 < r_q < cutoff_nm):
        raise ValueError(f"r_q must be finite and in (0, cutoff_nm), got {r_q}")

    s6 = (1.0 / c_lj) ** 6
    s12 = s6 * s6

    if use_switching:
        sw_expr = (
            f"sw = select(step(r - {switch_distance_nm:.17g}), "
            f"1 - 6*xsw^5 + 15*xsw^4 - 10*xsw^3, 1); "
            f"xsw = max(0, min(1, (r - {switch_distance_nm:.17g}) / {cutoff_nm - switch_distance_nm:.17g})); "
        )
        lj_term = "sw * u_lj"
    else:
        sw_expr = ""
        lj_term = "u_lj"

    full_expr = (
        f"u_coul + {lj_term}; "
        f"{sw_expr}"
        f"u_coul = {CUPO_ONE_4PI_EPS0:.17g} * q1 * q2 * "
        f"select(step(r - {r_q:.17g}), 1/r_coul, (1.5 - 0.5*(r/{r_q:.17g})^2)/{r_q:.17g}); "
        f"r_coul = max(r, {r_q:.17g}); "
        f"u_lj = select(step(r - r0), 4*eps*(sr12 - sr6), "
        f"4*eps*({s12:.17g} - {s6:.17g}) + 12*eps*({2.0 * s12 - s6:.17g})*(1 - (r/r0)^2)); "
        f"sr12 = sr6*sr6; "
        f"sr6 = (sig/r_lj)^6; "
        f"r_lj = max(r, r0); "
        f"r0 = max({c_lj:.17g}*sig, 1e-4); "
        f"sig = 0.5*(sigma1 + sigma2); "
        f"eps = sqrt(epsilon1 * epsilon2)"
    )

    lj_tail_expr = (
        "4*sqrt(epsilon1*epsilon2)*(sr6*sr6 - sr6); "
        "sr6 = (0.5*(sigma1 + sigma2)/r)^6"
    )
    return full_expr, lj_tail_expr


def _convert_nonbonded_to_ljcap_cupo(
    force, nv, safety, nv_method, c_lj=CUPO_DEFAULT_CAP_LJ_FACTOR
):
    """Convert stock PME/LJPME NonbondedForce to Standard nv.NonbondedForce with
    C1-capped LJ via setCutoffInteraction() (retaining canonical Coulomb and exceptions)."""
    cutoff_nm = _scalar_in_unit(force.getCutoffDistance(), unit.nanometer)
    use_sw = force.getUseSwitchingFunction()
    sw_nm = (
        _scalar_in_unit(force.getSwitchingDistance(), unit.nanometer) if use_sw else 0.0
    )
    is_ljpme = force.getNonbondedMethod() == mm.NonbondedForce.LJPME
    use_disp = force.getUseDispersionCorrection() and not is_ljpme

    lj_cnb = mm.CustomNonbondedForce(build_capped_lj_expression(c_lj=c_lj))
    lj_cnb.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    lj_cnb.setCutoffDistance(cutoff_nm * unit.nanometer)
    lj_cnb.setUseSwitchingFunction(use_sw)
    if use_sw:
        lj_cnb.setSwitchingDistance(sw_nm * unit.nanometer)
    lj_cnb.setUseLongRangeCorrection(False)
    lj_cnb.addPerParticleParameter("sigma")
    lj_cnb.addPerParticleParameter("epsilon")

    for i in range(force.getNumParticles()):
        _, sig, eps = force.getParticleParameters(i)
        lj_cnb.addParticle(
            [
                _scalar_in_unit(sig, unit.nanometer),
                _scalar_in_unit(eps, unit.kilojoule_per_mole),
            ]
        )
    for i in range(force.getNumExceptions()):
        p1, p2, _, _, _ = force.getExceptionParameters(i)
        lj_cnb.addExclusion(p1, p2)

    nv_nb = nv.NonbondedForce(force, safety, nv_method)
    nv_nb.setCutoffInteraction(lj_cnb, preserveDispersionCorrection=use_disp)
    return nv_nb


def _convert_nonbonded_to_capped_cupo(
    force,
    nv,
    safety,
    splitting,
    c_lj=CUPO_DEFAULT_CAP_LJ_FACTOR,
    r_q=CUPO_DEFAULT_CAP_COULOMB_RADIUS,
):
    """Convert stock PME NonbondedForce to C1-capped LJ + Coulomb nv.CustomNonbondedForce
    with LatticeSumInteraction, plus a CustomBondForce for any nonzero 1-4 exceptions."""
    cutoff_nm = _scalar_in_unit(force.getCutoffDistance(), unit.nanometer)
    use_sw = force.getUseSwitchingFunction()
    sw_nm = (
        _scalar_in_unit(force.getSwitchingDistance(), unit.nanometer) if use_sw else 0.0
    )
    use_disp = force.getUseDispersionCorrection()

    full_expr, lj_tail_expr = build_capped_pair_expressions(
        c_lj=c_lj,
        r_q=r_q,
        use_switching=use_sw,
        switch_distance_nm=sw_nm,
        cutoff_nm=cutoff_nm,
    )

    cnb = mm.CustomNonbondedForce(full_expr)
    cnb.setName(force.getName())
    cnb.setForceGroup(force.getForceGroup())
    cnb.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    cnb.setCutoffDistance(cutoff_nm * unit.nanometer)
    # Switching is applied only to LJ inside full_expr so Coulomb is unswitched.
    cnb.setUseSwitchingFunction(False)
    cnb.setUseLongRangeCorrection(False)
    cnb.addPerParticleParameter("q")
    cnb.addPerParticleParameter("sigma")
    cnb.addPerParticleParameter("epsilon")

    lj_tail = None
    if use_disp:
        lj_tail = mm.CustomNonbondedForce(lj_tail_expr)
        lj_tail.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
        lj_tail.setCutoffDistance(cutoff_nm * unit.nanometer)
        lj_tail.setUseSwitchingFunction(use_sw)
        if use_sw:
            lj_tail.setSwitchingDistance(sw_nm * unit.nanometer)
        lj_tail.setUseLongRangeCorrection(True)
        lj_tail.addPerParticleParameter("sigma")
        lj_tail.addPerParticleParameter("epsilon")

    for i in range(force.getNumParticles()):
        q, sig, eps = force.getParticleParameters(i)
        qv = _scalar_in_unit(q, unit.elementary_charge)
        sv = _scalar_in_unit(sig, unit.nanometer)
        ev = _scalar_in_unit(eps, unit.kilojoule_per_mole)
        cnb.addParticle([qv, sv, ev])
        if lj_tail is not None:
            lj_tail.addParticle([sv, ev])

    exc_expr = (
        f"4*epsilon*((sigma/r)^12 - (sigma/r)^6) + "
        f"{CUPO_ONE_4PI_EPS0:.17g}*chargeprod/r"
    )
    exc_force = mm.CustomBondForce(exc_expr)
    exc_force.setName("NonbondedExceptions14")
    exc_force.setForceGroup(force.getForceGroup())
    exc_force.setUsesPeriodicBoundaryConditions(
        force.getExceptionsUsePeriodicBoundaryConditions()
    )
    exc_force.addPerBondParameter("chargeprod")
    exc_force.addPerBondParameter("sigma")
    exc_force.addPerBondParameter("epsilon")

    n_nonzero_exc = 0
    for i in range(force.getNumExceptions()):
        p1, p2, qp, sig, eps = force.getExceptionParameters(i)
        cnb.addExclusion(p1, p2)
        if lj_tail is not None:
            lj_tail.addExclusion(p1, p2)
        qpv = _scalar_in_unit(qp, unit.elementary_charge**2)
        sv = _scalar_in_unit(sig, unit.nanometer)
        ev = _scalar_in_unit(eps, unit.kilojoule_per_mole)
        if abs(qpv) > 1e-12 or abs(ev) > 1e-12:
            exc_force.addBond(p1, p2, [qpv, sv, ev])
            n_nonzero_exc += 1

    nv_cnb = nv.CustomNonbondedForce(cnb, safety)
    nv_cnb.addLatticeSumInteraction(
        nv.LatticeSumInteraction(nv.CoulombRadialKernel(), "q", splitting)
    )
    if lj_tail is not None:
        nv_cnb.addExpressionTailCorrection(lj_tail)

    forces = [nv_cnb]
    if n_nonzero_exc > 0:
        forces.append(exc_force)
    return forces


def convert_nonbonded_force(
    force,
    nv,
    box_safety_factor=None,
    method=None,
    for_atmforce=False,
    logger=None,
):
    """Convert a compatible OpenMM NonbondedForce or CustomNonbondedForce to cuPotential.

    Returns the newly constructed cuPotential force on success, or None if the
    force is incompatible or conversion fails.
    """
    if isinstance(force, mm.NonbondedForce):
        compatible, reason = is_nonbonded_compatible(force)
        if not compatible:
            if logger is not None:
                logger.info(
                    "Force %s is not compatible with cuPotential (%s); keeping OpenMM force.",
                    force.getName(),
                    reason,
                )
            return None

        safety = _resolve_box_safety(box_safety_factor, nv, for_atmforce=for_atmforce)
        nv_method, _ = _resolve_cupo_method(method, nv, logger=logger)
        try:
            if method is not None:
                return nv.NonbondedForce(force, safety, nv_method)
            return nv.NonbondedForce(force, safety)
        except Exception as exc:
            if logger is not None:
                logger.warning(
                    "Could not convert NonbondedForce %s to cuPotential (%s); keeping OpenMM force.",
                    force.getName(),
                    exc,
                )
            return None

    if isinstance(force, mm.CustomNonbondedForce):
        compatible, reason = is_custom_nonbonded_compatible(force)
        if not compatible:
            if logger is not None:
                logger.info(
                    "Force %s is not compatible with cuPotential (%s); keeping OpenMM force.",
                    force.getName(),
                    reason,
                )
            return None

        try:
            if box_safety_factor is not None:
                return nv.CustomNonbondedForce(force, float(box_safety_factor))
            return nv.CustomNonbondedForce(force)
        except Exception as exc:
            if logger is not None:
                logger.warning(
                    "Could not convert CustomNonbondedForce %s to cuPotential (%s); keeping OpenMM force.",
                    force.getName(),
                    exc,
                )
            return None

    return None


def convert_nonbonded_force_for_atm(
    force,
    nv,
    box_safety_factor=None,
    method=None,
    cap_mode=None,
    c_lj=None,
    r_q=None,
    logger=None,
):
    """Convert a compatible nonbonded force to cuPotential for registration in ATMForce.

    Returns a list of forces to add to ATMForce (usually 1, or 2 when nonzero 1-4
    exceptions are separated alongside a capped CustomNonbondedForce), or None if
    incompatible or conversion fails.

    For NonbondedForce, defaults to C1-capped LJ + Coulomb ('both') to prevent
    libcupo's int32 direct-space overflow/wrap on overlapping alchemical states
    and r -> 0 Coulomb collapse on zero-LJ hydrogens. Also sets
    CUPO_COMPACT_AUTOTUNE=0 (when unset) to avoid multi-context autotune hangs
    across ATMForce's two internal CUDA contexts.
    """
    if isinstance(force, mm.NonbondedForce):
        compatible, reason = is_nonbonded_compatible(force)
        if not compatible:
            if logger is not None:
                logger.info(
                    "Force %s is not compatible with cuPotential (%s); keeping OpenMM force.",
                    force.getName(),
                    reason,
                )
            return None

        safety = _resolve_box_safety(box_safety_factor, nv, for_atmforce=True)
        nv_method, splitting = _resolve_cupo_method(method, nv, logger=logger)

        mode_str = (
            CUPO_DEFAULT_ATM_CAP_MODE
            if cap_mode is None
            else str(cap_mode).strip().lower()
        )
        if mode_str not in ("both", "lj", "none"):
            if logger is not None:
                logger.warning(
                    "Unrecognized CUPOTENTIAL_ATM_CAP_MODE '%s'; using '%s'.",
                    cap_mode,
                    CUPO_DEFAULT_ATM_CAP_MODE,
                )
            mode_str = CUPO_DEFAULT_ATM_CAP_MODE

        eff_c_lj = CUPO_DEFAULT_CAP_LJ_FACTOR if c_lj is None else float(c_lj)
        eff_r_q = CUPO_DEFAULT_CAP_COULOMB_RADIUS if r_q is None else float(r_q)

        has_offsets = (
            force.getNumParticleParameterOffsets() > 0
            or force.getNumExceptionParameterOffsets() > 0
        )
        is_ljpme = force.getNonbondedMethod() == mm.NonbondedForce.LJPME
        if mode_str == "both" and is_ljpme:
            if logger is not None:
                logger.info(
                    "Using LJ-only cuPotential capping for LJPME Force %s inside ATMForce.",
                    force.getName(),
                )
            mode_str = "lj"
        elif mode_str == "both" and has_offsets:
            if logger is not None:
                logger.info(
                    "Force %s has parameter offsets; using standard cuPotential conversion inside ATMForce.",
                    force.getName(),
                )
            mode_str = "none"

        try:
            if mode_str == "both":
                forces = _convert_nonbonded_to_capped_cupo(
                    force, nv, safety, splitting, c_lj=eff_c_lj, r_q=eff_r_q
                )
            elif mode_str == "lj":
                forces = [
                    _convert_nonbonded_to_ljcap_cupo(
                        force, nv, safety, nv_method, c_lj=eff_c_lj
                    )
                ]
            else:
                if method is not None:
                    forces = [nv.NonbondedForce(force, safety, nv_method)]
                else:
                    forces = [nv.NonbondedForce(force, safety)]
            os.environ.setdefault("CUPO_COMPACT_AUTOTUNE", "0")
            return forces
        except Exception as exc:
            if logger is not None:
                logger.warning(
                    "Could not convert NonbondedForce %s to cuPotential for ATMForce (%s); keeping OpenMM force.",
                    force.getName(),
                    exc,
                )
            return None

    converted = convert_nonbonded_force(
        force,
        nv,
        box_safety_factor=box_safety_factor,
        method=method,
        for_atmforce=True,
        logger=logger,
    )
    if converted is None:
        return None
    os.environ.setdefault("CUPO_COMPACT_AUTOTUNE", "0")
    return [converted]


def create_langevin_middle_integrator(
    system, temperature, friction_coeff, step_size, nv, logger=None
):
    """Create a cuPotential LangevinMiddleIntegrator if compatible with system.

    Drops any stock CMMotionRemover from system when creating the integrator,
    per cuPotential documentation, and enables cuPotential's built-in periodic
    COM motion removal when an active CMMotionRemover was present.

    Returns the integrator on success, or None if incompatible/failed.
    """
    compatible, reason = is_langevin_integrator_compatible(system)
    if not compatible:
        if logger is not None:
            logger.info(
                "Keeping OpenMM LangevinMiddleIntegrator (%s).",
                reason,
            )
        return None

    cmm_indices = []
    had_active_cmm = False
    for i in range(system.getNumForces()):
        force = system.getForce(i)
        if isinstance(force, mm.CMMotionRemover):
            cmm_indices.append(i)
            if force.getFrequency() > 0:
                had_active_cmm = True

    com_frequency = CUPO_DEFAULT_COM_FREQUENCY if had_active_cmm else 0

    try:
        integrator = nv.LangevinMiddleIntegrator(
            temperature, friction_coeff, step_size, comFrequency=com_frequency
        )
    except Exception as exc:
        if logger is not None:
            logger.warning(
                "Could not create cuPotential LangevinMiddleIntegrator (%s); keeping OpenMM integrator.",
                exc,
            )
        return None

    for i in reversed(cmm_indices):
        system.removeForce(i)
    if cmm_indices and logger is not None:
        logger.info(
            "Removed %d stock CMMotionRemover force(s); cuPotential LangevinMiddleIntegrator comFrequency=%d.",
            len(cmm_indices),
            com_frequency,
        )

    return integrator


def create_monte_carlo_barostat(
    system, pressure, temperature, frequency, nv, logger=None
):
    """Create a cuPotential MonteCarloBarostat if compatible with system, else None."""
    if not system.usesPeriodicBoundaryConditions():
        return None

    for i in range(system.getNumForces()):
        force = system.getForce(i)
        if isinstance(force, mm.MonteCarloBarostat) or type(force).__name__ == "MonteCarloBarostat":
            return None

    try:
        return nv.MonteCarloBarostat(pressure, temperature, int(frequency))
    except Exception as exc:
        if logger is not None:
            logger.warning(
                "Could not create cuPotential MonteCarloBarostat (%s); keeping OpenMM barostat.",
                exc,
            )
        return None

