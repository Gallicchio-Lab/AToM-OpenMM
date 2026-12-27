import logging
import math
import os
import pickle
import shutil

import openmm as mm
from openmm import unit
import pytest
import yaml

from atom_openmm.utils.cupotential import (
    CUPO_DEFAULT_ATM_CAP_MODE,
    CUPO_DEFAULT_CAP_COULOMB_RADIUS,
    CUPO_DEFAULT_CAP_LJ_FACTOR,
    CUPO_DEFAULT_COM_FREQUENCY,
    CUPO_EWALD_TOLERANCE,
    CUPO_ONE_4PI_EPS0,
    build_capped_lj_expression,
    build_capped_pair_expressions,
    convert_nonbonded_force,
    convert_nonbonded_force_for_atm,
    create_langevin_middle_integrator,
    create_monte_carlo_barostat,
    is_cupotential_enabled,
    is_custom_nonbonded_compatible,
    is_langevin_integrator_compatible,
    is_nonbonded_compatible,
    load_cupotential,
)
from atom_openmm.ommsystem import OMMSystemABFE, OMMSystemRBFE
from atom_openmm.abfe_structprep import OMMSystemABFEnoATM
from atom_openmm.rbfe_structprep import OMMSystemRBFEnoATM

CURR_DIR = os.path.dirname(os.path.abspath(__file__))


def _make_pme_force(
    method=mm.NonbondedForce.PME,
    cutoff_nm=0.9,
    ewald_tol=CUPO_EWALD_TOLERANCE,
    use_switching=False,
    switch_nm=0.7,
    use_dispersion=True,
):
    nb = mm.NonbondedForce()
    nb.setNonbondedMethod(method)
    nb.setCutoffDistance(cutoff_nm * unit.nanometer)
    nb.setEwaldErrorTolerance(ewald_tol)
    nb.setUseSwitchingFunction(use_switching)
    if use_switching:
        nb.setSwitchingDistance(switch_nm * unit.nanometer)
    nb.setUseDispersionCorrection(use_dispersion)
    nb.addParticle(0.1, 0.3, 0.5)
    nb.addParticle(-0.1, 0.3, 0.5)
    nb.addException(0, 1, 0.0, 0.1, 0.0)
    return nb


def _make_custom_nonbonded(
    method=mm.CustomNonbondedForce.CutoffPeriodic,
    cutoff_nm=0.9,
    use_switching=False,
    switch_nm=0.7,
):
    cnb = mm.CustomNonbondedForce("4*epsilon*((sigma/r)^12-(sigma/r)^6); sigma=0.5*(s1+s2); epsilon=sqrt(e1*e2)")
    cnb.addPerParticleParameter("s")
    cnb.addPerParticleParameter("e")
    cnb.setNonbondedMethod(method)
    cnb.setCutoffDistance(cutoff_nm * unit.nanometer)
    cnb.setUseSwitchingFunction(use_switching)
    if use_switching:
        cnb.setSwitchingDistance(switch_nm * unit.nanometer)
    cnb.addParticle([0.3, 0.5])
    cnb.addParticle([0.3, 0.5])
    cnb.addExclusion(0, 1)
    return cnb


# ---------------------------------------------------------------------------
# Compatibility predicate tests (no GPU / plugin required)
# ---------------------------------------------------------------------------


def _test_is_cupotential_enabled_gating():
    assert is_cupotential_enabled({}, platform_name="CUDA") is True
    assert is_cupotential_enabled({}, platform_name="cuda") is True
    assert is_cupotential_enabled({}, platform_name="CPU") is False
    assert is_cupotential_enabled({}, platform_name="Reference") is False
    assert is_cupotential_enabled({}, platform_name="OpenCL") is False
    assert is_cupotential_enabled({}, platform_name="HIP") is False
    assert is_cupotential_enabled({"USE_CUPOTENTIAL": False}, platform_name="CUDA") is False
    assert is_cupotential_enabled({"USE_CUPOTENTIAL": "no"}, platform_name="CUDA") is False
    assert is_cupotential_enabled({"USE_CUPOTENTIAL": "yes"}, platform_name="CUDA") is True
    assert is_cupotential_enabled({"OPENMM_PLATFORM": "CPU"}, platform_name=None) is False
    assert is_cupotential_enabled({"OPENMM_PLATFORM": "CUDA"}, platform_name=None) is True
    # Explicit platform_name overrides OPENMM_PLATFORM (e.g. Reference service worker)
    assert is_cupotential_enabled({"OPENMM_PLATFORM": "CUDA"}, platform_name="Reference") is False


def _test_nonbonded_compatibility():
    ok, _ = is_nonbonded_compatible(_make_pme_force())
    assert ok

    ok, _ = is_nonbonded_compatible(_make_pme_force(use_switching=True, switch_nm=0.7))
    assert ok

    ok, _ = is_nonbonded_compatible(
        _make_pme_force(method=mm.NonbondedForce.LJPME, use_switching=False)
    )
    assert ok

    # LJPME + switching is rejected by cuPotential
    ok, _ = is_nonbonded_compatible(
        _make_pme_force(method=mm.NonbondedForce.LJPME, use_switching=True, switch_nm=0.7)
    )
    assert not ok

    # Unsupported nonbonded methods
    for bad_method in (
        mm.NonbondedForce.NoCutoff,
        mm.NonbondedForce.CutoffNonPeriodic,
        mm.NonbondedForce.CutoffPeriodic,
        mm.NonbondedForce.Ewald,
    ):
        ok, _ = is_nonbonded_compatible(_make_pme_force(method=bad_method))
        assert not ok

    # Non-5e-4 Ewald tolerance
    ok, _ = is_nonbonded_compatible(_make_pme_force(ewald_tol=1e-5))
    assert not ok

    # Explicit PME mesh
    nb_mesh = _make_pme_force()
    nb_mesh.setPMEParameters(0.0, 32, 32, 32)
    ok, _ = is_nonbonded_compatible(nb_mesh)
    assert not ok

    # Mismatched pinned alpha vs exact derived alpha
    nb_alpha = _make_pme_force(cutoff_nm=0.9)
    nb_alpha.setPMEParameters(2.0, 0, 0, 0)
    ok, _ = is_nonbonded_compatible(nb_alpha)
    assert not ok

    derived = (1.0 / 0.9) * math.sqrt(-math.log(2.0 * CUPO_EWALD_TOLERANCE))
    nb_alpha.setPMEParameters(derived, 0, 0, 0)
    ok, _ = is_nonbonded_compatible(nb_alpha)
    assert ok

    # Direct space disabled or split reciprocal group
    nb_nodir = _make_pme_force()
    nb_nodir.setIncludeDirectSpace(False)
    ok, _ = is_nonbonded_compatible(nb_nodir)
    assert not ok

    nb_split = _make_pme_force()
    nb_split.setReciprocalSpaceForceGroup(2)
    ok, _ = is_nonbonded_compatible(nb_split)
    assert not ok


def _test_custom_nonbonded_compatibility():
    ok, _ = is_custom_nonbonded_compatible(_make_custom_nonbonded())
    assert ok

    ok, _ = is_custom_nonbonded_compatible(
        _make_custom_nonbonded(use_switching=True, switch_nm=0.7)
    )
    assert ok

    for bad_method in (
        mm.CustomNonbondedForce.NoCutoff,
        mm.CustomNonbondedForce.CutoffNonPeriodic,
    ):
        ok, _ = is_custom_nonbonded_compatible(_make_custom_nonbonded(method=bad_method))
        assert not ok

    # Interaction groups (e.g. AToM's ExclusionForce) are not supported
    cnb_ig = _make_custom_nonbonded()
    cnb_ig.addInteractionGroup([0], [1])
    ok, _ = is_custom_nonbonded_compatible(cnb_ig)
    assert not ok

    # Tabulated functions are not supported
    cnb_tab = _make_custom_nonbonded()
    cnb_tab.addTabulatedFunction("f", mm.Continuous1DFunction([0.0, 1.0], 0.0, 1.0))
    ok, _ = is_custom_nonbonded_compatible(cnb_tab)
    assert not ok

    # Energy parameter derivatives are not supported
    cnb_deriv = _make_custom_nonbonded()
    cnb_deriv.addGlobalParameter("lam", 1.0)
    cnb_deriv.addEnergyParameterDerivative("lam")
    ok, _ = is_custom_nonbonded_compatible(cnb_deriv)
    assert not ok


def _test_langevin_integrator_constraint_compatibility():
    # Unconstrained
    s = mm.System()
    s.addParticle(12.0)
    s.addParticle(1.0)
    assert is_langevin_integrator_compatible(s)[0]

    # SETTLE rigid water + SHAKE CH3 star (3 equal H's)
    s = mm.System()
    # Water (0=O, 1=H, 2=H)
    s.addParticle(16.0)
    s.addParticle(1.008)
    s.addParticle(1.008)
    s.addConstraint(0, 1, 0.09572)
    s.addConstraint(0, 2, 0.09572)
    s.addConstraint(1, 2, 0.15139)
    # CH3 (3=C, 4,5,6=H)
    s.addParticle(12.01)
    for _ in range(3):
        s.addParticle(1.008)
    for h in (4, 5, 6):
        s.addConstraint(3, h, 0.109)
    assert is_langevin_integrator_compatible(s)[0]

    # Coupled chain (requires CCMA)
    s_chain = mm.System()
    for _ in range(3):
        s_chain.addParticle(12.0)
    s_chain.addConstraint(0, 1, 0.15)
    s_chain.addConstraint(1, 2, 0.15)
    s_chain.addParticle(12.0)
    s_chain.addConstraint(2, 3, 0.15)
    assert not is_langevin_integrator_compatible(s_chain)[0]

    # 4-outer-atom star (e.g. NH4+/CH4 -> requires CCMA)
    s_ch4 = mm.System()
    s_ch4.addParticle(12.01)
    for _ in range(4):
        s_ch4.addParticle(1.008)
    for h in (1, 2, 3, 4):
        s_ch4.addConstraint(0, h, 0.109)
    assert not is_langevin_integrator_compatible(s_ch4)[0]

    # Massless-massless constraint is ignored
    s_ml = mm.System()
    s_ml.addParticle(0.0)
    s_ml.addParticle(0.0)
    s_ml.addConstraint(0, 1, 0.1)
    assert is_langevin_integrator_compatible(s_ml)[0]


def _test_real_atom_systems_constraint_compatibility():
    for rel_path in (
        os.path.join("1STP", "1STP_sys.xml"),
        os.path.join("QB_A08_A07_equil", "QB_A08_A07_sys.xml"),
    ):
        with open(os.path.join(CURR_DIR, rel_path)) as fh:
            system = mm.XmlSerializer.deserialize(fh.read())
        ok, reason = is_langevin_integrator_compatible(system)
        assert ok, f"{rel_path} unexpectedly incompatible: {reason}"


def _test_capped_pair_expressions_c1_and_bounded():
    """Verify C1 continuity, exact exterior match, and r -> 0 boundedness on Reference CPU."""
    c_lj = CUPO_DEFAULT_CAP_LJ_FACTOR
    r_q = CUPO_DEFAULT_CAP_COULOMB_RADIUS
    sig = 0.332
    eps = 0.5243
    q1, q2 = 0.5, -0.5
    r0 = c_lj * sig

    full_expr, _ = build_capped_pair_expressions(
        c_lj=c_lj, r_q=r_q, use_switching=False, cutoff_nm=0.9
    )

    def eval_cnb(expr, r_nm, params):
        s = mm.System()
        s.setDefaultPeriodicBoxVectors(
            mm.Vec3(4, 0, 0), mm.Vec3(0, 4, 0), mm.Vec3(0, 0, 4)
        )
        s.addParticle(12.0)
        s.addParticle(16.0)
        cnb = mm.CustomNonbondedForce(expr)
        cnb.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
        cnb.setCutoffDistance(0.9 * unit.nanometer)
        for name in params[0]:
            cnb.addPerParticleParameter(name)
        cnb.addParticle(params[1])
        cnb.addParticle(params[2])
        s.addForce(cnb)
        ctx = mm.Context(
            s, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference")
        )
        ctx.setPositions([mm.Vec3(1.0, 1.0, 1.0), mm.Vec3(1.0 + r_nm, 1.0, 1.0)])
        st = ctx.getState(getEnergy=True, getForces=True)
        e = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        fx = st.getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole / unit.nanometer
        )[1, 0]
        return e, fx

    # Exact match outside both caps (r = 0.35 nm > r0 and > r_q)
    r = 0.35
    e_cap, fx_cap = eval_cnb(full_expr, r, (("q", "sigma", "epsilon"), [q1, sig, eps], [q2, sig, eps]))
    sr6 = (sig / r) ** 6
    e_exact = CUPO_ONE_4PI_EPS0 * q1 * q2 / r + 4.0 * eps * (sr6 * sr6 - sr6)
    fx_exact = CUPO_ONE_4PI_EPS0 * q1 * q2 / (r * r) + 24.0 * eps * (2.0 * sr6 * sr6 - sr6) / r
    assert e_cap == pytest.approx(e_exact, rel=1e-10)
    assert fx_cap == pytest.approx(fx_exact, rel=1e-10)

    # C1 continuity across r = r0 (LJ join) and r = r_q (Coulomb join)
    delta = 1e-6
    for join in (r0, r_q):
        e_lo, fx_lo = eval_cnb(full_expr, join - delta, (("q", "sigma", "epsilon"), [q1, sig, eps], [q2, sig, eps]))
        e_hi, fx_hi = eval_cnb(full_expr, join + delta, (("q", "sigma", "epsilon"), [q1, sig, eps], [q2, sig, eps]))
        # Central-difference slope across the join must match the analytical force
        assert -(e_hi - e_lo) / (2.0 * delta) == pytest.approx(0.5 * (fx_lo + fx_hi), rel=1e-4)
        assert fx_lo == pytest.approx(fx_hi, rel=1e-3)

    # Bounded and finite near r -> 0 (no overflow, force -> 0)
    e_small, fx_small = eval_cnb(full_expr, 1e-4, (("q", "sigma", "epsilon"), [q1, sig, eps], [q2, sig, eps]))
    assert math.isfinite(e_small) and 0.0 < e_small < 1e4
    assert math.isfinite(fx_small) and abs(fx_small) < 20.0

    # Capped LJ-only expression matches exact LJ outside r0 and stays bounded near 0
    lj_expr = build_capped_lj_expression(c_lj=c_lj)
    e_lj_ext, _ = eval_cnb(lj_expr, 0.35, (("sigma", "epsilon"), [sig, eps], [sig, eps]))
    assert e_lj_ext == pytest.approx(4.0 * eps * (sr6 * sr6 - sr6), rel=1e-10)
    e_lj_0, fx_lj_0 = eval_cnb(lj_expr, 1e-4, (("sigma", "epsilon"), [sig, eps], [sig, eps]))
    assert math.isfinite(e_lj_0) and 0.0 < e_lj_0 < 1e4
    assert math.isfinite(fx_lj_0) and abs(fx_lj_0) < 20.0

    # Switching enabled inside full_expr matches quintic switch on LJ only
    full_sw, _ = build_capped_pair_expressions(
        c_lj=c_lj, r_q=r_q, use_switching=True, switch_distance_nm=0.7, cutoff_nm=0.9
    )
    r_sw = 0.8
    e_sw, _ = eval_cnb(full_sw, r_sw, (("q", "sigma", "epsilon"), [q1, sig, eps], [q2, sig, eps]))
    x = (r_sw - 0.7) / (0.9 - 0.7)
    sw = 1.0 - 6.0 * x**5 + 15.0 * x**4 - 10.0 * x**3
    sr6_sw = (sig / r_sw) ** 6
    e_sw_exact = CUPO_ONE_4PI_EPS0 * q1 * q2 / r_sw + sw * 4.0 * eps * (sr6_sw**2 - sr6_sw)
    assert e_sw == pytest.approx(e_sw_exact, rel=1e-10)

    # Parameter validation
    with pytest.raises(ValueError):
        build_capped_lj_expression(c_lj=1.2)
    with pytest.raises(ValueError):
        build_capped_pair_expressions(c_lj=0.63, r_q=1.0, cutoff_nm=0.9)


def _test_convert_nonbonded_force_for_atm_modes_mocked(monkeypatch):
    """Verify ATMForce cuPotential conversion modes and env guard without requiring GPU."""

    class _FakeLatticeSum:
        Ewald = "Ewald"
        Prolate = "Prolate"

        def __init__(self, kernel, weight, splitting):
            self.kernel = kernel
            self.weight = weight
            self.splitting = splitting

    class _FakeNb:
        PME = "PME"
        Prolate = "Prolate"
        AutoBoxSafety = 0.0
        DefaultNPTBoxSafety = 1.15

        def __init__(self, force, safety=0.0, method=None, mode="Standard"):
            self.source = force
            self.safety = safety
            self.method = method
            self.mode = mode
            self.cutoff_interaction = None
            self.preserve_disp = None
            self.lattice_sums = []
            self.tails = []

        def setCutoffInteraction(self, cnb, preserveDispersionCorrection=False):
            self.cutoff_interaction = cnb
            self.preserve_disp = preserveDispersionCorrection

        def addLatticeSumInteraction(self, ls):
            self.lattice_sums.append(ls)

        def addExpressionTailCorrection(self, tail):
            self.tails.append(tail)

    class _FakeNv:
        NonbondedForce = _FakeNb
        LatticeSumInteraction = _FakeLatticeSum

        @staticmethod
        def CoulombRadialKernel():
            return "CoulombKernel"

        @staticmethod
        def CustomNonbondedForce(cnb, safety=0.0):
            return _FakeNb(cnb, safety=safety, mode="Custom")

    monkeypatch.delenv("CUPO_COMPACT_AUTOTUNE", raising=False)

    # 1. PME with zero-interaction exclusion (post-separate14): default 'both' -> 1 Custom force + tail
    nb_zero_exc = _make_pme_force(use_dispersion=True)
    forces = convert_nonbonded_force_for_atm(nb_zero_exc, _FakeNv)
    assert len(forces) == 1
    assert forces[0].mode == "Custom"
    assert forces[0].safety == pytest.approx(1.15)
    assert len(forces[0].lattice_sums) == 1
    assert forces[0].lattice_sums[0].splitting == "Prolate"
    assert len(forces[0].tails) == 1
    assert os.environ.get("CUPO_COMPACT_AUTOTUNE") == "0"

    # 2. PME with nonzero 1-4 exception (var_regions=True): default 'both' -> [Custom force, CustomBondForce]
    nb_14 = _make_pme_force(use_dispersion=False)
    nb_14.setExceptionParameters(0, 0, 1, 0.05, 0.3, 0.2)
    forces_14 = convert_nonbonded_force_for_atm(nb_14, _FakeNv, method="PME")
    assert len(forces_14) == 2
    assert forces_14[0].mode == "Custom"
    assert forces_14[0].lattice_sums[0].splitting == "Ewald"
    assert len(forces_14[0].tails) == 0
    assert isinstance(forces_14[1], mm.CustomBondForce)
    assert forces_14[1].getNumBonds() == 1

    # 3. cap_mode='lj': Standard nv.NonbondedForce + setCutoffInteraction(preserveDispersionCorrection=True)
    forces_lj = convert_nonbonded_force_for_atm(nb_zero_exc, _FakeNv, cap_mode="lj")
    assert len(forces_lj) == 1
    assert forces_lj[0].mode == "Standard"
    assert isinstance(forces_lj[0].cutoff_interaction, mm.CustomNonbondedForce)
    assert forces_lj[0].preserve_disp is True

    # 4. cap_mode='none': unmodified Standard nv.NonbondedForce
    forces_none = convert_nonbonded_force_for_atm(nb_zero_exc, _FakeNv, cap_mode="none")
    assert len(forces_none) == 1
    assert forces_none[0].mode == "Standard"
    assert forces_none[0].cutoff_interaction is None

    # 5. LJPME with default 'both' automatically uses LJ-only cap with preserveDispersionCorrection=False
    nb_ljpme = _make_pme_force(method=mm.NonbondedForce.LJPME, use_dispersion=False)
    forces_ljpme = convert_nonbonded_force_for_atm(nb_ljpme, _FakeNv, cap_mode="both")
    assert len(forces_ljpme) == 1
    assert forces_ljpme[0].mode == "Standard"
    assert isinstance(forces_ljpme[0].cutoff_interaction, mm.CustomNonbondedForce)
    assert forces_ljpme[0].preserve_disp is False

    # 6. Respect explicit user CUPO_COMPACT_AUTOTUNE=1
    monkeypatch.setenv("CUPO_COMPACT_AUTOTUNE", "1")
    convert_nonbonded_force_for_atm(nb_zero_exc, _FakeNv)
    assert os.environ.get("CUPO_COMPACT_AUTOTUNE") == "1"


# ---------------------------------------------------------------------------
# Integration tests with real nv_openmm_plugin (when installed)
# ---------------------------------------------------------------------------


def _require_real_cupotential():
    nv = load_cupotential()
    if nv is None:
        pytest.skip("nv_openmm_plugin is not installed/loadable in this environment")
    return nv


def _nv_swig(nv):
    return nv._load()


def _test_real_cupotential_rbfe_atmforce_and_integrator(tmp_path):
    nv = _require_real_cupotential()
    nvs = _nv_swig(nv)
    run_dir = os.path.join(tmp_path, "QB_A08_A07_equil")
    shutil.copytree(os.path.join(CURR_DIR, "QB_A08_A07_equil"), run_dir)

    with open(os.path.join(run_dir, "QB_A08_A07_asyncre.yaml")) as fh:
        keywords = yaml.safe_load(fh)
    keywords["OPENMM_PLATFORM"] = "CUDA"

    logger = logging.getLogger("test_cupo_rbfe")
    pdbfile = os.path.join(run_dir, "QB_A08_A07.pdb")
    sysfile = os.path.join(run_dir, "QB_A08_A07_sys.xml")

    syst = OMMSystemRBFE("QB_A08_A07", keywords, pdbfile, sysfile, logger, platform_name="CUDA")
    # Ensure OMMSystem stays picklable before create_system() (required for spawn workers)
    assert pickle.loads(pickle.dumps(syst)).platform_name == "CUDA"

    syst.create_system()

    # NonbondedForce was converted to capped cuPotential (Custom + LatticeSum) and registered with ATMForce
    assert syst.atmforce is not None
    assert syst.atmforce.getNumForces() == 1
    atm_inner = syst.atmforce.getForce(0)
    casted_nb = nv.NonbondedForce.cast(atm_inner)
    assert casted_nb is not None
    assert casted_nb.getPairMode() == nv.NonbondedForce.Custom
    assert casted_nb.getNumLatticeSumInteractions() == 1
    assert casted_nb.getBoxSafetyFactor() == pytest.approx(nv.NonbondedForce.DefaultNPTBoxSafety)

    # Stock NonbondedForce and CMMotionRemover are no longer in the outer System
    outer_forces = [syst.system.getForce(i) for i in range(syst.system.getNumForces())]
    assert not any(isinstance(f, mm.NonbondedForce) for f in outer_forces)
    assert not any(isinstance(f, mm.CMMotionRemover) for f in outer_forces)
    # 1-4 CustomBondForce was separated into the outer System
    assert any(isinstance(f, mm.CustomBondForce) for f in outer_forces)

    # LangevinMiddleIntegrator and MonteCarloBarostat were converted
    assert isinstance(syst.integrator, nvs.LangevinMiddleIntegrator)
    assert syst.integrator.getComFrequency() == CUPO_DEFAULT_COM_FREQUENCY
    assert isinstance(syst.barostat, nvs.MonteCarloBarostat)


def _test_real_cupotential_disabled_on_non_cuda_or_flag(tmp_path):
    nv = _require_real_cupotential()
    nvs = _nv_swig(nv)
    run_dir = os.path.join(tmp_path, "QB_A08_A07_equil")
    shutil.copytree(os.path.join(CURR_DIR, "QB_A08_A07_equil"), run_dir)

    with open(os.path.join(run_dir, "QB_A08_A07_asyncre.yaml")) as fh:
        keywords = yaml.safe_load(fh)
    logger = logging.getLogger("test_cupo_disabled")
    pdbfile = os.path.join(run_dir, "QB_A08_A07.pdb")
    sysfile = os.path.join(run_dir, "QB_A08_A07_sys.xml")

    # Reference platform (like OMMWorker service_worker) MUST keep stock OpenMM
    syst_ref = OMMSystemRBFE(
        "QB_A08_A07", dict(keywords, OPENMM_PLATFORM="CUDA"), pdbfile, sysfile, logger, platform_name="Reference"
    )
    syst_ref.create_system()
    assert nv.NonbondedForce.cast(syst_ref.atmforce.getForce(0)) is None
    assert syst_ref.atmforce.getForce(0).getName() == "NonbondedForce"
    assert isinstance(syst_ref.integrator, mm.LangevinMiddleIntegrator)
    assert not isinstance(syst_ref.integrator, nvs.LangevinMiddleIntegrator)
    assert isinstance(syst_ref.barostat, mm.MonteCarloBarostat)
    assert not isinstance(syst_ref.barostat, nvs.MonteCarloBarostat)
    assert any(
        isinstance(syst_ref.system.getForce(i), mm.CMMotionRemover)
        for i in range(syst_ref.system.getNumForces())
    )

    # Explicit USE_CUPOTENTIAL=False on CUDA MUST keep stock OpenMM
    syst_off = OMMSystemRBFE(
        "QB_A08_A07",
        dict(keywords, OPENMM_PLATFORM="CUDA", USE_CUPOTENTIAL=False),
        pdbfile,
        sysfile,
        logger,
        platform_name="CUDA",
    )
    syst_off.create_system()
    assert nv.NonbondedForce.cast(syst_off.atmforce.getForce(0)) is None
    assert isinstance(syst_off.integrator, mm.LangevinMiddleIntegrator)
    assert not isinstance(syst_off.integrator, nvs.LangevinMiddleIntegrator)


def _test_real_cupotential_custom_nonbonded_in_atmforce(tmp_path):
    nv = _require_real_cupotential()
    nvs = _nv_swig(nv)
    run_dir = os.path.join(tmp_path, "1STP")
    shutil.copytree(os.path.join(CURR_DIR, "1STP"), run_dir)

    sysfile = os.path.join(run_dir, "1STP_sys.xml")
    with open(sysfile) as fh:
        system = mm.XmlSerializer.deserialize(fh.read())

    # Add a compatible periodic CustomNonbondedForce with default name "CustomNonbondedForce"
    cnb = mm.CustomNonbondedForce("4*eps*((sig/r)^12-(sig/r)^6); sig=0.5*(s1+s2); eps=sqrt(e1*e2)")
    cnb.addPerParticleParameter("s")
    cnb.addPerParticleParameter("e")
    cnb.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    cnb.setCutoffDistance(0.9 * unit.nanometer)
    for _ in range(system.getNumParticles()):
        cnb.addParticle([0.3, 0.0])
    system.addForce(cnb)

    with open(sysfile, "w") as fh:
        fh.write(mm.XmlSerializer.serialize(system))

    with open(os.path.join(run_dir, "1STP_asyncre.yaml")) as fh:
        keywords = yaml.safe_load(fh)
    keywords["OPENMM_PLATFORM"] = "CUDA"
    keywords.pop("INTEGRATOR", None)

    logger = logging.getLogger("test_cupo_custom")
    syst = OMMSystemABFE(
        "1STP",
        keywords,
        os.path.join(run_dir, "1STP.pdb"),
        sysfile,
        logger,
        platform_name="CUDA",
    )
    syst.create_system()

    # Both NonbondedForce (capped Custom + LatticeSum) and CustomNonbondedForce (Custom) are in ATMForce
    assert syst.atmforce.getNumForces() == 2
    casted = [
        nv.NonbondedForce.cast(syst.atmforce.getForce(i))
        for i in range(syst.atmforce.getNumForces())
    ]
    assert all(f is not None and f.getPairMode() == nv.NonbondedForce.Custom for f in casted)
    assert sorted(f.getNumLatticeSumInteractions() for f in casted) == [0, 1]
    # INTEGRATOR omitted with cuPotential active defaults to cuPotential LangevinMiddleIntegrator
    assert isinstance(syst.integrator, nvs.LangevinMiddleIntegrator)


def _test_real_cupotential_structprep_noatm(tmp_path):
    nv = _require_real_cupotential()
    nvs = _nv_swig(nv)
    run_dir = os.path.join(tmp_path, "QB_A08_A07_equil")
    shutil.copytree(os.path.join(CURR_DIR, "QB_A08_A07_equil"), run_dir)

    with open(os.path.join(run_dir, "QB_A08_A07_asyncre.yaml")) as fh:
        keywords = yaml.safe_load(fh)
    keywords["OPENMM_PLATFORM"] = "CUDA"
    logger = logging.getLogger("test_cupo_noatm")

    syst = OMMSystemRBFEnoATM(
        "QB_A08_A07",
        keywords,
        os.path.join(run_dir, "QB_A08_A07.pdb"),
        os.path.join(run_dir, "QB_A08_A07_sys.xml"),
        logger,
        platform_name="CUDA",
    )
    syst.create_system()

    nv_nbs = [
        syst.system.getForce(i)
        for i in range(syst.system.getNumForces())
        if isinstance(syst.system.getForce(i), nv.NonbondedForce)
    ]
    assert len(nv_nbs) == 1
    assert nv_nbs[0].getForceGroup() == syst.atmforcegroup
    assert isinstance(syst.integrator, nvs.LangevinMiddleIntegrator)
    assert isinstance(syst.barostat, nvs.MonteCarloBarostat)
    assert not any(
        isinstance(syst.system.getForce(i), mm.CMMotionRemover)
        for i in range(syst.system.getNumForces())
    )


def _test_real_cupotential_abfe_noatm(tmp_path):
    nv = _require_real_cupotential()
    nvs = _nv_swig(nv)
    run_dir = os.path.join(tmp_path, "1STP")
    shutil.copytree(os.path.join(CURR_DIR, "1STP"), run_dir)

    with open(os.path.join(run_dir, "1STP_asyncre.yaml")) as fh:
        keywords = yaml.safe_load(fh)
    keywords["OPENMM_PLATFORM"] = "CUDA"
    keywords["INTEGRATOR"] = "LangevinMiddle"
    logger = logging.getLogger("test_cupo_abfe_noatm")

    syst = OMMSystemABFEnoATM(
        "1STP",
        keywords,
        os.path.join(run_dir, "1STP.pdb"),
        os.path.join(run_dir, "1STP_sys.xml"),
        logger,
        platform_name="CUDA",
    )
    syst.create_system()

    nv_nbs = [
        syst.system.getForce(i)
        for i in range(syst.system.getNumForces())
        if isinstance(syst.system.getForce(i), nv.NonbondedForce)
    ]
    assert len(nv_nbs) == 1
    assert nv_nbs[0].getForceGroup() == syst.atmforcegroup
    assert isinstance(syst.integrator, nvs.LangevinMiddleIntegrator)
    assert isinstance(syst.barostat, nvs.MonteCarloBarostat)


def _test_real_cupotential_conversion_methods_and_fallbacks():
    nv = _require_real_cupotential()

    # Standard PME -> Prolate (default) and explicit PME
    nb = _make_pme_force()
    nv_prolate = convert_nonbonded_force(nb, nv, for_atmforce=True)
    assert isinstance(nv_prolate, nv.NonbondedForce)
    assert nv_prolate.getNonbondedMethod() == nv.NonbondedForce.Prolate
    assert nv_prolate.getBoxSafetyFactor() == pytest.approx(nv.NonbondedForce.DefaultNPTBoxSafety)

    nv_pme = convert_nonbonded_force(nb, nv, method="PME", box_safety_factor=1.2)
    assert isinstance(nv_pme, nv.NonbondedForce)
    assert nv_pme.getNonbondedMethod() == nv.NonbondedForce.PME
    assert nv_pme.getBoxSafetyFactor() == pytest.approx(1.2)

    # Incompatible NonbondedForce returns None
    nb_nocut = _make_pme_force(method=mm.NonbondedForce.NoCutoff)
    assert convert_nonbonded_force(nb_nocut, nv) is None

    # Compatible CustomNonbondedForce -> nv CustomNonbondedForce
    cnb = _make_custom_nonbonded()
    nv_cnb = convert_nonbonded_force(cnb, nv, for_atmforce=True)
    assert isinstance(nv_cnb, nv.NonbondedForce)
    assert nv_cnb.getPairMode() == nv.NonbondedForce.Custom

    # Incompatible CustomNonbondedForce returns None
    cnb.addInteractionGroup([0], [1])
    assert convert_nonbonded_force(cnb, nv) is None

    # Barostat skipped on non-periodic system
    s_nonper = mm.System()
    s_nonper.addParticle(1.0)
    assert create_monte_carlo_barostat(s_nonper, 1.0 * unit.bar, 300.0 * unit.kelvin, 25, nv) is None

    # Integrator keeps stock when CCMA constraints exist
    s_ccma = mm.System()
    s_ccma.addParticle(12.01)
    for _ in range(4):
        s_ccma.addParticle(1.008)
    for h in (1, 2, 3, 4):
        s_ccma.addConstraint(0, h, 0.109)
    s_ccma.addForce(mm.CMMotionRemover(1))
    assert (
        create_langevin_middle_integrator(
            s_ccma, 300 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picosecond, nv
        )
        is None
    )
    # CMMotionRemover must still be present on fallback!
    assert any(
        isinstance(s_ccma.getForce(i), mm.CMMotionRemover)
        for i in range(s_ccma.getNumForces())
    )


def _test_default_integrator_with_and_without_cupotential(tmp_path, monkeypatch):
    """When INTEGRATOR is omitted, cuPotential defaults to LangevinMiddle; stock keeps atmmts."""
    import atom_openmm.ommsystem as ommsystem_mod
    from atom_openmm.ommsystem import ATMMTSLangevinIntegrator

    run_dir = os.path.join(tmp_path, "1STP")
    shutil.copytree(os.path.join(CURR_DIR, "1STP"), run_dir)
    with open(os.path.join(run_dir, "1STP_asyncre.yaml")) as fh:
        base_kw = yaml.safe_load(fh)
    base_kw.pop("INTEGRATOR", None)
    pdbfile = os.path.join(run_dir, "1STP.pdb")
    sysfile = os.path.join(run_dir, "1STP_sys.xml")
    logger = logging.getLogger("test_default_integ")

    # 1. Without cuPotential (unavailable): defaults to ATMMTSLangevinIntegrator
    monkeypatch.setattr(ommsystem_mod, "load_cupotential", lambda logger=None: None)
    syst_stock = OMMSystemABFE(
        "1STP", dict(base_kw, OPENMM_PLATFORM="CUDA"), pdbfile, sysfile, logger, platform_name="CUDA"
    )
    syst_stock.create_system()
    assert isinstance(syst_stock.integrator, ATMMTSLangevinIntegrator)

    # 2. With cuPotential active (mocked): omitted INTEGRATOR defaults to LangevinMiddle
    class _StubNv:
        pass

    monkeypatch.setattr(ommsystem_mod, "load_cupotential", lambda logger=None: _StubNv())
    monkeypatch.setattr(ommsystem_mod, "convert_nonbonded_force_for_atm", lambda *a, **kw: None)
    monkeypatch.setattr(ommsystem_mod, "convert_nonbonded_force", lambda *a, **kw: None)
    monkeypatch.setattr(ommsystem_mod, "create_monte_carlo_barostat", lambda *a, **kw: None)
    monkeypatch.setattr(ommsystem_mod, "create_langevin_middle_integrator", lambda *a, **kw: None)

    syst_cupo = OMMSystemABFE(
        "1STP", dict(base_kw, OPENMM_PLATFORM="CUDA"), pdbfile, sysfile, logger, platform_name="CUDA"
    )
    syst_cupo.create_system()
    assert isinstance(syst_cupo.integrator, mm.LangevinMiddleIntegrator)

    # 3. Explicit INTEGRATOR=atmmts overrides the cuPotential default
    syst_explicit = OMMSystemABFE(
        "1STP",
        dict(base_kw, OPENMM_PLATFORM="CUDA", INTEGRATOR="atmmts"),
        pdbfile,
        sysfile,
        logger,
        platform_name="CUDA",
    )
    syst_explicit.create_system()
    assert isinstance(syst_explicit.integrator, ATMMTSLangevinIntegrator)

    # 4. Non-CUDA platform keeps stock atmmts even when plugin is available
    syst_ref = OMMSystemABFE(
        "1STP", dict(base_kw, OPENMM_PLATFORM="CUDA"), pdbfile, sysfile, logger, platform_name="Reference"
    )
    syst_ref.create_system()
    assert isinstance(syst_ref.integrator, ATMMTSLangevinIntegrator)


def _test_graceful_fallback_when_cupotential_unavailable(tmp_path, monkeypatch):
    import atom_openmm.ommsystem as ommsystem_mod

    monkeypatch.setattr(ommsystem_mod, "load_cupotential", lambda logger=None: None)
    run_dir = os.path.join(tmp_path, "QB_A08_A07_equil")
    shutil.copytree(os.path.join(CURR_DIR, "QB_A08_A07_equil"), run_dir)

    with open(os.path.join(run_dir, "QB_A08_A07_asyncre.yaml")) as fh:
        keywords = yaml.safe_load(fh)
    keywords["OPENMM_PLATFORM"] = "CUDA"
    logger = logging.getLogger("test_cupo_missing")

    syst = OMMSystemRBFE(
        "QB_A08_A07",
        keywords,
        os.path.join(run_dir, "QB_A08_A07.pdb"),
        os.path.join(run_dir, "QB_A08_A07_sys.xml"),
        logger,
        platform_name="CUDA",
    )
    syst.create_system()
    assert syst.atmforce.getNumForces() == 1
    assert syst.atmforce.getForce(0).getName() == "NonbondedForce"
    assert isinstance(syst.integrator, mm.LangevinMiddleIntegrator)
    assert isinstance(syst.barostat, mm.MonteCarloBarostat)
    assert any(
        isinstance(syst.system.getForce(i), mm.CMMotionRemover)
        for i in range(syst.system.getNumForces())
    )
