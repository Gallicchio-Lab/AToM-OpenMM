import shutil
import os
import yaml

curr_dir = os.path.dirname(os.path.abspath(__file__))


def _test_abfe_structprep(tmp_path):
    from atom_openmm.abfe_structprep import abfe_structprep

    run_dir = os.path.join(tmp_path, "1STP")
    shutil.copytree(os.path.join(curr_dir, "1STP"), run_dir)

    abfe_structprep(os.path.join(run_dir, "1STP_asyncre.yaml"))


def _test_abfe_production(tmp_path):
    from atom_openmm.abfe_production import abfe_production

    run_dir = os.path.join(tmp_path, "1STP_equil")
    shutil.copytree(os.path.join(curr_dir, "1STP_equil"), run_dir)

    abfe_production(os.path.join(run_dir, "1STP_asyncre.yaml"))


def _test_rbfe_structprep(tmp_path):
    from atom_openmm.rbfe_structprep import rbfe_structprep
    from openmm import unit
    from openmm import app
    from openmm.app.amberprmtopfile import AmberPrmtopFile
    from openmm import XmlSerializer
    import numpy as np

    run_dir = os.path.join(tmp_path, "QB_A08_A07")
    shutil.copytree(os.path.join(curr_dir, "QB_A08_A07"), run_dir)

    box_vectors = np.array([[80.1356, 0, 0], [0, 86.0443, 0], [0, 0, 81.4926]])
    a = unit.Quantity(box_vectors[0] * unit.angstrom)
    b = unit.Quantity(box_vectors[1] * unit.angstrom)
    c = unit.Quantity(box_vectors[2] * unit.angstrom)
    box_vectors = (a, b, c)
    omm_structure = AmberPrmtopFile(
        os.path.join(run_dir, "QB_A08_A07.prmtop"), periodicBoxVectors=box_vectors
    )
    system = omm_structure.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=9 * unit.angstrom,
        constraints=app.HBonds,
        hydrogenMass=1.5 * unit.amu,
        rigidWater=True,
        switchDistance=7 * unit.angstrom,
    )
    with open(os.path.join(run_dir, "QB_A08_A07_sys.xml"), "w") as f:
        f.write(XmlSerializer.serialize(system))

    rbfe_structprep(os.path.join(run_dir, "QB_A08_A07_asyncre.yaml"))


def _test_rbfe_structprep_from_keywords(tmp_path):
    from atom_openmm.rbfe_structprep import rbfe_structprep
    from openmm import unit
    from openmm import app
    from openmm.app.amberprmtopfile import AmberPrmtopFile
    from openmm import XmlSerializer
    import numpy as np

    run_dir = os.path.join(tmp_path, "QB_A08_A07")
    shutil.copytree(os.path.join(curr_dir, "QB_A08_A07"), run_dir)

    box_vectors = np.array([[80.1356, 0, 0], [0, 86.0443, 0], [0, 0, 81.4926]])
    a = unit.Quantity(box_vectors[0] * unit.angstrom)
    b = unit.Quantity(box_vectors[1] * unit.angstrom)
    c = unit.Quantity(box_vectors[2] * unit.angstrom)
    box_vectors = (a, b, c)
    omm_structure = AmberPrmtopFile(
        os.path.join(run_dir, "QB_A08_A07.prmtop"), periodicBoxVectors=box_vectors
    )
    system = omm_structure.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=9 * unit.angstrom,
        constraints=app.HBonds,
        hydrogenMass=1.5 * unit.amu,
        rigidWater=True,
        switchDistance=7 * unit.angstrom,
    )
    with open(os.path.join(run_dir, "QB_A08_A07_sys.xml"), "w") as f:
        f.write(XmlSerializer.serialize(system))

    keywords = None
    with open("QB_A08_A07_asyncre.yaml") as f:
        keywords = yaml.safe_load(f)
        keywords['WORKDIR'] = run_dir
    rbfe_structprep(config_file = None, options = keywords)

def _test_rbfe_production(tmp_path):
    from atom_openmm.rbfe_production import rbfe_production

    run_dir = os.path.join(tmp_path, "QB_A08_A07_equil")
    shutil.copytree(os.path.join(curr_dir, "QB_A08_A07_equil"), run_dir)

    rbfe_production(os.path.join(run_dir, "QB_A08_A07_asyncre.yaml"))

def _test_rbfe_production_from_keywords(tmp_path):
    from atom_openmm.rbfe_production import rbfe_production

    run_dir = os.path.join(tmp_path, "QB_A08_A07_equil")
    shutil.copytree(os.path.join(curr_dir, "QB_A08_A07_equil"), run_dir)
    keywords = None
    with open("QB_A08_A07_asyncre.yaml") as f:
        keywords = yaml.safe_load(f)
        keywords['WORKDIR'] = run_dir
    rbfe_production(config_file = None, options = keywords)

def _test_make_atm_system_from_amber(tmp_path):
    from atom_openmm.make_atm_system_from_amber import make_system

    refxml = os.path.join(curr_dir, "QB_A08_A07_equil", "QB_A08_A07_sys.xml")
    outxml = os.path.join(tmp_path, "QB_A08_A07_sys.xml")
    prmtopfile = os.path.join(curr_dir, "QB_A08_A07", "QB_A08_A07.prmtop")
    crdfile = os.path.join(curr_dir, "QB_A08_A07", "QB_A08_A07.inpcrd")
    pdboutfile = os.path.join(tmp_path, "QB_A08_A07_sys.pdb")
    make_system(
        prmtopfile=prmtopfile,
        crdfile=crdfile,
        xmloutfile=outxml,
        pdboutfile=pdboutfile,
        hmass=1.5,
        switchDistance=0.7,
        nonbondedCutoff=0.9,
    )
    with open(outxml, "r") as f:
        lines = f.readlines()[2:]  # Skipping OpenMM version header
    with open(refxml, "r") as f:
        ref_lines = f.readlines()[2:]  # Skipping OpenMM version header
    assert lines == ref_lines, f"Failed comparison of XML files: {outxml} != {refxml}"

    os.remove(outxml)
    os.system(
        f"make_atm_system_from_amber --AmberPrmtopinFile {prmtopfile} --AmberInpcrdinFile {crdfile} --systemXMLoutFile {outxml} --systemPDBoutFile {pdboutfile} --hmass 1.5 --switchDistance 0.7 --nonbondedCutoff 0.9"
    )
    with open(outxml, "r") as f:
        lines = f.readlines()[2:]  # Skipping OpenMM version header
    assert lines == ref_lines, f"Failed comparison of XML files: {outxml} != {refxml}"


def _test_make_atm_system_from_pdb(tmp_path):
    from atom_openmm.make_atm_system_from_pdb import make_system

    refxml = os.path.join(curr_dir, "3ptb", "3ptb_sys.xml")
    outxml = os.path.join(tmp_path, "3ptb_sys.xml")
    pdb = os.path.join(curr_dir, "3ptb", "3ptb.pdb")
    sdffile = os.path.join(curr_dir, "3ptb", "BEN_ideal.sdf")
    pdboutfile = os.path.join(tmp_path, "3ptb_sys.pdb")
    make_system(
        systempdbfile=pdb,
        ligandsdffile=sdffile,
        lig1resid=1,
        xmloutfile=outxml,
        pdboutfile=pdboutfile,
    )
    with open(outxml, "r") as f:
        lines = f.readlines()[2:]  # Skipping OpenMM version header
    with open(refxml, "r") as f:
        ref_lines = f.readlines()[2:]  # Skipping OpenMM version header
    assert lines == ref_lines, f"Failed comparison of XML files: {outxml} != {refxml}"

    os.remove(outxml)
    os.system(
        f"make_atm_system_from_pdb --systemPDBinFile {pdb} --ligandsSDFFile {sdffile} --LIG1resid 1 --systemXMLoutFile {outxml} --systemPDBoutFile {pdboutfile}"
    )
    with open(outxml, "r") as f:
        lines = f.readlines()[2:]  # Skipping OpenMM version header
    assert lines == ref_lines, f"Failed comparison of XML files: {outxml} != {refxml}"


def _test_make_atm_system_from_rcpt_lig(tmp_path):
    from atom_openmm.make_atm_system_from_rcpt_lig import make_system

    refxml = os.path.join(curr_dir, "3ptb", "3ptb_sys_2.xml")
    outxml = os.path.join(tmp_path, "3ptb_sys_2.xml")
    pdb = os.path.join(curr_dir, "3ptb", "3ptb.pdb")
    sdffile = os.path.join(curr_dir, "3ptb", "BEN_ideal.sdf")
    pdboutfile = os.path.join(tmp_path, "3ptb_sys_2.pdb")
    make_system(
        receptorfile=pdb,
        lig1file=sdffile,
        displacement=[22, 22, 22],
        xmloutfile=outxml,
        pdboutfile=pdboutfile,
        ionicstrength=0,
    )
    with open(outxml, "r") as f:
        lines = f.readlines()[2:]  # Skipping OpenMM version header
    with open(refxml, "r") as f:
        ref_lines = f.readlines()[2:]  # Skipping OpenMM version header
    assert lines == ref_lines, f"Failed comparison of XML files: {outxml} != {refxml}"

    os.remove(outxml)
    os.system(
        f"make_atm_system_from_rcpt_lig --receptorinFile {pdb} --LIG1inFile {sdffile} --displacement '22.0 22.0 22.0' --systemXMLoutFile {outxml} --systemPDBoutFile {pdboutfile} --ionicStrength 0.0 "
    )
    with open(outxml, "r") as f:
        lines = f.readlines()[2:]  # Skipping OpenMM version header
    assert lines == ref_lines, f"Failed comparison of XML files: {outxml} != {refxml}"


def _test_input_parser():
    from atom_openmm.utils.config import parse_config

    config_yaml = parse_config(os.path.join(curr_dir, "QB_A08_A07_asyncre.yaml"))
    config_json = parse_config(os.path.join(curr_dir, "QB_A08_A07_asyncre.json"))
    config_cntl = parse_config(os.path.join(curr_dir, "QB_A08_A07_asyncre.cntl"))

    assert config_yaml == config_json
    assert config_yaml == config_cntl

    for key in config_yaml.keys():
        assert config_yaml[key] == config_json[key]
        assert config_yaml[key] == config_cntl[key]
        assert type(config_yaml[key]) is type(
            config_json[key]
        ), f"{key} {type(config_yaml[key])} {type(config_json[key])}"
        assert type(config_yaml[key]) is type(
            config_cntl[key]
        ), f"{key} {type(config_yaml[key])} {type(config_cntl[key])}"


def _test_sync_production_ats(tmp_path):
    from atom_openmm.rbfe_production import rbfe_production

    run_dir = os.path.join(tmp_path, "QB_A08_A07_equil_sync_ats")
    shutil.copytree(os.path.join(curr_dir, "QB_A08_A07_equil_sync_ats"), run_dir)

    rbfe_production(os.path.join(run_dir, "QB_A08_A07.yaml"))

    for i in range(4):
        assert os.path.exists(os.path.join(run_dir, f"r{i}", "QB_A08_A07.xtc"))


def _test_sync_production_incremental(tmp_path):
    from atom_openmm.rbfe_production import rbfe_production
    from atom_openmm.out_to_csv import ATM_CSV_COLUMNS
    from openmm.app.internal.xtc_utils import read_xtc
    import numpy as np
    import pandas as pd
    import yaml

    run_dir = os.path.join(tmp_path, "QB_A08_A07_equil_sync")
    shutil.copytree(os.path.join(curr_dir, "QB_A08_A07_equil_sync"), run_dir)

    configfile = os.path.join(run_dir, "QB_A08_A07.yaml")
    with open(configfile, "r") as f:
        config = yaml.safe_load(f)
    config["MAX_SAMPLES"] = "+1"
    with open(configfile, "w") as f:
        yaml.dump(config, f)

    rbfe_production(configfile)
    for i in range(4):
        xtcf = os.path.join(run_dir, f"r{i}", "QB_A08_A07.xtc")
        csvf = os.path.join(run_dir, f"r{i}", "QB_A08_A07.csv")
        assert os.path.isfile(csvf)
        df = pd.read_csv(csvf)
        assert tuple(df.columns) == ATM_CSV_COLUMNS
        assert df["mdsteps"].tolist() == [10]
        coords_read, box_read, time, step = read_xtc(xtcf.encode("utf-8"))
        assert coords_read.shape == (46380, 3, 1)
        assert box_read.shape == (3, 3, 1)
        assert len(time) == 1
        assert len(step) == 1
        assert step.tolist() == [10]
        assert np.allclose(time, df["time"].to_numpy(), atol=1e-5)

    startsampl_file = os.path.join(run_dir, "starting_sample")
    with open(startsampl_file, "r") as f:
        starting_sample = int(f.read().strip())
        assert starting_sample == 0
    prog_file = os.path.join(run_dir, "progress")
    with open(prog_file, "r") as f:
        progress = float(f.read().strip())
        assert progress == 0.0

    # Test restarting
    config["MAX_SAMPLES"] = "+2"
    with open(configfile, "w") as f:
        yaml.dump(config, f)
    rbfe_production(configfile)
    for i in range(4):
        xtcf = os.path.join(run_dir, f"r{i}", "QB_A08_A07.xtc")
        csvf = os.path.join(run_dir, f"r{i}", "QB_A08_A07.csv")
        df = pd.read_csv(csvf)
        assert df["mdsteps"].tolist() == [10, 20]
        coords_read, box_read, time, step = read_xtc(xtcf.encode("utf-8"))
        assert coords_read.shape == (46380, 3, 2)
        assert box_read.shape == (3, 3, 2)
        assert len(time) == 2
        assert len(step) == 2
        assert step.tolist() == [10, 20]
        assert np.allclose(time, df["time"].to_numpy(), atol=1e-5)

    with open(startsampl_file, "r") as f:
        starting_sample = int(f.read().strip())
        assert (
            starting_sample == 0
        )  # The starting_sample file existed so was not overwritten
    with open(prog_file, "r") as f:
        progress = float(f.read().strip())
        assert progress == 0.5

    # Add two more samples
    os.remove(startsampl_file)
    os.remove(prog_file)
    config["MAX_SAMPLES"] = "+2"
    with open(configfile, "w") as f:
        yaml.dump(config, f)
    rbfe_production(configfile)
    for i in range(4):
        xtcf = os.path.join(run_dir, f"r{i}", "QB_A08_A07.xtc")
        csvf = os.path.join(run_dir, f"r{i}", "QB_A08_A07.csv")
        df = pd.read_csv(csvf)
        assert df["mdsteps"].tolist() == [10, 20, 30, 40]
        coords_read, box_read, time, step = read_xtc(xtcf.encode("utf-8"))
        assert coords_read.shape == (46380, 3, 4)
        assert box_read.shape == (3, 3, 4)
        assert len(time) == 4
        assert len(step) == 4
        assert step.tolist() == [10, 20, 30, 40]
        assert np.allclose(time, df["time"].to_numpy(), atol=1e-5)

    with open(startsampl_file, "r") as f:
        starting_sample = int(f.read().strip())
        assert (
            starting_sample == 2
        )  # We removed the starting_sample file so it was written from the checkpoint
    with open(prog_file, "r") as f:
        progress = float(f.read().strip())
        assert progress == 0.5


def _test_xtc_writing_every_n_cycles(tmp_path):
    from atom_openmm.rbfe_production import rbfe_production
    from openmm.app.internal.xtc_utils import read_xtc
    import numpy as np
    import pandas as pd
    import yaml

    run_dir = os.path.join(tmp_path, "QB_A08_A07_equil_sync")
    shutil.copytree(os.path.join(curr_dir, "QB_A08_A07_equil_sync"), run_dir)

    configfile = os.path.join(run_dir, "QB_A08_A07.yaml")
    with open(configfile, "r") as f:
        config = yaml.safe_load(f)
    config["MAX_SAMPLES"] = "3"
    config["PRODUCTION_STEPS"] = "10"
    config["TRJ_FREQUENCY"] = "20"
    with open(configfile, "w") as f:
        yaml.dump(config, f)

    rbfe_production(configfile)
    for i in range(4):
        xtcf = os.path.join(run_dir, f"r{i}", "QB_A08_A07.xtc")
        csvf = os.path.join(run_dir, f"r{i}", "QB_A08_A07.csv")
        df = pd.read_csv(csvf)
        assert df["mdsteps"].tolist() == [10, 20, 30]
        coords_read, box_read, time, step = read_xtc(xtcf.encode("utf-8"))
        assert coords_read.shape == (46380, 3, 1)
        assert box_read.shape == (3, 3, 1)
        assert len(time) == 1
        assert len(step) == 1
        assert step.tolist() == [20]
        matched = df.loc[df["mdsteps"] == step[0]]
        assert len(matched) == 1
        assert np.allclose(time[0], matched["time"].iloc[0], atol=1e-5)


def _test_structprep_preserves_caller_options(tmp_path, monkeypatch):
    import copy
    import atom_openmm.abfe_structprep as abfe_sp
    import atom_openmm.rbfe_structprep as rbfe_sp

    run_dir = os.path.join(tmp_path, "1STP")
    shutil.copytree(os.path.join(curr_dir, "1STP"), run_dir)
    with open(os.path.join(run_dir, "1STP_asyncre.yaml")) as fh:
        base_options = yaml.safe_load(fh)
    base_options["WORKDIR"] = run_dir
    base_options["TIME_STEP"] = 0.004
    base_options["POS_RESTRAINED_ATOMS"] = [0, 1, 2]

    orig_cwd = os.getcwd()
    try:
        for mod, fn in ((rbfe_sp, rbfe_sp.rbfe_structprep), (abfe_sp, abfe_sp.abfe_structprep)):
            seen = {}

            def _record(stage):
                def _hook(kw, logger):
                    seen[stage] = (kw["TIME_STEP"], list(kw.get("POS_RESTRAINED_ATOMS") or []))
                return _hook

            monkeypatch.setattr(mod, "do_mintherm", _record("mintherm"))
            monkeypatch.setattr(mod, "do_lambda_annealing", _record("anneal"))
            monkeypatch.setattr(mod, "do_equil", _record("equil"))

            caller_options = copy.deepcopy(base_options)
            fn(config_file=None, options=caller_options)

            # Structprep uses massaged 1 fs time step and full solute restraints during mintherm/anneal
            assert seen["mintherm"][0] == 0.001
            assert seen["anneal"][0] == 0.001
            assert len(seen["mintherm"][1]) > 3
            # Equilibration restores original POS_RESTRAINED_ATOMS
            assert seen["equil"][1] == [0, 1, 2]
            # Caller's options dict must remain completely unmodified (e.g. TIME_STEP still 4 fs)
            assert caller_options == base_options
    finally:
        os.chdir(orig_cwd)
