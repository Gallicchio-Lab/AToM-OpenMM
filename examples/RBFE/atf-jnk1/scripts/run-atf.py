import os
import argparse
import yaml
import string
import pickle
from copy import deepcopy
import numpy as np
from pathlib import Path
import pandas as pd
from rdkit import Chem
import openmm as mm
from openmm import *
from openmm.app import *
from openmm.unit import *
from atom_openmm.make_atm_system_from_rcpt_lig import make_system
from atom_openmm.ommsystem import openmm_supports_frame_displacements
from atom_openmm.rbfe_structprep import rbfe_structprep
from atom_openmm.rbfe_production import rbfe_production
from atom_openmm.utils.AtomUtils import (
    AtomUtils,
    get_selected_principal_groups,
    get_indexes_from_query,
    get_indexes_from_residue,
    cm_from_indexes,
    calc_displ_vec,
    is_list,
    is_list_of_lists,
)
from atom_openmm.uwham import calculate_uwham_from_rundir, create_quality_assessment_plot
from find_corresponding_atoms import get_corresponding_atoms_molpair


def _normalize_atom_lists(atom_spec, name):
    """Normalize a single list or a list of lists of atom indexes into a list of lists of ints."""
    assert atom_spec is not None, f"{name} must be specified"
    assert is_list(atom_spec), f"{name} must be a list or list of lists"
    if is_list_of_lists(atom_spec):
        normalized = []
        for sublist in atom_spec:
            assert not any(is_list(x) for x in sublist), (
                f"{name} cannot be nested deeper than a list of lists"
            )
            normalized.append([int(x) for x in sublist])
        return normalized
    assert not any(is_list(x) for x in atom_spec), (
        f"{name} must not mix scalar atom indexes and sublists"
    )
    return [[int(x) for x in atom_spec]]


def _tokenize_cli_groups(raw_args):
    """Convert CLI argument(s) (single string or list of strings) into group tokens."""
    if isinstance(raw_args, str):
        raw_args = [raw_args]
    tokens = []
    for item in raw_args:
        if item == "":
            tokens.append("[]")
        else:
            tokens.extend(item.replace(";", " ").split())
    return tokens


def parse_anchor_groups(raw_args, arg_name, max_atom_idx=None):
    """Parse 1-indexed 3-atom anchor groups from CLI argument(s)."""
    tokens = _tokenize_cli_groups(raw_args)
    if not tokens:
        raise ValueError(f"{arg_name} must specify at least one group of 3 anchor atoms.")
    groups = []
    for tok in tokens:
        parts = [p.strip() for p in tok.split(",") if p.strip()]
        if len(parts) != 3:
            raise ValueError(
                f"Each anchor group in {arg_name} must contain exactly 3 comma-separated atom indexes, got '{tok}'."
            )
        idxs = [int(p) for p in parts]
        if len(set(idxs)) != 3:
            raise ValueError(f"Anchor atoms in {arg_name} group '{tok}' must be distinct.")
        if max_atom_idx is not None:
            for idx in idxs:
                if idx < 1 or idx > max_atom_idx:
                    raise ValueError(
                        f"Anchor atom index {idx} in {arg_name} is out of range [1, {max_atom_idx}]."
                    )
        groups.append(idxs)
    return groups


def parse_sidechain_groups(raw_args, arg_name, max_atom_idx=None):
    """Parse 1-indexed sidechain atom lists from CLI argument(s).
    Use 'none', '-', or '[]' (or an explicit empty string '') for an empty sidechain list."""
    tokens = _tokenize_cli_groups(raw_args)
    if not tokens:
        raise ValueError(f"{arg_name} must specify at least one sidechain atom list.")
    groups = []
    seen = set()
    for tok in tokens:
        if tok.lower() in ("none", "-", "[]"):
            groups.append([])
            continue
        parts = [p.strip() for p in tok.split(",") if p.strip()]
        idxs = sorted([int(p) for p in parts])
        if len(idxs) != len(set(idxs)):
            raise ValueError(f"Duplicate atom index in {arg_name} group '{tok}'.")
        for idx in idxs:
            if max_atom_idx is not None and (idx < 1 or idx > max_atom_idx):
                raise ValueError(
                    f"Sidechain atom index {idx} in {arg_name} is out of range [1, {max_atom_idx}]."
                )
            if idx in seen:
                raise ValueError(
                    f"Atom index {idx} appears in multiple sidechain lists in {arg_name}."
                )
            seen.add(idx)
        groups.append(idxs)
    return groups


def rbfe_setup(receptor_file, lig1_file, lig2_file, ff_json_file, options):
    #prepare the system, unless already done
    basename = options['BASENAME']
    setup = {}
    setup['receptorfile'] = receptor_file
    setup['lig1file'] = lig1_file
    setup['lig2file'] = lig2_file
    setup['displacement'] = options['DISPLACEMENT']
    setup['xmloutfile'] = basename + "_sys.xml"
    setup['pdboutfile'] = basename + ".pdb"
    setup['ffcachefile'] = ff_json_file
    if 'HMASS' in options:
        setup['hmass'] = options['HMASS']
    if 'LIGAND_FORCE_FIELD' in options:
        setup['ligandforcefield'] = options['LIGAND_FORCE_FIELD']

    make_system(**setup)


def rbfe_prepare_args(options, var_1, var_2, common_1, common_2):
    basename = options['BASENAME']

    #system from pdb file
    pdb = PDBFile(basename + ".pdb")
    topology = pdb.topology
    positions = pdb.positions

    #LIGAND1_ATOMS (residue L1)
    res1 = None
    lig1resname = 'L1'
    for chain in topology.chains():
        for residue in chain.residues():
            if residue.name == lig1resname:
                res1 = residue
                break
    assert(res1)
    ligand1_atoms = get_indexes_from_residue(res1)
    options['LIGAND1_ATOMS'] = ligand1_atoms

    #LIGAND2_ATOMS (residue L2)
    res2 = None
    lig2resname = 'L2'
    for chain in topology.chains():
        for residue in chain.residues():
            if residue.name == lig2resname:
                res2 = residue
                break
    assert(res2)
    ligand2_atoms = get_indexes_from_residue(res2)
    options['LIGAND2_ATOMS'] = ligand2_atoms

    #variable atoms (supports single list or list of any number of lists)
    var1_groups = _normalize_atom_lists(var_1, 'LIGAND1_VAR_ATOMS')
    var2_groups = _normalize_atom_lists(var_2, 'LIGAND2_VAR_ATOMS')
    assert len(var1_groups) == len(var2_groups), (
        f"Inconsistent number of variable atom lists: {len(var1_groups)} vs {len(var2_groups)}"
    )
    if is_list_of_lists(var_1) or is_list_of_lists(var_2):
        options['LIGAND1_VAR_ATOMS'] = [[ligand1_atoms[i] for i in vl] for vl in var1_groups]
        options['LIGAND2_VAR_ATOMS'] = [[ligand2_atoms[i] for i in vl] for vl in var2_groups]
    else:
        options['LIGAND1_VAR_ATOMS'] = [ligand1_atoms[i] for i in var1_groups[0]]
        options['LIGAND2_VAR_ATOMS'] = [ligand2_atoms[i] for i in var2_groups[0]]

    #common atoms
    options['LIGAND1_COMMON_ATOMS'] = [ligand1_atoms[i] for i in common_1]
    options['LIGAND2_COMMON_ATOMS'] = [ligand2_atoms[i] for i in common_2]

    #ligand anchor atoms (verify consistency with variable atom lists)
    ligand1_ref_groups = _normalize_atom_lists(options['ALIGN_LIGAND1_REF_ATOMS'], 'ALIGN_LIGAND1_REF_ATOMS')
    ligand2_ref_groups = _normalize_atom_lists(options['ALIGN_LIGAND2_REF_ATOMS'], 'ALIGN_LIGAND2_REF_ATOMS')
    assert len(ligand1_ref_groups) == len(var1_groups), (
        f"ALIGN_LIGAND1_REF_ATOMS ({len(ligand1_ref_groups)}) and LIGAND1_VAR_ATOMS ({len(var1_groups)}) must have the same number of lists"
    )
    assert len(ligand2_ref_groups) == len(var2_groups), (
        f"ALIGN_LIGAND2_REF_ATOMS ({len(ligand2_ref_groups)}) and LIGAND2_VAR_ATOMS ({len(var2_groups)}) must have the same number of lists"
    )
    for rl in ligand1_ref_groups:
        assert len(rl) == 3, f"Each ALIGN_LIGAND1_REF_ATOMS list must have 3 atoms, got {rl}"
    for rl in ligand2_ref_groups:
        assert len(rl) == 3, f"Each ALIGN_LIGAND2_REF_ATOMS list must have 3 atoms, got {rl}"

    #ligand CM atoms (all of the atoms of the ligands)
    options['LIGAND1_CM_ATOMS'] = ligand1_atoms
    options['LIGAND2_CM_ATOMS'] = ligand2_atoms

    #position of CMs of the ligands
    lig1cm_pos = cm_from_indexes(topology, positions, options['LIGAND1_CM_ATOMS'])
    lig2cm_pos = cm_from_indexes(topology, positions, options['LIGAND2_CM_ATOMS'])

    #displacement (distance between the ligand CMs)
    displ = (lig2cm_pos - lig1cm_pos).value_in_unit(angstrom)
    options['DISPLACEMENT'] = [displ.x, displ.y, displ.z]

    #CM atoms of the receptor, all C-alpha atoms
    rcpt_chain_names = options.get('RCPT_CHAIN_NAMES', options.get('RCPT_CHAIN_NAME', ['A']))
    if not is_list(rcpt_chain_names):
        rcpt_chain_names = [rcpt_chain_names]
    rcpt_chain_query = f'atom.residue.chain.id in {list(rcpt_chain_names)}'
    rcpt_frame_query = rcpt_chain_query + ' and atom.name == "CA"'
    rcpt_frame_indexes = get_indexes_from_query(topology, rcpt_frame_query)

    #internal receptor frame
    rcpt_frame = get_selected_principal_groups(topology, positions, rcpt_frame_indexes)

    #receptor CM atoms (origin of the internal frame)
    options['RCPT_CM_ATOMS'] = rcpt_frame['origin']['indices']
    options['RCPT_FRAME_ATOMS_O'] = options['RCPT_CM_ATOMS']
    options['RCPT_FRAME_ATOMS_Z'] = rcpt_frame['z_axis']['indices']
    options['RCPT_FRAME_ATOMS_Y'] = rcpt_frame['y_axis']['indices']

    #offset is the distance from the CM of the first ligand from the CM of the receptor
    rcpt_cm_pos = Vec3(float(rcpt_frame['origin']['com'][0]),
                       float(rcpt_frame['origin']['com'][1]),
                       float(rcpt_frame['origin']['com'][2])) * nanometer
    offset = (lig1cm_pos - rcpt_cm_pos).value_in_unit(angstrom)
    options['LIGOFFSET'] = [offset.x, offset.y, offset.z]

    #restrained atoms (same as RCPT_CM_ATOMS)
    options['POS_RESTRAINED_ATOMS'] = options['RCPT_CM_ATOMS']

    #receptor-ligand exclusion potential
    receptor_idx = get_indexes_from_query(
        topology, f'( {rcpt_chain_query} ) and (atom.element.atomic_number != 1)')
    lig1_idx = get_indexes_from_residue(res1, query='(atom.element.atomic_number != 1)')
    options['EXCLUSION_POT_MOL1_INDEXES'] = receptor_idx + lig1_idx
    options['EXCLUSION_POT_MOL2_INDEXES'] = get_indexes_from_residue(res2, query='(atom.element.atomic_number != 1)')

    #working directory
    options['WORKDIR'] = '.'


def rbfe_production_data(options):
    rundir = options['WORKDIR']
    jobname = options['BASENAME']
    nstates = len(options['LAMBDAS'])
    # Create list of data files
    datafiles = [
        os.path.join(rundir, f"r{i}", f"{jobname}.out") for i in range(nstates)
    ]
    # find the smallest number of samples for each state
    line_counts = {}
    for file_path in datafiles:
        try:
            count = 0
            with pd.read_csv(file_path, chunksize=10000, header=None, sep=None, engine='python') as reader:
                for chunk in reader:
                    count += len(chunk)
            line_counts[file_path] = count
        except:
            pass
    # Find the minimum count
    if line_counts:
        min_file = min(line_counts, key=line_counts.get)
        min_value = line_counts[min_file]
        return min_value
    else:
        return None


def create_vmd_infile(options):
    template_path = 'vmd_template.in'
    output_path = 'vmd.in'
    replacements = {
        "<LIG1_FIRST_INDEX>": options['LIGAND1_ATOMS'][0],
        "<LIG2_FIRST_INDEX>": options['LIGAND2_ATOMS'][0]
    }
    with open(template_path, 'r') as f:
        content = f.read()
    # Loop through the dictionary and apply each replacement
    for key, value in replacements.items():
        content = content.replace(key, str(value))
    with open(output_path, 'w') as f:
        f.write(content)


def run_atf(options,
            jobname,
            receptor_file,
            lig1_file,
            lig2_file,
            lig1_ref_atoms,
            lig2_ref_atoms,
            lig1_var_atoms,
            lig2_var_atoms,
            lig1_common_atoms,
            lig2_common_atoms,
            ff_json_file='ff.json',
            csv_datafileout_leg1=None,
            csv_datafileout_leg2=None,
            figfileout=None):

    #basename
    options['BASENAME'] = jobname

    if not Path(jobname + "_0.xml").exists() and not openmm_supports_frame_displacements():
        raise RuntimeError(
            f"Frame-based alchemical transfer (ATF) requires OpenMM's ATMForce "
            f"ParticleFrameDisplacement() API, which is not supported by the installed "
            f"OpenMM ({mm.Platform.getOpenMMVersion()}). Please use a custom OpenMM build "
            f"with ParticleFrameDisplacement support (branch atm-roto-trans)."
        )

    #anchor and variable atom lists
    ref1_groups = _normalize_atom_lists(lig1_ref_atoms, 'lig1_ref_atoms')
    ref2_groups = _normalize_atom_lists(lig2_ref_atoms, 'lig2_ref_atoms')
    var1_groups = _normalize_atom_lists(lig1_var_atoms, 'lig1_var_atoms')
    var2_groups = _normalize_atom_lists(lig2_var_atoms, 'lig2_var_atoms')
    assert len(ref1_groups) == len(ref2_groups) == len(var1_groups) == len(var2_groups), (
        f"Inconsistent number of atom lists: lig1_ref={len(ref1_groups)}, lig2_ref={len(ref2_groups)}, "
        f"lig1_var={len(var1_groups)}, lig2_var={len(var2_groups)}"
    )
    for rl in ref1_groups:
        assert len(rl) == 3, f"Each lig1_ref_atoms list must contain 3 atoms, got {rl}"
    for rl in ref2_groups:
        assert len(rl) == 3, f"Each lig2_ref_atoms list must contain 3 atoms, got {rl}"

    if is_list_of_lists(lig1_ref_atoms) or is_list_of_lists(lig2_ref_atoms) or len(ref1_groups) > 1:
        options['ALIGN_LIGAND1_REF_ATOMS'] = [[i - 1 for i in ref_atoms] for ref_atoms in ref1_groups]
        options['ALIGN_LIGAND2_REF_ATOMS'] = [[i - 1 for i in ref_atoms] for ref_atoms in ref2_groups]
    else:
        options['ALIGN_LIGAND1_REF_ATOMS'] = [i - 1 for i in ref1_groups[0]]
        options['ALIGN_LIGAND2_REF_ATOMS'] = [i - 1 for i in ref2_groups[0]]

    #figures out an optimal displacement if one is not provided
    if not options.get('DISPLACEMENT'):
        displ = calc_displ_vec(receptor_file, lig2_file)
        options['DISPLACEMENT'] = [float(x) for x in displ]
    assert(options['DISPLACEMENT'])

    #sets up the system
    if not Path(jobname + '.pdb').exists():
        rbfe_setup(receptor_file, lig1_file, lig2_file, ff_json_file, options)

    #calculate atom indexes, distances, internal frame
    if is_list_of_lists(lig1_var_atoms) or is_list_of_lists(lig2_var_atoms) or len(var1_groups) > 1:
        var_1 = [[i - 1 for i in var_atoms] for var_atoms in var1_groups]
        var_2 = [[i - 1 for i in var_atoms] for var_atoms in var2_groups]
    else:
        var_1 = [i - 1 for i in var1_groups[0]]
        var_2 = [i - 1 for i in var2_groups[0]]
    common_1 = [i - 1 for i in lig1_common_atoms]
    common_2 = [i - 1 for i in lig2_common_atoms]
    rbfe_prepare_args(options, var_1, var_2, common_1, common_2)

    #writes options to a yaml file for later executions
    if not Path(options['BASENAME'] + ".yaml").exists():
        with open(options['BASENAME'] + '.yaml', 'w') as file:
            yaml.dump(options, file, default_flow_style=None, width=1000000, sort_keys=False)

    #prepares vmd.in file if the template is present
    if Path('vmd_template.in').exists() and not Path('vmd.in').exists():
        create_vmd_infile(options)

    #minimization, equilibration, unless already done
    if not Path(options['BASENAME'] + "_0.xml").exists():
        rbfe_structprep(config_file = None, options = deepcopy(options))

    #assess existing production if any
    nsamples_per_replica = rbfe_production_data(options)

    #production
    if (not options.get('MAX_SAMPLES', None) or
            not nsamples_per_replica or
            nsamples_per_replica < options['MAX_SAMPLES']):
        rbfe_production(config_file = None, options = options)

    #assess final production if any
    nsamples_per_replica = rbfe_production_data(options)

    #free energy analysis
    if nsamples_per_replica:
        discard = int(nsamples_per_replica/3)
        ddg, ddg_std, uwham_data = calculate_uwham_from_rundir(
            options['WORKDIR'], options['BASENAME'], mintimeid = discard)

        dgbind1 = uwham_data['dg_leg1']
        dgbind1_std = uwham_data['dg_stderr_leg1']
        dgbind2 = uwham_data['dg_leg2']
        dgbind2_std = uwham_data['dg_stderr_leg2']
        nsamples = uwham_data['nsamples']
        print(f'Relative binding free energy estimate after {nsamples+discard} perturbation energy samples per replica discarding the first {discard} samples:')
        print(f"{jobname}: DG = {ddg:8.3f} +/- {ddg_std:8.3f}  DG(leg1) = {dgbind1:8.3f} +/- {dgbind1_std:8.3f}   DG(leg2) = {dgbind2:8.3f} +/- {dgbind2_std:8.3f} kcal/mol, n_samples: {nsamples}")

        #creates a plot for quality assessment
        df1 = uwham_data['df_leg1']
        N = len(uwham_data['uwham_out_leg1']['W'][:,0])
        df1['W'] = uwham_data['uwham_out_leg1']['W'][:,0]/float(N)
        df2 = uwham_data['df_leg2']
        N = len(uwham_data['uwham_out_leg2']['W'][:,0])
        df2['W'] = uwham_data['uwham_out_leg2']['W'][:,0]/float(N)
        if csv_datafileout_leg1:
            df1.to_csv(csv_datafileout_leg1, index=False)
        if csv_datafileout_leg2:
            df2.to_csv(csv_datafileout_leg2, index=False)
        if figfileout:
            fig = create_quality_assessment_plot(df1, df2)
            fig.savefig(figfileout)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()

    #required arguments
    parser.add_argument('--optionsYAMLinFile',        help='A YAML file with the default options (alchemical schedule, etc.)', required=True)
    parser.add_argument('--jobBasename',              help='The basename of the job', required=True)
    parser.add_argument('--receptorinFile',           help='The structure file of the receptor usually in PDB format', required=True)
    parser.add_argument('--LIG1inFile',               help='The structure file of the first ligand usually in SDF format', required=True)
    parser.add_argument('--LIG2inFile',               help='The structure file of the second ligand usually in SDF format', required=True)
    parser.add_argument('--LIG1anchorAtoms',          nargs='+', action='extend', required=True,
                        help='One or more 3-atom backbone attachment groups of the first ligand (1-indexed). '
                             'May be passed as space-separated groups in quotes (e.g. "1,2,3 4,5,6 7,8,9"), '
                             'multiple arguments (e.g. 1,2,3 4,5,6 7,8,9), or repeated flags.')
    parser.add_argument('--LIG1sidechainAtoms',       nargs='+', action='extend', required=True,
                        help='One or more sidechain atom lists of the first ligand (1-indexed). '
                             'For example "7,8 18 22,23,24" or 7,8 18 22,23,24 (use "none" or "[]" for an empty list).')
    parser.add_argument('--LIG2anchorAtoms',          nargs='+', action='extend', required=True,
                        help='One or more 3-atom backbone attachment groups of the second ligand (1-indexed). '
                             'For example "1,2,3 4,5,6 7,8,9" or 1,2,3 4,5,6 7,8,9.')
    parser.add_argument('--LIG2sidechainAtoms',       nargs='+', action='extend', required=True,
                        help='One or more sidechain atom lists of the second ligand (1-indexed). '
                             'For example "7,8 18 22,23,24" or 7,8 18 22,23,24 (use "none" or "[]" for an empty list).')

    #optional arguments
    parser.add_argument('--forcefieldJSONCachefile', help='file to store force field information', default='ff.json')
    parser.add_argument('--leg1DataCSVoutFile', type=str,
                        help='Saves the samples for leg1 that were processed in a CSV file, includes the WHAM weights')
    parser.add_argument('--leg2DataCSVoutFile', type=str,
                        help='Saves the samples for leg2 that were processed in a CSV file, includes the WHAM weights')
    parser.add_argument('--plotOutFile', type=str,
                        help='A png file where to save the plot for simulation quality assessment')

    #dictionary of arguments
    args = vars(parser.parse_args())

    jobname = args['jobBasename']
    lig1_file = args['LIG1inFile']
    lig2_file = args['LIG2inFile']
    receptor_file = args['receptorinFile']
    ff_json_file = args['forcefieldJSONCachefile']

    #load default settings
    options = None
    with open(args['optionsYAMLinFile'], 'r') as file:
        options = yaml.safe_load(file)
    assert(options)

    # Load molecules SDF
    suppl = Chem.SDMolSupplier(lig1_file, removeHs=False)
    mol_1 = next(suppl)
    if not mol_1:
        raise ValueError(f"Could not read molecule from {lig1_file}")
    suppl = Chem.SDMolSupplier(lig2_file, removeHs=False)
    mol_2 = next(suppl)
    if not mol_2:
        raise ValueError(f"Could not read molecule from {lig2_file}")

    #explicit atom indexes, 1-indexed (any number of lists >= 1)
    try:
        lig1_ref_atoms = parse_anchor_groups(
            args['LIG1anchorAtoms'], '--LIG1anchorAtoms', max_atom_idx=mol_1.GetNumAtoms()
        )
        variable_atoms_1 = parse_sidechain_groups(
            args['LIG1sidechainAtoms'], '--LIG1sidechainAtoms', max_atom_idx=mol_1.GetNumAtoms()
        )
        lig2_ref_atoms = parse_anchor_groups(
            args['LIG2anchorAtoms'], '--LIG2anchorAtoms', max_atom_idx=mol_2.GetNumAtoms()
        )
        variable_atoms_2 = parse_sidechain_groups(
            args['LIG2sidechainAtoms'], '--LIG2sidechainAtoms', max_atom_idx=mol_2.GetNumAtoms()
        )
    except ValueError as exc:
        parser.error(str(exc))

    counts = (
        len(lig1_ref_atoms),
        len(variable_atoms_1),
        len(lig2_ref_atoms),
        len(variable_atoms_2),
    )
    if len(set(counts)) != 1:
        parser.error(
            "Inconsistent number of lists across arguments: "
            f"--LIG1anchorAtoms={counts[0]}, --LIG1sidechainAtoms={counts[1]}, "
            f"--LIG2anchorAtoms={counts[2]}, --LIG2sidechainAtoms={counts[3]}."
        )

    #find the list of corresponding common atoms
    atom_map = get_corresponding_atoms_molpair(mol_1, mol_2, cutoff=0.75)
    all_1 = [idx + 1 for idx in range(mol_1.GetNumAtoms())]
    all_2 = [idx + 1 for idx in range(mol_2.GetNumAtoms())]
    all_var_atoms_1 = [i for l in variable_atoms_1 for i in l]
    all_var_atoms_2 = [i for l in variable_atoms_2 for i in l]
    assert len(all_var_atoms_1) == len(set(all_var_atoms_1)), "Overlapping variable atom lists in ligand 1"
    assert len(all_var_atoms_2) == len(set(all_var_atoms_2)), "Overlapping variable atom lists in ligand 2"
    common_1 = sorted(list(set(all_1) - set(all_var_atoms_1)))
    common_2 = [atom_map['forward'][idx] for idx in common_1]

    assert None not in common_2, "Could not map all of the common atoms of ligand 1 to those of ligand 2"
    assert len(set(common_2)) == len(common_2), "Duplicate mapped common atoms in ligand 2"
    assert set(common_1).isdisjoint(set(all_var_atoms_1)), "Common atoms of ligand 1 present in variable atoms or viceversa"
    assert set(common_2).isdisjoint(set(all_var_atoms_2)), "Common atoms of ligand 2 present in variable atoms or viceversa"
    assert set(common_1) | set(all_var_atoms_1) == set(all_1), "The union of common atoms and variable atoms does not match the atoms of ligand 1"
    assert set(common_2) | set(all_var_atoms_2) == set(all_2), "The union of common atoms and variable atoms does not match the atoms of ligand 2"

    run_atf(options, jobname, receptor_file, lig1_file, lig2_file,
            lig1_ref_atoms = lig1_ref_atoms, lig2_ref_atoms = lig2_ref_atoms,
            lig1_var_atoms = variable_atoms_1, lig2_var_atoms = variable_atoms_2,
            lig1_common_atoms = common_1, lig2_common_atoms = common_2,
            ff_json_file = ff_json_file,
            csv_datafileout_leg1 = args['leg1DataCSVoutFile'],
            csv_datafileout_leg2 = args['leg2DataCSVoutFile'],
            figfileout = args['plotOutFile'])
