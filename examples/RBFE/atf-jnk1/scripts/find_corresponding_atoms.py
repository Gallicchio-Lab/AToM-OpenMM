import os
import argparse
import pickle
import yaml
import numpy as np
from scipy.spatial import distance_matrix
from scipy.spatial.distance import cdist
from pathlib import Path
from rdkit import Chem
from scipy.spatial import KDTree

def build_star_mapping(ref_sdf, target_sdf_list, cutoff, level = 3):
    # Load the reference ligand
    ref_mol = Chem.MolFromMolFile(ref_sdf, removeHs=False)
    ref_element = [ref_mol.GetAtomWithIdx(i).GetSymbol() for i in range(ref_mol.GetNumAtoms())]
    ref_coords = [list(ref_mol.GetConformer().GetAtomPosition(i)) for i in range(ref_mol.GetNumAtoms())]
    
    # Build the reference tree once
    ref_tree = KDTree(ref_coords)
    
    star_map = {}

    sdf_list = target_sdf_list
    sdf_list.append(ref_sdf)
    for target_file in sdf_list:
        target_mol = Chem.MolFromMolFile(target_file, removeHs=False)
        target_element = [target_mol.GetAtomWithIdx(i).GetSymbol() for i in range(target_mol.GetNumAtoms())]
        target_coords = [list(target_mol.GetConformer().GetAtomPosition(i)) for i in range(target_mol.GetNumAtoms())]
        
        # Query target atoms against the reference tree
        distances, indices = ref_tree.query(target_coords, k=level)

        rev = {}
        for i in range(len(target_coords)):
        # Look through the closest matches
            found_match = False
            for j in range(level):
                d = distances[i][j]
                idx = indices[i][j]
                # Check if this neighbor satisfies the constraints
                if d <= cutoff and target_element[i] == ref_element[idx]:
                    rev[i+1] = int(idx) + 1
                    found_match = True
                    break # Stop looking once you find the best valid match
            if not found_match:
                rev[i+1] = None

        # forward mapping : Reference -> Target (One-to-One)
        # We initialize with None to show no mapping exists
        fwd = {i+1: None for i in range(ref_mol.GetNumAtoms())}
        for t_idx, r_idx in rev.items():
            if r_idx is not None:
                fwd[r_idx] = t_idx # This overwrites if multiple found, keeping the last one
        
        key = f"{target_file.split('.')[0]}_map"
        star_map[key] = {'forward': fwd, 'reverse': rev}
        
    return star_map

# Usage
#reference = 'reference_ligand.sdf'
#targets = ['B.sdf', 'C.sdf', 'D.sdf']
#mapping_data = build_star_mapping(reference, targets)
#with open('star_map_mapping.yaml', 'w') as f:
#    yaml.dump(mapping_data, f)

def get_corresponding_atoms(ref_lig_file, target_sdf_list, cutoff=0.5):
    return build_star_mapping(ref_lig_file, target_sdf_list, cutoff)

def get_corresponding_atoms_molpair(ref_mol, target_mol, cutoff=0.5, level = 3):
    # Load the reference ligand
    ref_element = [ref_mol.GetAtomWithIdx(i).GetSymbol() for i in range(ref_mol.GetNumAtoms())]
    ref_coords = [list(ref_mol.GetConformer().GetAtomPosition(i)) for i in range(ref_mol.GetNumAtoms())]
    
    # Build the reference tree once
    ref_tree = KDTree(ref_coords)
    
    target_element = [target_mol.GetAtomWithIdx(i).GetSymbol() for i in range(target_mol.GetNumAtoms())]
    target_coords = [list(target_mol.GetConformer().GetAtomPosition(i)) for i in range(target_mol.GetNumAtoms())]
        
    # Query target atoms against the reference tree
    distances, indices = ref_tree.query(target_coords, k=level)

    rev = {}
    for i in range(len(target_coords)):
    # Look through the closest matches
        found_match = False
        for j in range(level):
            d = distances[i][j]
            idx = indices[i][j]
            # Check if this neighbor satisfies the constraints
            if d <= cutoff and target_element[i] == ref_element[idx]:
                rev[i+1] = int(idx) + 1
                found_match = True
                break # Stop looking once you find the best valid match
        if not found_match:
            rev[i+1] = None

    # forward mapping : Reference -> Target (One-to-One)
    # We initialize with None to show no mapping exists
    fwd = {i+1: None for i in range(ref_mol.GetNumAtoms())}
    for t_idx, r_idx in rev.items():
        if r_idx is not None:
            fwd[r_idx] = t_idx # This overwrites if multiple found, keeping the last one

    return {'forward': fwd, 'reverse': rev}

if __name__ == '__main__':
    parser = argparse.ArgumentParser()

    #required arguments
    parser.add_argument('--refligFile',        help='The structure file of the reference ligand usually in SDF format', required=True)
    parser.add_argument('--mapYAMLoutFile',    help='The yaml-formatted file where to save the mappings.', type=str, required=True)
    #optional arguments
    parser.add_argument('--cutoff',            help='The distance cutoff in Angstroms', type=float, default=1.0)
    parser.add_argument('--ligFilesGlob',      help='A glob pattern to find all the other ligands', default='*.sdf')

    #dictionary of arguments
    args = vars(parser.parse_args())

    #list of ligand files
    p = Path('.')
    # .glob() returns a generator (efficient for thousands of files)
    # use list() if you need to sort them or access them by index
    ligfiles_path = list(p.glob(args['ligFilesGlob']))
    #to access the file names:
    lig_files = [f.name for f in ligfiles_path]
    
    ref_lig_file = args['refligFile']
    mapping_data = get_corresponding_atoms(args['refligFile'], lig_files, args['cutoff'])

    #writes the alignments to a yaml file
    with open(args['mapYAMLoutFile'], 'w') as file:
        yaml.dump(mapping_data, file, default_flow_style=None, width=1000000, sort_keys=False)
