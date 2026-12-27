Frame-Based Alchemical Transfer RBFE for JNK1 (`18635-1` to `18658-1`)
----------------------------------------------------------------------

In this tutorial, we use an automated workflow to calculate the relative binding free energy (RBFE) between the congeneric JNK1 inhibitors `18635-1` and `18658-1` using the frame-based alchemical transfer (ATF) method with multiple simultaneous R-group transformations.

The transformation `jnk1-18635-1-18658-1` transfers three variable R-group sidechains between `18635-1` and `18658-1` using local coordinate frames defined by three 3-atom anchor groups on each ligand, while keeping the shared core atoms mapped between the two ligands.

We assume that a version of OpenMM supporting frame-based ATM coordinate transfers (`ParticleFrameDisplacement`) and the latest AToM-OpenMM package and its dependencies are available in a `conda` environment (see the [README](../../../README.md)), and that the `examples` folder is available under `$HOME/AToM-OpenMM/examples`. Adjust this pathname as needed.

## For the Impatient

Run the workflow:

```bash
cd $HOME/AToM-OpenMM/examples/RBFE/atf-jnk1
bash ./scripts/setup-atm.sh
cd complexes

# run the job on a SLURM cluster
for i in jnk1-* ; do ( cd $i && sbatch ./run.sh ) ; done

# without a SLURM cluster
# for i in jnk1-* ; do ( cd $i && bash ./run.sh > ${i}.log 2>&1 ) ; done
```

Collect the results once the simulation has completed:

```bash
cd $HOME/AToM-OpenMM/examples/RBFE/atf-jnk1/complexes
for i in jnk1-* ; do ( echo $i && tail -2 ${i}/${i}.log ) ; done
```

## Tell me More: I Want to Adapt This to my System

### Input Files

This automated workflow assumes that the `sdf` files of the ligands are stored in the `ligands/` subdirectory (`18635-1.sdf` and `18658-1.sdf`) and the PDB file of the receptor is stored in the `receptor/` subdirectory (`jnk1.pdb`). The receptor structure should be fully prepared, including hydrogen atoms, and the congeneric ligands should be docked and aligned on their common core in the binding site.

The workflow is controlled by [`setup-settings.sh`](scripts/setup-settings.sh) in the `scripts/` folder. This file specifies:

- `receptor`: the basename of the receptor PDB file (`jnk1`, corresponding to `receptor/jnk1.pdb`).
- `multiple_mutations`: an array of ligand-pair specifications with `2 + 4*k` space-separated fields for `k >= 1` simultaneous R-group transformation sites:
  `lig1 lig2 anchors_lig1_1 ... anchors_lig1_k sidechain_lig1_1 ... sidechain_lig1_k anchors_lig2_1 ... anchors_lig2_k sidechain_lig2_1 ... sidechain_lig2_k`
  All atom indices are 1-indexed according to each ligand's SDF file. Each anchor entry specifies 3 comma-separated core atoms defining the local frame for the corresponding R-group; each sidechain entry specifies the comma-separated variable atoms for that site (or `none` / `[]` for an empty sidechain).

### System Preparation

```bash
cd $HOME/AToM-OpenMM/examples/RBFE/atf-jnk1
bash ./scripts/setup-atm.sh
```

The `setup-atm.sh` script performs the following actions:

- Parses each entry in `multiple_mutations` from `scripts/setup-settings.sh`.
- Creates a simulation directory under `complexes/` named `jnk1-18635-1-18658-1`.
- Generates a `run.sh` launch script from `scripts/run_template.sh` that can be submitted to SLURM or run directly with `bash`.
- Generates a `vmd_template.in` visualization script from `scripts/vmd_template.in` populated with the anchor and sidechain atom lists.

When `run.sh` launches `scripts/run-atf.py`, the script builds the solvated system (`jnk1-18635-1-18658-1.pdb` and `jnk1-18635-1-18658-1_sys.xml`) and derives the system-specific control parameters written to `jnk1-18635-1-18658-1.yaml`. The key parameters and how they are constructed are described below.

#### Common, Variable, and Anchor Atom Sets

From the generated PDB topology, `run-atf.py` extracts the global 0-indexed atom lists of the bound ligand residue (`L1`, stored as `LIGAND1_ATOMS`) and the unbound ligand residue (`L2`, stored as `LIGAND2_ATOMS`), and partitions each ligand into common core atoms and variable R-group regions:

- **`LIGAND1_VAR_ATOMS` and `LIGAND2_VAR_ATOMS`**: Lists of lists of global 0-indexed topology atom indices defining the variable sidechain (R-group) regions of each ligand (three regions in `jnk1-18635-1-18658-1`). They are derived by taking the 1-indexed per-ligand sidechain lists from `setup-settings.sh` (passed via `--LIG1sidechainAtoms` and `--LIG2sidechainAtoms`), converting them to 0-indexed ligand-local offsets, and indexing into `LIGAND1_ATOMS` and `LIGAND2_ATOMS`. During the alchemical transfer, each atom in variable region $k$ is mapped to the other ligand using a rigid-body frame transformation (`ParticleFrameDisplacement`) between the $k$-th local anchor frames of `L1` and `L2`.
- **`ALIGN_LIGAND1_REF_ATOMS` and `ALIGN_LIGAND2_REF_ATOMS`**: Lists of lists of 0-indexed ligand-local atom indices (relative to the first atom of each ligand), with three core anchor atoms per variable region. They are derived directly from the 1-indexed anchor triplets in `--LIG1anchorAtoms` and `--LIG2anchorAtoms` (subtracting 1). Each triplet defines a right-handed local coordinate frame (origin, axis, and plane) anchored to the common core for the corresponding variable R-group. Because `LIGAND1_ATTACH_ATOM` and `LIGAND2_ATTACH_ATOM` are not set, `AToM-OpenMM` uses `ALIGN_LIGAND1_REF_ATOMS` and `ALIGN_LIGAND2_REF_ATOMS` to activate frame-based variable displacements (`ParticleFrameDisplacement`).
- **`LIGAND1_COMMON_ATOMS` and `LIGAND2_COMMON_ATOMS`**: Global 0-indexed atom lists of the shared core atoms in one-to-one correspondence between `L1` and `L2`. In `run-atf.py`, ligand 1's common atoms are all atoms not included in any `LIGAND1_VAR_ATOMS` list; each common atom is then paired with its closest same-element counterpart in ligand 2 by `get_corresponding_atoms_molpair` in `scripts/find_corresponding_atoms.py` (using a KD-tree with a `0.75 Å` cutoff on the aligned input SDF coordinates). `run-atf.py` verifies that the common and variable sets form a complete, non-overlapping partition of both ligands before converting them to global indices. During the alchemical transfer, paired common atoms directly swap coordinates (`ParticleOffsetDisplacement`).

#### Receptor Internal Frame and Binding Site Volume

To allow the receptor–ligand complex and unbound ligand to translate and rotate freely without biasing the binding pose, the binding site volume is defined relative to an internal coordinate frame of the receptor:

- **`RCPT_FRAME_ATOMS_O` (also `RCPT_CM_ATOMS` and `POS_RESTRAINED_ATOMS`), `RCPT_FRAME_ATOMS_Z`, and `RCPT_FRAME_ATOMS_Y`**: `run-atf.py` selects all Cα atoms belonging to the receptor chains specified in `RCPT_CHAIN_NAMES` (`['A']` in `scripts/defaults.yaml`, excluding the JIP1 peptide chain `F`) and calls `get_selected_principal_groups` to partition them along the receptor's principal axes into three atom groups defining the origin (`O`), $z$-axis (`Z`), and $yz$-plane (`Y`) of a receptor-fixed frame.
- **`LIGOFFSET`**: The initial vector from the center of mass of `RCPT_FRAME_ATOMS_O` to the center of mass of the bound ligand (`LIGAND1_CM_ATOMS`, all atoms of `L1`).
- Using `RCPT_FRAME_ATOMS_O`, `RCPT_FRAME_ATOMS_Z`, `RCPT_FRAME_ATOMS_Y`, and `LIGOFFSET`, `AToM-OpenMM` applies a flat-bottom spherical restraint (`VsiteRestraintForceCMCMInternal`) confining the center of mass of `L1` within a sphere of radius `CM_TOL` (`3.5 Å`, force constant `CM_KF = 25.0 kcal/mol/Å²`) centered at `LIGOFFSET` in the receptor's internal frame.

#### Exclusion Potential for the Unbound Ligand

- **`EXCLUSION_POT_MOL1_INDEXES` and `EXCLUSION_POT_MOL2_INDEXES`**: `run-atf.py` assigns all heavy (non-hydrogen) atoms of the receptor (`RCPT_CHAIN_NAMES`) **together with** all heavy atoms of the bound ligand (`L1`) to `EXCLUSION_POT_MOL1_INDEXES`, and all heavy atoms of the unbound ligand (`L2`) to `EXCLUSION_POT_MOL2_INDEXES`.
- `AToM-OpenMM` uses these index sets to add a short-ranged, purely repulsive nonbonded potential (`ExclusionForce`, default $4\varepsilon(\sigma/r)^6$ with $\sigma = 6.0\ \text{Å}$ and $\varepsilon = 1.0\ \text{kcal/mol}$, smoothly switched to zero at the nonbonded cutoff) between `MOL1` and `MOL2`. This keeps the freely diffusing unbound ligand (`L2`) from approaching or colliding with the receptor or the bound ligand (`L1`) in the solvent box. When the exclusion potential is enabled, no VSite restraint is applied to `L2`.

#### Zero Alignment Restraints (`ALIGN_KF_SEP`, `ALIGN_K_THETA`, `ALIGN_K_PSI`)

In `scripts/defaults.yaml`, the ligand–ligand alignment restraint force constants `ALIGN_KF_SEP`, `ALIGN_K_THETA`, and `ALIGN_K_PSI` are all set to `0.0`. In standard dual-topology ATM with purely translational displacements, these restraints are required to maintain the relative orientation and separation of `L2` with respect to `L1` so that translating `L2` into the binding site produces a well-aligned pose. With frame-based coordinate transfer, however, common core atoms are swapped one-to-one and each variable R-group is rigidly transformed from its local 3-atom anchor frame on one ligand onto the corresponding anchor frame on the other ligand. Because the frame transformation automatically accounts for arbitrary rigid-body rotations and translations between `L1` and `L2`, no ligand–ligand alignment restraints are needed, allowing `L2` to tumble and diffuse freely in bulk solvent.

#### Mass Scaling of Variable and Anchor Atoms (`VAR_ATOMS_MASS_SCALE`)

`VAR_ATOMS_MASS_SCALE` (set to `4.0` in `scripts/defaults.yaml`) multiplies the atomic masses of all variable atoms (`LIGAND1_VAR_ATOMS`, `LIGAND2_VAR_ATOMS`) and all frame-defining anchor atoms (`ALIGN_LIGAND1_REF_ATOMS`, `ALIGN_LIGAND2_REF_ATOMS`) by that factor during simulation. Because a variable atom's transformed coordinates depend nonlinearly on the positions of its three anchor atoms, forces acting on transferred variable atoms in the perturbed state propagate back onto the anchor triplet via lever-arm derivatives; rapid bond and angle vibrations of light anchor and variable atoms can amplify these forces and destabilize MD integration. Scaling up the masses of the anchor and variable atoms damps these high-frequency motions and improves numerical stability (especially together with the `0.001 ps` `TIME_STEP`) without changing equilibrium configurational averages or the calculated relative binding free energy $\Delta\Delta G$, since momentum-space integrals cancel between end states.

### Execution and Free Energy Analysis

The `run.sh` script executes `scripts/run-atf.py`, which performs the following tasks:

- Loads the default control options from `scripts/defaults.yaml` (including the alchemical schedule, `VAR_ATOMS_MASS_SCALE`, `TIME_STEP`, and `LIGAND_FORCE_FIELD`). `MAX_SAMPLES` is set to `10` per replica for quick tutorial runs; increase `MAX_SAMPLES` (e.g., to `100`–`270`) and `WALL_TIME` (and SLURM `-t` in `scripts/run_template.sh`) for quantitative calculations.
- Parses the explicit 1-indexed anchor and sidechain atom lists for both ligands and maps the remaining common core atoms between the two ligands using `scripts/find_corresponding_atoms.py`.
- Determines an optimal initial displacement vector for the unbound ligand and builds the solvated OpenMM system (`jnk1-18635-1-18658-1.pdb` and `jnk1-18635-1-18658-1_sys.xml`).
- Computes the global topology indices for common, variable, anchor, receptor frame, and exclusion-potential atom sets, writes `jnk1-18635-1-18658-1.yaml`, and creates `vmd.in`.
- Runs `rbfe_structprep` for minimization, thermalization, annealing, and equilibration, followed by `rbfe_production` for asynchronous Hamiltonian replica exchange.
- Runs UWHAM analysis via `calculate_uwham_from_rundir` and writes a quality assessment plot (`jnk1-18635-1-18658-1.png`).

After or during production, you can visualize the trajectories with VMD:

```bash
cd $HOME/AToM-OpenMM/examples/RBFE/atf-jnk1/complexes/jnk1-18635-1-18658-1
vmd -f jnk1-18635-1-18658-1_0.pdb `/bin/ls -v r*/*xtc` -e vmd.in
```
