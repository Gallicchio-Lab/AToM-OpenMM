# Theory

This page summarizes the theoretical ideas behind the Alchemical Transfer Method (ATM) as implemented in AToM-OpenMM. It follows the treatment in Prof. Gallicchio's group note, [The Science Behind AToM](https://www.compmolbiophysbc.org/atom-openmm/the-science-behind-atom), with formatting adapted for this documentation.

## Alchemical Free Energy Perturbation

Alchemical free energy methods connect two thermodynamic states with a parameterized potential energy function. Let \(U_0(x)\) be the reference potential and \(U_1(x)\) be the perturbed potential for coordinates \(x\). The perturbation energy is

\[
u(x) = U_1(x) - U_0(x).
\]

An alchemical potential \(U_\lambda(x)\) interpolates between the two endpoints as the progress variable \(\lambda\) changes from 0 to 1. Samples collected at multiple alchemical states are combined with a free energy estimator, such as UWHAM, to estimate the free energy difference.

For binding, the reference state can be viewed as the ligand interacting with solvent, while the perturbed state corresponds to the ligand interacting with the receptor binding site.

## Alchemical Transfer

ATM differs from conventional alchemical approaches because it changes coordinates rather than force-field parameters. Instead of gradually turning interaction parameters on and off, ATM evaluates the energy change associated with transferring a ligand from one position to another.

For ABFE, the coordinate transformation translates the ligand from a solvent position into the binding site. If \(T\) denotes that transfer operation, the perturbed potential can be written schematically as

\[
U_1(x) = U_0(Tx),
\]

and the perturbation energy becomes

\[
u(x) = U_0(Tx) - U_0(x).
\]

The same idea extends to RBFE. One ligand is placed in solution and another in the binding site, and the alchemical coordinate transformation swaps their positions. ABFE and RBFE therefore use the same underlying idea: the physical meaning changes from translation of one ligand to coordinate swapping of two molecular partners.

Because the transformation is applied to coordinates, ATM can use standard molecular topologies and standard OpenMM energy functions. This is one of the central advantages of the method: it can be applied with any potential energy function &mdash; fixed-charge and polarizable potentials, neural network potentials, implicit solvent models, etc.&mdash; without any customization and with standard chemical topologies. 

## Perturbation Function

AToM-OpenMM expresses the alchemical potential as

\[
U_\lambda(x) = U_0(x) + W_\lambda(u(x)),
\]

where \(W_\lambda(u)\) is the alchemical perturbation function. It must satisfy the endpoint conditions

\[
W_0(u) = 0,
\qquad
W_1(u) = u.
\]

A simple choice is the linear perturbation

\[
W_\lambda(u) = \lambda u.
\]

AToM-OpenMM commonly uses a softplus perturbation function instead:

\[
W_\lambda(u) =
\frac{\lambda_2-\lambda_1}{\alpha}
\ln \left[1+\exp\left(-\alpha(u-u_0)\right)\right]
+ \lambda_2 u + w_0.
\]

The parameters `LAMBDA1`, `LAMBDA2`, `ALPHA`, `U0`, and `W0COEFF` are functions of \(\lambda\) and define the achemical schedule. The softplus form behaves linearly at low and high perturbation energies, but it can use different slopes in those regimes. The linear perturbation is recovered when \(\lambda_1=\lambda_2=\lambda\).

This extra flexibility helps build smoother alchemical paths and improves overlap between neighboring states.

## Soft-Core Perturbation Energy

Alchemical binding calculations can suffer from endpoint singularities when atoms overlap. In ATM, large perturbation energies appear when a coordinate transfer places a ligand into a region already occupied by receptor or solvent atoms. Conventional approaches often address this with soft-core pair potentials.

AToM instead applies a soft-core mapping to the perturbation energy itself. The raw perturbation energy \(u\) is replaced by a bounded value \(u_\mathrm{sc}(u)\) before it is passed to \(W_\lambda\). In AToM-OpenMM, the relevant keywords are:

| Keyword | Role |
| --- | --- |
| `UMAX` | Upper bound approached by the soft-core perturbation energy. |
| `UBCORE` | Energy threshold below which the raw perturbation energy is left unchanged. |
| `ACORE` | Shape parameter controlling the smooth transition into the capped regime. |

For \(u \le U_\mathrm{bcore}\), the mapping leaves \(u\) unchanged. For larger values, it smoothly compresses the high-energy tail toward \(U_\mathrm{max}\). This preserves ordinary perturbation energies while preventing rare atomic-overlap samples from dominating averages.

The important conceptual point is that the soft-core transformation is applied to the scalar perturbation energy, not to every pair interaction in the force field. This keeps the method compatible with standard OpenMM potentials and avoids the need to re-evaluate stored configurations with a different lambda-dependent force field for multi-state free energy estimation.

## Two Legs in Explicit Solvent

In explicit solvent, the full transformation is split into two alchemical legs. The split is used because a direct path all the way from one endpoint to the other can create severe solvent-ligand overlap near the opposite endpoint.

The first leg starts from the reference endpoint and proceeds to an alchemical intermediate near \(\lambda=1/2\). For a linear path, the intermediate has the symmetric form

\[
U_{1/2}(x) = \frac{1}{2}U_0(x) + \frac{1}{2}U_1(x).
\]

In this state, the transferred ligand has partial interaction with both environments. This avoids the most severe endpoint overlap problem while preserving a well-defined thermodynamic connection.

The second leg starts from the opposite endpoint and proceeds back to the same intermediate. If \(u(x)=U_1(x)-U_0(x)\), then the second leg uses the opposite perturbation, \(-u(x)\). If \(\Delta G_1\) and \(\Delta G_2\) are the free energy differences from the two endpoints to the intermediate, the binding free energy is obtained from their difference:

\[
\Delta G_b = \Delta G_1 - \Delta G_2.
\]

AToM-OpenMM marks the two legs with the `DIRECTION` schedule parameter. The `INTERMEDIATE` schedule parameter identifies states at the shared alchemical midpoint.

The soft-core mapping does not change the physical endpoint potentials. At the intermediate, the mapping should also leave relevant perturbation energies unchanged; in practice, this is checked by confirming that intermediate-state perturbation energies stay below the soft-core threshold.

## Relative Binding Free Energies

The same two-leg construction applies to RBFE. The endpoints correspond to opposite ligand placements: one ligand in solution and the other in the binding site, then the reverse placement. The intermediate is a nonphysical but useful alchemical state in which both partners partially interact with both environments.

AToM computes the perturbation energy by comparing energies before and after the coordinate swap. Because each energy evaluation places the ligands in different positions, the two ligands are not interpreted as directly interacting with each other in the intermediate state.

This is why ATM can treat ABFE and RBFE with a unified coordinate-transfer framework. Translation, swapping, and the variable-displacement workflows used by current examples are different coordinate transformations built around the same free energy machinery.

## Capped Pair Potentials for cuPotential ATM

As described above, ATM resolves endpoint singularities at the level of the total perturbation energy \(u = U_1 - U_0\) via the scalar soft-core function \(u_\mathrm{sc}(u)\). When running on stock OpenMM, standard uncapped pair potentials can be evaluated inside `ATMForce` directly.

When NVIDIA cuPotential (`nv_openmm_plugin`) is enabled inside `ATMForce`, however, severe atomic overlaps (\(r \to 0\)) in the displaced state can produce raw \(r^{-12}\) Lennard-Jones pair energies that exceed cuPotential's internal 32-bit fixed-point direct-space accumulator range, causing integer wrap-around into large negative energies that bypass ATM's scalar soft-core. In addition, oppositely charged atoms overlapping zero-LJ sites (such as TIP3P water hydrogens with \(\varepsilon = 0\)) can produce divergent negative Coulomb energies as \(r \to 0\).

To prevent both issues while preserving cuPotential's GPU acceleration and exact equilibrium energetics, AToM-OpenMM replaces the short-range pair potential inside `ATMForce` (on the cuPotential path only) with a \(C^1\)-smooth capped pair potential.

### Capped Lennard-Jones Potential

For a pair of atoms with Lorentz&ndash;Berthelot combining parameters \(\sigma = \frac{1}{2}(\sigma_1 + \sigma_2)\) and \(\varepsilon = \sqrt{\varepsilon_1 \varepsilon_2}\), define the join radius

\[
r_0 = \max\!\left(c_\mathrm{LJ}\,\sigma,\ 10^{-4}\ \mathrm{nm}\right),
\qquad
s_6 = c_\mathrm{LJ}^{-6},
\qquad
s_{12} = s_6^2 = c_\mathrm{LJ}^{-12},
\]

where \(c_\mathrm{LJ} \in (0, 1)\) is controlled by `CUPOTENTIAL_CAP_LJ_FACTOR` (default \(0.63\)). The capped 12&ndash;6 Lennard-Jones pair energy is

\[
u_\mathrm{LJ}^\mathrm{cap}(r) =
\begin{cases}
4\varepsilon \left[\left(\dfrac{\sigma}{r}\right)^{12} - \left(\dfrac{\sigma}{r}\right)^6\right], & r \ge r_0, \\[12pt]
4\varepsilon(s_{12} - s_6) + 12\varepsilon(2s_{12} - s_6)\left[1 - \left(\dfrac{r}{r_0}\right)^2\right], & r < r_0.
\end{cases}
\]

At the join radius \(r = r_0\), both the energy and its radial derivative match the standard 12&ndash;6 potential continuously (\(C^1\) smooth):

\[
u_\mathrm{LJ}^\mathrm{cap}(r_0) = 4\varepsilon(s_{12} - s_6),
\qquad
\left.\frac{\mathrm{d}u_\mathrm{LJ}^\mathrm{cap}}{\mathrm{d}r}\right|_{r=r_0} = -\frac{24\varepsilon(2s_{12} - s_6)}{r_0}.
\]

Inside the core (\(r < r_0\)), the energy rises smoothly to a finite maximum \(u_\mathrm{LJ}^\mathrm{cap}(0) = 4\varepsilon(7s_{12} - 4s_6)\), and the radial force decreases linearly to zero as \(r \to 0\):

\[
F_\mathrm{LJ}^\mathrm{cap}(r) = -\frac{\mathrm{d}u_\mathrm{LJ}^\mathrm{cap}}{\mathrm{d}r} = \frac{24\varepsilon(2s_{12} - s_6)}{r_0^2}\, r
\qquad (r < r_0).
\]

When the source `NonbondedForce` enables OpenMM's quintic switching function on \([r_\mathrm{sw}, r_c)\), the same switching factor \(S(r) = 1 - 6x^5 + 15x^4 - 10x^3\) with \(x = (r - r_\mathrm{sw}) / (r_c - r_\mathrm{sw})\) multiplies \(u_\mathrm{LJ}^\mathrm{cap}(r)\) for \(r \in [r_\mathrm{sw}, r_c)\). Long-range dispersion corrections (when enabled) are evaluated from the standard un-capped \(r \ge r_c\) tail.

### Capped Coulomb Potential

When `CUPOTENTIAL_ATM_CAP_MODE` is `"both"` (the default), the full unsplit Coulomb interaction is capped below the join radius \(r_q\) (`CUPOTENTIAL_CAP_COULOMB_RADIUS`, default \(0.08\ \mathrm{nm}\)) by the electrostatic potential of a uniformly charged sphere of radius \(r_q\):

\[
u_\mathrm{Coul}^\mathrm{cap}(r) =
\begin{cases}
k_e \dfrac{q_1 q_2}{r}, & r \ge r_q, \\[12pt]
k_e \dfrac{q_1 q_2}{r_q}\left[\dfrac{3}{2} - \dfrac{1}{2}\left(\dfrac{r}{r_q}\right)^2\right], & r < r_q,
\end{cases}
\]

where \(k_e = \frac{1}{4\pi\varepsilon_0} = 138.93545764498\ \mathrm{kJ\cdot nm\cdot mol^{-1}\cdot e^{-2}}\). At \(r = r_q\), both the energy and its radial derivative match \(k_e q_1 q_2 / r\) identically:

\[
u_\mathrm{Coul}^\mathrm{cap}(r_q) = k_e \frac{q_1 q_2}{r_q},
\qquad
\left.\frac{\mathrm{d}u_\mathrm{Coul}^\mathrm{cap}}{\mathrm{d}r}\right|_{r=r_q} = -k_e \frac{q_1 q_2}{r_q^2}.
\]

At \(r \to 0\), the energy approaches the finite limit \(\frac{3}{2} k_e q_1 q_2 / r_q\) and the radial force \(F_\mathrm{Coul}^\mathrm{cap}(r) = k_e q_1 q_2 r / r_q^3\) vanishes smoothly.

In cuPotential's custom lattice-sum mode (`LatticeSumInteraction` with `Prolate` or `Ewald`/`PME` splitting), cuPotential takes the full unsplit pair potential \(u_\mathrm{Coul}^\mathrm{cap}(r) + S(r)\,u_\mathrm{LJ}^\mathrm{cap}(r)\) and automatically subtracts the smooth, finite reciprocal-space complement \(u_\mathrm{LR}(r)\) in direct space while evaluating the long-range periodic sum on the reciprocal mesh. Because \(u_\mathrm{LR}(r)\) is finite at \(r = 0\), the direct-space interaction remains bounded everywhere.

### Effect on Physical States

With the default parameters \(c_\mathrm{LJ} = 0.63\) and \(r_q = 0.08\ \mathrm{nm}\):

- For a typical heavy-atom diameter \(\sigma = 0.33\ \mathrm{nm}\), the LJ core begins at \(r_0 \approx 0.21\ \mathrm{nm}\), where the un-capped LJ repulsion already exceeds \(50\ \mathrm{kJ/mol}\) (\(\sim 20\,k_\mathrm{B}T\) at \(300\ \mathrm{K}\)) and rises to \(\sim 3 \times 10^3\ \mathrm{kJ/mol}\) at \(r = 0\) (well above `UBCORE` yet orders of magnitude below cuPotential's 32-bit overflow limit).
- Equilibrium thermal configurations at the physical endpoints (\(\lambda = 0, 1\)) and relaxed intermediate states do not sample \(r < r_0\) or \(r < r_q\), so their energies and forces match the un-capped Hamiltonian to within the PME/Prolate mesh tolerance.

## Practical Connections

The theory maps directly onto the workflow keywords:

| Concept | AToM-OpenMM keywords |
| --- | --- |
| Alchemical states | `LAMBDAS`, `DIRECTION`, `INTERMEDIATE` |
| Softplus perturbation | `LAMBDA1`, `LAMBDA2`, `ALPHA`, `U0`, `W0COEFF` |
| Soft-core perturbation energy | `UMAX`, `ACORE`, `UBCORE` |
| Coordinate transfer | `DISPLACEMENT`, `LIGOFFSET`, ligand atom selections |
| Binding-site frame and restraints | `RCPT_CM_ATOMS`, `RCPT_FRAME_ATOMS_*`, `CM_KF`, `CM_TOL` |
| cuPotential acceleration and capped pair potentials | `USE_CUPOTENTIAL`, `CUPOTENTIAL_METHOD`, `CUPOTENTIAL_BOX_SAFETY_FACTOR`, `CUPOTENTIAL_ATM_CAP_MODE`, `CUPOTENTIAL_CAP_LJ_FACTOR`, `CUPOTENTIAL_CAP_COULOMB_RADIUS` |

For the workflow-level meaning of these keywords, see [Configuration Files](../user-guide/configuration.md).

## Source and Further Reading

This page is a documentation-oriented summary of [The Science Behind AToM](https://www.compmolbiophysbc.org/atom-openmm/the-science-behind-atom). The original page includes additional figures and CHK1 animations illustrating ligand transfer and coordinate swapping.
