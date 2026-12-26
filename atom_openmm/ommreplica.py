from __future__ import print_function
"""
Multiprocessing job transport for AsyncRE/OpenMM
"""
import os
import copy
import numpy as np
from openmm.unit import (
    is_quantity,
    kelvin,
    kilojoules_per_mole,
    kilocalories_per_mole,
    nanometers,
    picoseconds,
)
from openmm.app.internal.xtc_utils import xtc_write_frame, get_xtc_natoms
from openmm import unit

from atom_openmm.out_to_csv import (
    TRE_CSV_COLUMNS,
    ATM_CSV_COLUMNS,
    ATM_MULTISOFTPLUS_CSV_COLUMNS,
)

class OMMReplica(object):
    #
    # Holds and manages OpenMM state for a replica
    #
    def __init__(self, replica_id, basename, worker, logger, keywords):
        self._id = replica_id
        self.basename = basename
        self.worker = worker
        self.context = worker.context
        self.ommsystem = worker.ommsystem
        self.logger = logger
        self.keywords = keywords
        self.pot = None
        self.par = None
        self.cycle = 1
        self.stateid = None
        self.mdsteps = 0
        dt = self.ommsystem.MDstepsize
        self.dt_ps = float(dt.value_in_unit(picoseconds)) if is_quantity(dt) else float(dt)
        self.outfile = None
        self.safeckpt_file = "ckpt_is_valid"
        self.multisoftplus = False
        if keywords.get('LAMBDA3'):
            self.multisoftplus = True
        
        state = self.context.getState(getPositions=True, getVelocities=True)
        self.positions = state.getPositions(asNumpy=True).value_in_unit(unit.nanometers)
        self.velocities = state.getVelocities(asNumpy=True).value_in_unit(unit.nanometers/unit.picoseconds)
        self.contextchkpt = None #holds a complete state of the Context
        
        if not os.path.isdir('r%d' % self._id):
            os.mkdir('r%d' % self._id)
            
        self.open_out()
        #may override stateid, positions, etc.
        self.load_checkpoint()
        self.open_xtc()

    def set_state(self, stateid, par):
        self.stateid = int(stateid)
        self.par = copy.deepcopy(par)
        self.is_state_assigned = True
        self.update_context_from_state()
        
    def get_state(self):
        return (self.stateid, self.par)

    def get_energy(self):
        return self.pot

    def set_energy(self, pot):
        self.pot = copy.deepcopy(pot)
        
    def set_posvel(self, positions, velocities):
        self.positions[:] = positions
        self.velocities[:] = velocities

    def set_chkpt(self, chkpt):
        self.contextchkpt = chkpt

    def get_output_columns(self):
        raise NotImplementedError("Subclasses must define get_output_columns()")

    def open_out(self):
        outfilename = 'r%d/%s.csv' % (self._id, self.basename)
        legacy_out = 'r%d/%s.out' % (self._id, self.basename)
        if not os.path.isfile(outfilename) and os.path.isfile(legacy_out):
            self.logger.warning(
                "Found legacy output file %s without %s; writing new samples to %s. "
                "Convert legacy .out files with atm_out_to_csv before restarting if you want a single combined CSV.",
                legacy_out,
                outfilename,
                outfilename,
            )
        needs_header = (not os.path.isfile(outfilename)) or (os.path.getsize(outfilename) == 0)
        self.outfile = open(outfilename, 'a+')
        if self.outfile is None:
            self.logger.warning("unable to open outfile %s" % outfilename)
        elif needs_header:
            self.outfile.write(",".join(self.get_output_columns()) + "\n")
            self.outfile.flush()

    def load_checkpoint(self):
        override_safecheckpoint = self.keywords.get('OVERRIDE_SAFECHECKPOINT')
        ckptname = self.keywords.get('CHECKPOINT_FILE', f'{self.basename}_ckpt.xml')
        ckptfile = 'r%d/%s' % (self._id,ckptname)
        if os.path.isfile(ckptfile):
            if os.path.isfile(self.safeckpt_file) or (override_safecheckpoint is not None):
                self.logger.info("Loading checkpointfile %s" % ckptfile) 
                self.worker.simulation.loadState(ckptfile)
                self.update_state_from_context()
            else:
                self.logger.error("The simulation has been interrupted while writing the checkpoint files. The checkpoint files might be corrupted. Remove the replica directories and restart from scratch. Alternatively, force the loading of the checkpoint files by setting OVERRIDE_SAFECHECKPOINT in the control file.")
                raise ValueError('Bad checkpoints')

    def save_checkpoint(self):
        ckptname = self.keywords.get('CHECKPOINT_FILE', f'{self.basename}_ckpt.xml')
        ckptfile = 'r%d/%s' % (self._id,ckptname)
        if not os.path.isfile(self.safeckpt_file):#refuse to write checkpoint in unsafe mode
            self.update_context_from_state()
            self.worker.simulation.saveState(ckptfile)
        else:
            self.logger.warning("Refused attempt to save checkpoint file %s in unsafe mode. Remove file %s prior to writing checkpoints and restore it when done." % (ckptfile, self.safeckpt_file) )

    def open_xtc(self):
        xtcfilename = 'r%d/%s.xtc' % (self._id, self.basename)
        self.xtcfile = xtcfilename
        if os.path.isfile(self.xtcfile) and os.path.getsize(self.xtcfile) > 0:
            natoms = get_xtc_natoms(self.xtcfile.encode("utf-8"))
            expected = self.worker.topology.getNumAtoms()
            if natoms != expected:
                raise ValueError(
                    f"The number of atoms in the topology ({expected}) does not match "
                    f"the number of atoms in the XTC file ({natoms})"
                )

    def save_xtc(self, mdsteps=None):
        #TODO
        #boxsize options works only for NVT because the boxsize of the service worker
        #is not updated from the compute worker
        step = int(self.mdsteps if mdsteps is None else mdsteps)
        time_ps = float(step * self.dt_ps)

        positions = self.positions
        if is_quantity(positions):
            positions = positions.value_in_unit(nanometers)
        positions = np.asarray(positions, dtype=np.float32)
        if self.worker.topology.getNumAtoms() != len(positions):
            raise ValueError("The number of positions must match the number of atoms")
        if np.isnan(positions).any():
            raise ValueError("Particle position is NaN.")
        if np.isinf(positions).any():
            raise ValueError("Particle position is infinite.")
        if (np.abs(positions * 1000) > (2 ** 31 - 1)).any():
            raise ValueError("Particle position is too large for XTC format")

        boxsize = self.worker.simulation.context.getState().getPeriodicBoxVectors()
        if boxsize is not None:
            if is_quantity(boxsize):
                boxsize = boxsize.value_in_unit(nanometers)
            box_vectors = np.array(
                [
                    [
                        v.value_in_unit(nanometers).x,
                        v.value_in_unit(nanometers).y,
                        v.value_in_unit(nanometers).z,
                    ]
                    if is_quantity(v)
                    else [v.x, v.y, v.z]
                    for v in boxsize
                ],
                dtype=np.float32,
            )
        else:
            box_vectors = np.zeros((3, 3), dtype=np.float32)

        xtc_write_frame(
            self.xtcfile.encode("utf-8"),
            positions,
            box_vectors,
            np.float32(time_ps),
            np.int32(step),
        )

    def set_mdsteps(self, mdsteps):
        self.mdsteps = mdsteps

    def get_mdsteps(self):
        return self.mdsteps

    def set_cycle(self, cycle):
        self.cycle = cycle
        
    def get_cycle(self):
        return self.cycle

    def get_stateid(self):
        return self.stateid


class OMMReplicaTRE(OMMReplica):
    def get_output_columns(self):
        return TRE_CSV_COLUMNS

    def save_out(self):
        if self.pot is not None and self.par is not None:
            pot_energy = self.pot['potential_energy']
            temperature = self.par['temperature']
            temp_val = temperature / kelvin if is_quantity(temperature) else float(temperature)
            pot_val = pot_energy / kilojoules_per_mole if is_quantity(pot_energy) else float(pot_energy)
            time_ps = float(self.mdsteps * self.dt_ps)
            if self.outfile is not None:
                self.outfile.write(
                    "%d,%.6f,%d,%.6f,%.6f\n"
                    % (int(self.mdsteps), time_ps, int(self.stateid), temp_val, pot_val)
                )
                self.outfile.flush()

    def update_state_from_context(self):
        self.cycle = int(self.context.getParameter(self.ommsystem.parameter['cycle']))
        self.stateid = int(self.context.getParameter(self.ommsystem.parameter['stateid']))
        self.mdsteps = int(self.context.getParameter(self.ommsystem.parameter['mdsteps']))
        if self.par is None:
            self.par = {}
        self.par['temperature'] = self.context.getParameter(self.ommsystem.parameter['temperature'])*kelvin
        if self.pot is None:
            self.pot = {}
        self.pot['potential_energy'] = self.context.getParameter(self.ommsystem.parameter['potential_energy'])*kilojoules_per_mole
        state = self.context.getState(getPositions=True, getVelocities=True)
        self.positions = state.getPositions(asNumpy=True).value_in_unit(unit.nanometers)
        self.velocities = state.getVelocities(asNumpy=True).value_in_unit(unit.nanometers/unit.picoseconds)

    def update_context_from_state(self):
        self.context.setParameter(self.ommsystem.parameter['cycle'], self.cycle)
        self.context.setParameter(self.ommsystem.parameter['stateid'], self.stateid)
        self.context.setParameter(self.ommsystem.parameter['mdsteps'], self.mdsteps)
        if self.par is None:
            self.context.setParameter(self.ommsystem.parameter['temperature'], self.par['temperature']/kelvin)
        if self.pot is None:
            self.context.setParameter(self.ommsystem.parameter['potential_energy'], self.pot['potential_energy']/kilojoules_per_mole)

class OMMReplicaATM(OMMReplica):
    def get_output_columns(self):
        if self.multisoftplus:
            return ATM_MULTISOFTPLUS_CSV_COLUMNS
        return ATM_CSV_COLUMNS

    def get_output_data(self):
        # return the output data for current state as a tuple
        if self.pot is not None and self.par is not None:
            pot_energy = self.pot["potential_energy"]
            pert_energy = self.pot["perturbation_energy"]
            bias_energy = self.pot["bias_energy"]
            temperature = self.par["temperature"]
            lmbd1 = self.par["lambda1"]
            lmbd2 = self.par["lambda2"]
            lmbd3 = self.par["lambda3"]
            alpha = self.par["alpha"]
            uh = self.par["uh"]
            uh1 = self.par["uh1"]
            w0 = self.par["w0"]
            direction = int(round(self.par["atmdirection"]))
            time_ps = float(self.mdsteps * self.dt_ps)

            if self.multisoftplus:
                replica_state_data = (
                    int(self.mdsteps),
                    time_ps,
                    int(self.stateid),
                    temperature / kelvin,
                    direction,
                    lmbd1,
                    lmbd2,
                    lmbd3,
                    alpha * kilocalories_per_mole,
                    uh / kilocalories_per_mole,
                    uh1 / kilocalories_per_mole,
                    w0 / kilocalories_per_mole,
                    pot_energy / kilocalories_per_mole,
                    pert_energy / kilocalories_per_mole,
                    bias_energy / kilocalories_per_mole,
                )
            else:
                replica_state_data = (
                    int(self.mdsteps),
                    time_ps,
                    int(self.stateid),
                    temperature / kelvin,
                    direction,
                    lmbd1,
                    lmbd2,
                    alpha * kilocalories_per_mole,
                    uh / kilocalories_per_mole,
                    w0 / kilocalories_per_mole,
                    pot_energy / kilocalories_per_mole,
                    pert_energy / kilocalories_per_mole,
                    bias_energy / kilocalories_per_mole,
                )

            return replica_state_data
        else:
            self.logger.error("unable to save output")
            raise ValueError
    
    def save_out(self, data=None):
        if data is None:
            try:
                data = [self.get_output_data()]
            except ValueError:
                self.logger.error("unable to save output")
                return

        ndata = len(data[0])
        fmt = "%d,%.6f,%d,%.6f,%d" + ",%.6f" * (ndata - 5) + "\n"

        if self.outfile is not None:
            for line in data:
                self.outfile.write(fmt % line)
            self.outfile.flush()
        else:
            self.logger.warning("unable to save output")
        
    def update_state_from_context(self):
        self.cycle = int(self.context.getParameter(self.ommsystem.parameter['cycle']))
        self.stateid = int(self.context.getParameter(self.ommsystem.parameter['stateid']))
        self.mdsteps = int(self.context.getParameter(self.ommsystem.parameter['mdsteps']))
        if self.par is None:
            self.par = {}
        self.par['temperature'] = self.context.getParameter(self.ommsystem.parameter['temperature'])*kelvin
        self.par['lambda1'] = self.context.getParameter(self.ommsystem.atmforce.Lambda1())
        self.par['lambda2'] = self.context.getParameter(self.ommsystem.atmforce.Lambda2())
        if self.multisoftplus:
            self.par['lambda3'] = self.context.getParameter('Lambda3')
        else:
            self.par['lambda3'] = self.par['lambda2']
        self.par['alpha'] = self.context.getParameter(self.ommsystem.atmforce.Alpha())/kilojoules_per_mole
        self.par['uh'] = self.context.getParameter(self.ommsystem.atmforce.Uh())*kilojoules_per_mole
        if self.multisoftplus:
            self.par['uh1'] = self.context.getParameter('Uh1')*kilojoules_per_mole
        else:
            self.par['uh1'] = self.par['uh']
        self.par['w0'] = self.context.getParameter(self.ommsystem.atmforce.W0())*kilojoules_per_mole
        self.par['atmdirection'] = self.context.getParameter(self.ommsystem.atmforce.Direction())
        self.par['atmintermediate'] = self.context.getParameter(self.ommsystem.parameter['atmintermediate'])
        self.par[self.ommsystem.atmforce.Umax()] = self.context.getParameter(self.ommsystem.atmforce.Umax())*kilojoules_per_mole
        self.par[self.ommsystem.atmforce.Ubcore()] = self.context.getParameter(self.ommsystem.atmforce.Ubcore())*kilojoules_per_mole
        self.par[self.ommsystem.atmforce.Acore()] = self.context.getParameter(self.ommsystem.atmforce.Acore())
        if self.pot is None:
            self.pot = {}
        self.pot['potential_energy'] = self.context.getParameter(self.ommsystem.parameter['potential_energy'])*kilojoules_per_mole
        self.pot['perturbation_energy'] = self.context.getParameter(self.ommsystem.parameter['perturbation_energy'])*kilojoules_per_mole
        self.pot['bias_energy'] = self.context.getParameter(self.ommsystem.parameter['bias_energy'])*kilojoules_per_mole
        state = self.context.getState(getPositions=True, getVelocities=True)
        self.positions = state.getPositions(asNumpy=True).value_in_unit(unit.nanometers)
        self.velocities = state.getVelocities(asNumpy=True).value_in_unit(unit.nanometers/unit.picoseconds)

    def update_context_from_state(self):
        self.context.setParameter(self.ommsystem.parameter['cycle'], self.cycle)
        self.context.setParameter(self.ommsystem.parameter['stateid'], self.stateid)
        self.context.setParameter(self.ommsystem.parameter['mdsteps'], self.mdsteps)
        if self.par is not None:
            self.context.setParameter(self.ommsystem.parameter['temperature'], self.par['temperature']/kelvin)
            self.context.setParameter(self.ommsystem.atmforce.Lambda1(), self.par['lambda1'])
            self.context.setParameter(self.ommsystem.atmforce.Lambda2(), self.par['lambda2'])
            if self.multisoftplus:
                self.context.setParameter('Lambda3', self.par['lambda3'])
            self.context.setParameter(self.ommsystem.atmforce.Alpha(), self.par['alpha']*kilojoules_per_mole)
            self.context.setParameter(self.ommsystem.atmforce.Uh(), self.par['uh']/kilojoules_per_mole)
            if self.multisoftplus:
                self.context.setParameter('Uh1', self.par['uh1'])
            self.context.setParameter(self.ommsystem.atmforce.W0(), self.par['w0']/kilojoules_per_mole)
            self.context.setParameter(self.ommsystem.atmforce.Direction(), self.par['atmdirection'])
            self.context.setParameter(self.ommsystem.parameter['atmintermediate'], self.par['atmintermediate'])
            self.context.setParameter(self.ommsystem.atmforce.Umax(), self.par[self.ommsystem.atmforce.Umax()]/kilojoules_per_mole)
            self.context.setParameter(self.ommsystem.atmforce.Ubcore(), self.par[self.ommsystem.atmforce.Ubcore()]/kilojoules_per_mole)
            self.context.setParameter(self.ommsystem.atmforce.Acore(), self.par[self.ommsystem.atmforce.Acore()])
        if self.pot is not None:
            self.context.setParameter(self.ommsystem.parameter['potential_energy'], self.pot['potential_energy']/kilojoules_per_mole)
            self.context.setParameter(self.ommsystem.parameter['perturbation_energy'], self.pot['perturbation_energy']/kilojoules_per_mole)
            self.context.setParameter(self.ommsystem.parameter['bias_energy'], self.pot['bias_energy']/kilojoules_per_mole)
        self.context.setPositions(self.positions)
        self.context.setVelocities(self.velocities)
