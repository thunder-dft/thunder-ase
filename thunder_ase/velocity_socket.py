"""Opt-in Fireball extension to ASE's i-PI socket protocol."""

import numpy as np
from ase import units
from ase.calculators.calculator import all_changes
from ase.calculators.socketio import IPIProtocol, SocketIOCalculator, SocketServer


class VelocityIPIProtocol(IPIProtocol):
    """Append one native float64 (natoms, 3) array in Å/fs to each frame."""

    def calculate_atoms(self, atoms):
        self._outgoing_velocities = atoms.get_velocities()
        result = super().calculate(atoms.positions, atoms.cell)
        result['velocities'] = self._returned_velocities
        return result

    def sendposdata(self, cell, icell, positions):
        super().sendposdata(cell, icell, positions)
        self.send(self._outgoing_velocities * units.fs, np.float64)

    def sendrecv_force(self):
        response = super().sendrecv_force()
        if response[1].shape != self._outgoing_velocities.shape:
            raise ValueError('Fireball returned forces for a different number of atoms.')
        self._returned_velocities = self.recv(response[1].shape, np.float64) / units.fs
        return response


class VelocitySocketServer(SocketServer):
    """ASE server for a Fireball executable using the extended wire format."""

    def _accept(self):
        super()._accept()
        self.protocol = VelocityIPIProtocol(self.clientsocket, txt=self.log)
        self._received_first_frame = False

    def calculate(self, atoms):
        if self._closed:
            raise RuntimeError('The Fireball velocity socket server is closed.')
        if self.protocol is None:
            self._accept()

        result = self.protocol.calculate_atoms(atoms)
        # The companion Fireball driver discards the initial POSDATA velocity
        # during setup. Keep ASE's initial momenta, but expose the reply as-is.
        if self._received_first_frame:
            atoms.set_velocities(result['velocities'])
        self._received_first_frame = True
        return result


class VelocitySocketIOCalculator(SocketIOCalculator):
    """Expose raw received velocities in ``results['velocities']`` (ASE units)."""

    supported_changes = set(SocketIOCalculator.supported_changes) | {'velocities'}

    def launch_server(self):
        return self.closelater(VelocitySocketServer(
            port=self._port, unixsocket=self._unixsocket, timeout=self.timeout,
            log=self.log,
        ))

    def check_state(self, atoms, tol=1e-15):
        changes = super().check_state(atoms, tol=tol)
        if self.atoms is not None and not np.array_equal(
            self.atoms.get_velocities(), atoms.get_velocities()
        ):
            changes.append('velocities')
        return changes

    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        # ASE's cache snapshot is made before the server updates the atoms.
        # Treat that update as part of this frame, not as the next user change.
        self.atoms.set_momenta(atoms.get_momenta(), apply_constraint=False)
