"""Portable tests for the opt-in i-PI velocity extension."""

import socket
import threading

import numpy as np
from ase import Atoms, units
from ase.calculators.socketio import IPIProtocol

from thunder_ase.fireball import Fireball
from thunder_ase.velocity_socket import VelocityIPIProtocol


def test_velocity_frame_round_trips_angstrom_per_fs_over_socketpair():
    """Check both velocity payloads on a real local socket, without FIREBALL."""
    driver_sock, peer_sock = socket.socketpair()
    driver_sock.settimeout(5)
    peer_sock.settimeout(5)
    protocol = VelocityIPIProtocol(driver_sock)
    peer = IPIProtocol(peer_sock)
    atoms = Atoms("H2", positions=[[0, 0, 0], [1, 0, 0]], cell=[5, 5, 5])

    # ASE stores velocities in its internal time unit.  The extension's wire
    # format is explicitly Angstrom/fs, so use nonzero, non-round values.
    sent_angstrom_per_fs = np.array([[0.013, -0.027, 0.041],
                                     [-0.052, 0.064, -0.076]])
    atoms.set_velocities(sent_angstrom_per_fs / units.fs)
    returned_angstrom_per_fs = np.array([[-0.019, 0.023, 0.037],
                                         [0.043, -0.059, 0.071]])
    peer_error = []

    def fake_peer():
        try:
            assert peer.recvmsg() == "STATUS"
            peer.sendmsg("READY")
            assert peer.recvmsg() == "POSDATA"
            _cell, _icell, positions = peer.recvposdata()
            received_velocities = peer.recv((2, 3), np.float64)
            np.testing.assert_allclose(positions, atoms.positions)
            np.testing.assert_allclose(received_velocities,
                                       sent_angstrom_per_fs, rtol=0, atol=1e-14)

            assert peer.recvmsg() == "STATUS"
            peer.sendmsg("HAVEDATA")
            assert peer.recvmsg() == "GETFORCE"
            # The velocity extension follows the standard FORCEREADY fields,
            # including any implementation-specific extra bytes.
            peer.sendforce(energy=0.25, forces=np.zeros((2, 3)),
                           virial=np.zeros((3, 3)),
                           morebytes=np.array([7, 9], dtype=np.int8))
            peer.send(returned_angstrom_per_fs, np.float64)
        except BaseException as exc:  # propagate thread assertions to pytest
            peer_error.append(exc)
        finally:
            peer_sock.close()

    thread = threading.Thread(target=fake_peer, daemon=True)
    thread.start()
    try:
        result = protocol.calculate_atoms(atoms)
        thread.join(timeout=5)
        assert not thread.is_alive(), "fake i-PI peer did not finish"
        if peer_error:
            raise peer_error[0]
        assert "velocities" in result
        # Protocol returns ASE velocity units; multiplying by fs recovers the
        # Angstrom/fs values sent by the peer.
        np.testing.assert_allclose(result["velocities"] * units.fs,
                                   returned_angstrom_per_fs,
                                   rtol=0, atol=1e-14)
        # Parsing the first reply must not apply it to the caller's Atoms.
        np.testing.assert_allclose(atoms.get_velocities(),
                                   sent_angstrom_per_fs / units.fs)
    finally:
        driver_sock.close()
        thread.join(timeout=5)


def test_velocity_socket_is_opt_in_and_requires_ipi(tmp_path):
    class DynamicsStub:
        atoms = Atoms("H")

        def __init__(self):
            self.kwargs = None

        def run(self, **kwargs):
            self.kwargs = kwargs

    calc = Fireball(Fdata_path=str(tmp_path))
    dynamics = DynamicsStub()

    # The default path remains the existing non-socket dynamics path.
    calc.dynamics(dynamics, steps=3)
    assert dynamics.kwargs == {"steps": 3}

    # Enabling the extension accidentally with the normal (ipi=0) setup must
    # fail before starting dynamics.
    try:
        calc.dynamics(dynamics, socket_velocities=True, steps=3)
    except ValueError as exc:
        assert "ipi=1" in str(exc)
    else:
        raise AssertionError("velocity transport should require ipi=1")


def test_velocity_changes_invalidate_cached_force():
    from thunder_ase.CustomSocket import SocketIOCalculator
    from thunder_ase.velocity_socket import VelocitySocketIOCalculator

    assert SocketIOCalculator is VelocitySocketIOCalculator
    atoms = Atoms("H", positions=[[0, 0, 0]])
    # A launcher defers opening the socket. State checks need no transport.
    with VelocitySocketIOCalculator(launch_client=lambda *a, **k: None) as calc:
        calc.atoms = atoms.copy()
        assert not calc.check_state(atoms)
        atoms.set_velocities([[0.01, -0.02, 0.03]])
        assert calc.check_state(atoms) == ["velocities"]
