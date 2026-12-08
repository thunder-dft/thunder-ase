"""Optional integration test for an extended Fireball driver and HDF5 Fdata.

Set THUNDER_HDF5_EXE to the driver and THUNDER_FDATA to its Fdata directory.
That directory must contain Fdata.h5 and hydrogen parameters. This test runs
an H2 calculation and needs h5py; it does not modify either supplied path.
"""

import os
from pathlib import Path
import subprocess
import threading
import uuid

import numpy as np
import pytest
from ase import Atoms

from thunder_ase.velocity_socket import VelocitySocketServer


def test_velocity_socket_with_hdf5_engine(tmp_path):
    executable = os.environ.get('THUNDER_HDF5_EXE')
    fdata_dir = os.environ.get('THUNDER_FDATA')
    if not executable or not fdata_dir:
        pytest.skip('Set THUNDER_HDF5_EXE and THUNDER_FDATA to run the engine test')
    h5py = pytest.importorskip('h5py')
    executable = Path(executable).resolve()
    fdata_dir = Path(fdata_dir).resolve()
    assert executable.is_file() and os.access(executable, os.X_OK), executable
    assert (fdata_dir / 'Fdata.h5').is_file(), fdata_dir
    with h5py.File(fdata_dir / 'Fdata.h5', 'r') as handle:
        assert len(handle) > 0

    # Do not expose the loose integral tables: passing now requires the
    # driver to read its tables from Fdata.h5. The tested driver also needs
    # hydrogen basis functions, species metadata and a pseudopotential.
    inputs = tmp_path / 'Fdata'
    inputs.mkdir()
    for name in ('Fdata.h5', 'basis', 'info.dat', 'clPP.01.dat'):
        source = fdata_dir / name
        if source.exists():
            (inputs / name).symlink_to(source, target_is_directory=source.is_dir())
    (tmp_path / 'Fdata.inp').write_text("1\n1\n'Fdata'\n")
    (tmp_path / '001.inp').write_text(
        '2 1\n999 0 0\n0 999 0\n0 0 999\n1 0 0 0\n1 0 0 0.74\n'
    )
    socket_name = 'thunder-test-' + uuid.uuid4().hex
    (tmp_path / 'structures.inp').write_text(f"""1
001.inp
&OUTPUT
iwriteout_dij_nac = 0
&END
&OPTIONS
max_scf_iterations_set = 500
scf_tolerance_set = 1e-8
beta_set = 0.04
nstepi = 1
nstepf = 2
ipi = 1
inet = 0
host = '{socket_name}'
&END
""")
    atoms = Atoms('H2', positions=[[0, 0, 0], [0, 0, 0.74]],
                  cell=[999, 999, 999], pbc=True)
    velocities = np.array([[0.01, -0.02, 0.03], [-0.04, 0.05, -0.06]])
    atoms.set_velocities(velocities)
    with (tmp_path / 'driver.log').open('w') as log:
        server = VelocitySocketServer(unixsocket=socket_name, timeout=60)
        process = subprocess.Popen([str(executable)], cwd=tmp_path,
                                   stdout=log, stderr=subprocess.STDOUT)
        # ASE's accept loop polls a running child indefinitely, independent of
        # the socket timeout. Bound the entire external process as well.
        watchdog = threading.Timer(180, process.kill)
        watchdog.daemon = True
        watchdog.start()
        server.proc = process
        try:
            first = server.calculate(atoms)
            # The driver discards the startup frame's velocities. The adapter
            # must leave initial momenta intact even if its raw reply differs.
            np.testing.assert_allclose(atoms.get_velocities(), velocities)
            second = server.calculate(atoms)
            np.testing.assert_allclose(second['velocities'], velocities,
                                       rtol=1e-12, atol=1e-12)
            np.testing.assert_allclose(atoms.get_velocities(), velocities,
                                       rtol=1e-12, atol=1e-12)
            for result in (first, second):
                assert np.isfinite(result['energy'])
                assert np.isfinite(result['forces']).all()
        finally:
            # ASE's close waits indefinitely when proc is set; avoid that and
            # bound process shutdown even when an assertion or socket fails.
            server.proc = None
            server.close()
            try:
                process.wait(timeout=15)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait(timeout=15)
            finally:
                watchdog.cancel()
        assert process.returncode == 0, (tmp_path / 'driver.log').read_text()

    with h5py.File(tmp_path / '001.h5', 'r') as output:
        energy = output['observables/etot/value'][...]
        forces = output['particles/001/force/value'][...]
        assert energy.shape == (1, 2) and forces.shape == (3, 2, 2)
        assert np.isfinite(energy).all() and np.isfinite(forces).all()
