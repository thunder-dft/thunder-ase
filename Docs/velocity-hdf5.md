# Velocity transport with an HDF5 Fireball engine

The Python wrapper exchanges positions, velocities, forces and energy with
Fireball over a socket. **Fireball** reads its integral tables from
`Fdata/Fdata.h5` and writes the calculation's HDF5 result (normally
`001.h5`). This branch does not bundle the engine or its parameters and does
not add a Python HDF5 writer. Use a Fireball executable that supports **both**
the velocity-extended socket protocol and HDF5 input/output. A stock i-PI
peer cannot read the extra velocity payload and may hang.

## Run a calculation

Install this branch from its checkout with `python -m pip install .`. The
example below was tested with ASE 3.26.0, NumPy 1.26 and a non-NAMD HDF5
Fireball build. Use a fresh working directory: the engine writes input and
output under fixed names. Set `THUNDER_HDF5_EXE` to the executable and
`THUNDER_FDATA` to a matching parameter directory containing hydrogen data.

```python
import os
import shlex
from ase import Atoms, units
from ase.md.verlet import VelocityVerlet
from thunder_ase.fireball import Fireball

atoms = Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.75]])
atoms.set_velocities([[0.01, 0, 0], [-0.01, 0, 0]])  # ASE internal units
calc = Fireball(atoms=atoms, command=shlex.quote(os.environ["THUNDER_HDF5_EXE"]),
                Fdata_path=os.environ["THUNDER_FDATA"], ipi=1)
dyn = VelocityVerlet(atoms, timestep=0.25 * units.fs)
calc.dynamics(dyn, steps=1, socket_velocities=True)
print(atoms.calc.results["energy"])  # eV
```

Velocity transport is opt-in. Omit `socket_velocities=True` when using a
standard i-PI engine. Existing driver scripts can also import `SocketServer`
or `SocketIOCalculator` from `thunder_ase.CustomSocket`.

The wire format appends one `(natoms, 3)` float64 array in Å/fs to each
`POSDATA` message and each `FORCEREADY` reply (after the extra bytes). In
Python, `atoms.get_velocities()` and `atoms.calc.results["velocities"]` use ASE
internal units. The tested driver does not apply the initial velocities it
receives on startup. The wrapper therefore keeps ASE's initial momenta on the
first reply; subsequent replies update them. The raw first reply is still
available in the calculator results. An HDF5 record corresponds to a force
exchange, **not necessarily one completed ASE time step**.

## Check the result

```python
import h5py

with h5py.File("001.h5", "r") as f:
    energy = f["observables/etot/value"][0, :]
    forces = f["particles/001/force/value"][:]  # (xyz, atom, record)
    print(energy.shape, forces.shape)
```

To reproduce the tests from the checkout on Linux:

```bash
python -m pip install -r requirements.txt
python -m pip install . pytest h5py
export THUNDER_HDF5_EXE=/absolute/path/to/fireball-ase.x
export THUNDER_FDATA=/absolute/path/to/Fdata
python -m pytest -q tests/test_velocity_socket.py tests/test_velocity_hdf5_engine.py
```

The socket tests need neither the engine nor parameter files. The engine
test skips when the paths are unset. When enabled, it runs H₂ in a temporary
directory containing the HDF5 integral tables and the hydrogen basis and
metadata, but **no loose integral tables**. It checks that nonzero velocities
return on the second exchange and that Fireball wrote two energy and force
records to the output file.
