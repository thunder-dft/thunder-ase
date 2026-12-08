"""Transcribe FIREBALL-QMD ASCII radials to this ifx build's sequential format."""
from pathlib import Path
from struct import pack
import json
import shutil
import numpy as np
from scipy.integrate import simpson

root = Path(__file__).resolve().parent
out = root / "inputs"
basis = out / "Fdata/basis"
catalog = [("H_02",1,1.008,1), ("C_04",6,12.011,4),
           ("O_02",8,15.999,6), ("Si_04",14,28.09,4)]
species = ["H","C","O","Al","Si"]
bohr = 0.529177249  # source archive conversion, verified from NA radial grids

def check(ok, message):
    if not ok:
        raise ValueError(message)

def rec(f, data):
    size = pack("<I", len(data))
    f.write(size + data + size)

def table(path):
    return path.read_text().replace("D+", "E+").replace("D-", "E-").splitlines()

def lines(path, items):
    path.write_text("".join(f"{x}\n" for x in items))

def import_archive(entry, z, mass, valence):
    src = root / "upstream" / entry
    symbol = entry.split("_")[0]
    pp = src / f"{z:03}.pp"
    check(int(pp.read_text().splitlines()[14].split()[0]) == 9, str(pp))
    shutil.copy2(pp, basis)
    orbitals = []
    norms = {}
    for file in sorted(src.glob("*.wf?")):
        rows = table(file)
        nz, name = rows[1].split()
        n = int(rows[2])
        rc, maxrc, neutral = map(float, rows[3].split())
        angular = int(rows[4])
        wave = np.array([float(x) for line in rows[5:] for x in line.split()])
        check(int(nz)==z and len(wave)==n and angular==len(orbitals), str(file))
        r = np.linspace(0., rc*bohr, n)
        norm = simpson((r*wave)**2, x=r)
        check(np.isclose(norm,1.,atol=1e-6,rtol=0) and wave[-1]==0, str(file))
        norms[file.name] = norm
        # Thunder CREATE consumes only l and Qneutral in record 3. No BEGIN
        # SCF is performed with the imported orbitals; store only known fields.
        with (basis/file.name).open("wb") as f:
            rec(f, file.name.encode().ljust(20))
            rec(f, name.encode().ljust(15) + pack("<i", z))
            rec(f, pack("<id", angular, neutral))
            rec(f, pack("<dd", rc, maxrc))
            rec(f, pack("<i", n))
            for point, value in zip(r, wave):
                rec(f, pack("<dd",point,value))
        orbitals.append((angular, neutral, rc, maxrc, file))
    check(sum(o[1] for o in orbitals)==valence, str(src))
    maximum = max(o[2] for o in orbitals)
    potentials = {}
    for file in sorted(src.glob("*.na?")):
        shell = int(file.suffix[-1])
        rows = table(file)
        cutoff = orbitals[shell-1][2] if shell else maximum
        n = int(rows[3])
        energy = float(rows[4]) if not shell else None
        data = np.array([[float(x) for x in l.split()] for l in rows[4 if shell else 5:]])
        check(int(rows[1])==z and abs(float(rows[2])-cutoff)<0.005, str(file))
        check(data.shape==(n,2) and np.isfinite(data).all(), str(file))
        np.testing.assert_allclose(data[:,0],np.linspace(0., maximum*bohr,n),atol=5e-7,rtol=0)
        # QMD's NA header rounds the shell cutoff, but its points use the
        # species-wide grid. Thunder checks this header against the WF cutoff.
        with (basis/file.name).open("wb") as f:
            rec(f, pack("<dd",cutoff,maximum) if shell else pack("<d",maximum))
            rec(f, pack("<i",n))
            if not shell:
                rec(f,pack("<d",energy))
            for point,value in data:
                rec(f,pack("<dd",point,value))
        potentials[shell] = file.name
    deck = [symbol,z,mass,valence,f"basis/{pp.name}",f"basis/{potentials[0]}",len(orbitals)]
    for angular,neutral,rc,_,wf in orbitals:
        deck.extend([angular,neutral,rc,f"basis/{wf.name}",f"basis/{potentials[angular+1]}"])
    lines(out/f"{symbol}-create.inp", deck)
    return norms

if __name__ == "__main__":
    norms = {entry[0]:import_archive(*entry) for entry in catalog}
    check("BEGIN RUNTIME" in (root/"al-begin/output.log").read_text(),"Incomplete Al BEGIN")
    for path in (root/"al-begin/Fdata/basis").iterdir():
        if path.name != "013++.pp":   # no ionic BEGIN orbitals in this deck
            shutil.copy2(path,basis)
    shutil.copy2(root/"al-begin/Al-create.inp",out)
    lines(out/"Fdata.inp",[5,1,6,8,13,14,"Fdata"])
    lines(out/"create.inp",["H-ZSM-5 / methanol trial: QMD + experimental Al BLYP",
                            *[f"{s}-create.inp" for s in species]])
    print(json.dumps(norms, indent=2))
