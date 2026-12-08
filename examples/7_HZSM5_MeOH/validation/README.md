# H-ZSM-5 + Methanol Validation

## Structure and provenance

- `MFI_IZA_idealized_parent.cif` is the idealized pure-silica MFI parent distributed from the IZA Structure Commission database by the Avogadro crystal collection. IZA reports orthorhombic Pnma, a = 20.0900 A, b = 19.7380 A, c = 13.1420 A; its ideal framework cell has Si96O192. Sources: [IZA MFI framework](https://www.iza-structure.org/IZA-SC/framework.php?ID=149) and [IZA-derived CIF](https://github.com/cryos/avogadro/blob/master/crystals/zeolites/MFI.cif).
- `HZSM5_MeOH_trial_P1.cif` is an explicitly unrelaxed trial derived from that framework. It substitutes three separated Si by Al, adds three framework protons, and places one methanol in the pore: H3Al3Si93O192 + CH4O, Si/Al = 31. This is a nearest simple integer approximation to the experimental sample's Si/Al = 37, not its measured Al siting or guest geometry. The 3D orientation follows the CIF axes; parent channels are intersecting 10-rings.
- Experimental context: Simons et al., [“Ca Cations Impact the Local Environment inside HZSM-5 Pores during the Methanol-to-Hydrocarbons Reaction”](https://pmc.ncbi.nlm.nih.gov/articles/PMC10028611/), reports HZSM-5 with Si/Al = 37 and methanol reaction conditions. It does not publish the atom-resolved HZSM-5 plus methanol CIF used here.

## Periodic Run

`prepare_fireball_input.py` converts the P1 CIF to the native Thunder structure format without changing units: `thunder_ase/fireball.py` writes cell and positions directly in Angstrom. It emits a periodic Gamma-point structure (`icluster=0`), a one-active-band `001.mdet.inp` (`1` then `1 1.0 1`), and zero-temperature single-step settings. No `.VATOM` is needed; the pinned executable's velocity input is optional.

`run_validation.slurm` requires `FIREBALL_EXE` and checks its SHA-256. The default pinned digest is `7f15154aaa097746049767d63b47a331e97c95a98be669b07f6df1201b8ed98e`, for `/users/zhaofa/thunder2025/thunder-test/thunder-fireball/src/fireball.x` as inspected during preparation. Set `FIREBALL_SHA256` only when deliberately pinning another executable. It also expects the merged Fdata directory (`Fdata.h5` and `info.dat`); `Fdata.inp` uses a run-relative `Fdata` symlink to avoid path-length limits. The installed writer is HDF5: `<stem>.h5`, `/observables/etot/value`, and `/particles/001/force/value`. The checker also reads JSON for legacy-run regression tests.

Submit from this directory after merged Fdata is published:

```sh
cd /users/zhaofa/thunder2025/HZSM5-MeOH-BLYP-bwDm3r/validation
sbatch --export=ALL,FIREBALL_EXE=/absolute/path/to/fireball.x,FIREBALL_SHA256=7f15154aaa097746049767d63b47a331e97c95a98be669b07f6df1201b8ed98e,FDATA_DIR=/absolute/path/to/Fdata run_validation.slurm
```

The Slurm stdout file is the publication gate: success emits exactly one `PASS:` line. `check_fireball_run.py` requires Fdata species and all 125 three-center triplets to load, both completion markers, final SCF sigma at or below tolerance, finite energy, and finite forces for every atom. For HDF5 force histories it checks the last sample along the time axis.

The supplied pinned-binary H2 preflight at `/tmp/fireball-mdet-llgetn95` passed this checker in strict mode (HDF5, four Fdata species, 64 triplets, MDET row `1 1.0 1`, finite energy/forces, sigma `4.93e-32`). No H-ZSM-5 calculation or scheduler job was run/submitted. The trial structure remains unrelaxed and is a post-generation basis-validation input, not a benchmark prediction.
