# H-ZSM-5 with methanol: trial basis

These are the exact H/C/O/Al/Si inputs to Thunder CREATE, not a validated
zeolite force field. The intended system is a protonated MFI framework with
adsorbed methanol. The orbital parameters are **not** a joint fit to this system.

| Element | Radial source | Shell cutoffs (bohr, in s/p/d order) | Neutral shell occupations | Generation method |
|---|---|---|---|---|
| H | [H_02](https://fireball-qmd.github.io/tabla/H/index.html) | 4.0000 | 1 | published mixed s orbital, mix 0.85 |
| C | [C_04](https://fireball-qmd.github.io/tabla/C/index.html) | 3.9960, 4.5000 | 2, 2 | published mixed sp orbitals, mix 0.4 |
| O | [O_02](https://fireball-qmd.github.io/tabla/O/index.html) | 3.2984, 3.8000 | 2, 4 | published sp orbitals, mix 1.0 |
| Al | [Al_00 settings](https://fireball-qmd.github.io/tabla/Al/index.html), new orbitals | 6.0, 6.0, 6.0 | 2, 1, 0 | native BEGIN with SCF input occupations 1.5, 0, 0; no excited shells or additional confinement |
| Si | [Si_04](https://fireball-qmd.github.io/tabla/Si/index.html) | 5.60, 6.40 | 1, 3 | published sp orbitals; orbital-generation occupations 0.54, 1.48 |

H/C/O archive author: JI Mendieta-Moreno. Si and Al catalog settings:
Daniel G. Trabada. Si_04 was checked by its author against diamond Si;
Al_00 was for fcc Al with **LDA**. Only its orbital settings were adapted:
this trial uses the [BLYP Al pseudopotential](https://github.com/fireball-QMD/begin/blob/daeda85709c15b0b740388b52a5de68b23baa72a/PPfiles/9/013.pp),
not the Al_00 pseudopotential, orbitals, or neutral potentials. The Al
pseudopotential has s and p nonlocal channels; d is a polarization orbital.
The Al generation charge is not the physical oxidation state of framework Al.

- `inputs/Fdata/basis/*.pp`: five neutral pseudopotentials actually read by CREATE;
  each has numeric XC option 9 (BLYP). No ionic ++ potential is used by CREATE.
- `inputs/Fdata/basis/*.wf?`, `*.na?`: tabulated wavefunctions and neutral-atom/shell
  potentials in the Intel build's little-endian sequential Fortran format. The
  seven H/C/O/Si wavefunction amplitude arrays come from the archives without
  fitting. The NA potentials retain the published samples and species-wide grid.
- `inputs/*inp`: ordered species, occupations, cutoffs, and filenames used by
  CREATE. `al-begin/` contains the native deck used to generate the three Al
  orbitals and their potentials. Check the exact staged files with
  `sha256sum -c SHA256SUMS` in this directory.
- `prepare_inputs.py` documents the ASCII-to-native transcription (Python,
  NumPy, SciPy). To reproduce in a scratch copy: download and extract
  `https://fireball-qmd.github.io/tabla/<element>/<entry>.tar.gz` into
  `upstream/` for H_02, C_04, O_02, Si_04. Verify against
  `upstream-archives.sha256`. Put `inputs/Fdata/basis/013.pp` in
  `al-begin/Fdata/basis/`; run Thunder BEGIN from `al-begin/`, then run
  `python prepare_inputs.py` here. The supplied native inputs can also be used
  directly, without downloading or regenerating orbitals.

The generator uses BLYP pseudopotentials and one-/two-center XC but its
three-center XC implementation uses Ceperley-Alder LDA. This is not an
all-centers BLYP calculation. The source archives set the isolated-atom energy
offset to zero for H, C, and Si. Do not interpret absolute cohesive energies
using these offsets. Convergence of an example is not validation of adsorption
energies, proton affinities, or forces against a reference method.
