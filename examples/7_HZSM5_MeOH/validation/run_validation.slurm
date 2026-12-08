#!/bin/bash
#SBATCH --job-name=hzsm5-meoh-check
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=48:00:00
#SBATCH --output=slurm-%j.out
set -euo pipefail

HERE=${SLURM_SUBMIT_DIR:?Submit from the validation directory}
PROJECT_ROOT=$(cd -- "$HERE/.." && pwd)
FIREBALL_EXE=${FIREBALL_EXE:?Pass FIREBALL_EXE as an absolute path}
EXPECTED_FIREBALL_SHA256=${FIREBALL_SHA256:-7f15154aaa097746049767d63b47a331e97c95a98be669b07f6df1201b8ed98e}
FDATA_DIR=${FDATA_DIR:-"$PROJECT_ROOT/Fdata"}
RUN_DIR="$HERE/run-${SLURM_JOB_ID:?Submit this script with sbatch}"

test -x "$FIREBALL_EXE"
test "$(sha256sum "$FIREBALL_EXE" | awk '{print $1}')" = "$EXPECTED_FIREBALL_SHA256"
python3 "$HERE/prepare_fireball_input.py" --fdata-dir "$FDATA_DIR" --output "$RUN_DIR"
cd "$RUN_DIR"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
srun --ntasks=1 "$FIREBALL_EXE" > fireball.stdout 2>&1
python3 "$HERE/check_fireball_run.py" "$RUN_DIR"
