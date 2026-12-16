#!/bin/bash
# Run the remaining LOA22-B3/rep3_arg142pose gmx_MMPBSA calculation solo (using mpirun -np 4 if mpi4py is available)
# at low priority (nice -n 19 ionice -c 3) so the live TGR GPU run is undisturbed.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
source /usr/local/gromacs/bin/GMXRC >/dev/null 2>&1
set -u

R=/home/donmigcage/Research
RUN="$R/05_MD_v2/LOA22-B3/rep3_arg142pose"
OUT="$RUN/mmpbsa"
LOG="$R/mmpbsa_b3_rep3_solo.log"
OUT_SUMMARY=/mnt/c/Users/donmi/Desktop/Loa22_Research/09_data/mmpbsa_altconfig_replicated_summary.txt
EXTRACT_PY=/mnt/c/Users/donmi/.gemini/antigravity/brain/620782b9-0375-4df6-80c3-843630183f66/scratch/extract_loa22_dossier_data.py

source ~/miniconda3/etc/profile.d/conda.sh
conda activate mmpbsa

{
  echo "### LOA22-B3/rep3_arg142pose SOLO STARTED $(date) ###"
  cd "$OUT" || { echo "MISSING DIR: $OUT"; exit 1; }

  for f in mmpbsa_traj_clean.xtc mmpbsa.in mmpbsa.ndx md_prod.tpr topol.top; do
    [ -e "$f" ] || { echo "MISSING FILE: $f"; exit 1; }
  done

  ARCHIVE_DIR="archive_failed_20261215"
  mkdir -p "$ARCHIVE_DIR"
  for f in _GMXMMPBSA_* gmx_MMPBSA.log gmx_mmpbsa_run.log FINAL_RESULTS.dat FINAL_RESULTS.csv FINAL_DECOMP.dat FINAL_DECOMP.csv; do
    [ -e "$f" ] && mv -f "$f" "$ARCHIVE_DIR/"
  done

  if python -c "import mpi4py" >/dev/null 2>&1 && command -v mpirun >/dev/null 2>&1; then
    MODE="MPI_4"
    echo "MODE=$MODE"
    nice -n 19 ionice -c 3 mpirun -np 4 gmx_MMPBSA -O -i mmpbsa.in \
      -cs md_prod.tpr -ci mmpbsa.ndx -cg 1 12 \
      -ct mmpbsa_traj_clean.xtc -cp topol.top \
      -o FINAL_RESULTS.dat -eo FINAL_RESULTS.csv \
      -do FINAL_DECOMP.dat -deo FINAL_DECOMP.csv \
      -nogui > gmx_mmpbsa_run.log 2>&1
    rc=$?
    if [ "$rc" -ne 0 ] && grep -qE "Hydra|MPI_Init|PMIX|ORTE|mpi4py" gmx_mmpbsa_run.log 2>/dev/null; then
      echo "MPI_4 failed at startup (rc=$rc); archiving and retrying MODE=SINGLE"
      mkdir -p "${ARCHIVE_DIR}_mpi"
      for f in _GMXMMPBSA_* gmx_MMPBSA.log gmx_mmpbsa_run.log; do
        [ -e "$f" ] && mv -f "$f" "${ARCHIVE_DIR}_mpi/"
      done
      MODE="SINGLE"
      echo "MODE=$MODE"
      nice -n 19 ionice -c 3 gmx_MMPBSA -O -i mmpbsa.in \
        -cs md_prod.tpr -ci mmpbsa.ndx -cg 1 12 \
        -ct mmpbsa_traj_clean.xtc -cp topol.top \
        -o FINAL_RESULTS.dat -eo FINAL_RESULTS.csv \
        -do FINAL_DECOMP.dat -deo FINAL_DECOMP.csv \
        -nogui > gmx_mmpbsa_run.log 2>&1
      rc=$?
    fi
  else
    MODE="SINGLE"
    echo "MODE=$MODE"
    nice -n 19 ionice -c 3 gmx_MMPBSA -O -i mmpbsa.in \
      -cs md_prod.tpr -ci mmpbsa.ndx -cg 1 12 \
      -ct mmpbsa_traj_clean.xtc -cp topol.top \
      -o FINAL_RESULTS.dat -eo FINAL_RESULTS.csv \
      -do FINAL_DECOMP.dat -deo FINAL_DECOMP.csv \
      -nogui > gmx_mmpbsa_run.log 2>&1
    rc=$?
  fi

  echo "END LOA22-B3/rep3_arg142pose MODE=$MODE exit=$rc at $(date)"
  if [ "$rc" -eq 0 ] && [ -f "$OUT/FINAL_RESULTS.dat" ]; then
    {
      echo "=== SUMMARY ACROSS ALL 9 ALT-CONFIG REPLICATES ==="
      for LEAD in LOA22-B1 LOA22-B2 LOA22-B3; do
        for REPDIR in rep1_arg142pose rep2_arg142pose rep3_arg142pose; do
          DAT="$R/05_MD_v2/$LEAD/$REPDIR/mmpbsa/FINAL_RESULTS.dat"
          echo "--- $LEAD / $REPDIR ---"
          if [ -f "$DAT" ]; then
            grep -E "^(DELTA TOTAL|ΔTOTAL|VDWAALS|ΔVDWAALS|EEL|ΔEEL|EPB|ENPOLAR|EGB|ESURF)" "$DAT"
          else
            echo "  MISSING FINAL_RESULTS.dat"
          fi
        done
      done
    } > "$OUT_SUMMARY"
    echo "UPDATED SUMMARY: $OUT_SUMMARY"
    python3 "$EXTRACT_PY"
  fi
  echo "### FINISHED $(date) (exit=$rc) ###"
  exit "$rc"
} > "$LOG" 2>&1
