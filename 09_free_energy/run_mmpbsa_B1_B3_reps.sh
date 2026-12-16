#!/bin/bash
# Run the 4 missing replicated gmx_MMPBSA calculations for LOA22-B1 (rep2, rep3) and LOA22-B3 (rep2, rep3)
# alt-config (arg142pose) trajectories in 4-way parallel, matching run_mmpbsa.sh's exact protocol and mmpbsa.in.
# Runs with nice -n 19 ionice -c 3 and OMP_NUM_THREADS=1 so the live TGR GPU run is undisturbed.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
source /usr/local/gromacs/bin/GMXRC >/dev/null 2>&1
set -u

GMX=/usr/local/gromacs/bin/gmx
R=/home/donmigcage/Research
OUT_SUMMARY=/mnt/c/Users/donmi/Desktop/Loa22_Research/09_data/mmpbsa_altconfig_replicated_summary.txt
LOG=/home/donmigcage/Research/mmpbsa_b1_b3_reps.log

gi() { awk -v g="$2" 'BEGIN{c=0} /^\[/{n=$0; gsub(/[][]/,"",n);
       gsub(/^ +| +$/,"",n); if(n==g){print c; exit} c++}' "$1"; }

source ~/miniconda3/etc/profile.d/conda.sh
conda activate mmpbsa

run_one () {
  local LEAD=$1
  local REPDIR=$2
  local RUN="$R/05_MD_v2/$LEAD/$REPDIR"
  local BUILD="$R/05_MD_v2/$LEAD/build"
  local OUT="$RUN/mmpbsa"

  if [ -f "$OUT/FINAL_RESULTS.dat" ]; then
    echo "[$LEAD/$REPDIR] SKIP: FINAL_RESULTS.dat already exists"
    return 0
  fi

  echo "============================================================"
  echo "[$LEAD/$REPDIR] START at $(date)"
  for f in "$RUN/md_prod.tpr" "$RUN/md_prod.xtc" "$BUILD/topol.top"; do
    [ -f "$f" ] || { echo "[$LEAD/$REPDIR] MISSING: $f"; return 1; }
  done

  mkdir -p "$OUT"
  cd "$OUT" || return 1

  ln -sfn "$BUILD/topol.top" topol.top
  for f in "$BUILD"/*.itp; do [ -f "$f" ] && ln -sfn "$f" "$(basename "$f")"; done
  for d in "$BUILD"/*.ff; do [ -d "$d" ] && ln -sfn "$d" "$(basename "$d")"; done
  ln -sfn "$RUN/md_prod.tpr" md_prod.tpr
  ln -sfn "$RUN/md_prod.xtc" md_prod.xtc

  printf 'q\n' | "$GMX" make_ndx -f md_prod.tpr -o mmpbsa.ndx > mkndx.log 2>&1
  local P L
  P=$(gi mmpbsa.ndx Protein)
  L=$(gi mmpbsa.ndx "$LEAD")
  [ -z "$L" ] && L=$(gi mmpbsa.ndx Other)
  echo "[$LEAD/$REPDIR] Protein=$P  Ligand=$L"
  if [ -z "$P" ] || [ -z "$L" ]; then
    echo "[$LEAD/$REPDIR] group lookup failed"; return 1
  fi

  if [ ! -f mmpbsa_traj_clean.xtc ]; then
    printf '0\n' | nice -n 19 ionice -c 3 "$GMX" trjconv -s md_prod.tpr -f md_prod.xtc -n mmpbsa.ndx \
      -o whole.xtc -pbc whole > /dev/null 2>&1
    printf '0\n' | nice -n 19 ionice -c 3 "$GMX" trjconv -s md_prod.tpr -f whole.xtc -n mmpbsa.ndx \
      -o nojump.xtc -pbc nojump > /dev/null 2>&1
    rm -f whole.xtc
    printf '%s\n0\n' "$P" | nice -n 19 ionice -c 3 "$GMX" trjconv -s md_prod.tpr -f nojump.xtc \
      -n mmpbsa.ndx -o mmpbsa_traj_clean.xtc -center -ur compact > /dev/null 2>&1
    rm -f nojump.xtc
  fi

  cat > mmpbsa.in <<'EOF'
Binding free energy with per-residue decomposition

&general
  sys_name             = "Loa22_dual_site"
  startframe           = 2501
  endframe             = 5001
  interval             = 25
  verbose              = 2
  forcefields          = "leaprc.protein.ff14SB,leaprc.gaff2"
  PBRadii              = 3
/

&gb
  igb                  = 5
  saltcon              = 0.150
/

&pb
  istrng               = 0.150
  inp                  = 1
  radiopt              = 1
/

&decomp
  idecomp              = 2
  dec_verbose          = 0
  print_res            = "within 6"
/
EOF

  nice -n 19 ionice -c 3 gmx_MMPBSA -O -i mmpbsa.in \
    -cs md_prod.tpr -ci mmpbsa.ndx -cg "$P" "$L" \
    -ct mmpbsa_traj_clean.xtc -cp topol.top \
    -o FINAL_RESULTS.dat -eo FINAL_RESULTS.csv \
    -do FINAL_DECOMP.dat -deo FINAL_DECOMP.csv \
    -nogui > gmx_mmpbsa_run.log 2>&1

  local rc=$?
  echo "[$LEAD/$REPDIR] END exit=$rc at $(date)"
  return $rc
}

{
  echo "### LOA22-B1 / LOA22-B3 MMPBSA PARALLEL REPLICATION STARTED $(date) ###"
  PIDS=()
  NAMES=(
    "LOA22-B1 rep2_arg142pose"
    "LOA22-B1 rep3_arg142pose"
    "LOA22-B3 rep2_arg142pose"
    "LOA22-B3 rep3_arg142pose"
  )
  for entry in "${NAMES[@]}"; do
    read -r LEAD REPDIR <<< "$entry"
    run_one "$LEAD" "$REPDIR" &
    PIDS+=($!)
  done
  FAIL=0
  for i in "${!PIDS[@]}"; do
    if ! wait "${PIDS[$i]}"; then
      echo "FAILED: ${NAMES[$i]}"
      FAIL=1
    fi
  done
  echo "ALL 4 PARALLEL WORKERS FINISHED (FAIL=$FAIL) at $(date)"

  echo ""
  echo "=== SUMMARY ACROSS ALL 9 ALT-CONFIG REPLICATES ==="
  for LEAD in LOA22-B1 LOA22-B2 LOA22-B3; do
    for REPDIR in rep1_arg142pose rep2_arg142pose rep3_arg142pose; do
      DAT="$R/05_MD_v2/$LEAD/$REPDIR/mmpbsa/FINAL_RESULTS.dat"
      echo "--- $LEAD / $REPDIR ---"
      if [ -f "$DAT" ]; then
        grep -E "^(DELTA TOTAL|VDWAALS|EEL|EPB|ENPOLAR|EGB|ESURF)" "$DAT" | head -n 16
      else
        echo "  MISSING FINAL_RESULTS.dat"
      fi
    done
  done | tee "$OUT_SUMMARY"
  echo "### COMPLETE $(date) ###"
} > "$LOG" 2>&1
