#!/bin/bash
# Apo-ensemble pocket druggability check (3 x 100 ns = 303 frames at 1 ns spacing)
# Uses nice -n 19 ionice -c 3 on 1 CPU core to avoid competing with live GPU/CPU jobs.
source /usr/local/gromacs/bin/GMXRC >/dev/null 2>&1
set -euo pipefail

FP=/home/donmigcage/miniconda3/envs/fpocket_env/bin/fpocket
GMX=/usr/local/gromacs/bin/gmx
APO=/home/donmigcage/Research/06_MD_apo_v2
ENS=$APO/fpocket_ensemble
STATIC_PDB=/home/donmigcage/Research/04_Molecular_Dynamics/loa22_clean.pdb
AF_PDB=/mnt/c/Users/donmi/Desktop/Loa22_Research/04_structure/AF-M4QAZ7-F1-model_v6.pdb

mkdir -p "$ENS/static"

if [ ! -d "$ENS/static/loa22_clean_out" ]; then
  cp "$STATIC_PDB" "$ENS/static/loa22_clean.pdb"
  nice -n 19 ionice -c 3 "$FP" -f "$ENS/static/loa22_clean.pdb" >/dev/null
fi
if [ ! -d "$ENS/static/AF_v6_out" ]; then
  cp "$AF_PDB" "$ENS/static/AF_v6.pdb"
  nice -n 19 ionice -c 3 "$FP" -f "$ENS/static/AF_v6.pdb" >/dev/null
fi

for rep in rep1 rep2 rep3; do
  RDIR="$APO/$rep"
  ODIR="$ENS/$rep"
  mkdir -p "$ODIR"

  # Extract 101 protein-only PBC-whole centered frames (0 to 100 ns, dt = 1000 ps)
  if [ "$(ls -1 "$ODIR"/frame*.pdb 2>/dev/null | wc -l)" -lt 101 ]; then
    rm -f "$ODIR"/frame*.pdb
    printf '1\n1\n' | nice -n 19 ionice -c 3 "$GMX" trjconv \
      -s "$RDIR/md_prod.tpr" -f "$RDIR/md_prod.xtc" \
      -pbc whole -center -dt 1000 -sep -o "$ODIR/frame_.pdb" >/dev/null 2>&1
  fi

  count=$(ls -1 "$ODIR"/frame_*.pdb | wc -l)
  echo "[$rep] extracted $count frames; running fpocket..."
  done_n=0
  for pdb in "$ODIR"/frame_*.pdb; do
    base="${pdb%.pdb}"
    if [ ! -f "${base}_out/$(basename "$base")_info.txt" ]; then
      nice -n 19 ionice -c 3 "$FP" -f "$pdb" >/dev/null
    fi
    done_n=$((done_n + 1))
  done
  echo "[$rep] fpocket finished on $done_n frames."
done

/home/donmigcage/miniconda3/bin/python /mnt/c/Users/donmi/Desktop/Loa22_Research/02_scripts/parse_apo_fpocket.py
