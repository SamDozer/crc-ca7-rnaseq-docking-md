#!/usr/bin/env bash
# sasa.sh — make each production chunk whole across periodic boundaries.
#
# This is ALL that GROMACS is used for here. The surface-area calculation itself
# is done in scripts/06_sasa_analysis.py, because gmx's selection parser in this
# build rejects named selections ("Protein_grp = protein" -> syntax error near
# 'protein', both on the command line and in a -sf file), and fighting it would
# have meant referring to index groups by number, which is easy to get silently
# wrong. Atom selection in Python is explicit and checkable.
#
# WHY THE PBC STEP MATTERS: a protein whose atoms are split across the box edge
# looks like two distant fragments, and its solvent-accessible surface would be
# computed as if both faces were exposed. -pbc mol reassembles whole molecules.
set -euo pipefail
cd "$(dirname "$0")"
G="${GMX:-$HOME/miniforge3/envs/md/bin/gmx}"
OUT=sasa_out
mkdir -p "$OUT"

for i in 1 2 3 4 5 6; do
  if [ -f "$OUT/whole_$i.xtc" ]; then
    printf '  chunk %s  already done\n' "$i"
    continue
  fi
  echo SYSTEM | "$G" trjconv -s step5_$i.tpr -f step5_$i.xtc \
      -o "$OUT/whole_$i.xtc" -pbc mol -ur compact -n index.ndx \
      > "$OUT/trjconv_$i.log" 2>&1
  printf '  chunk %s  -> %s/whole_%s.xtc\n' "$i" "$OUT" "$i"
done

echo
echo "done — now run:  py -3.11 scripts/06_sasa_analysis.py"
