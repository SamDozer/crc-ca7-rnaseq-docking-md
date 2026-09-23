#!/usr/bin/env bash
# edr_stats.sh <file.edr> — print convergence statistics for a finished stage
set -euo pipefail
G="${GMX:-$HOME/miniforge3/envs/md/bin/gmx}"
EDR="${1:?usage: bash edr_stats.sh <file.edr>}"
{ echo Potential; echo Temperature; echo Pressure; echo Density; echo Volume; echo; } \
  | "$G" energy -f "$EDR" -o /tmp/stats.xvg 2>&1 | grep -A10 'Statistics over'
