#!/usr/bin/env bash
# install_cuda_gromacs.sh — get a CUDA-enabled GROMACS into WSL (Ubuntu-24.04)
#
# The distro package (/usr/bin/gmx, GROMACS 2023.3-Ubuntu) is CPU-only and built
# for SSE4.1. This installs a conda-forge GROMACS with CUDA support, which uses
# the GTX 1650. The distro gmx is left in place and untouched.
#
#   bash install_cuda_gromacs.sh
#
# Afterwards, run MD with:  GMX=~/miniforge3/envs/md/bin/gmx bash run_md.sh ...

set -euo pipefail
PREFIX="$HOME/miniforge3"
ENVNAME=md

echo "=== 1/3  Miniforge ==="
if [ -d "$PREFIX" ]; then
  echo "  already present at $PREFIX"
else
  cd /tmp
  curl -L -o miniforge.sh \
    "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
  bash miniforge.sh -b -p "$PREFIX"
  rm -f miniforge.sh
fi
# shellcheck disable=SC1091
source "$PREFIX/etc/profile.d/conda.sh"

echo
echo "=== 2/3  GROMACS with CUDA (conda-forge) ==="
# The CUDA runtime libraries (libcublas, libcusolver) are several hundred MB each and
# the download failed once on a transient connection reset. Make conda patient and
# retry the whole solve a few times; partially fetched packages resume from the cache.
conda config --set remote_max_retries 10   --file "$PREFIX/.condarc"
conda config --set remote_backoff_factor 2 --file "$PREFIX/.condarc"
conda config --set remote_read_timeout_secs 120 --file "$PREFIX/.condarc"

if conda env list | grep -q "^$ENVNAME "; then
  echo "  env '$ENVNAME' already exists"
else
  ok=0
  for attempt in 1 2 3 4 5; do
    echo "  --- attempt $attempt ---"
    # the build-string selector is what picks the CUDA variant over the CPU one
    if conda create -y -n "$ENVNAME" -c conda-forge "gromacs=*=nompi_cuda*"; then
      ok=1; break
    fi
    echo "  attempt $attempt failed; retrying in 15 s"
    sleep 15
  done
  [ "$ok" = "1" ] || { echo "  all attempts failed — network problem, not a config problem"; exit 1; }
fi
conda activate "$ENVNAME"

echo
echo "=== 3/3  verify ==="
which gmx
gmx --version 2>/dev/null | grep -Ei 'GROMACS version|Precision|GPU support|SIMD instructions|CUDA' || true

echo
if gmx --version 2>/dev/null | grep -i 'GPU support' | grep -qi 'CUDA'; then
  echo "  *** CUDA GROMACS READY ***"
  echo "  run with:  GMX=$PREFIX/envs/$ENVNAME/bin/gmx bash run_md.sh all"
else
  echo "  *** STILL NO GPU SUPPORT — do not proceed, report this output ***"
  exit 1
fi
