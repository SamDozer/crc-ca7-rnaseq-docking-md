#!/usr/bin/env bash
# run_md.sh — CA7 + Zn2+ + chlorthalidone (ANIONIC), CHARMM-GUI job 8707261082
#
# Bash port of the csh README that CHARMM-GUI ships, with the checks it does not do.
# Run inside WSL (Ubuntu-24.04).
#
#   bash run_md.sh check     inspect engine + system, run nothing
#   bash run_md.sh mini      energy minimisation
#   bash run_md.sh equil     NVT equilibration, 125 ps, restrained
#   bash run_md.sh npt       NPT equilibration, 250 ps, restrained (added, see below)
#   bash run_md.sh prod      NPT production, $CNTMAX x 1 ns chunks
#   bash run_md.sh all       mini -> equil -> npt -> prod
#
# Use the CUDA build (scripts/install_cuda_gromacs.sh):
#   GMX=~/miniforge3/envs/md/bin/gmx bash run_md.sh all
#
# Restartable: every stage skips itself if its .gro already exists.

set -euo pipefail

GMX="${GMX:-gmx}"
CNTMAX="${CNTMAX:-10}"          # 1 ns per chunk; 10 = the agreed 10 ns total
# GPU offload. NOTE: "-update gpu" is deliberately NOT here. The ligand carries a
# CGenFF halogen lone pair (LP1, a virtual site on the chlorine), and GPU-resident
# update does not support virtual sites:
#   "Update task can not run on the GPU ... Virtual sites are not supported."
# Non-bonded, PME and bonded still run on the GPU; only the integrator stays on CPU.
GPUFLAGS="${GPUFLAGS:--nb gpu -pme gpu -bonded gpu}"

init=step3_input
mini=step4.0_minimization
equi=step4.1_equilibration
npt=step4.2_equilibration_npt
prod=step5_production

banner() { printf '\n\033[1m=== %s ===\033[0m\n' "$*"; }
HAS_GPU=0

# ---------------------------------------------------------------- check
check() {
  banner "ENGINE"
  echo "  binary: $(command -v "$GMX")"
  $GMX --version 2>/dev/null | grep -Ei 'GROMACS version|Precision|GPU support|SIMD instructions' || true

  if $GMX --version 2>/dev/null | grep -i 'GPU support' | grep -qi 'CUDA\|SYCL\|OpenCL'; then
    HAS_GPU=1
    echo "  -> GPU-capable build"
    nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || true
  else
    cat <<'EOF'

  *** WARNING: this GROMACS has NO GPU SUPPORT. ***
  A ~41,000-atom system on CPU alone runs at a few ns/day. Minimisation and the
  125 ps equilibration are fine; production is not.
  Install the CUDA build:  bash ../scripts/install_cuda_gromacs.sh
  then re-run with:        GMX=~/miniforge3/envs/md/bin/gmx bash run_md.sh ...

EOF
  fi

  banner "SYSTEM"
  [ -f $init.gro ] || { echo "  MISSING $init.gro — wrong directory?"; exit 1; }
  echo "  atoms in $init.gro : $(sed -n '2p' $init.gro | tr -d ' ')"
  echo "  box (nm)           : $(tail -n1 $init.gro)"
  printf '  ions               : SOD %s / CLA %s / POT %s\n' \
    "$(grep -c ' SOD ' $init.pdb || true)" \
    "$(grep -c ' CLA ' $init.pdb || true)" \
    "$(grep -c ' POT ' $init.pdb || true)"

  banner "LIGAND — protonation state and parameter quality"
  local q pen
  q=$(grep -E '^RESI' lig/lig.rtf | awk '{print $3}')
  echo "  RESI LIG total charge = $q"
  case "$q" in
    -1.000) echo "  OK — anionic sulfonamide, the species the docking identified as the binder" ;;
     0.000) echo "  *** STOP: NEUTRAL ligand. Wrong species. See LIGAND_PROTONATION_HISTORY.md ***"; exit 1 ;;
         *) echo "  *** STOP: unexpected ligand charge '$q' ***"; exit 1 ;;
  esac

  pen=$(grep -oiE 'param penalty= *[0-9.]+' lig/lig.rtf | grep -oE '[0-9.]+' || echo 0)
  echo "  CGenFF param penalty  = $pen"
  if awk "BEGIN{exit !($pen > 50)}"; then
    cat <<'EOF'
  *** CGenFF penalty is ABOVE 50 — its own manual: "poor analogy and mandate
  *** extensive validation/optimization". The sulfonamide is typed as a
  *** SULFOXIMINE (S=N, sp2 N). The ligand's INTERNAL geometry is not
  *** trustworthy. This is limitation D-L17 and MUST appear in the report.
EOF
  fi
  grep -i 'typer WARNING' lig/lig.rtf | sed 's/^/  /' || true
  echo
}

# ---------------------------------------------------------- minimisation
mini_run() {
  banner "MINIMISATION  (steepest descent, 5000 steps, position-restrained)"
  [ -f $mini.gro ] && { echo "  already done — skipping"; return; }
  # CHARMM-GUI's README passes "-maxwarn -1"; GROMACS 2023+ rejects it and it would
  # blanket-suppress every warning. Verified: this system raises ZERO grompp warnings.
  $GMX grompp -f $mini.mdp -o $mini.tpr -c $init.gro -r $init.gro \
              -p topol.top -n index.ndx
  $GMX mdrun -v -deffnm $mini -ntmpi 1
  grep -E 'Steepest Descents|Potential Energy|Maximum force' $mini.log | tail -4
}

# --------------------------------------------------------- equilibration
equil_run() {
  banner "NVT EQUILIBRATION  (125 ps, 310 K, restraints BB 400 / SC 40 kJ/mol/nm^2)"
  [ -f $equi.gro ] && { echo "  already done — skipping"; return; }
  [ -f $mini.gro ] || { echo "  minimisation not done yet"; exit 1; }
  $GMX grompp -f $equi.mdp -o $equi.tpr -c $mini.gro -r $init.gro \
              -p topol.top -n index.ndx
  # shellcheck disable=SC2086
  $GMX mdrun -v -deffnm $equi $GPUFLAGS
  grep -i 'Performance' $equi.log | tail -1 || true
}

# ----------------------------------------------------- NPT equilibration
# Not part of CHARMM-GUI's generated protocol. Added because the NVT run finished
# at an average pressure of -1094 bar: the solvator's box is under tension, and
# going straight to production would spend the opening of "production" relaxing
# the box instead of sampling. See step4.2_equilibration_npt.mdp for the exact
# five-line diff against CHARMM-GUI's own equilibration input.
npt_run() {
  banner "NPT EQUILIBRATION  (250 ps, 310 K, 1 bar, restraints still on)"
  [ -f $npt.gro ] && { echo "  already done — skipping"; return; }
  [ -f $equi.gro ] || { echo "  NVT equilibration not done yet"; exit 1; }
  $GMX grompp -f $npt.mdp -o $npt.tpr -c ${equi}.gro -r $init.gro \
              -t ${equi}.cpt -p topol.top -n index.ndx
  # shellcheck disable=SC2086
  $GMX mdrun -v -deffnm $npt $GPUFLAGS
  grep -i 'Performance' $npt.log | tail -1 || true
}

# ------------------------------------------------------------ production
prod_run() {
  banner "NPT PRODUCTION  ($CNTMAX x 1 ns, 310 K, 1 bar, unrestrained)"
  [ -f $npt.gro ] || { echo "  NPT equilibration not done yet"; exit 1; }
  for ((cnt = 1; cnt <= CNTMAX; cnt++)); do
    istep=step5_${cnt}
    [ -f ${istep}.gro ] && { echo "  chunk $cnt already done — skipping"; continue; }
    if [ "$cnt" -eq 1 ]; then
      $GMX grompp -f $prod.mdp -o ${istep}.tpr -c ${npt}.gro -t ${npt}.cpt \
                  -p topol.top -n index.ndx
    else
      pstep=step5_$((cnt - 1))
      $GMX grompp -f $prod.mdp -o ${istep}.tpr -c ${pstep}.gro -t ${pstep}.cpt \
                  -p topol.top -n index.ndx
    fi
    echo "  --- chunk $cnt / $CNTMAX  (ns $((cnt - 1)) -> $cnt) ---"
    # shellcheck disable=SC2086
    $GMX mdrun -v -deffnm ${istep} $GPUFLAGS
    grep -i 'Performance' ${istep}.log | tail -1 || true
  done
}

case "${1:-check}" in
  check) check ;;
  mini)  check; mini_run ;;
  equil) check; equil_run ;;
  npt)   check; npt_run ;;
  prod)  check; prod_run ;;
  all)   check; mini_run; equil_run; npt_run; prod_run ;;
  *)     echo "usage: bash run_md.sh {check|mini|equil|npt|prod|all}"; exit 1 ;;
esac

banner "DONE"
