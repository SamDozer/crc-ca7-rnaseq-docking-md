@echo off
REM ===========================================================================
REM 14_dock_20_compounds.bat
REM
REM Dock all 20 screening compounds into CA7 using the AD4Zn protocol validated
REM in Stage 3 (DOCKING_RECORD.md section 12B).
REM
REM EVERYTHING IS HELD CONSTANT ACROSS ALL 20 COMPOUNDS:
REM   receptor        CA7_TZ.pdbqt          (chain A + Zn2+ + 1 TZ pseudo-atom)
REM   grid maps       CA7_TZ.*.map          one shared set, union of all ligand types
REM   box centre      19.409  23.598  3.367 (crystallographic J8I centroid)
REM   box size        58 x 58 x 58 pts @ 0.375 A = 21.75 A
REM   scoring         ad4                   (AutoDock4Zn force field)
REM   exhaustiveness  100
REM   num_modes       20
REM   seed            5678
REM   cpu             8
REM
REM The box is NOT re-centred per compound. No pose is selected by hand. The
REM complete screen is generated first; ranking and interpretation come after.
REM ===========================================================================

REM Paths are resolved relative to this script. AutoDock Vina 1.2.7 is not
REM redistributed here: put it on PATH, or set VINA to its full path first.
set "ROOT=%~dp0.."
if not defined VINA set "VINA=vina_1.2.7_win.exe"
set "GRID=%ROOT%\results\screen\grid"
set "LIG=%ROOT%\results\screen\ligands"
set "OUT=%ROOT%\results\screen\docked"

if not exist "%OUT%" mkdir "%OUT%"
cd /d "%GRID%"

for %%L in ("%LIG%\*.pdbqt") do (
  echo ============================================================
  echo Docking %%~nL
  echo ============================================================
  "%VINA%" --ligand "%%L" --maps CA7_TZ --scoring ad4 ^
    --exhaustiveness 100 --num_modes 20 --seed 5678 --cpu 8 ^
    --out "%OUT%\%%~nL_docked.pdbqt" > "%OUT%\%%~nL.log" 2>&1
  echo   done %%~nL
)

echo.
echo All ligands processed. Output in %OUT%
