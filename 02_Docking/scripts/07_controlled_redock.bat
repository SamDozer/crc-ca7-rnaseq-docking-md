@echo off
REM ===========================================================================
REM 07_controlled_redock.bat
REM
REM Controlled J8I redocking, run through AutoDock Vina DIRECTLY so that the
REM ligand file we supply is the ligand file that is actually docked.
REM
REM WHY BYPASS THE GUI: Dockey re-prepares the ligand from its own project
REM database, which silently discarded the edited PDBQT (run 5 output came back
REM with 31 atoms / 2 polar H / N1 typed 'N', i.e. the neutral sulfonamide).
REM Runs 4 and 5 therefore used the same ligand and the experiment was never
REM actually performed.
REM
REM TWO RUNS, identical in every parameter except the ligand:
REM   A = neutral  sulfonamide  (control - should reproduce the Dockey result)
REM   B = anionic  sulfonamide  (the variable under test)
REM
REM Box, seed, exhaustiveness, modes and CPU count are held constant.
REM ===========================================================================

REM Paths are resolved relative to this script. AutoDock Vina 1.2.7 is not
REM redistributed here: put it on PATH, or set VINA to its full path first.
set "ROOT=%~dp0.."
if not defined VINA set "VINA=vina_1.2.7_win.exe"
set "REC=%ROOT%\inputs\manual_ADT_preparation\receptor\CA7_docking_clean.pdbqt"
set "VAL=%ROOT%\inputs\manual_ADT_preparation\validation"
set "OUT=%ROOT%\results"

if not exist "%OUT%" mkdir "%OUT%"

set BOX=--center_x 19.409 --center_y 23.598 --center_z 3.367 --size_x 22 --size_y 22 --size_z 22
set OPTS=--exhaustiveness 100 --num_modes 20 --seed 5678 --cpu 8

echo ============================================================
echo RUN A : NEUTRAL sulfonamide (control)
echo ============================================================
"%VINA%" --receptor "%REC%" --ligand "%VAL%\J8I_crystal.pdbqt" ^
  %BOX% %OPTS% --out "%OUT%\J8I_neutral_directvina.pdbqt" > "%OUT%\J8I_neutral_directvina.log" 2>&1
type "%OUT%\J8I_neutral_directvina.log"

echo.
echo ============================================================
echo RUN B : ANIONIC sulfonamide (test)
echo ============================================================
"%VINA%" --receptor "%REC%" --ligand "%VAL%\J8I_crystal_anionic.pdbqt" ^
  %BOX% %OPTS% --out "%OUT%\J8I_anionic_directvina.pdbqt" > "%OUT%\J8I_anionic_directvina.log" 2>&1
type "%OUT%\J8I_anionic_directvina.log"

echo.
echo Done. Poses written to %OUT%
