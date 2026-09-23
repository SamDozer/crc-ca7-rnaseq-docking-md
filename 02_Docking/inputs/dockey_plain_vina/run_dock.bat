for /f %%i in ('dir *.pdbqt /b') do (
vina_1.2.7_win.exe --ligand "%%i" --seed 5 --config conf.txt > "%%~ni.log"
)