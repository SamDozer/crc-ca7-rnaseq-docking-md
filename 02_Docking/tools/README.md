# Third-party docking tools (not included)

These programs were used exactly as distributed and are not redistributed in this
repository. Download them from their official sources and place the files here (or put the
executables on `PATH`).

| Tool | Version used | Used for | Source |
|---|---|---|---|
| AutoDock Vina | 1.2.7 (win64) | all docking; `--scoring ad4 --maps` for the zinc-aware runs | https://github.com/ccsb-scripps/AutoDock-Vina/releases |
| AutoGrid | 4.2.6 | affinity maps for AutoDock4Zn | `autodocksuite-4.2.6.i86Windows.exe` from https://autodock.scripps.edu/download-autodock4/ (SHA-256 `306DC72A…C9D48755`) |
| `AD4Zn.dat` | — | AutoDock4Zn force-field parameters | AutoDock-Vina repository, `data/AD4Zn.dat` (7.4 KB) — the copy under `example/.../data/` is a 23-byte pointer, not the file |
| `zinc_pseudo.py` | — | adds the tetrahedral TZ pseudo-atom above the zinc | AutoDock-Vina repository, `example/autodock_scripts/` |
| `prepare_gpf4zn.py` | — | grid parameter file with the zinc terms (runs under MGLTools' Python 2.7) | AutoDock-Vina repository, `example/autodock_scripts/` |
| MGLTools / AutoDockTools | 1.5.7 | manual receptor and J8I PDBQT preparation (see `../inputs/`) | https://ccsb.scripps.edu/mgltools/ |
| Dockey | 1.0.5 | GUI runs of plain Vina during redocking (runs 1–5) | https://github.com/lmdu/dockey |

The `.bat` scripts in `../scripts/` look for `vina_1.2.7_win.exe` on `PATH`; set the `VINA`
environment variable to its full path to use a copy elsewhere.

**Regenerating the AutoDock4Zn maps** (the `.map` files are excluded because they are
large and fully determined by the inputs). From `results/screen/grid/`, with the tools
above available:

```bat
python zinc_pseudo.py -r CA7_docking_clean.pdbqt -o CA7_TZ.pdbqt
"C:\Program Files (x86)\MGLTools-1.5.7\python.exe" prepare_gpf4zn.py -r CA7_TZ.pdbqt -l ..\ligands\acetazolamide.pdbqt -o CA7_screen.gpf -p npts=58,58,58 -p gridcenter=19.409,23.598,3.367 --zinc_ff AD4Zn.dat
autogrid4.exe -p CA7_screen.gpf -l CA7_screen.glg
```

The `.gpf` and `.glg` actually used are kept in `results/`, so the regenerated maps can be
checked against them.
