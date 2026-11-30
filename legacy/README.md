# Legacy scripts

The original single-code scripts whose analysis is now offered for every code by a shared tool.
They are kept unchanged (apart from the stage 2A fixes recorded in the catalogue), so that results
made with them can be reproduced. New work should use the per-code folders.

| Original script | Replaced by | How to run the replacement |
|---|---|---|
| `orca/IR_Raman_extract_plot.py` | `vibrational_spectrum` | `python vasp/vibrations.py --help` (any code folder) |
| `orca/gen_homo_lumo_auto.sh` | `orbital_cubes` | `python vasp/orbitals.py --help` (any code folder) |
| `gaussian/g16_homo_lumo_gap.py` | `electronic_gap` | `python vasp/gap.py --help` (any code folder) |
| `vasp/BandGap_collect_save.py` | `electronic_gap` | `python vasp/gap.py --help` (any code folder) |
| `vasp/BandStructuresPlotOverlap.py` | `band_structure` | `python vasp/bands.py --help` (any code folder) |
| `vasp/extract_defect_wfc.py` | `orbital_cubes` | `python vasp/orbitals.py --help` (any code folder) |
| `vasp/pDOS-StatesOverlap.py` | `dos_plot` | `python vasp/dos.py --help` (any code folder) |
| `vasp/pDOS.py` | `dos_plot` | `python vasp/dos.py --help` (any code folder) |
| `vasp/pDOS_collect_plot.py` | `dos_plot` | `python vasp/dos.py --help` (any code folder) |
| `vasp/plot_bs.py` | `band_structure` | `python vasp/bands.py --help` (any code folder) |
| `vasp/plot_defect_levels.py` | `energy_levels` | `python vasp/levels.py --help` (any code folder) |
| `vasp/plot_energy_levels.py` | `energy_levels` | `python vasp/levels.py --help` (any code folder) |

`vasp/README_original.md`, `orca/README_original.md`: the folder READMEs as they were.
