# CompMatTools: tool catalogue

<!-- Generated from catalog.json by `compmattools markdown > TOOLS.md`. Edit catalog.json, not this file. -->

Catalogue of the scripts in this repository, for people and for agents. Read it before writing a new script from scratch.

*How this was built (2026-12-01).* Every entry was written from the script's source code and the folder READMEs. Stage 1 ran no script on data. Stage 2 runs are smoke checks on analytic or code-generated cases, named in each status_detail; none is a validation against a reference calculation. Known issues were found by reading the code. Claims about removed library APIs were checked on 2026-12-01 against numpy 1.26.4, scipy 1.13.1, pandas 2.3.2 and the pymatgen installed in the author's environment. Stage 2 (December 2026) fixed some of them; each fix is listed under the tool's 'changes', and the issues still open stay under 'known_issues'.

**Status values**

- `validated`: A test in tests/ compares the tool's output with a known answer (an analytic case or a reference calculation). The entry says whether that is a validation (nothing fitted) or a calibration.
- `ok`: Parses, and nothing in the source points at a particular machine or project. It may still need its standard input files in the working directory, and may have the known issues listed.
- `hardcoded_paths`: Input locations or dataset-specific file names are fixed in the source (explicit placeholders or project folder names). Edit the lines listed in edit_before_use before running.
- `broken`: Cannot produce its intended output as written: a syntax error, or an error or logic fault reached on every input. See status_detail. Not fixed on purpose: the correct fix is the author's decision.

## Summary

| Tool | Script | Codes | Status | Purpose |
|---|---|---|---|---|
| [`omp_parallelism`](#omp-parallelism) | `HPCbenchmarking/omp_parallelism.py` | VASP | ok | Bar chart of SCF time for 4, 8 and 16 OpenMP threads, with the times normalised to a 1-OMP reference annotated on the bars. |
| [`speedup_efficiency_single_node`](#speedup-efficiency-single-node) | `HPCbenchmarking/speedup_efficiency_single_node.py` | VASP | ok | Speed-up S(N) = T(1)/T(N) and parallel efficiency S(N)/N x 100 versus number of CPUs on one node, plus SCF time versus CPUs. |
| [`speedup_efficiency_multiple_nodes`](#speedup-efficiency-multiple-nodes) | `HPCbenchmarking/speedup_efficiency_multiple_nodes.py` | VASP | ok | Speed-up, efficiency and SCF time versus number of CPUs, one curve per node count (1, 2, 4 nodes). |
| [`orca_ir_raman`](#orca-ir-raman) | `ORCA/IR_Raman_extract_plot.py` | ORCA | ok | Parse the IR SPECTRUM and RAMAN SPECTRUM blocks of an ORCA frequency output and plot both with Lorentzian broadening. |
| [`orca_homo_lumo_cubes`](#orca-homo-lumo-cubes) | `ORCA/gen_homo_lumo_auto.sh` | ORCA | ok | Find the HOMO and LUMO indices from an ORCA output and drive orca_plot non-interactively to write cube files for both orbitals. |
| [`g16_homo_lumo_gap`](#g16-homo-lumo-gap) | `gaussian16/g16-get-band-gap.sh` | Gaussian16 | ok | Read alpha and beta HOMO/LUMO eigenvalues after the last 'SCF Done' in a Gaussian 16 log; print the HOMO-LUMO gap and the two spin-flip gaps in Ha and eV (1 Ha = 27.2114 eV). |
| [`vesta_render_wavefunctions`](#vesta-render-wavefunctions) | `scripts/mkimages.sh` | VASP, VESTA | ok | Batch-render every *.vasp volumetric file in the working directory to PNG with VESTA (rotated 90 degrees about x). |
| [`poscar_layer_distances`](#poscar-layer-distances) | `VASPtools/poscar-interlayer-distances.py` | VASP | ok | Group atoms into z-layers and list, ranked, the interatomic distances within each layer (minimum image), grouping equal distances within a tolerance. |
| [`bandgap_collect`](#bandgap-collect) | `VASPtools/BandGap_collect_save.py` | VASP | ok | Walk the working directory recursively, read every vasprun.xml, and collect the band gap and whether it is direct. |
| [`bandstructure_overlay`](#bandstructure-overlay) | `VASPtools/BandStructuresPlotOverlap.py` | VASP | ok | Overlay line-mode band structures from several VASP runs (e.g. |
| [`c3v_defects`](#c3v-defects) | `VASPtools/C3vDefects.py` | VASP | ok | Substitute or remove atoms around the atom closest to the centre of a diamond supercell, to build C3v-type defects such as NV: the centre, its first neighbour, its other neighbours, and the carbon neighbours of the first neighbour each get a symbol or 'V' (vacancy). |
| [`charge_count`](#charge-count) | `VASPtools/ChargeCount.py` | VASP | ok | Electrons below and above an interface plane in a CHGCAR (e.g. |
| [`charge_transfer`](#charge-transfer) | `VASPtools/ChargeTransfer.py` | VASP | ok | Charge transfer across a metal/MoS2-type interface, for a series of systems, from the CHGCARs of the combined system and of the two isolated fragments in the same cell. |
| [`chem_group_count`](#chem-group-count) | `VASPtools/ChemGroupCount.py` | VASP | ok | Count CH, CH2, CH3, CH4, hydroxyl and water groups in a structure from O-H and C-H neighbour cutoffs (minimum image over the 27 neighbouring cells), and list isolated atoms. |
| [`diffusion_green_kubo`](#diffusion-green-kubo) | `VASPtools/DiffusionCoeff.py` | VASP | ok | Self-diffusion coefficient from a velocity autocorrelation function by the Green-Kubo relation D = (1/3) * integral of VACF dt (trapezoid rule), for every VACF* file in the working directory. |
| [`elastic_properties`](#elastic-properties) | `VASPtools/ElasticProperties.py` | VASP | ok | Read the 6x6 elastic tensor from the TOTAL ELASTIC MODULI block of an OUTCAR (kBar, divided by 10 to GPa) and compute Voigt, Reuss and Voigt-Reuss-Hill bulk and shear moduli and the isotropic Poisson ratio. |
| [`elastic_tensor_ml`](#elastic-tensor-ml) | `VASPtools/ElasticTensorML.py` | MaterialsProject | ok | Random-forest regression of the bulk modulus K_VRH on matminer's elastic-tensor dataset (load_elastic_tensor), with magpie composition, oxidation-state and density features; prints train/test R^2 and RMSE and plots residuals. |
| [`generate_bilayers`](#generate-bilayers) | `VASPtools/GenerateBilayers.py` | VASP | ok | Find commensurate supercells of two 2D layers with pymatgen's ZSLGenerator (Zur-McGill), or near-commensurate ones by a fallback search, pick one by strain and area, write the matched supercells and optionally a stacked bilayer, and log every candidate to CSV. |
| [`generate_structure_grid`](#generate-structure-grid) | `VASPtools/GenerateStructure.py` | VASP | ok | Build two-atom cells (sites at 0,0,0 and 1/2,1/2,1/2) for element pairs over a grid of lattice lengths, report space groups of the unique structures, and write every structure as a POSCAR. |
| [`mp_structures_ml`](#mp-structures-ml) | `VASPtools/GenerateStructuresMLAnalysis.py` | MaterialsProject | ok | Fetch every Materials Project entry in a chemical system (default Si-Li-C-O) and write each structure as poscar_<i>.vasp; optionally a table of Materials Project id, formula, space group, lattice constants and crystal system. |
| [`huang_rhys`](#huang-rhys) | `VASPtools/Huang-Rhys.py` | VASP, QuantumESPRESSO | ok | Huang-Rhys factor S and effective phonon energy for an optical transition: energy method (four single-point energies), displacement method (Delta Q between relaxed ground and excited states) and mode-resolved method (projection on phonon eigenvectors). |
| [`umap_projection`](#umap-projection) | `VASPtools/UMAP.py` | - | ok | Standardise the first N feature columns of a CSV dataset and plot a 2D UMAP embedding coloured by a discrete class column. |
| [`variables_correlations`](#variables-correlations) | `VASPtools/VariablesCorrelations.py` | MaterialsProject | ok | For a materials dataset: histogram of bulk modulus, bulk modulus against element 'fractions', random-forest feature importance of those fractions with its test-set MSE and R2, and bulk modulus by space group. |
| [`extract_defect_wfc`](#extract-defect-wfc) | `VASPtools/extract_defect_wfc.py` | VASP, VASPKIT | ok | Identify in-gap defect bands for both spin channels from EIGENVAL (between the bulk-like VBM and CBM, found from occupations and exchange splitting) and drive VASPKIT task 511 to export their real-space pseudo-wavefunctions. |
| [`freysoldt_nv`](#freysoldt-nv) | `VASPtools/freysoldt_correction.py` | VASP, doped | ok | Charge transition level eps(0/-) of a defect (written for NV in diamond) from bulk, q = 0 and q = -1 calculations, with the Freysoldt (FNV) correction from doped applied to the charged state. |
| [`bilayer_info`](#bilayer-info) | `VASPtools/get_bilayer_info.py` | VASP | ok | From a relaxed bilayer CONTCAR: vacuum thickness, double-layer thickness, and interlayer distance from k-means (k = 2) clustering of the z coordinates. |
| [`level_scheme_template`](#level-scheme-template) | `VASPtools/level_scheme_template.py` | VASP | ok | Vector-PDF Kohn-Sham level-scheme template: VB/CB continua as gradients, one column per spin channel, level bars with occupation arrows, optional excitation arrow and dimension bracket, panels in a grid. |
| [`phonopy_thermal_compare`](#phonopy-thermal-compare) | `VASPtools/multiple_phonopy.py` | Phonopy | ok | Compare Phonopy thermal properties (free energy, entropy, heat capacity, energy versus temperature) of several phases in one 2x2 figure; optionally report the values at chosen temperatures. |
| [`pdos_states_overlap`](#pdos-states-overlap) | `VASPtools/pDOS-StatesOverlap.py` | VASP | ok | For every directory below ROOT with a 'dos' sub-folder: plot per-atom element-resolved and element/orbital-resolved pDOS, and compute the overlap integral of every pair of element-orbital pDOS, integral rho1(E) rho2(E) dE between EMIN and EMAX around E_F (Simpson rule). |
| [`pdos_element`](#pdos-element) | `VASPtools/pDOS.py` | VASP | ok | Total and element-projected DOS for one calculation with pymatgen's DosPlotter (Gaussian smearing 0.05 eV, window -10 to 10 eV around E_F). |
| [`pdos_collect_plot`](#pdos-collect-plot) | `VASPtools/pDOS_collect_plot.py` | VASP | ok | For each immediate sub-directory with a vasprun.xml, plot the element-projected DOS between -5 and 5 eV around E_F, divided by a maximum density. |
| [`plot_bandstructure`](#plot-bandstructure) | `VASPtools/plot_bs.py` | VASP | ok | Band structure of one calculation with pymatgen's BSPlotter, thicker lines, window -4 to 8 eV. |
| [`plot_defect_levels`](#plot-defect-levels) | `VASPtools/plot_defect_levels.py` | VASP | ok | Kohn-Sham eigenvalues per spin channel at k-point 1, referenced to an automatically detected bulk-like VBM, with occupation-aware styling to show in-gap defect states. |
| [`plot_energy_levels`](#plot-energy-levels) | `VASPtools/plot_energy_levels.py` | VASP | ok | Kohn-Sham eigenvalues per spin channel from EIGENVAL, referenced to a Fermi energy, with the value annotated on each level. |
| [`plot_pdos_template`](#plot-pdos-template) | `VASPtools/plot_pdos_template.py` | VASP | ok | Publication pDOS for one or several systems: built-in vasprun.xml/DOSCAR parser, user-defined element/orbital groups, spin-mirrored panels, magnification shown in the legend, antiferromagnetic sublattices from OUTCAR moments, and band centre over an explicit, always-reported energy window. |
| [`bond_angle_histograms`](#bond-angle-histograms) | `VASPtools/radial_distr_funct.py` | VASP | ok | Gaussian-broadened histograms of interatomic distances per element pair (bond-length histograms, not a normalised g(r)) and, optionally, of ligand-centre-ligand bond angles, from a POSCAR/CONTCAR. |
| [`generate_bilayer_notebook`](#generate-bilayer-notebook) | `VASPtools/generate_bilayer.ipynb` | VASP | ok | Scratch notebook from the development of GenerateBilayers.py. |

## omp_parallelism

`HPCbenchmarking/omp_parallelism.py` · python · hpc-benchmarking · status: **ok**

Bar chart of SCF time for 4, 8 and 16 OpenMP threads, with the times normalised to a 1-OMP reference annotated on the bars.

- **Run:** `python HPCbenchmarking/omp_parallelism.py`
- **Inputs:** None: the SCF times are lists typed into the script (lines 16-18).
- **Outputs:** OMP.png
- **Python packages:** numpy, matplotlib
- **External programs:** -
- **Status detail:** Runs as is, but it plots only the numbers typed into the source.
- **Edit before use:** omp_levels, scf_times and ref_time (lines 16-18): the data from your own benchmark.
- **Known issues:**
  - The normalised times (values near 1) are annotated at y = normalised value on an axis in seconds, so the labels sit near the bottom of the bars rather than at their tops.

## speedup_efficiency_single_node

`HPCbenchmarking/speedup_efficiency_single_node.py` · python · hpc-benchmarking · status: **ok**

Speed-up S(N) = T(1)/T(N) and parallel efficiency S(N)/N x 100 versus number of CPUs on one node, plus SCF time versus CPUs.

- **Run:** `cd HPCbenchmarking && python speedup_efficiency_single_node.py`
- **Inputs:** SCF_222_111kp.csv in the working directory, columns 'Number of CPUs' and 'SCF Time'; must contain a 1-CPU row (the reference). An example ships in HPCbenchmarking/.
- **Outputs:** metrics_1cpu_test.png
- **Python packages:** pandas, matplotlib
- **External programs:** -
- **Status detail:** Runs on the shipped example CSV.
- **Edit before use:** CSV file name (line 15) for other data; ax3 y-limit is fixed at 0-200 s (line 56).
- **Known issues:**
  - The folder README names the example CSV '222_111kp_CPU_scf.csv'; the code reads 'SCF_222_111kp.csv'.

## speedup_efficiency_multiple_nodes

`HPCbenchmarking/speedup_efficiency_multiple_nodes.py` · python · hpc-benchmarking · status: **ok**

Speed-up, efficiency and SCF time versus number of CPUs, one curve per node count (1, 2, 4 nodes).

- **Run:** `cd HPCbenchmarking && python speedup_efficiency_multiple_nodes.py`
- **Inputs:** SCF_222_222kp.csv in the working directory, columns 'Number of CPUs', 'Number of Nodes', 'SCF Time'. An example ships in HPCbenchmarking/.
- **Outputs:** metrics_Ncpu.png
- **Python packages:** pandas, matplotlib
- **External programs:** -
- **Status detail:** Runs on the shipped example CSV.
- **Edit before use:** CSV file name (line 5); node colours assume node counts 1, 2, 4 (line 20); axis limits fixed (lines 56-80).
- **Known issues:**
  - The reference time is the largest SCF time among the 4-node rows (line 16), not a serial run, so 'speedup' is relative to that run.
  - Efficiency is renormalised to its maximum within each node group (line 48), so curves for different node counts are not on a common absolute scale.

## orca_ir_raman

`ORCA/IR_Raman_extract_plot.py` · python · spectroscopy · status: **ok**

Parse the IR SPECTRUM and RAMAN SPECTRUM blocks of an ORCA frequency output and plot both with Lorentzian broadening.

- **Run:** `python ORCA/IR_Raman_extract_plot.py molecule.out [--fwhm 15] [--xmin 200] [--xmax 2000] [--out spectra.png]`
- **Inputs:** ORCA .out/.log file from a frequency calculation (Raman block optional).
- **Outputs:** Figure with IR and Raman panels, shown or saved with --out.
- **Python packages:** numpy, matplotlib
- **External programs:** -
- **Status detail:** Command-line interface; --help works.

## orca_homo_lumo_cubes

`ORCA/gen_homo_lumo_auto.sh` · bash · molecular-orbitals · status: **ok**

Find the HOMO and LUMO indices from an ORCA output and drive orca_plot non-interactively to write cube files for both orbitals.

- **Run:** `bash ORCA/gen_homo_lumo_auto.sh <basename>`
- **Inputs:** <basename>.gbw and <basename>.out in the working directory.
- **Outputs:** HOMO and LUMO cube files written by orca_plot.
- **Python packages:** -
- **External programs:** orca_plot (on PATH)
- **Status detail:** Shell syntax checks with bash -n.
- **Edit before use:** The default basename when none is given is 'carbon_fluoride'. The orca_plot menu sequence is hard-coded and may differ between ORCA versions.

## g16_homo_lumo_gap

`gaussian16/g16-get-band-gap.sh` · bash · electronic-structure · status: **ok**

Read alpha and beta HOMO/LUMO eigenvalues after the last 'SCF Done' in a Gaussian 16 log; print the HOMO-LUMO gap and the two spin-flip gaps in Ha and eV (1 Ha = 27.2114 eV).

- **Run:** `bash gaussian16/g16-get-band-gap.sh molecule.log`
- **Inputs:** Gaussian 16 .log file.
- **Outputs:** Text on stdout.
- **Python packages:** -
- **External programs:** bash, awk, bc
- **Status detail:** Shell syntax checks with bash -n.

## vesta_render_wavefunctions

`scripts/mkimages.sh` · bash · visualisation · status: **ok**

Batch-render every *.vasp volumetric file in the working directory to PNG with VESTA (rotated 90 degrees about x).

- **Run:** `cd <dir with .vasp files> && bash /path/to/scripts/mkimages.sh`
- **Inputs:** *.vasp files in the working directory (e.g. the output of extract_defect_wfc).
- **Outputs:** <name>.png for each file.
- **Python packages:** -
- **External programs:** VESTA (macOS: launched with 'open -a VESTA')
- **Status detail:** Shell syntax checks with bash -n.
- **Edit before use:** macOS only as written; 'sleep 2' between files may need tuning.

## poscar_layer_distances

`VASPtools/poscar-interlayer-distances.py` · python · structure-analysis · status: **ok**

Group atoms into z-layers and list, ranked, the interatomic distances within each layer (minimum image), grouping equal distances within a tolerance.

- **Run:** `cd <calc dir> && python /path/to/VASPtools/poscar-interlayer-distances.py`
- **Inputs:** POSCAR in the working directory.
- **Outputs:** Text on stdout.
- **Python packages:** numpy, ase
- **External programs:** -
- **Edit before use:** layer_tolerance = 0.1 A and distance_tolerance = 0.05 A are defaults of classify_distances (line 8).
- **Known issues:**
  - Despite the file name, it reports distances within each layer, not between layers.

## bandgap_collect

`VASPtools/BandGap_collect_save.py` · python · electronic-structure · status: **ok**

Walk the working directory recursively, read every vasprun.xml, and collect the band gap and whether it is direct.

- **Run:** `cd <root dir> && python /path/to/VASPtools/BandGap_collect_save.py`
- **Inputs:** vasprun.xml files anywhere below the working directory.
- **Outputs:** band_gaps.csv (Directory, Band Gap (eV), Direct).
- **Python packages:** pymatgen
- **External programs:** -
- **Known issues:**
  - Files that fail to parse are skipped with a printed message and do not appear in the CSV.

## bandstructure_overlay

`VASPtools/BandStructuresPlotOverlap.py` · python · electronic-structure · status: **ok**

Overlay line-mode band structures from several VASP runs (e.g. PBE, HSE06, CAM-B3LYP), each shifted so that its own VBM is at 0 eV; prints each run's VBM and band gap.

- **Run:** `python VASPtools/BandStructuresPlotOverlap.py PBE-prim HSE-prim CAM-prim --labels PBE HSE06 CAM-B3LYP --kpoints KPOINTS`
- **Inputs:** One directory per run, each with a line-mode vasprun.xml.; A line-mode KPOINTS file for the labels (default ./KPOINTS, shared by all runs).
- **Outputs:** band_structure_shifted.pdf and .png (stem set by --out), each with a .provenance.json; VBM and gap per run to stdout.
- **Python packages:** numpy, matplotlib, pymatgen
- **External programs:** -
- **Status detail:** Runs --help in both test environments; not run on real outputs in this repository.
- **Known issues:**
  - Only the first spin channel (Spin.up) of each run is plotted.
  - The k-point labels and distances come from the first run; all runs must share the same path.
- **Changed from the original script:**
  - Run directories, labels, KPOINTS file, energy window and output name are arguments (were fixed to PBE-prim, HSE-prim, CAM-prim).
  - Any number of runs (was three).
  - The legend has one entry per run plus the VBM line; the original added a second set of empty legend entries.
  - Saves PDF as well as PNG; --show opens a window; --no-plot prints the numbers only.

## c3v_defects

`VASPtools/C3vDefects.py` · python · defects · status: **ok**

Substitute or remove atoms around the atom closest to the centre of a diamond supercell, to build C3v-type defects such as NV: the centre, its first neighbour, its other neighbours, and the carbon neighbours of the first neighbour each get a symbol or 'V' (vacancy). Writes a POSCAR.

- **Run:** `python VASPtools/C3vDefects.py POSCAR --elements V N C C -o POSCAR_NV`
- **Inputs:** Pristine diamond supercell in POSCAR format (default POSCAR).; --elements: four symbols, e.g. V N C C for NV.
- **Outputs:** Defect POSCAR (default POSCAR_C3v) and POSCAR_C3v.provenance.json.
- **Python packages:** numpy, ase
- **External programs:** -
- **Status detail:** Runs. Checked on a 216-atom cubic diamond cell built with ASE: V N C C gives 215 atoms with one N next to the vacancy.
- **Known issues:**
  - The centre is found from half the cell diagonal (find_central_atom), which assumes an orthogonal cell.
  - Which neighbour is 'first' follows ASE's NeighborList order, not a crystallographic direction.
  - The species order in the written POSCAR follows the atom order, so species can repeat (e.g. 'C N C'); the POTCAR must follow the same order, or sort the file first.
  - In the second-shell step the central atom is also a carbon neighbour of the first neighbour, unless it was substituted; with some --elements combinations it is marked twice. The script now stops with an error instead of deleting a wrong atom.
- **Changed from the original script:**
  - Docstring indentation fixed (was an IndentationError at line 16).
  - Added a command-line driver (the file had none).
  - Cutoff is an option (default 1.6 A, as before).
  - New check: stops if the same site is marked as a vacancy twice; before, the second deletion removed an unrelated atom.

## charge_count

`VASPtools/ChargeCount.py` · python · charge-analysis · status: **ok**

Electrons below and above an interface plane in a CHGCAR (e.g. a metal/MoS2 slab). The plane is halfway in fractional z between the highest atom of the lower species and the lowest atom of the upper species. Electron counts are grid sums divided by the number of grid points.

- **Run:** `python VASPtools/ChargeCount.py CHGCAR --poscar POSCAR --lower Au --upper S --json charge.json`
- **Inputs:** CHGCAR (default ./CHGCAR).; Structure file used to place the interface (default ./POSCAR).; --lower / --upper species (defaults Au and S, as in the original).
- **Outputs:** Electron counts to stdout; with --json, a summary with N_electrons_total, N_electrons_below, N_electrons_above, the raw grid sums and the interface position.
- **Python packages:** numpy, pymatgen
- **External programs:** -
- **Status detail:** Runs. Checked on an analytic case (uniform density of 10 electrons, plane at z = 0.3): 3 and 7 electrons.
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Known issues:**
  - Assumes the c axis along z with a and b in the xy plane.
  - No unwrapping: an atom wrapped across the cell boundary can move the interface plane.
  - The plane index is floor(z_frac x N_z), as in the original, so the plane lies on the grid point at or below the midpoint.
- **Changed from the original script:**
  - Line 18 fixed: it read .species_string from numpy rows of frac_coords (AttributeError on every input); it now iterates over sites.
  - Reports electrons (grid sum / N_grid). The original printed the raw grid sum as 'Total charge'; the raw sums are still printed and saved, labelled as such.
  - Species and file names are options (defaults as before).

## charge_transfer

`VASPtools/ChargeTransfer.py` · python · charge-analysis · status: **ok**

Charge transfer across a metal/MoS2-type interface, for a series of systems, from the CHGCARs of the combined system and of the two isolated fragments in the same cell. Reports the plane-partitioned transfer dN_lower = N_below(AB) - N_below(A) - N_below(B) (and above), the original script's definition N_below(AB) - N_total(A), and a check of the electron count against NELECT.

- **Run:** `python VASPtools/ChargeTransfer.py --metals Au Ni Cu Ag Pd Al --json transfer.json`
- **Inputs:** Per system directory (default pattern '{m}-MoS2'): CHGCAR, CHGCAR.{m}, CHGCAR.MoS2, CONTCAR, OUTCAR (for NELECT). Patterns and species are options.; --metals: the list substituted for {m}.
- **Outputs:** Per system, to stdout; with --json, a summary keyed by system directory with dN_lower_e, dN_upper_e, original_definition_to_lower_e, original_definition_to_upper_e, N_total_change_e, N_AB_minus_NELECT_e and the electron counts.
- **Python packages:** numpy, pymatgen
- **External programs:** -
- **Status detail:** Rewritten in stage 2A from the documented purpose (the original stopped at an incomplete line). Checked on an analytic case (step densities): transfer of -2 / +2 electrons as constructed. Not yet checked on real CHGCARs.
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Known issues:**
  - A plane partition is not a Bader or Hirshfeld partition; tails of one fragment's density across the plane count for the other.
  - Assumes the c axis along z, the same grid in all three CHGCARs, and no atoms wrapped across the cell boundary.
  - Which of the two transfer definitions to quote is the author's decision; both are reported.
- **Changed from the original script:**
  - Rewritten from the documented purpose: the right-hand side of line 85 ('tran1=') was not recoverable; the variable was never used.
  - Electrons are grid sum / N_grid; the original divided grid sums by the cell volume, which does not give electrons.
  - Adds the plane-partitioned transfer of the density difference, alongside the original definition.
  - NELECT is read from the 'NELECT =' line of OUTCAR instead of pymatgen's Outcar parser, and compared with the integrated charge.
  - The interface uses fractional z (the original used Cartesian z divided by c_zz, the same thing when c is along z).

## chem_group_count

`VASPtools/ChemGroupCount.py` · python · structure-analysis · status: **ok**

Count CH, CH2, CH3, CH4, hydroxyl and water groups in a structure from O-H and C-H neighbour cutoffs (minimum image over the 27 neighbouring cells), and list isolated atoms.

- **Run:** `python VASPtools/ChemGroupCount.py CONTCAR --oh_cutoff 1.2 --ch_cutoff 1.2`
- **Inputs:** POSCAR/CONTCAR-format file.
- **Outputs:** Group counts and atom indices on stdout.
- **Python packages:** numpy
- **External programs:** -
- **Status detail:** Command-line interface; --help works.
- **Known issues:**
  - The reader takes coordinate lines as Cartesian and adds Cartesian lattice translations; it does not read the Direct/Cartesian line. For a file in Direct coordinates the distances are wrong.
  - Assumes no 'Selective dynamics' line (coordinates read from line 9).

## diffusion_green_kubo

`VASPtools/DiffusionCoeff.py` · python · molecular-dynamics · status: **ok**

Self-diffusion coefficient from a velocity autocorrelation function by the Green-Kubo relation D = (1/3) * integral of VACF dt (trapezoid rule), for every VACF* file in the working directory.

- **Run:** `cd <dir with VACF files> && python /path/to/VASPtools/DiffusionCoeff.py`
- **Inputs:** Files whose names start with 'VACF' in the working directory: column 1 time in fs, column 2 VACF.
- **Outputs:** diffusion_coefficients.csv (Crystal, Diffusion Coefficient (cm^2/s)).
- **Python packages:** numpy, pandas
- **External programs:** -
- **Known issues:**
  - Unit assumption: the factor 1e4 converts m^2/s to cm^2/s, so the VACF column must be in m^2/s^2. This is not stated in the file.
  - Files that give NaN are collected in error_files but never reported.
  - Uses np.trapz, deprecated in NumPy 2.0 in favour of np.trapezoid.

## elastic_properties

`VASPtools/ElasticProperties.py` · python · mechanical-properties · status: **ok**

Read the 6x6 elastic tensor from the TOTAL ELASTIC MODULI block of an OUTCAR (kBar, divided by 10 to GPa) and compute Voigt, Reuss and Voigt-Reuss-Hill bulk and shear moduli and the isotropic Poisson ratio. Optional directional Young's modulus, linear compressibility and shear maps.

- **Run:** `python VASPtools/ElasticProperties.py OUTCAR --json elastic.json`
- **Inputs:** OUTCAR from an IBRION = 6, ISIF >= 3 run (default ./OUTCAR).
- **Outputs:** Cij.csv (GPa) and output.csv in --outdir (default: the OUTCAR's directory), each with a .provenance.json; with --directional, YoungsModulus.eps and LinearCompress.eps; with --json, K_Voigt_GPa, K_Reuss_GPa, G_Voigt_GPa, G_Reuss_GPa, K_VRH_GPa, G_VRH_GPa, poisson_ratio_isotropic and Cij_GPa.
- **Python packages:** numpy, pandas, matplotlib
- **External programs:** -
- **Status detail:** moduli() is checked by tests/test_elastic_moduli.py against closed forms (isotropic tensors from K and G; a cubic tensor): a validation, nothing fitted. The OUTCAR reader was run only on an analytic tensor written in the OUTCAR block format, not on a real OUTCAR, so the tool is not marked validated yet.
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Known issues:**
  - The directional functions index the compliance in Voigt order (xx, yy, zz, yz, xz, xy); VASP prints the tensor as XX YY ZZ XY YZ ZX. Bulk and shear moduli do not depend on this; the directional maps do. Unverified.
  - Every 7-column line with a two-letter first field after the first 'TOTAL ...' line is read; the script now stops unless exactly 6 rows are found.
- **Changed from the original script:**
  - G_Voigt formula corrected to ((C11+C22+C33) - (C12+C23+C31) + 3(C44+C55+C66))/15 (Hill 1952). The original had a factor 4 on the first two sums, which overestimates G_V by ((C11+C22+C33) - (C12+C23+C31))/5: for an isotropic tensor with K = 100 GPa and G = 50 GPa it gave G_V = 110 GPa, G_VRH = 80 GPa and Poisson ratio 0.184 instead of 50, 50 and 0.286. Every G_V, G_VRH and Poisson ratio computed with the old script is affected; K values are not.
  - np.float replaced by float (np.float was removed in NumPy 1.24; same meaning).
  - The summary table is built from an ordered list. The original built it from a Python set, which reorders the values, so the labels in output.csv could be attached to the wrong numbers.
  - OUTCAR path and output directory are arguments (were a placeholder plus a project sub-folder).
  - The directional maps, unreachable after sys.exit in the original, run with --directional; pylab.colorbar replaced by plt.colorbar, tick labels trimmed to the 6 ticks, and a stray imshow in the shear loop removed so that it runs on current matplotlib.

## elastic_tensor_ml

`VASPtools/ElasticTensorML.py` · python · machine-learning · status: **ok**

Random-forest regression of the bulk modulus K_VRH on matminer's elastic-tensor dataset (load_elastic_tensor), with magpie composition, oxidation-state and density features; prints train/test R^2 and RMSE and plots residuals.

- **Run:** `python VASPtools/ElasticTensorML.py`
- **Inputs:** None: the dataset is downloaded by matminer.
- **Outputs:** R^2 and RMSE on stdout; rf_regression_residuals.html through figrecipes.
- **Python packages:** numpy, pandas, scikit-learn, matminer, figrecipes
- **External programs:** network access for the dataset download
- **Needs:** matminer<0.9.2
- **Known issues:**
  - The VASPtools README says cross-validation; the code does a single 80/20 split (cross_val_score and KFold are imported but not used).
  - The residual plot imports figrecipes (line 63), an old matminer plotting package; if it is missing the script fails after printing the metrics.
  - Fails at import on matminer 0.9.2 (checked): line 7 imports CompositionToOxidComposition from matminer.featurizers.composition, but in 0.9.2 it lives in matminer.featurizers.conversions. The version where it moved was not checked, so the constraint below only excludes what was tested.

## generate_bilayers

`VASPtools/GenerateBilayers.py` · python · structure-generation · status: **ok**

Find commensurate supercells of two 2D layers with pymatgen's ZSLGenerator (Zur-McGill), or near-commensurate ones by a fallback search, pick one by strain and area, write the matched supercells and optionally a stacked bilayer, and log every candidate to CSV.

- **Run:** `cd <dir with the two POSCARs> && python /path/to/VASPtools/GenerateBilayers.py`
- **Inputs:** POSCAR_WO3 and POSCAR_graphene in the working directory (names set on lines 38-39).
- **Outputs:** POSCAR_WO3_SC, POSCAR_graphene_SC, optional POSCAR_bilayer_check, bilayers_summary.csv.
- **Python packages:** numpy, pymatgen, ase
- **External programs:** -
- **Status detail:** Settings live in a configuration block at the top of the file.
- **Edit before use:** Input file names (lines 38-39) and search tolerances, autopick limits, interlayer gap and vacuum (lines 42-65).

## generate_structure_grid

`VASPtools/GenerateStructure.py` · python · structure-generation · status: **ok**

Build two-atom cells (sites at 0,0,0 and 1/2,1/2,1/2) for element pairs over a grid of lattice lengths, report space groups of the unique structures, and write every structure as a POSCAR.

- **Run:** `python VASPtools/GenerateStructure.py`
- **Inputs:** None: elements and parameter ranges are set in the script (lines 15-26).
- **Outputs:** <formula>_<spacegroup>_cell<i>.vasp files in the working directory.
- **Python packages:** pymatgen
- **External programs:** -
- **Edit before use:** elements and the a, b, c, alpha, beta, gamma ranges (lines 15-26).
- **Known issues:**
  - The angle ranges are looped over but never used: the lattice is always orthogonal [[a,0,0],[0,b,0],[0,0,c]] (line 36), so the angle loop only produces duplicates.
  - The files written are all generated structures (line 57), not the unique ones found by StructureMatcher.
  - The VASPtools README mentions an output directory argument; the script writes to the working directory.

## mp_structures_ml

`VASPtools/GenerateStructuresMLAnalysis.py` · python · machine-learning · status: **ok**

Fetch every Materials Project entry in a chemical system (default Si-Li-C-O) and write each structure as poscar_<i>.vasp; optionally a table of Materials Project id, formula, space group, lattice constants and crystal system.

- **Run:** `MP_API_KEY=... python VASPtools/GenerateStructuresMLAnalysis.py --elements Si Li C O --outdir structures --table structures.csv`
- **Inputs:** Environment variable MP_API_KEY (your Materials Project key).; --elements: the chemical system.
- **Outputs:** poscar_<i>.vasp in --outdir; with --table, a CSV (lattice constants in Angstrom) and its .provenance.json.
- **Python packages:** pandas, matplotlib, pymatgen, mp-api, matminer
- **External programs:** network access to Materials Project
- **Status detail:** Runs --help. Not run against Materials Project here: it needs a key and network access, and mp-api does not import in the author's conda environment (emmet/pymatgen mismatch).
- **Known issues:**
  - The Materials Project id is taken from entry.material_id, entry.data['material_id'] or entry.entry_id, whichever exists; which one this mp-api version provides was not checked.
  - The VASPtools README promises JSON or CSV descriptor files; that draft code never ran and was removed (see changes).
- **Changed from the original script:**
  - The API key is read from the environment variable MP_API_KEY only; it is never a file value or an argument (two keys had been committed in the past).
  - Output directory and chemical system are arguments.
  - The unreachable code after sys.exit(-1) (draft phase-diagram and descriptor code with undefined names) was removed; it is in the git history up to commit d4eda9d.
  - The table built in the original but never saved can be written with --table.

## huang_rhys

`VASPtools/Huang-Rhys.py` · python · defects · status: **ok**

Huang-Rhys factor S and effective phonon energy for an optical transition: energy method (four single-point energies), displacement method (Delta Q between relaxed ground and excited states) and mode-resolved method (projection on phonon eigenvectors).

- **Run:** `python VASPtools/Huang-Rhys.py vasp --gs-poscar gs/CONTCAR --es-poscar es/CONTCAR --gs-outcar gs/OUTCAR --es-outcar es/OUTCAR [--gs-sp-outcar gs_sp/OUTCAR --es-sp-outcar es_sp/OUTCAR] [--phonon-outcar phonons/OUTCAR] [--omega 0.065] [--plot]`
- **Inputs:** VASP: ground- and excited-state CONTCAR/OUTCAR, optional cross single-point OUTCARs, optional IBRION = 6 phonon OUTCAR. QE: the matching .out files and an optional dynmat output.
- **Outputs:** Summary on stdout; with --plot, configuration-coordinate diagram and spectral function figures.
- **Python packages:** numpy, matplotlib (optional, for --plot), ase (optional; built-in parsers otherwise)
- **External programs:** -
- **Status detail:** Command-line interface; --help works.
- **Known issues:**
  - Run with no subcommand, or with 'demo', it computes on random synthetic structures (np.random, seed 42). Those numbers are illustrative only and must never be reported as results.
  - The demo docstring says 215 atoms; the code uses N = 64.
  - The header calls the file auto-generated. No benchmark against a system with a known answer is in this repository: validate before production use.

## umap_projection

`VASPtools/UMAP.py` · python · machine-learning · status: **ok**

Standardise the first N feature columns of a CSV dataset and plot a 2D UMAP embedding coloured by a discrete class column. Defaults reproduce the original (ALMAP_test.csv, 49 features, classes L, AL1, AL2, AL3 in column HSE).

- **Run:** `python VASPtools/UMAP.py ALMAP_test.csv --drop 'Unnamed: 0' Bilayer --n-features 49 --target HSE --classes L AL1 AL2 AL3`
- **Inputs:** CSV dataset (default ALMAP_test.csv); feature columns first, after the dropped columns.
- **Outputs:** umap.pdf and umap.png (stem set by --out), each with a .provenance.json.
- **Python packages:** pandas, scikit-learn, matplotlib, seaborn, umap-learn
- **External programs:** -
- **Status detail:** Runs --help in the author's conda environment (scikit-learn missing in the clean venv); not run on real outputs in this repository.
- **Known issues:**
  - Rows with any missing value are dropped before the embedding.
  - UMAP coordinates have no physical meaning; distances between clusters are not quantitative.
- **Changed from the original script:**
  - dropna(0) replaced by dropna(axis=0) (pandas 2 rejects the positional axis).
  - File, dropped columns, number of features, class column and labels, and seed are arguments.
  - A second scaled array of 50 columns, computed but unused, was removed.
  - The figure is saved (PDF and PNG); the original only showed it.

## variables_correlations

`VASPtools/VariablesCorrelations.py` · python · machine-learning · status: **ok**

For a materials dataset: histogram of bulk modulus, bulk modulus against element 'fractions', random-forest feature importance of those fractions with its test-set MSE and R2, and bulk modulus by space group. Defaults reproduce the original (dataframe.csv, Si C Li O, K_VRH).

- **Run:** `python VASPtools/VariablesCorrelations.py dataframe.csv --elements Si C Li O --target K_VRH --outdir figs`
- **Inputs:** CSV with a formula column ('-'-separated parts), a bulk-modulus column in GPa and a space-group column.
- **Outputs:** BulkModDist, ConcSpaceGroup, ML and Correlations as PDF and PNG in --outdir, each with a .provenance.json; MSE, R2 and the correlation matrix to stdout.
- **Python packages:** pandas, matplotlib, seaborn, scikit-learn
- **External programs:** -
- **Status detail:** Parses; seaborn is not installed in either test environment, so the import and --help checks are skipped.
- **Known issues:**
  - The 'element fraction' counts substring occurrences in the string form of a list divided by the string length; it is not a stoichiometric fraction (e.g. 'C' also matches inside 'Cl').
  - The forest has no fixed seed by default (as in the original), so the importances vary between runs; use --seed.
- **Changed from the original script:**
  - The first df.corr() on the whole frame (unused, and a ValueError on pandas 2 with text columns) was removed; the correlation of the numeric columns is printed.
  - File, columns, elements and output directory are arguments.
  - MSE and R2, computed but never shown in the original, are printed.
  - Unused imports (adjustText, re, scipy.stats, pymatgen Composition) removed, so those packages are no longer needed.
  - Figures saved as PDF and PNG; the plots are no longer shown by default.

## extract_defect_wfc

`VASPtools/extract_defect_wfc.py` · python · defects · status: **ok**

Identify in-gap defect bands for both spin channels from EIGENVAL (between the bulk-like VBM and CBM, found from occupations and exchange splitting) and drive VASPKIT task 511 to export their real-space pseudo-wavefunctions.

- **Run:** `cd <calc dir> && python /path/to/VASPtools/extract_defect_wfc.py`
- **Inputs:** EIGENVAL (spin-polarised), WAVECAR and POSCAR in the working directory.
- **Outputs:** <dirname>_band<N>_spin<S>_<orig>.vasp files and vaspkit_511.log.
- **Python packages:** pandas
- **External programs:** vaspkit (on PATH)
- **Edit before use:** VASPKIT_INPUT_TEMPLATE (line 98) if your VASPKIT version uses a different menu sequence for task 511.
- **Known issues:**
  - Only k-point 1 is used for band detection and extraction.

## freysoldt_nv

`VASPtools/freysoldt_correction.py` · python · defects · status: **ok**

Charge transition level eps(0/-) of a defect (written for NV in diamond) from bulk, q = 0 and q = -1 calculations, with the Freysoldt (FNV) correction from doped applied to the charged state. Reports the level above the bulk VBM and as a fraction of the Kohn-Sham gap.

- **Run:** `python VASPtools/freysoldt_correction.py --bulk bulk --neutral NV0 --charged NVm --dielectric 5.7 --json nv.json`
- **Inputs:** --bulk, --neutral, --charged: directories with vasprun.xml; the bulk and charged ones also with LOCPOT.; --dielectric: static dielectric constant (required; the original used 5.7 for diamond).
- **Outputs:** freysoldt_correction_NVm.pdf and .png (correction plot) with .provenance.json; with --json, E_corr_Freysoldt_qm1_eV, epsilon_0m_above_VBM_eV, gap_KS_bulk_eV and the energies.
- **Python packages:** numpy, matplotlib, pymatgen, doped
- **External programs:** -
- **Status detail:** Runs --help. Not run on real outputs here; doped does not import in the author's conda environment (doped requires a different pymatgen).
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Known issues:**
  - A private doped function (_get_species_from_composition_diff) is replaced at run time. This depends on doped's internals and may break with other doped versions.
  - Only the (0/-) level: charge states 0 and -1 are fixed in the code.
  - The VBM is the bulk Kohn-Sham VBM; the result inherits the functional's gap error.
- **Changed from the original script:**
  - The three directories and the dielectric constant are arguments (were placeholders and a fixed 5.7). The dielectric constant has no default, so a run on another material cannot silently use diamond's value.
  - doped is imported and patched only when the calculation runs, not at import.
  - Figure saved as PDF and PNG (was PNG only).

## bilayer_info

`VASPtools/get_bilayer_info.py` · python · structure-analysis · status: **ok**

From a relaxed bilayer CONTCAR: vacuum thickness, double-layer thickness, and interlayer distance from k-means (k = 2) clustering of the z coordinates.

- **Run:** `cd <calc dir> && python /path/to/VASPtools/get_bilayer_info.py`
- **Inputs:** CONTCAR in the working directory.
- **Outputs:** Text on stdout.
- **Python packages:** numpy, pymatgen, scikit-learn
- **External programs:** -
- **Edit before use:** cut = 0.9 (line 26): fractional z above which atoms are wrapped down by 1.
- **Known issues:**
  - Assumes Direct coordinates, no 'Selective dynamics' line, and the c axis along z (only the z component of c is used).
  - The interlayer distance is the separation of the two cluster centres (mean z of each layer), not the closest approach between layers.

## level_scheme_template

`VASPtools/level_scheme_template.py` · python · plotting-template · status: **ok**

Vector-PDF Kohn-Sham level-scheme template: VB/CB continua as gradients, one column per spin channel, level bars with occupation arrows, optional excitation arrow and dimension bracket, panels in a grid. Drawn entirely from a Python dictionary.

- **Run:** `python VASPtools/level_scheme_template.py   # or: import and call scheme_grid(specs)`
- **Inputs:** Level energies and occupations written into the EXAMPLE dictionary (line 278) or passed to scheme_grid() from another script.
- **Outputs:** level_scheme_example.pdf and level_scheme_example.png.
- **Python packages:** numpy, matplotlib
- **External programs:** -
- **Edit before use:** The EXAMPLE data (line 278) for your own levels.
- **Known issues:**
  - The EXAMPLE energies in the file only illustrate the layout. Do not cite them as results.

## phonopy_thermal_compare

`VASPtools/multiple_phonopy.py` · python · phonons · status: **ok**

Compare Phonopy thermal properties (free energy, entropy, heat capacity, energy versus temperature) of several phases in one 2x2 figure; optionally report the values at chosen temperatures.

- **Run:** `python VASPtools/multiple_phonopy.py bulk-alpha/phonons333 bulk-delta/phonons222 --labels Alpha Delta --at-T 300 --json thermal.json`
- **Inputs:** One directory per phase, each with thermal_properties.yaml from phonopy -t.; --labels: one label per directory.
- **Outputs:** phonopy_thermal_properties.pdf and .png (stem set by --out), each with a .provenance.json; with --json, F_kJ_mol, S_J_K_mol, Cv_J_K_mol, E_kJ_mol per phase at each --at-T temperature on the phonopy grid.
- **Python packages:** numpy, matplotlib, pyyaml
- **External programs:** -
- **Status detail:** Runs on two code-generated thermal_properties.yaml files; the JSON values match the files. Not run on real phonopy output here.
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Known issues:**
  - Quantities are as stored in thermal_properties.yaml (kJ/mol, J/K/mol per mole of the phonopy unit cell); cells of different size are not normalised to a common formula unit.
  - A temperature not on the phonopy grid is reported as null, not interpolated.
- **Changed from the original script:**
  - Phase directories and labels are arguments (were five fixed project folders).
  - Any number of phases; colours and line styles cycle.
  - Default output stem is phonopy_thermal_properties (was phonopy_style_thermal_properties_5phases).
  - A missing or unreadable file is reported in the JSON summary, as well as printed.

## pdos_states_overlap

`VASPtools/pDOS-StatesOverlap.py` · python · electronic-structure · status: **ok**

For every directory below ROOT with a 'dos' sub-folder: plot per-atom element-resolved and element/orbital-resolved pDOS, and compute the overlap integral of every pair of element-orbital pDOS, integral rho1(E) rho2(E) dE between EMIN and EMAX around E_F (Simpson rule).

- **Run:** `python VASPtools/pDOS-StatesOverlap.py ROOT --emin -6 --emax 6`
- **Inputs:** ROOT directory (default .) containing sub-folders named 'dos' (configurable) with vasprun.xml.
- **Outputs:** Per dos directory: Element_spd_dos_normalized.png, Element_dos_normalized.png, overlaps.csv, each with a .provenance.json.
- **Python packages:** matplotlib, pymatgen, scipy
- **External programs:** -
- **Status detail:** Runs --help in both test environments; not run on real outputs in this repository.
- **Known issues:**
  - The overlap uses only the first spin channel of each DOS; for spin-polarised runs the second channel is ignored.
  - The overlap is not normalised, so its value depends on the pDOS magnitude and units (states/eV squared times eV).
  - An error in one directory is printed and the crawl continues; check the log.
- **Changed from the original script:**
  - scipy.integrate.simps replaced by simpson (simps was removed in SciPy 1.14). For an even number of samples SciPy >= 1.11 uses a different end correction, so overlaps can differ slightly from runs with older SciPy.
  - Root directory, sub-folder name and energy window are arguments; the unused placeholder vasprun.xml read was removed.
  - File names fixed: the original wrote the element/orbital plot as Element_dos_normalized.png and then overwrote Element_spd_dos_normalized.png with the element plot, so the names were swapped.
  - Works with pymatgen plotters that return either pyplot or an Axes.

## pdos_element

`VASPtools/pDOS.py` · python · electronic-structure · status: **ok**

Total and element-projected DOS for one calculation with pymatgen's DosPlotter (Gaussian smearing 0.05 eV, window -10 to 10 eV around E_F).

- **Run:** `cd <calc dir> && python /path/to/VASPtools/pDOS.py`
- **Inputs:** vasprun.xml in the working directory (LORBIT = 11).
- **Outputs:** <dirname>_pdos.png
- **Python packages:** numpy, matplotlib, pymatgen
- **External programs:** -
- **Edit before use:** energy_range, dos_sigma, stack_dos (lines 8-11).

## pdos_collect_plot

`VASPtools/pDOS_collect_plot.py` · python · electronic-structure · status: **ok**

For each immediate sub-directory with a vasprun.xml, plot the element-projected DOS between -5 and 5 eV around E_F, divided by a maximum density.

- **Run:** `cd <parent dir> && python /path/to/VASPtools/pDOS_collect_plot.py`
- **Inputs:** Sub-directories of the working directory, each with vasprun.xml.
- **Outputs:** normalized_pdos_<subdir>.png in the working directory.
- **Python packages:** matplotlib, pymatgen
- **External programs:** -
- **Edit before use:** Energy window x_min, x_max (line 26).
- **Known issues:**
  - max_density is overwritten for each element (line 36) instead of taking the maximum over elements, so the normalisation uses the last element only and curves can exceed the fixed y-limit of 1.

## plot_bandstructure

`VASPtools/plot_bs.py` · python · electronic-structure · status: **ok**

Band structure of one calculation with pymatgen's BSPlotter, thicker lines, window -4 to 8 eV.

- **Run:** `cd <calc dir> && python /path/to/VASPtools/plot_bs.py`
- **Inputs:** vasprun.xml and line-mode KPOINTS in the working directory.
- **Outputs:** band_structure.png
- **Python packages:** matplotlib, pymatgen
- **External programs:** -

## plot_defect_levels

`VASPtools/plot_defect_levels.py` · python · defects · status: **ok**

Kohn-Sham eigenvalues per spin channel at k-point 1, referenced to an automatically detected bulk-like VBM, with occupation-aware styling to show in-gap defect states. The band window runs from VBM-1 to the highest LUMO + 1.

- **Run:** `cd <calc dir> && python /path/to/VASPtools/plot_defect_levels.py`
- **Inputs:** EIGENVAL (spin-polarised) in the working directory; OUTCAR optional (E-fermi printed only).
- **Outputs:** <dirname>_shifted.png
- **Python packages:** numpy, pandas, matplotlib
- **External programs:** -
- **Known issues:**
  - The VBM reference is the spin-down eigenvalue of the detected VBM band at k-point 1.

## plot_energy_levels

`VASPtools/plot_energy_levels.py` · python · electronic-structure · status: **ok**

Kohn-Sham eigenvalues per spin channel from EIGENVAL, referenced to a Fermi energy, with the value annotated on each level. Earlier, simpler version of plot_defect_levels.py.

- **Run:** `cd <calc dir> && python /path/to/VASPtools/plot_energy_levels.py`
- **Inputs:** EIGENVAL (spin-polarised) and OUTCAR in the working directory.
- **Outputs:** <dirname>_vbm.png
- **Python packages:** numpy, pandas, matplotlib
- **External programs:** -
- **Status detail:** Runs, but with values from one specific calculation in the source. Prefer plot_defect_levels.py.
- **Edit before use:** Line 169: the Fermi energy read from OUTCAR is overwritten with -1.46 eV. Line 138: band window fixed to 1021-1025.
- **Known issues:**
  - The energy reference is the hard-coded -1.46 eV (line 169), not the value just read from OUTCAR.
  - find_homo_lumo assumes a closed shell (HOMO = NELECT/2) and the spin-up channel only.

## plot_pdos_template

`VASPtools/plot_pdos_template.py` · python · plotting-template · status: **ok**

Publication pDOS for one or several systems: built-in vasprun.xml/DOSCAR parser, user-defined element/orbital groups, spin-mirrored panels, magnification shown in the legend, antiferromagnetic sublattices from OUTCAR moments, and band centre over an explicit, always-reported energy window.

- **Run:** `python VASPtools/plot_pdos_template.py scf_dir --group "Cu 3d=Cu:d" --group "O 2p=O:p" --centre "Cu 3d" --centre-window -8 4 --out fig_pdos`
- **Inputs:** One or more calculation directories with vasprun.xml (LORBIT = 11), or DOSCAR + POSCAR; OUTCAR optional.
- **Outputs:** <out>.pdf and <out>.png; band centres on stdout and in the annotation; curves as CSV with --csv.
- **Python packages:** numpy, matplotlib
- **External programs:** -
- **Status detail:** Command-line interface; --help works. pymatgen is used if present but not required.
- **Known issues:**
  - Help texts of the options are in Italian.

## bond_angle_histograms

`VASPtools/radial_distr_funct.py` · python · structure-analysis · status: **ok**

Gaussian-broadened histograms of interatomic distances per element pair (bond-length histograms, not a normalised g(r)) and, optionally, of ligand-centre-ligand bond angles, from a POSCAR/CONTCAR.

- **Run:** `python VASPtools/radial_distr_funct.py CONTCAR --xmax 2.0 [--angles --central Au --ligand Au --cutoff 3.0]`
- **Inputs:** Structure file readable by pymatgen (default CONTCAR.txt, as in the original).
- **Outputs:** anaDistances.dat and anaDistances.pdf/.png; with --angles, anaAngles.dat and anaAngles.pdf/.png; a .provenance.json for each.
- **Python packages:** numpy, scipy, matplotlib, pymatgen
- **External programs:** -
- **Status detail:** Runs. Checked on cubic diamond (3x3x3, a = 3.567 A): the first-shell C-C histogram integrates to 432 pairs (216 x 4 / 2) and the C-C-C angle peaks at 109.45 degrees.
- **Known issues:**
  - Distances use the minimum-image convention, so pairs beyond half the cell length are missed in small cells.
  - The histogram is a sum of normalised Gaussians (counts per Angstrom); it is not divided by the shell volume or density, so it is not g(r).
- **Changed from the original script:**
  - Imports Structure and Element from pymatgen.core (top-level pymatgen.Structure no longer exists).
  - Line 186 condition inverted to keep distances <= xmax, as its comment says ('xmax act as a cutoff'); before, only the pairs beyond the cutoff were kept.
  - get_neighbors returns Neighbor objects in current pymatgen; the angle code reads nn_distance from them.
  - Debug prints removed (one per atom pair, and 'stop' at import).
  - Figures are saved (PDF and PNG) instead of only shown; --show opens them; --no-plot skips them.
  - Options for all parameters that were hard-coded (sigma, ranges, species, cutoff).

## generate_bilayer_notebook

`VASPtools/generate_bilayer.ipynb` · notebook · scratch · status: **ok**

Scratch notebook from the development of GenerateBilayers.py. It holds a single cell that imports ZSLGenerator.

- **Run:** `Not a tool; use GenerateBilayers.py.`
- **Inputs:** -
- **Outputs:** -
- **Python packages:** pymatgen
- **External programs:** jupyter
- **Status detail:** Valid notebook JSON; nothing to run.
- **Known issues:**
  - Imports from pymatgen.analysis.interface, a path that pymatgen itself warns will be removed; GenerateBilayers.py uses pymatgen.analysis.interfaces.zsl.
