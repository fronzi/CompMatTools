# CompMatTools: tool catalogue

<!-- Generated from catalog.json by `compmattools markdown > TOOLS.md`. Edit catalog.json, not this file. -->

Catalogue of the scripts in this repository, for people and for agents. Read it before writing a new script from scratch.

*How this was built (2026-12-01).* Every entry was written from the script's source code and the folder READMEs. No script was run on real data. Known issues were found by reading the code. Claims about removed library APIs were checked on 2026-12-01 against numpy 1.26.4, scipy 1.13.1, pandas 2.3.2 and the pymatgen installed in the author's environment. They are listed so that a caller is not surprised; none has been fixed.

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
| [`bandstructure_overlay`](#bandstructure-overlay) | `VASPtools/BandStructuresPlotOverlap.py` | VASP | fixed paths: edit before use | Overlay band structures from three calculations (labelled PBE, HSE06, CAM-B3LYP), each shifted so its VBM is at 0 eV. |
| [`c3v_defects`](#c3v-defects) | `VASPtools/C3vDefects.py` | VASP | NOT WORKING | Intended: substitute the central atom of a diamond supercell, its neighbours and second neighbours (or remove them, 'V' = vacancy) to build a C3v defect, and write a POSCAR. |
| [`charge_count`](#charge-count) | `VASPtools/ChargeCount.py` | VASP | NOT WORKING | Intended: total charge in a CHGCAR, and the charge below and above an Au/S interface plane placed midway between the top Au and the bottom S atom. |
| [`charge_transfer`](#charge-transfer) | `VASPtools/ChargeTransfer.py` | VASP | NOT WORKING | Intended: for a series of metal/MoS2 heterostructures (M = Au, Ni, Cu, Ag, Pd, Al), split the CHGCAR at the metal/S interface and compare with the isolated-fragment densities to estimate charge transfer. |
| [`chem_group_count`](#chem-group-count) | `VASPtools/ChemGroupCount.py` | VASP | ok | Count CH, CH2, CH3, CH4, hydroxyl and water groups in a structure from O-H and C-H neighbour cutoffs (minimum image over the 27 neighbouring cells), and list isolated atoms. |
| [`diffusion_green_kubo`](#diffusion-green-kubo) | `VASPtools/DiffusionCoeff.py` | VASP | ok | Self-diffusion coefficient from a velocity autocorrelation function by the Green-Kubo relation D = (1/3) * integral of VACF dt (trapezoid rule), for every VACF* file in the working directory. |
| [`elastic_properties`](#elastic-properties) | `VASPtools/ElasticProperties.py` | VASP | fixed paths: edit before use | Read the 6x6 elastic tensor from an OUTCAR (kBar, divided by 10 to GPa), compute Voigt, Reuss and Voigt-Reuss-Hill bulk and shear moduli and the isotropic Poisson ratio; the file also contains directional Young's modulus, shear modulus and linear compressibility maps after an early exit. |
| [`elastic_tensor_ml`](#elastic-tensor-ml) | `VASPtools/ElasticTensorML.py` | MaterialsProject | ok | Random-forest regression of the bulk modulus K_VRH on matminer's elastic-tensor dataset (load_elastic_tensor), with magpie composition, oxidation-state and density features; prints train/test R^2 and RMSE and plots residuals. |
| [`generate_bilayers`](#generate-bilayers) | `VASPtools/GenerateBilayers.py` | VASP | ok | Find commensurate supercells of two 2D layers with pymatgen's ZSLGenerator (Zur-McGill), or near-commensurate ones by a fallback search, pick one by strain and area, write the matched supercells and optionally a stacked bilayer, and log every candidate to CSV. |
| [`generate_structure_grid`](#generate-structure-grid) | `VASPtools/GenerateStructure.py` | VASP | ok | Build two-atom cells (sites at 0,0,0 and 1/2,1/2,1/2) for element pairs over a grid of lattice lengths, report space groups of the unique structures, and write every structure as a POSCAR. |
| [`mp_structures_ml`](#mp-structures-ml) | `VASPtools/GenerateStructuresMLAnalysis.py` | MaterialsProject | fixed paths: edit before use | Fetch all Materials Project entries in the Si-Li-C-O chemical system, tabulate formula, space group, lattice constants and crystal system, and write each structure as poscar_<i>.vasp. |
| [`huang_rhys`](#huang-rhys) | `VASPtools/Huang-Rhys.py` | VASP, QuantumESPRESSO | ok | Huang-Rhys factor S and effective phonon energy for an optical transition: energy method (four single-point energies), displacement method (Delta Q between relaxed ground and excited states) and mode-resolved method (projection on phonon eigenvectors). |
| [`umap_projection`](#umap-projection) | `VASPtools/UMAP.py` | - | fixed paths: edit before use | Standardise the first 49 feature columns of a dataset and plot a 2D UMAP embedding coloured by a discrete band-gap class (L, AL1, AL2, AL3). |
| [`variables_correlations`](#variables-correlations) | `VASPtools/VariablesCorrelations.py` | MaterialsProject | fixed paths: edit before use | For a Si-C-Li-O dataset: histogram of bulk modulus, bulk modulus versus element fraction, random-forest feature importance of the element fractions, and bulk modulus by space group. |
| [`extract_defect_wfc`](#extract-defect-wfc) | `VASPtools/extract_defect_wfc.py` | VASP, VASPKIT | ok | Identify in-gap defect bands for both spin channels from EIGENVAL (between the bulk-like VBM and CBM, found from occupations and exchange splitting) and drive VASPKIT task 511 to export their real-space pseudo-wavefunctions. |
| [`freysoldt_nv`](#freysoldt-nv) | `VASPtools/freysoldt_correction.py` | VASP, doped | fixed paths: edit before use | For an NV centre in diamond: parse bulk, NV0 and NV- calculations with doped, apply the Freysoldt (FNV) correction to NV-, and print the (0/-) charge-transition level relative to the VBM and as a fraction of the Kohn-Sham gap. |
| [`bilayer_info`](#bilayer-info) | `VASPtools/get_bilayer_info.py` | VASP | ok | From a relaxed bilayer CONTCAR: vacuum thickness, double-layer thickness, and interlayer distance from k-means (k = 2) clustering of the z coordinates. |
| [`level_scheme_template`](#level-scheme-template) | `VASPtools/level_scheme_template.py` | VASP | ok | Vector-PDF Kohn-Sham level-scheme template: VB/CB continua as gradients, one column per spin channel, level bars with occupation arrows, optional excitation arrow and dimension bracket, panels in a grid. |
| [`phonopy_thermal_compare`](#phonopy-thermal-compare) | `VASPtools/multiple_phonopy.py` | Phonopy | fixed paths: edit before use | Plot Helmholtz free energy, entropy, heat capacity and energy versus temperature from several Phonopy thermal_properties.yaml files on common axes (2x2 panels). |
| [`pdos_states_overlap`](#pdos-states-overlap) | `VASPtools/pDOS-StatesOverlap.py` | VASP | fixed paths: edit before use | For every directory containing a 'dos' sub-folder: plot element- and orbital-resolved pDOS (per atom) and compute the overlap integral of every pair of element-orbital pDOS, integral rho1(E) rho2(E) dE over -6 to 6 eV around E_F (Simpson rule). |
| [`pdos_element`](#pdos-element) | `VASPtools/pDOS.py` | VASP | ok | Total and element-projected DOS for one calculation with pymatgen's DosPlotter (Gaussian smearing 0.05 eV, window -10 to 10 eV around E_F). |
| [`pdos_collect_plot`](#pdos-collect-plot) | `VASPtools/pDOS_collect_plot.py` | VASP | ok | For each immediate sub-directory with a vasprun.xml, plot the element-projected DOS between -5 and 5 eV around E_F, divided by a maximum density. |
| [`plot_bandstructure`](#plot-bandstructure) | `VASPtools/plot_bs.py` | VASP | ok | Band structure of one calculation with pymatgen's BSPlotter, thicker lines, window -4 to 8 eV. |
| [`plot_defect_levels`](#plot-defect-levels) | `VASPtools/plot_defect_levels.py` | VASP | ok | Kohn-Sham eigenvalues per spin channel at k-point 1, referenced to an automatically detected bulk-like VBM, with occupation-aware styling to show in-gap defect states. |
| [`plot_energy_levels`](#plot-energy-levels) | `VASPtools/plot_energy_levels.py` | VASP | ok | Kohn-Sham eigenvalues per spin channel from EIGENVAL, referenced to a Fermi energy, with the value annotated on each level. |
| [`plot_pdos_template`](#plot-pdos-template) | `VASPtools/plot_pdos_template.py` | VASP | ok | Publication pDOS for one or several systems: built-in vasprun.xml/DOSCAR parser, user-defined element/orbital groups, spin-mirrored panels, magnification shown in the legend, antiferromagnetic sublattices from OUTCAR moments, and band centre over an explicit, always-reported energy window. |
| [`bond_angle_histograms`](#bond-angle-histograms) | `VASPtools/radial_distr_funct.py` | VASP | NOT WORKING | Intended: Gaussian-broadened histograms of bond lengths per element pair (0.9-2.0 A) and of bond angles (Au-Au-Au, 80-100 degrees, cutoff 3 A). |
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
- **Known issues (not fixed):**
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
- **Known issues (not fixed):**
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
- **Known issues (not fixed):**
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
- **Known issues (not fixed):**
  - Despite the file name, it reports distances within each layer, not between layers.

## bandgap_collect

`VASPtools/BandGap_collect_save.py` · python · electronic-structure · status: **ok**

Walk the working directory recursively, read every vasprun.xml, and collect the band gap and whether it is direct.

- **Run:** `cd <root dir> && python /path/to/VASPtools/BandGap_collect_save.py`
- **Inputs:** vasprun.xml files anywhere below the working directory.
- **Outputs:** band_gaps.csv (Directory, Band Gap (eV), Direct).
- **Python packages:** pymatgen
- **External programs:** -
- **Known issues (not fixed):**
  - Files that fail to parse are skipped with a printed message and do not appear in the CSV.

## bandstructure_overlay

`VASPtools/BandStructuresPlotOverlap.py` · python · electronic-structure · status: **fixed paths: edit before use**

Overlay band structures from three calculations (labelled PBE, HSE06, CAM-B3LYP), each shifted so its VBM is at 0 eV.

- **Run:** `cd <parent dir> && python /path/to/VASPtools/BandStructuresPlotOverlap.py`
- **Inputs:** PBE-prim/vasprun.xml, HSE-prim/vasprun.xml, CAM-prim/vasprun.xml and a line-mode KPOINTS in the working directory.
- **Outputs:** band_structure_shifted.png
- **Python packages:** numpy, matplotlib, pymatgen
- **External programs:** -
- **Status detail:** Project-specific directory names in the source.
- **Edit before use:** The three directory names and labels (lines 6-8, 34-36, 63-65); energy window fixed at -18 to 18 eV (line 60).
- **Known issues (not fixed):**
  - The VASPtools README describes two runs (PBE, HSE); the code reads three.
  - Only the first spin channel of the first calculation's band dictionary is plotted for all three runs (line 16).

## c3v_defects

`VASPtools/C3vDefects.py` · python · defects · status: **NOT WORKING**

Intended: substitute the central atom of a diamond supercell, its neighbours and second neighbours (or remove them, 'V' = vacancy) to build a C3v defect, and write a POSCAR.

- **Run:** `Not runnable as written.`
- **Inputs:** Intended: an ASE Atoms diamond supercell and a list of four substituent symbols.
- **Outputs:** Intended: POSCAR of the defect cell.
- **Python packages:** numpy, ase
- **External programs:** -
- **Status detail:** IndentationError at line 16: the docstring of substitute_and_write is indented 6 spaces and the body 4. In addition, the file only defines functions and has no code that reads a structure or calls them, so it would produce nothing even after the indentation is fixed.

## charge_count

`VASPtools/ChargeCount.py` · python · charge-analysis · status: **NOT WORKING**

Intended: total charge in a CHGCAR, and the charge below and above an Au/S interface plane placed midway between the top Au and the bottom S atom.

- **Run:** `Not runnable as written.`
- **Inputs:** CHGCAR and POSCAR in the working directory (Au and S atoms expected).
- **Outputs:** Text on stdout.
- **Python packages:** numpy, pymatgen
- **External programs:** -
- **Status detail:** AttributeError on every input at line 18: the loop iterates over structure.frac_coords (numpy arrays) and reads .species_string, which arrays do not have. Checked: numpy arrays have no species_string attribute.
- **Edit before use:** Species 'Au' and 'S' are hard-coded (lines 18-19).
- **Known issues (not fixed):**
  - To check, not fixed: the script prints the raw grid sum of the CHGCAR data as 'Total charge'. VASP stores rho(r) x V_cell on the grid, and pymatgen's own Chgcar.get_integrated_diff divides grid sums by the number of grid points (checked in the installed source), so the electron count is sum/N_grid.
  - The interface index assumes the c axis is along z (line 27).

## charge_transfer

`VASPtools/ChargeTransfer.py` · python · charge-analysis · status: **NOT WORKING**

Intended: for a series of metal/MoS2 heterostructures (M = Au, Ni, Cu, Ag, Pd, Al), split the CHGCAR at the metal/S interface and compare with the isolated-fragment densities to estimate charge transfer.

- **Run:** `Not runnable as written.`
- **Inputs:** One directory per system named '<M>-MoS2/' containing OUTCAR, CONTCAR, CHGCAR, CHGCAR.<M> and CHGCAR.MoS2. The VASPtools README lists only CHGCAR, CONTCAR, OUTCAR.
- **Outputs:** Text on stdout.
- **Python packages:** numpy, pymatgen
- **External programs:** -
- **Status detail:** SyntaxError at line 85: the assignment 'tran1=' has no right-hand side. The intended expression cannot be recovered from the code.
- **Edit before use:** Metal list M (line 7) and the directory pattern '<M>-MoS2/' (lines 13-26).
- **Known issues (not fixed):**
  - To check, not fixed: the script divides grid sums by the cell volume (lines 38-40, 69-70). pymatgen's own Chgcar.get_integrated_diff divides by the number of grid points instead (checked in the installed source), which gives the electron count.
  - Line 56 treats site.z (Cartesian, A) as Cartesian although the comment on line 55 speaks of fractional coordinates; the conversion is commented out.

## chem_group_count

`VASPtools/ChemGroupCount.py` · python · structure-analysis · status: **ok**

Count CH, CH2, CH3, CH4, hydroxyl and water groups in a structure from O-H and C-H neighbour cutoffs (minimum image over the 27 neighbouring cells), and list isolated atoms.

- **Run:** `python VASPtools/ChemGroupCount.py CONTCAR --oh_cutoff 1.2 --ch_cutoff 1.2`
- **Inputs:** POSCAR/CONTCAR-format file.
- **Outputs:** Group counts and atom indices on stdout.
- **Python packages:** numpy
- **External programs:** -
- **Status detail:** Command-line interface; --help works.
- **Known issues (not fixed):**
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
- **Known issues (not fixed):**
  - Unit assumption: the factor 1e4 converts m^2/s to cm^2/s, so the VACF column must be in m^2/s^2. This is not stated in the file.
  - Files that give NaN are collected in error_files but never reported.
  - Uses np.trapz, deprecated in NumPy 2.0 in favour of np.trapezoid.

## elastic_properties

`VASPtools/ElasticProperties.py` · python · mechanical-properties · status: **fixed paths: edit before use**

Read the 6x6 elastic tensor from an OUTCAR (kBar, divided by 10 to GPa), compute Voigt, Reuss and Voigt-Reuss-Hill bulk and shear moduli and the isotropic Poisson ratio; the file also contains directional Young's modulus, shear modulus and linear compressibility maps after an early exit.

- **Run:** `Edit path0 and path, then: python VASPtools/ElasticProperties.py`
- **Inputs:** OUTCAR from an IBRION = 6 elastic calculation, at <path0>/Anodes2ndPhases/AnodesElastic/SiLiC2/OUTCAR.
- **Outputs:** Cij.csv and output.csv in the same directory; YoungsModulus.eps and LinearCompress.eps only if the early exit is removed.
- **Python packages:** numpy, pandas, matplotlib
- **External programs:** -
- **Status detail:** Placeholder path to set before use; see also the known issues, which stop it from running on current NumPy.
- **Edit before use:** path0 (line 99, placeholder) and the project sub-folder appended on line 105.
- **Needs:** numpy<1.24
- **Known issues (not fixed):**
  - Line 37 uses np.float, removed in NumPy 1.24 (checked: absent in 1.26.4). The script fails on the first call to get_elastic_tensor on NumPy >= 1.24.
  - Lines 143-147 build the summary table from a Python set {Kv, Kr, Gv, Gr, Kvrh, Gvrh, mu}. A set is unordered and drops equal values, so the labels written to output.csv are not guaranteed to match the numbers. Checked: a set of floats is reordered when passed to a DataFrame.
  - sys.exit(-1) on line 154 makes everything after it (directional plots) unreachable.
  - To check: the directional functions use the Voigt order (xx, yy, zz, yz, xz, xy); VASP prints the tensor as XX YY ZZ XY YZ ZX. The bulk and shear moduli are unaffected (sums over the shear diagonal), the directional quantities are.

## elastic_tensor_ml

`VASPtools/ElasticTensorML.py` · python · machine-learning · status: **ok**

Random-forest regression of the bulk modulus K_VRH on matminer's elastic-tensor dataset (load_elastic_tensor), with magpie composition, oxidation-state and density features; prints train/test R^2 and RMSE and plots residuals.

- **Run:** `python VASPtools/ElasticTensorML.py`
- **Inputs:** None: the dataset is downloaded by matminer.
- **Outputs:** R^2 and RMSE on stdout; rf_regression_residuals.html through figrecipes.
- **Python packages:** numpy, pandas, scikit-learn, matminer, figrecipes
- **External programs:** network access for the dataset download
- **Needs:** matminer<0.9.2
- **Known issues (not fixed):**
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
- **Known issues (not fixed):**
  - The angle ranges are looped over but never used: the lattice is always orthogonal [[a,0,0],[0,b,0],[0,0,c]] (line 36), so the angle loop only produces duplicates.
  - The files written are all generated structures (line 57), not the unique ones found by StructureMatcher.
  - The VASPtools README mentions an output directory argument; the script writes to the working directory.

## mp_structures_ml

`VASPtools/GenerateStructuresMLAnalysis.py` · python · machine-learning · status: **fixed paths: edit before use**

Fetch all Materials Project entries in the Si-Li-C-O chemical system, tabulate formula, space group, lattice constants and crystal system, and write each structure as poscar_<i>.vasp. Later blocks (phase diagrams, descriptors) are not reached.

- **Run:** `Edit path and the API key, then: python VASPtools/GenerateStructuresMLAnalysis.py`
- **Inputs:** A Materials Project API key (placeholder 'API-KEY', lines 48 and 139).
- **Outputs:** poscar_<i>.vasp files in the output directory 'path'.
- **Python packages:** pandas, matplotlib, pymatgen, mp-api, matminer
- **External programs:** network access to Materials Project
- **Status detail:** Placeholder output path and API key to set before use.
- **Edit before use:** path (line 45, placeholder); MPRester API key (line 48, placeholder); chemical system comp (line 50).
- **Known issues (not fixed):**
  - sys.exit(-1) on line 121 stops the script after the POSCAR export. Everything below is unreachable and refers to names that are never defined (e.g. compound_plotter, df['Lattice Constant']).
  - The VASPtools README promises JSON or CSV descriptor files; that code is in the unreachable part.

## huang_rhys

`VASPtools/Huang-Rhys.py` · python · defects · status: **ok**

Huang-Rhys factor S and effective phonon energy for an optical transition: energy method (four single-point energies), displacement method (Delta Q between relaxed ground and excited states) and mode-resolved method (projection on phonon eigenvectors).

- **Run:** `python VASPtools/Huang-Rhys.py vasp --gs-poscar gs/CONTCAR --es-poscar es/CONTCAR --gs-outcar gs/OUTCAR --es-outcar es/OUTCAR [--gs-sp-outcar gs_sp/OUTCAR --es-sp-outcar es_sp/OUTCAR] [--phonon-outcar phonons/OUTCAR] [--omega 0.065] [--plot]`
- **Inputs:** VASP: ground- and excited-state CONTCAR/OUTCAR, optional cross single-point OUTCARs, optional IBRION = 6 phonon OUTCAR. QE: the matching .out files and an optional dynmat output.
- **Outputs:** Summary on stdout; with --plot, configuration-coordinate diagram and spectral function figures.
- **Python packages:** numpy, matplotlib (optional, for --plot), ase (optional; built-in parsers otherwise)
- **External programs:** -
- **Status detail:** Command-line interface; --help works.
- **Known issues (not fixed):**
  - Run with no subcommand, or with 'demo', it computes on random synthetic structures (np.random, seed 42). Those numbers are illustrative only and must never be reported as results.
  - The demo docstring says 215 atoms; the code uses N = 64.
  - The header calls the file auto-generated. No benchmark against a system with a known answer is in this repository: validate before production use.

## umap_projection

`VASPtools/UMAP.py` · python · machine-learning · status: **fixed paths: edit before use**

Standardise the first 49 feature columns of a dataset and plot a 2D UMAP embedding coloured by a discrete band-gap class (L, AL1, AL2, AL3).

- **Run:** `cd <dir with ALMAP_test.csv> && python /path/to/VASPtools/UMAP.py`
- **Inputs:** ALMAP_test.csv in the working directory, with columns 'Unnamed: 0', 'Bilayer' and 'HSE' plus at least 49 feature columns.
- **Outputs:** Scatter plot (shown, not saved).
- **Python packages:** pandas, scikit-learn, matplotlib, seaborn, umap-learn
- **External programs:** -
- **Status detail:** Dataset-specific file name and column layout in the source.
- **Edit before use:** Input file name (line 16), dropped columns (line 23), feature column range (lines 40-43), class labels (line 59).
- **Needs:** pandas<2.0
- **Known issues (not fixed):**
  - umap_test.dropna(0) on line 31 passes the axis positionally, which pandas >= 2.0 rejects. Checked: TypeError on pandas 2.3.2.

## variables_correlations

`VASPtools/VariablesCorrelations.py` · python · machine-learning · status: **fixed paths: edit before use**

For a Si-C-Li-O dataset: histogram of bulk modulus, bulk modulus versus element fraction, random-forest feature importance of the element fractions, and bulk modulus by space group.

- **Run:** `cd <dir with dataframe.csv> && python /path/to/VASPtools/VariablesCorrelations.py`
- **Inputs:** dataframe.csv in the working directory with columns 'formula', 'K_VRH', 'space_group_y'.
- **Outputs:** BulkModDist.png, ConcSpaceGroup.png, ML.png, Correlations.png.
- **Python packages:** numpy, pandas, matplotlib, seaborn, scipy, scikit-learn, pymatgen, adjustText
- **External programs:** -
- **Status detail:** Dataset-specific file name and columns in the source.
- **Edit before use:** Input file name (line 15) and elements_to_include (line 19).
- **Needs:** pandas<2.0
- **Known issues (not fixed):**
  - df.corr() on line 48 runs on a frame that contains text columns; pandas >= 2.0 raises ValueError. Checked on pandas 2.3.2.
  - The 'element fraction' on line 21 counts substring occurrences in the string form of a list divided by the string length; it is not a stoichiometric fraction.

## extract_defect_wfc

`VASPtools/extract_defect_wfc.py` · python · defects · status: **ok**

Identify in-gap defect bands for both spin channels from EIGENVAL (between the bulk-like VBM and CBM, found from occupations and exchange splitting) and drive VASPKIT task 511 to export their real-space pseudo-wavefunctions.

- **Run:** `cd <calc dir> && python /path/to/VASPtools/extract_defect_wfc.py`
- **Inputs:** EIGENVAL (spin-polarised), WAVECAR and POSCAR in the working directory.
- **Outputs:** <dirname>_band<N>_spin<S>_<orig>.vasp files and vaspkit_511.log.
- **Python packages:** pandas
- **External programs:** vaspkit (on PATH)
- **Edit before use:** VASPKIT_INPUT_TEMPLATE (line 98) if your VASPKIT version uses a different menu sequence for task 511.
- **Known issues (not fixed):**
  - Only k-point 1 is used for band detection and extraction.

## freysoldt_nv

`VASPtools/freysoldt_correction.py` · python · defects · status: **fixed paths: edit before use**

For an NV centre in diamond: parse bulk, NV0 and NV- calculations with doped, apply the Freysoldt (FNV) correction to NV-, and print the (0/-) charge-transition level relative to the VBM and as a fraction of the Kohn-Sham gap.

- **Run:** `Edit the three paths, then: python VASPtools/freysoldt_correction.py`
- **Inputs:** Bulk, NV0 and NV- calculation directories (vasprun.xml, OUTCAR, LOCPOT).
- **Outputs:** Text on stdout; freysoldt_correction_NVm.png (potential-alignment plot).
- **Python packages:** numpy, matplotlib, pymatgen, doped
- **External programs:** -
- **Status detail:** Placeholder paths to set before use.
- **Edit before use:** bulk_path, nv0_path, nvm_path (lines 30-32, placeholders); DIELECTRIC = 5.7 (line 34, diamond).
- **Known issues (not fixed):**
  - Lines 10-22 replace a private doped function (_get_species_from_composition_diff). This depends on doped's internals and may break with other doped versions.
  - Labels, charge states (0, -1) and the dielectric constant are specific to NV in diamond.
  - The neutral state is parsed with skip_corrections=True and no correction is applied to it (correct for q = 0).

## bilayer_info

`VASPtools/get_bilayer_info.py` · python · structure-analysis · status: **ok**

From a relaxed bilayer CONTCAR: vacuum thickness, double-layer thickness, and interlayer distance from k-means (k = 2) clustering of the z coordinates.

- **Run:** `cd <calc dir> && python /path/to/VASPtools/get_bilayer_info.py`
- **Inputs:** CONTCAR in the working directory.
- **Outputs:** Text on stdout.
- **Python packages:** numpy, pymatgen, scikit-learn
- **External programs:** -
- **Edit before use:** cut = 0.9 (line 26): fractional z above which atoms are wrapped down by 1.
- **Known issues (not fixed):**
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
- **Known issues (not fixed):**
  - The EXAMPLE energies in the file only illustrate the layout. Do not cite them as results.

## phonopy_thermal_compare

`VASPtools/multiple_phonopy.py` · python · phonons · status: **fixed paths: edit before use**

Plot Helmholtz free energy, entropy, heat capacity and energy versus temperature from several Phonopy thermal_properties.yaml files on common axes (2x2 panels).

- **Run:** `cd <parent dir> && python /path/to/VASPtools/multiple_phonopy.py`
- **Inputs:** thermal_properties.yaml in each directory listed in phase_dirs.
- **Outputs:** phonopy_style_thermal_properties_5phases.pdf and .png.
- **Python packages:** numpy, matplotlib, pyyaml
- **External programs:** -
- **Status detail:** Project-specific directory names in the source; missing directories are skipped with a warning.
- **Edit before use:** phase_dirs, labels, colors, linestyles (lines 35-59) and the output name (line 106).
- **Known issues (not fixed):**
  - Quantities are plotted as stored in thermal_properties.yaml (kJ/mol and J/K/mol according to the code comments); cells of different size are not normalised to a common formula unit.

## pdos_states_overlap

`VASPtools/pDOS-StatesOverlap.py` · python · electronic-structure · status: **fixed paths: edit before use**

For every directory containing a 'dos' sub-folder: plot element- and orbital-resolved pDOS (per atom) and compute the overlap integral of every pair of element-orbital pDOS, integral rho1(E) rho2(E) dE over -6 to 6 eV around E_F (Simpson rule).

- **Run:** `Edit root_path (and the vasprun.xml on line 323), then: python VASPtools/pDOS-StatesOverlap.py`
- **Inputs:** A root directory; every '<dir>/dos/vasprun.xml' below it is processed.
- **Outputs:** Per dos directory: Element_dos_normalized.png, Element_spd_dos_normalized.png, overlaps.csv.
- **Python packages:** matplotlib, pymatgen, scipy
- **External programs:** -
- **Status detail:** Placeholder paths to set before use.
- **Edit before use:** Line 323 (placeholder vasprun.xml, read but not used afterwards) and root_path on line 326 (placeholder).
- **Needs:** scipy<1.14
- **Known issues (not fixed):**
  - Imports scipy.integrate.simps (line 23), removed in SciPy 1.14. Checked: SciPy 1.13.1 warns that it will be removed in 1.14.0.
  - The overlap uses only the first spin channel of each DOS (lines 48-53); for spin-polarised runs the second channel is ignored.
  - The overlap is not normalised, so its value depends on the pDOS magnitude and units.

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
- **Known issues (not fixed):**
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
- **Known issues (not fixed):**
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
- **Known issues (not fixed):**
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
- **Known issues (not fixed):**
  - Help texts of the options are in Italian.

## bond_angle_histograms

`VASPtools/radial_distr_funct.py` · python · structure-analysis · status: **NOT WORKING**

Intended: Gaussian-broadened histograms of bond lengths per element pair (0.9-2.0 A) and of bond angles (Au-Au-Au, 80-100 degrees, cutoff 3 A). The README calls it a radial distribution function; it is a broadened distance histogram, not g(r).

- **Run:** `Not usable as written.`
- **Inputs:** Structure file given as the only argument (default CONTCAR.txt).
- **Outputs:** anaDistances.dat (and anaAngles.dat if angles are enabled); plots shown on screen.
- **Python packages:** numpy, scipy, matplotlib, pymatgen
- **External programs:** -
- **Status detail:** Two faults, each enough to stop it. (1) It calls mg.Structure and mg.Element on the top-level pymatgen package (lines 30, 93); current pymatgen has no such attributes (checked), so it fails with AttributeError. (2) Line 186 skips every pair with distance <= xmax and keeps the others, so the histogram on [xmin, xmax] holds only the tails of Gaussians centred outside the window. The condition looks inverted, but the intended form is the author's call.
- **Edit before use:** Histogram ranges, sigma, centralAtom/ligandAtom (lines 36-67).
- **Known issues (not fixed):**
  - Prints debug output for every atom pair and prints 'stop' at import (line 139).

## generate_bilayer_notebook

`VASPtools/generate_bilayer.ipynb` · notebook · scratch · status: **ok**

Scratch notebook from the development of GenerateBilayers.py. It holds a single cell that imports ZSLGenerator.

- **Run:** `Not a tool; use GenerateBilayers.py.`
- **Inputs:** -
- **Outputs:** -
- **Python packages:** pymatgen
- **External programs:** jupyter
- **Status detail:** Valid notebook JSON; nothing to run.
- **Known issues (not fixed):**
  - Imports from pymatgen.analysis.interface, a path that pymatgen itself warns will be removed; GenerateBilayers.py uses pymatgen.analysis.interfaces.zsl.
