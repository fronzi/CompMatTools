# CompMatTools: tool catalogue

<!-- Generated from catalog.json by `compmattools markdown > TOOLS.md`. Edit catalog.json, not this file. -->

Catalogue of the scripts in this repository, for people and for agents. Every analysis is offered for VASP, Quantum ESPRESSO, SIESTA, ORCA and Gaussian 16 where it exists (code folders vasp/, qe/, siesta/, orca/, gaussian/). Read it before writing a new script from scratch.

*How this was built (2026-12-01).* Every entry was written from the script's source code and the folder READMEs. Stage 1 ran no script on data. Stage 2 runs are smoke checks on analytic or code-generated cases, named in each status_detail; none is a validation against a reference calculation. Known issues were found by reading the code. Claims about removed library APIs were checked on 2026-12-01 against numpy 1.26.4, scipy 1.13.1, pandas 2.3.2 and the pymatgen installed in the author's environment. Stage 2 (December 2026) fixed some of them; each fix is listed under the tool's 'changes', and the issues still open stay under 'known_issues'.

**Status values**

- `validated`: A test in tests/ compares the tool's output with a known answer (an analytic case or a reference calculation). The entry says whether that is a validation (nothing fitted) or a calibration.
- `ok`: Parses, and nothing in the source points at a particular machine or project. It may still need its standard input files in the working directory, and may have the known issues listed.
- `hardcoded_paths`: Input locations or dataset-specific file names are fixed in the source (explicit placeholders or project folder names). Edit the lines listed in edit_before_use before running.
- `broken`: Cannot produce its intended output as written: a syntax error, or an error or logic fault reached on every input. See status_detail. Not fixed on purpose: the correct fix is the author's decision.

## Same analyses for every code

One implementation per analysis (`compmattools/tools/`), one entry script per code folder. n/a = the analysis does not exist for that code; the reason is in the code folder's README.

| Analysis | VASP | Quantum ESPRESSO | SIESTA | ORCA | Gaussian 16 | CP2K | FHI-aims | ABINIT | CASTEP | DMol3 |
|---|---|---|---|---|---|---|---|---|---|---|
| Band gap / HOMO-LUMO gap (one file, many files, or a whole tree) | `vasp/gap.py` | `qe/gap.py` | `siesta/gap.py` | `orca/gap.py` | `gaussian/gap.py` | `cp2k/gap.py` | `fhi-aims/gap.py` | `abinit/gap.py` | `castep/gap.py` | `dmol3/gap.py` |
| Density of states, total and projected; overlap integrals of projections | `vasp/dos.py` | `qe/dos.py` | `siesta/dos.py` | `orca/dos.py` | `gaussian/dos.py` | `cp2k/dos.py` | `fhi-aims/dos.py` | `abinit/dos.py` | `castep/dos.py` | `dmol3/dos.py` |
| Band structure, overlays of several runs, DOS side panel | `vasp/bands.py` | `qe/bands.py` | `siesta/bands.py` | n/a | n/a | n/a | n/a | `abinit/bands.py` | `castep/bands.py` | n/a |
| Kohn-Sham / orbital level diagram (defect levels with --reference bulk-VBM) | `vasp/levels.py` | `qe/levels.py` | `siesta/levels.py` | `orca/levels.py` | `gaussian/levels.py` | `cp2k/levels.py` | `fhi-aims/levels.py` | `abinit/levels.py` | `castep/levels.py` | `dmol3/levels.py` |
| IR (and Raman) spectrum | `vasp/vibrations.py` | `qe/vibrations.py` | n/a | `orca/vibrations.py` | `gaussian/vibrations.py` | n/a | n/a | n/a | n/a | n/a |
| Thermal properties: phonopy F, S, Cv, E (periodic) or the program's thermochemistry (molecules) | `vasp/thermochemistry.py` | `qe/thermochemistry.py` | `siesta/thermochemistry.py` | `orca/thermochemistry.py` | `gaussian/thermochemistry.py` | `cp2k/thermochemistry.py` | `fhi-aims/thermochemistry.py` | `abinit/thermochemistry.py` | `castep/thermochemistry.py` | n/a |
| Electrons on each side of a plane (CHGCAR or density cube) | `vasp/charge_partition.py` | `qe/charge_partition.py` | `siesta/charge_partition.py` | `orca/charge_partition.py` | `gaussian/charge_partition.py` | `cp2k/charge_partition.py` | n/a | n/a | n/a | n/a |
| Charge transfer between two fragments (CHGCAR or density cubes) | `vasp/charge_transfer.py` | `qe/charge_transfer.py` | `siesta/charge_transfer.py` | `orca/charge_transfer.py` | `gaussian/charge_transfer.py` | `cp2k/charge_transfer.py` | n/a | n/a | n/a | n/a |
| Elastic tensor and moduli (VASP IBRION = 6 OUTCAR, or stress-strain fit for any periodic code) | `vasp/elastic.py` | `qe/elastic.py` | `siesta/elastic.py` | n/a | n/a | `cp2k/elastic.py` | `fhi-aims/elastic.py` | `abinit/elastic.py` | `castep/elastic.py` | n/a |
| Velocity autocorrelation from an MD trajectory | `vasp/vacf.py` | `qe/vacf.py` | `siesta/vacf.py` | `orca/vacf.py` | n/a | `cp2k/vacf.py` | `fhi-aims/vacf.py` | n/a | `castep/vacf.py` | n/a |
| Diffusion coefficient from the VACF (Green-Kubo) | `vasp/diffusion.py` | `qe/diffusion.py` | `siesta/diffusion.py` | `orca/diffusion.py` | n/a | `cp2k/diffusion.py` | `fhi-aims/diffusion.py` | n/a | `castep/diffusion.py` | n/a |
| Huang-Rhys factors (energy, displacement and mode-resolved methods) | `vasp/huang_rhys.py` | `qe/huang_rhys.py` | `siesta/huang_rhys.py` | `orca/huang_rhys.py` | `gaussian/huang_rhys.py` | n/a | n/a | n/a | n/a | n/a |
| Photoluminescence / absorption line shape from Huang-Rhys factors (generating function) | `vasp/lineshape.py` | `qe/lineshape.py` | `siesta/lineshape.py` | `orca/lineshape.py` | `gaussian/lineshape.py` | `cp2k/lineshape.py` | `fhi-aims/lineshape.py` | `abinit/lineshape.py` | `castep/lineshape.py` | `dmol3/lineshape.py` |
| Charged-defect correction for slabs and 2D materials (dielectric profile) | `vasp/defect_2d.py` | `qe/defect_2d.py` | `siesta/defect_2d.py` | n/a | n/a | `cp2k/defect_2d.py` | n/a | n/a | n/a | n/a |
| Charged-defect correction, extended FNV (Kumagai-Oba) from atomic-site potentials | `vasp/efnv.py` | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| Charge-transition level with the Freysoldt (FNV) correction | `vasp/freysoldt.py` | `qe/freysoldt.py` | `siesta/freysoldt.py` | n/a | n/a | `cp2k/freysoldt.py` | n/a | n/a | n/a | n/a |
| Orbital / band wavefunctions as volumetric files (inputs for the code's post-processor) | `vasp/orbitals.py` | `qe/orbitals.py` | `siesta/orbitals.py` | `orca/orbitals.py` | `gaussian/orbitals.py` | n/a | n/a | n/a | n/a | n/a |
| Substitutions and vacancies around a supercell centre (C3v-type defects) | `vasp/defect_c3v.py` | `qe/defect_c3v.py` | `siesta/defect_c3v.py` | n/a | n/a | `cp2k/defect_c3v.py` | `fhi-aims/defect_c3v.py` | `abinit/defect_c3v.py` | `castep/defect_c3v.py` | `dmol3/defect_c3v.py` |
| Distances within each atomic layer | `vasp/layer_distances.py` | `qe/layer_distances.py` | `siesta/layer_distances.py` | n/a | n/a | `cp2k/layer_distances.py` | `fhi-aims/layer_distances.py` | `abinit/layer_distances.py` | `castep/layer_distances.py` | `dmol3/layer_distances.py` |
| Vacuum, bilayer thickness and interlayer distance of a slab | `vasp/bilayer_info.py` | `qe/bilayer_info.py` | `siesta/bilayer_info.py` | n/a | n/a | `cp2k/bilayer_info.py` | `fhi-aims/bilayer_info.py` | `abinit/bilayer_info.py` | `castep/bilayer_info.py` | `dmol3/bilayer_info.py` |
| Commensurate bilayer supercells (ZSL) | `vasp/bilayers.py` | `qe/bilayers.py` | `siesta/bilayers.py` | n/a | n/a | `cp2k/bilayers.py` | `fhi-aims/bilayers.py` | `abinit/bilayers.py` | `castep/bilayers.py` | `dmol3/bilayers.py` |
| Bond-length and bond-angle histograms | `vasp/bond_histograms.py` | `qe/bond_histograms.py` | `siesta/bond_histograms.py` | `orca/bond_histograms.py` | `gaussian/bond_histograms.py` | `cp2k/bond_histograms.py` | `fhi-aims/bond_histograms.py` | `abinit/bond_histograms.py` | `castep/bond_histograms.py` | `dmol3/bond_histograms.py` |
| Chemical groups (OH, CH, CH2, CH3, CH4, water) | `vasp/chem_groups.py` | `qe/chem_groups.py` | `siesta/chem_groups.py` | `orca/chem_groups.py` | `gaussian/chem_groups.py` | `cp2k/chem_groups.py` | `fhi-aims/chem_groups.py` | `abinit/chem_groups.py` | `castep/chem_groups.py` | `dmol3/chem_groups.py` |
| Grid of two-atom cells over lattice constants | `vasp/structure_grid.py` | `qe/structure_grid.py` | `siesta/structure_grid.py` | n/a | n/a | `cp2k/structure_grid.py` | `fhi-aims/structure_grid.py` | `abinit/structure_grid.py` | `castep/structure_grid.py` | `dmol3/structure_grid.py` |
| Wall time and cores of runs, as a CSV for the HPC speed-up scripts | `vasp/timings.py` | `qe/timings.py` | `siesta/timings.py` | `orca/timings.py` | `gaussian/timings.py` | `cp2k/timings.py` | n/a | `abinit/timings.py` | `castep/timings.py` | n/a |

## Summary

| Tool | Script | Codes | Status | Purpose |
|---|---|---|---|---|
| [`omp_parallelism`](#omp-parallelism) | `hpc/omp_parallelism.py` | VASP | ok | Bar chart of SCF time for 4, 8 and 16 OpenMP threads, with the times normalised to a 1-OMP reference annotated on the bars. |
| [`speedup_efficiency_single_node`](#speedup-efficiency-single-node) | `hpc/speedup_efficiency_single_node.py` | VASP | validated | Speed-up S(N) = T(1)/T(N) and parallel efficiency S(N)/N x 100 versus number of CPUs on one node, plus SCF time versus CPUs. |
| [`speedup_efficiency_multiple_nodes`](#speedup-efficiency-multiple-nodes) | `hpc/speedup_efficiency_multiple_nodes.py` | VASP | validated | Speed-up, efficiency and SCF time versus number of CPUs, one curve per node count (1, 2, 4 nodes). |
| [`orca_ir_raman`](#orca-ir-raman) | `legacy/orca/IR_Raman_extract_plot.py` | ORCA | ok | Parse the IR SPECTRUM and RAMAN SPECTRUM blocks of an ORCA frequency output and plot both with Lorentzian broadening. |
| [`orca_homo_lumo_cubes`](#orca-homo-lumo-cubes) | `legacy/orca/gen_homo_lumo_auto.sh` | ORCA | ok | Find the HOMO and LUMO indices from an ORCA output and drive orca_plot non-interactively to write cube files for both orbitals. |
| [`g16_homo_lumo_gap`](#g16-homo-lumo-gap) | `legacy/gaussian/g16_homo_lumo_gap.py` | Gaussian16 | ok | HOMO, LUMO and HOMO-LUMO gap (Ha and eV) from a Gaussian 16 log file, using the orbital energies after the last 'SCF Done'. |
| [`vesta_render_wavefunctions`](#vesta-render-wavefunctions) | `visualisation/vesta_render.sh` | VASP, VESTA | ok | Batch-render every *.vasp volumetric file in the working directory to PNG with VESTA (rotated 90 degrees about x). |
| [`poscar_layer_distances`](#poscar-layer-distances) | `compmattools/tools/layer_distances.py` | VASP, QuantumESPRESSO, SIESTA, CP2K, FHI-aims, ABINIT, CASTEP, DMol3 | validated | Group atoms into z-layers and list, ranked, the interatomic distances within each layer (minimum image), grouping equal distances within a tolerance. |
| [`bandgap_collect`](#bandgap-collect) | `legacy/vasp/BandGap_collect_save.py` | VASP | ok | Walk the working directory recursively, read every vasprun.xml, and collect the band gap and whether it is direct. |
| [`bandstructure_overlay`](#bandstructure-overlay) | `legacy/vasp/BandStructuresPlotOverlap.py` | VASP | ok | Overlay line-mode band structures from several VASP runs (e.g. |
| [`c3v_defects`](#c3v-defects) | `compmattools/tools/c3v_defects.py` | VASP, QuantumESPRESSO, SIESTA, CP2K, FHI-aims, ABINIT, CASTEP, DMol3 | validated | Substitute or remove atoms around the atom closest to the centre of a diamond supercell, to build C3v-type defects such as NV: the centre, its first neighbour, its other neighbours, and the carbon neighbours of the first neighbour each get a symbol or 'V' (vacancy). |
| [`charge_count`](#charge-count) | `compmattools/tools/charge_count.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16, CP2K | validated | Electrons below and above an interface plane in a CHGCAR (e.g. |
| [`charge_transfer`](#charge-transfer) | `compmattools/tools/charge_transfer.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16, CP2K | validated | Charge transfer across a metal/MoS2-type interface, for a series of systems, from the CHGCARs of the combined system and of the two isolated fragments in the same cell. |
| [`chem_group_count`](#chem-group-count) | `compmattools/tools/chem_groups.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16, CP2K, FHI-aims, ABINIT, CASTEP, DMol3 | validated | Count CH, CH2, CH3, CH4, hydroxyl and water groups in a structure from O-H and C-H neighbour cutoffs (minimum image over the 27 neighbouring cells), and list isolated atoms. |
| [`diffusion_green_kubo`](#diffusion-green-kubo) | `compmattools/tools/diffusion_green_kubo.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, CP2K, FHI-aims, CASTEP | validated | Self-diffusion coefficient from a velocity autocorrelation function by the Green-Kubo relation D = (1/3) * integral of VACF dt (trapezoid rule), for every VACF* file in the working directory. |
| [`elastic_properties`](#elastic-properties) | `compmattools/tools/elastic_properties.py` | VASP, QuantumESPRESSO, SIESTA, CP2K, FHI-aims, ABINIT, CASTEP | validated | Read the 6x6 elastic tensor from the TOTAL ELASTIC MODULI block of an OUTCAR (kBar, divided by 10 to GPa) and compute Voigt, Reuss and Voigt-Reuss-Hill bulk and shear moduli and the isotropic Poisson ratio. |
| [`elastic_tensor_ml`](#elastic-tensor-ml) | `ml/ElasticTensorML.py` | MaterialsProject | ok | Random-forest regression of the bulk modulus K_VRH on matminer's elastic-tensor dataset (load_elastic_tensor), with magpie composition, oxidation-state and density features; prints train/test R^2 and RMSE and plots residuals. |
| [`generate_bilayers`](#generate-bilayers) | `compmattools/tools/bilayers.py` | VASP, QuantumESPRESSO, SIESTA, CP2K, FHI-aims, ABINIT, CASTEP, DMol3 | validated | Find commensurate supercells of two 2D layers with pymatgen's ZSLGenerator (Zur-McGill), or near-commensurate ones by a fallback search, pick one by strain and area, write the matched supercells and optionally a stacked bilayer, and log every candidate to CSV. |
| [`generate_structure_grid`](#generate-structure-grid) | `compmattools/tools/structure_grid.py` | VASP, QuantumESPRESSO, SIESTA, CP2K, FHI-aims, ABINIT, CASTEP, DMol3 | validated | Two-atom orthorhombic cells (sites at 0 and 1/2,1/2,1/2) for every pair of the given elements and every combination of a, b, c; groups equivalent structures with StructureMatcher and prints their space groups; writes each structure (or one per group with --unique) as a POSCAR. |
| [`mp_structures_ml`](#mp-structures-ml) | `ml/GenerateStructuresMLAnalysis.py` | MaterialsProject | ok | Fetch every Materials Project entry in a chemical system (default Si-Li-C-O) and write each structure as poscar_<i>.vasp; optionally a table of Materials Project id, formula, space group, lattice constants and crystal system. |
| [`huang_rhys`](#huang-rhys) | `compmattools/tools/huang_rhys.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16 | validated | Huang-Rhys factor S and effective phonon energy for an optical transition: energy method (four single-point energies), displacement method (Delta Q between relaxed ground and excited states) and mode-resolved method (projection on phonon eigenvectors). |
| [`pl_lineshape`](#pl-lineshape) | `compmattools/tools/pl_lineshape.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16, CP2K, FHI-aims, ABINIT, CASTEP, DMol3 | validated | Photoluminescence (or absorption) line shape of a defect from partial Huang-Rhys factors with the generating function: phonon sideband, zero-phonon line, Debye-Waller factor, relaxation energy, temperature dependence; or from one effective mode. |
| [`umap_projection`](#umap-projection) | `ml/UMAP.py` | - | ok | Standardise the first N feature columns of a CSV dataset and plot a 2D UMAP embedding coloured by a discrete class column. |
| [`variables_correlations`](#variables-correlations) | `ml/VariablesCorrelations.py` | MaterialsProject | ok | For a materials dataset: histogram of bulk modulus, bulk modulus against element 'fractions', random-forest feature importance of those fractions with its test-set MSE and R2, and bulk modulus by space group. |
| [`extract_defect_wfc`](#extract-defect-wfc) | `legacy/vasp/extract_defect_wfc.py` | VASP, VASPKIT | ok | Identify in-gap defect bands for both spin channels from EIGENVAL (between the bulk-like VBM and CBM, found from occupations and exchange splitting) and drive VASPKIT task 511 to export their real-space pseudo-wavefunctions. |
| [`freysoldt_nv`](#freysoldt-nv) | `compmattools/tools/freysoldt.py` | VASP, QuantumESPRESSO, SIESTA, CP2K | validated | Charge-transition level eps(0/q) of a point defect with the Freysoldt (FNV) finite-size correction, for VASP, QE and SIESTA: pymatgen-analysis-defects on LOCPOT or cube potentials (any code), or doped on VASP directories (the original NV workflow). |
| [`efnv`](#efnv) | `compmattools/tools/efnv.py` | VASP | validated | Extended FNV (Kumagai-Oba) finite-size correction of a charged point defect with an anisotropic dielectric tensor, from atomic-site potentials; optional transition level; implemented here (no pydefect/vise needed). |
| [`charged_defect_2d`](#charged-defect-2d) | `compmattools/tools/charged_defect_2d.py` | VASP, QuantumESPRESSO, SIESTA, CP2K | ok | Finite-size correction of a charged defect in a slab or 2D material: Gaussian model charge in an anisotropic dielectric profile, periodic energy in Fourier space and isolated energy computed directly (not extrapolated), alignment with the in-plane averaged DFT potential. |
| [`bilayer_info`](#bilayer-info) | `compmattools/tools/bilayer_info.py` | VASP, QuantumESPRESSO, SIESTA, CP2K, FHI-aims, ABINIT, CASTEP, DMol3 | validated | From a relaxed bilayer CONTCAR: vacuum thickness, double-layer thickness, and interlayer distance from k-means (k = 2) clustering of the z coordinates. |
| [`level_scheme_template`](#level-scheme-template) | `templates/level_scheme_template.py` | VASP | ok | Vector-PDF Kohn-Sham level-scheme template: VB/CB continua as gradients, one column per spin channel, level bars with occupation arrows, optional excitation arrow and dimension bracket, panels in a grid. |
| [`phonopy_thermal_compare`](#phonopy-thermal-compare) | `compmattools/tools/thermal_properties.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16, CP2K, FHI-aims, ABINIT, CASTEP | validated | Compare Phonopy thermal properties (free energy, entropy, heat capacity, energy versus temperature) of several phases in one 2x2 figure; optionally report the values at chosen temperatures. |
| [`pdos_states_overlap`](#pdos-states-overlap) | `legacy/vasp/pDOS-StatesOverlap.py` | VASP | ok | For every directory below ROOT with a 'dos' sub-folder: plot per-atom element-resolved and element/orbital-resolved pDOS, and compute the overlap integral of every pair of element-orbital pDOS, integral rho1(E) rho2(E) dE between EMIN and EMAX around E_F (Simpson rule). |
| [`pdos_element`](#pdos-element) | `legacy/vasp/pDOS.py` | VASP | ok | Total and element-projected DOS for one calculation with pymatgen's DosPlotter (Gaussian smearing 0.05 eV, window -10 to 10 eV around E_F). |
| [`pdos_collect_plot`](#pdos-collect-plot) | `legacy/vasp/pDOS_collect_plot.py` | VASP | ok | For every sub-directory of ROOT with a vasprun.xml: element-projected DOS between EMIN and EMAX around E_F, divided by the largest element-projected density in that window (over all elements). |
| [`plot_bandstructure`](#plot-bandstructure) | `legacy/vasp/plot_bs.py` | VASP | ok | Band structure of one calculation with pymatgen's BSPlotter, thicker lines, window -4 to 8 eV. |
| [`plot_defect_levels`](#plot-defect-levels) | `legacy/vasp/plot_defect_levels.py` | VASP | ok | Kohn-Sham eigenvalues per spin channel at k-point 1, referenced to an automatically detected bulk-like VBM, with occupation-aware styling to show in-gap defect states. |
| [`plot_energy_levels`](#plot-energy-levels) | `legacy/vasp/plot_energy_levels.py` | VASP | ok | Kohn-Sham eigenvalues per spin channel from EIGENVAL, referenced to a Fermi energy, with the value annotated on each level. |
| [`plot_pdos_template`](#plot-pdos-template) | `templates/plot_pdos_template.py` | VASP | ok | Publication pDOS for one or several systems: built-in vasprun.xml/DOSCAR parser, user-defined element/orbital groups, spin-mirrored panels, magnification shown in the legend, antiferromagnetic sublattices from OUTCAR moments, and band centre over an explicit, always-reported energy window. |
| [`bond_angle_histograms`](#bond-angle-histograms) | `compmattools/tools/bond_histograms.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16, CP2K, FHI-aims, ABINIT, CASTEP, DMol3 | validated | Gaussian-broadened histograms of interatomic distances per element pair (bond-length histograms, not a normalised g(r)) and, optionally, of ligand-centre-ligand bond angles, from a POSCAR/CONTCAR. |
| [`electronic_gap`](#electronic-gap) | `compmattools/tools/electronic_gap.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16, CP2K, FHI-aims, ABINIT, CASTEP, DMol3 | validated | Band gap (periodic codes) or HOMO-LUMO gap (molecular codes) from any supported output, per spin and overall, with the smallest direct gap on the sampled k-points. |
| [`dos_plot`](#dos-plot) | `compmattools/tools/dos_plot.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16, CP2K, FHI-aims, ABINIT, CASTEP, DMol3 | validated | Density of states for any supported code: total DOS from the eigenvalues (Gaussian broadening, k-point weights), with projected DOS where the code writes it (VASP vasprun.xml, QE projwfc.x files, SIESTA .PDOS). |
| [`band_structure`](#band-structure) | `compmattools/tools/band_structure.py` | VASP, QuantumESPRESSO, SIESTA, ABINIT, CASTEP | validated | Band structure along a k-path for VASP, QE or SIESTA, with the gap shaded, VBM/CBM marked and the gap value and type (direct/indirect) printed; optional DOS side panel from any eigenvalue file on the same reference. |
| [`energy_levels`](#energy-levels) | `compmattools/tools/energy_levels.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16, CP2K, FHI-aims, ABINIT, CASTEP, DMol3 | validated | Kohn-Sham / molecular-orbital level diagram near the gap at one k-point, per spin, for any supported code: thick bars occupied, thin bars empty, degenerate levels side by side (xN), energies relative to the HOMO, E_F or a given value. |
| [`vibrational_spectrum`](#vibrational-spectrum) | `compmattools/tools/vibrational_spectrum.py` | VASP, QuantumESPRESSO, ORCA, Gaussian16 | validated | IR (and Raman, when the code prints it) spectrum: Lorentzian-broadened sticks, strongest peaks labelled, intensities in each code's own units. |
| [`vacf_from_md`](#vacf-from-md) | `compmattools/tools/vacf_from_md.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, CP2K, FHI-aims, CASTEP | validated | Velocity autocorrelation and mean-square displacement from an MD trajectory of VASP, QE, SIESTA or ORCA; diffusion coefficient by Green-Kubo (plateau of the running integral) and by Einstein (MSD fit), each with a block standard error, and a three-panel figure. |
| [`orbital_cubes`](#orbital-cubes) | `compmattools/tools/orbital_cubes.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16 | validated | Orbital or band wavefunctions as volumetric files for any code: finds the HOMO/LUMO (or chosen, or defect) indices from the output and writes the post-processor inputs and a make_cubes.sh (VASPKIT 511, QE pp.x plot_num 7, SIESTA denchar, ORCA orca_plot, Gaussian formchk + cubegen); --run executes it. |
| [`run_timings`](#run-timings) | `compmattools/tools/run_timings.py` | VASP, QuantumESPRESSO, SIESTA, ORCA, Gaussian16, CP2K, ABINIT, CASTEP | validated | Total wall time and core count of runs of any code (VASP, QE, SIESTA, ORCA, Gaussian), written as a CSV that the HPC speed-up scripts read. |

## omp_parallelism

`hpc/omp_parallelism.py` · python · hpc-benchmarking · status: **ok**

Bar chart of SCF time for 4, 8 and 16 OpenMP threads, with the times normalised to a 1-OMP reference annotated on the bars.

- **Run:** `python hpc/omp_parallelism.py --labels 4-OMP 8-OMP 16-OMP --times 8.03225 7.35925 7.41075 --ref-time 7.403 --json omp.json`
- **Inputs:** SCF times and labels on the command line (--labels, --times, --ref-time), in seconds.
- **Outputs:** OMP.pdf and OMP.png (stem set by --out); with --json, time_s and time_over_reference per run.
- **Python packages:** numpy, matplotlib
- **External programs:** -
- **Status detail:** Runs. The usage example passes the timings that were typed into the original script (divided by 4 there); they illustrate the call and are not a result to cite.
- **Former paths:** `HPCbenchmarking/omp_parallelism.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Changed from the original script:**
  - Timings are arguments (were lists in the source).
  - The normalised times are annotated at the top of each bar; the original placed them at y = normalised value (about 1) on a seconds axis, near the bottom of the bars.
  - The dashed reference line is drawn at the reference time (where the normalised time is 1); it was at 1 s.
  - Figures are saved as PDF and PNG with a .provenance.json each; --no-plot skips them and --show opens a window.

## speedup_efficiency_single_node

`hpc/speedup_efficiency_single_node.py` · python · hpc-benchmarking · status: **validated**

Speed-up S(N) = T(1)/T(N) and parallel efficiency S(N)/N x 100 versus number of CPUs on one node, plus SCF time versus CPUs.

- **Run:** `python hpc/speedup_efficiency_single_node.py hpc/SCF_222_111kp.csv --json speedup.json`
- **Inputs:** CSV with columns 'Number of CPUs' and 'SCF Time' (seconds) and a row with the reference CPU count (default 1). Example: HPCbenchmarking/SCF_222_111kp.csv (default file name).
- **Outputs:** metrics_1cpu_test.pdf and .png (stem set by --out); with --json, speedup and efficiency_percent per CPU count.
- **Python packages:** pandas, matplotlib
- **External programs:** -
- **Status detail:** Runs on the shipped example CSV; the numbers match the original definitions S = T(1)/T(N), E = S/N x 100.
- **Former paths:** `HPCbenchmarking/speedup_efficiency_single_node.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Speed-up and efficiency of synthetic Amdahl timings with p = 0.5, 0.9, 0.99 reproduce 1/((1-p)+p/N) and its ratio to N exactly. Not covered: Definitions only; the shipped timings are not a known answer. Tests: `tests/test_benchmarks.py::test_speedup_matches_amdahl`
- **Known issues:**
  - The folder README names the example CSV '222_111kp_CPU_scf.csv'; the file is SCF_222_111kp.csv.
- **Changed from the original script:**
  - CSV file, column names and reference CPU count are arguments; efficiency generalises to S x N_ref / N (identical for N_ref = 1).
  - The time panel starts at 0 with an automatic top (was fixed at 0-200 s, which can clip data); --time-ylim restores a fixed range.
  - The efficiency axis is labelled 'Efficiency (%)' (it was 'Normalized Efficiency (%)' but is not normalised in this script).
  - Figures are saved as PDF and PNG with a .provenance.json each; --no-plot skips them and --show opens a window.

## speedup_efficiency_multiple_nodes

`hpc/speedup_efficiency_multiple_nodes.py` · python · hpc-benchmarking · status: **validated**

Speed-up, efficiency and SCF time versus number of CPUs, one curve per node count (1, 2, 4 nodes).

- **Run:** `python hpc/speedup_efficiency_multiple_nodes.py hpc/SCF_222_222kp.csv --ref-nodes 4 --json speedup_nodes.json`
- **Inputs:** CSV with columns 'Number of CPUs', 'Number of Nodes', 'SCF Time' (seconds). Example: HPCbenchmarking/SCF_222_222kp.csv (default file name).
- **Outputs:** metrics_Ncpu.pdf and .png (stem set by --out); with --json, per node count and CPU count: speedup, efficiency_percent, efficiency_normalised_to_group_max_percent.
- **Python packages:** pandas, matplotlib
- **External programs:** -
- **Status detail:** Runs on the shipped example CSV with the original definitions.
- **Former paths:** `HPCbenchmarking/speedup_efficiency_multiple_nodes.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** With a serial reference, speed-up and raw efficiency of Amdahl timings match the closed forms. Not covered: The default reference (largest time with 4 nodes) is not a serial run; see known issues. Tests: `tests/test_benchmarks.py::test_multi_node_definitions_on_amdahl`
- **Known issues:**
  - The reference time is the largest SCF time among the 4-node rows (line 16), not a serial run, so 'speedup' is relative to that run.
  - Efficiency is renormalised to its maximum within each node group (line 48), so curves for different node counts are not on a common absolute scale.
- **Changed from the original script:**
  - CSV file and reference node count are arguments (reference: largest SCF time among the --ref-nodes rows, default 4 as before).
  - Any node counts (colours beyond 1, 2, 4 cycle); axis limits automatic (were fixed to 1-140 CPUs and 0-70 s, and set_xlim(0, ...) on a log axis).
  - Legends moved outside the axes; in the original they covered data points.
  - Figures are saved as PDF and PNG with a .provenance.json each; --no-plot skips them and --show opens a window.

## orca_ir_raman

`legacy/orca/IR_Raman_extract_plot.py` · python · spectroscopy · status: **ok**

Parse the IR SPECTRUM and RAMAN SPECTRUM blocks of an ORCA frequency output and plot both with Lorentzian broadening.

- **Run:** `python legacy/orca/IR_Raman_extract_plot.py molecule.out --fwhm 15 --style both --json ir.json`
- **Inputs:** ORCA .out/.log file from a frequency calculation (Raman block optional).
- **Outputs:** <out>.pdf/.png (default <file stem>_spectra) with caveats and provenance; with --json, the mode table.
- **Python packages:** numpy, matplotlib
- **External programs:** -
- **Status detail:** Run (through vibrational_spectrum) on cclib's ORCA 5.0 and 6.0 dvb IR and Raman outputs.
- **Superseded by:** [`vibrational_spectrum`](#vibrational-spectrum) (kept unchanged in legacy/)
- **Former paths:** `ORCA/IR_Raman_extract_plot.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Changed from the original script:**
  - Plotting delegated to multicode/vibrational_spectrum.py (shared style, labelled peaks, --json); the intensity column is chosen from the table header ('Int' in km/mol when ORCA prints it, otherwise 'T**2'). Confirmed on ORCA 5.0 and 6.0 outputs: the IR table is 'Mode freq eps Int T**2 ...', so the original script plotted eps (L/(mol cm)) labelled as km/mol. In those files eps and Int are proportional (ratio constant within 1 %), so the normalised shape was right; the axis unit was not. Default output <file stem>_spectra.pdf/.png (the original only showed the figure without --out).

## orca_homo_lumo_cubes

`legacy/orca/gen_homo_lumo_auto.sh` · bash · molecular-orbitals · status: **ok**

Find the HOMO and LUMO indices from an ORCA output and drive orca_plot non-interactively to write cube files for both orbitals.

- **Run:** `bash legacy/orca/gen_homo_lumo_auto.sh <basename>`
- **Inputs:** <basename>.gbw and <basename>.out in the working directory.
- **Outputs:** HOMO and LUMO cube files written by orca_plot.
- **Python packages:** -
- **External programs:** orca_plot (on PATH)
- **Status detail:** Shell syntax checks with bash -n.
- **Superseded by:** [`orbital_cubes`](#orbital-cubes) (kept unchanged in legacy/)
- **Former paths:** `ORCA/gen_homo_lumo_auto.sh`
- **Known issues:**
  - The orca_plot menu sequence is hard-coded and may differ between ORCA versions. With no argument the basename defaults to 'carbon_fluoride'.

## g16_homo_lumo_gap

`legacy/gaussian/g16_homo_lumo_gap.py` · python · electronic-structure · status: **ok**

HOMO, LUMO and HOMO-LUMO gap (Ha and eV) from a Gaussian 16 log file, using the orbital energies after the last 'SCF Done'. For open-shell runs also the beta gap, the overall gap (lowest LUMO minus highest HOMO) and the two spin-flip gaps.

- **Run:** `python legacy/gaussian/g16_homo_lumo_gap.py molecule.log --json gap.json   # or: bash gaussian16/g16-get-band-gap.sh molecule.log`
- **Inputs:** Gaussian 16 log file.
- **Outputs:** Gaps to stdout; with --json, Alpha/Beta HOMO_Ha, LUMO_Ha, gap_eV, overall gap_eV and spin-flip gaps.
- **Python packages:** -
- **External programs:** -
- **Status detail:** Run on cclib's Gaussian 16 dvb_sp.out; the gap agrees with the shared reader (compmattools.io) to the precision of the Hartree conversion. Matches the original shell script on a hand-written excerpt.
- **Superseded by:** [`electronic_gap`](#electronic-gap) (kept unchanged in legacy/)
- **Former paths:** `gaussian16/g16_homo_lumo_gap.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Old paths kept as wrappers:** `legacy/gaussian/g16-get-band-gap.sh`
- **Known issues:**
  - Orbital (Kohn-Sham or Hartree-Fock) gaps, not optical or fundamental gaps.
  - 1 Ha = 27.2114 eV as in the original (CODATA 2018 gives 27.211386 eV; the difference is below 1e-6 relative).
- **Changed from the original script:**
  - Reimplemented in Python with --json; the old shell path is now a wrapper that calls it (needs python3 instead of awk and bc).
  - Eigenvalues are matched by their five decimals, so values that Gaussian prints run together (e.g. -10.12345-10.12340) are read correctly; the shell version passed them to bc as one string.
  - The LUMO is the first virtual eigenvalue even when that line has fewer than five values; the shell version took field NF-4, which is then a label.

## vesta_render_wavefunctions

`visualisation/vesta_render.sh` · bash · visualisation · status: **ok**

Batch-render every *.vasp volumetric file in the working directory to PNG with VESTA (rotated 90 degrees about x).

- **Run:** `cd <dir with .vasp files> && bash /path/to/visualisation/vesta_render.sh`
- **Inputs:** *.vasp files in the working directory (e.g. the output of extract_defect_wfc).
- **Outputs:** <name>.png for each file.
- **Python packages:** -
- **External programs:** VESTA (macOS: launched with 'open -a VESTA')
- **Status detail:** Shell syntax checks with bash -n.
- **Former paths:** `scripts/mkimages.sh`
- **Known issues:**
  - macOS only as written (open -a VESTA); 'sleep 2' between files may need tuning.

## poscar_layer_distances

`compmattools/tools/layer_distances.py` · python · structure-analysis · status: **validated**

Group atoms into z-layers and list, ranked, the interatomic distances within each layer (minimum image), grouping equal distances within a tolerance.

- **Run:** `python vasp/layer_distances.py --help   # same script in vasp/, qe/, siesta/`
- **Inputs:** POSCAR (default ./POSCAR).
- **Outputs:** Text on stdout.
- **Python packages:** numpy, ase
- **External programs:** -
- **Status detail:** Validated on graphene neighbour shells.
- **Per code:** `vasp/layer_distances.py`, `qe/layer_distances.py`, `siesta/layer_distances.py`, `cp2k/layer_distances.py`, `fhi-aims/layer_distances.py`, `abinit/layer_distances.py`, `castep/layer_distances.py`, `dmol3/layer_distances.py`
- **Not available for:** orca: molecular code: no periodic cell (layers are defined in a slab); gaussian: molecular code: no periodic cell (layers are defined in a slab)
- **Former paths:** `VASPtools/poscar-interlayer-distances.py`
- **Validation (validation (nothing fitted)):** Graphene 3 x 3: in-layer shells a/sqrt(3), a, 2a/sqrt(3) (a = 2.46 A). Not covered: Buckled layers (each distinct z starts a layer, as documented). Tests: `tests/test_analyses.py::test_layer_distances_graphene_shells`
- **Known issues:**
  - Despite the file name, it reports distances within each layer, not between layers.
  - Every distinct z value starts its own 'layer' of atoms within --layer-tol, so a buckled layer is listed several times with overlapping members.
- **Changed from the original script:**
  - File name and tolerances are arguments.
  - Reads any structure file the library reads (POSCAR/CONTCAR, QE pw.x input/output, SIESTA .XV/.STRUCT_OUT, ORCA and Gaussian output, CIF, xyz).
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP, DMol3 (readers in compmattools/adapters; status per reader in the README formats table)

## bandgap_collect

`legacy/vasp/BandGap_collect_save.py` · python · electronic-structure · status: **ok**

Walk the working directory recursively, read every vasprun.xml, and collect the band gap and whether it is direct.

- **Run:** `python legacy/vasp/BandGap_collect_save.py ROOT --out band_gaps.csv --json gaps.json`
- **Inputs:** vasprun.xml files anywhere below ROOT (default .).
- **Outputs:** band_gaps.csv (Directory, Band Gap (eV), Direct) and its .provenance.json; with --json, gap_eV and direct per directory and the list of files that failed to parse.
- **Python packages:** pymatgen
- **External programs:** -
- **Status detail:** Runs on ASE's test vasprun.xml (smoke check only).
- **Superseded by:** [`electronic_gap`](#electronic-gap) (kept unchanged in legacy/)
- **Former paths:** `VASPtools/BandGap_collect_save.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Known issues:**
  - Files that fail to parse are left out of the CSV; they are listed in the JSON summary under 'failed'.
  - The gap is the Kohn-Sham gap on the k-points of each run; for a uniform grid it can exceed the true gap.
- **Changed from the original script:**
  - Root directory and output file are arguments.
  - Directories are visited in sorted order, so the CSV row order is reproducible.

## bandstructure_overlay

`legacy/vasp/BandStructuresPlotOverlap.py` · python · electronic-structure · status: **ok**

Overlay line-mode band structures from several VASP runs (e.g. PBE, HSE06, CAM-B3LYP), each shifted so that its own VBM is at 0 eV; prints each run's VBM and band gap.

- **Run:** `python legacy/vasp/BandStructuresPlotOverlap.py PBE-prim HSE-prim CAM-prim --labels PBE HSE06 CAM-B3LYP --kpoints KPOINTS`
- **Inputs:** One directory per run, each with a line-mode vasprun.xml.; A line-mode KPOINTS file for the labels (default ./KPOINTS, shared by all runs).
- **Outputs:** band_structure_shifted.pdf and .png (stem set by --out), each with a .provenance.json; VBM and gap per run to stdout.
- **Python packages:** numpy, matplotlib, pymatgen
- **External programs:** -
- **Status detail:** Layout checked on analytic bands; not run on real line-mode vasprun.xml files here.
- **Superseded by:** [`band_structure`](#band-structure) (kept unchanged in legacy/)
- **Former paths:** `VASPtools/BandStructuresPlotOverlap.py`
- **Known issues:**
  - Only the first spin channel (Spin.up) of each run is plotted.
  - The k-point labels and distances come from the first run; all runs must share the same path.
- **Changed from the original script:**
  - Run directories, labels, KPOINTS file, energy window and output name are arguments (were fixed to PBE-prim, HSE-prim, CAM-prim).
  - Any number of runs (was three).
  - The legend has one entry per run plus the VBM line; the original added a second set of empty legend entries.
  - Saves PDF as well as PNG; --show opens a window; --no-plot prints the numbers only.
  - Drawn by compmattools.plotting: one colour and dash pattern per run, legend with each run's gap on the path. Figures use the shared style (compmattools/style.py): --style editorial|modern|both, PDF + PNG, <stem>.caveats.txt and provenance per file.

## c3v_defects

`compmattools/tools/c3v_defects.py` · python · defects · status: **validated**

Substitute or remove atoms around the atom closest to the centre of a diamond supercell, to build C3v-type defects such as NV: the centre, its first neighbour, its other neighbours, and the carbon neighbours of the first neighbour each get a symbol or 'V' (vacancy). Writes a POSCAR.

- **Run:** `python vasp/defect_c3v.py --help   # same script in vasp/, qe/, siesta/`
- **Inputs:** Pristine diamond supercell in POSCAR format (default POSCAR).; --elements: four symbols, e.g. V N C C for NV.
- **Outputs:** Defect POSCAR (default POSCAR_C3v) and POSCAR_C3v.provenance.json.
- **Python packages:** numpy, ase
- **External programs:** -
- **Status detail:** Validated by symmetry on the NV centre in diamond.
- **Per code:** `vasp/defect_c3v.py`, `qe/defect_c3v.py`, `siesta/defect_c3v.py`, `cp2k/defect_c3v.py`, `fhi-aims/defect_c3v.py`, `abinit/defect_c3v.py`, `castep/defect_c3v.py`, `dmol3/defect_c3v.py`
- **Not available for:** orca: molecular code: no periodic cell; gaussian: molecular code: no periodic cell
- **Former paths:** `VASPtools/C3vDefects.py`
- **Validation (validation (nothing fitted)):** 64-atom diamond cell: the NV cell (centre vacancy, first neighbour N) has space group R3m (160, point group C3v) and 63 atoms; a lone substitution keeps Td (P-43m, 215). Not covered: Non-orthogonal cells (the centre is found from half the cell diagonal). Tests: `tests/test_analyses.py::test_c3v_defects_symmetry_of_nv_and_substitution`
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
  - Reads any structure file the library reads (POSCAR/CONTCAR, QE pw.x input/output, SIESTA .XV/.STRUCT_OUT, ORCA and Gaussian output, CIF, xyz). Output written for the chosen code (--out-code).
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP, DMol3 (readers in compmattools/adapters; status per reader in the README formats table)

## charge_count

`compmattools/tools/charge_count.py` · python · charge-analysis · status: **validated**

Electrons below and above an interface plane in a CHGCAR (e.g. a metal/MoS2 slab). The plane is halfway in fractional z between the highest atom of the lower species and the lowest atom of the upper species. Electron counts are grid sums divided by the number of grid points.

- **Run:** `python vasp/charge_partition.py --help   # same script in vasp/, qe/, siesta/, orca/, gaussian/`
- **Inputs:** CHGCAR (default ./CHGCAR).; Structure file used to place the interface (default ./POSCAR).; --lower / --upper species (defaults Au and S, as in the original).
- **Outputs:** Electron counts to stdout; with --json, a summary with N_electrons_total, N_electrons_below, N_electrons_above, the raw grid sums and the interface position.
- **Python packages:** numpy, pymatgen
- **External programs:** -
- **Status detail:** Runs. Checked on an analytic case (uniform density of 10 electrons, plane at z = 0.3): 3 and 7 electrons.
- **Per code:** `vasp/charge_partition.py`, `qe/charge_partition.py`, `siesta/charge_partition.py`, `orca/charge_partition.py`, `gaussian/charge_partition.py`, `cp2k/charge_partition.py`
- **Not available for:** fhi-aims: no density file of this code checked yet (a Gaussian cube in e/Bohr^3 from any code works with the cp2k/ script); abinit: no density file of this code checked yet (a Gaussian cube in e/Bohr^3 from any code works with the cp2k/ script); castep: no density file of this code checked yet (a Gaussian cube in e/Bohr^3 from any code works with the cp2k/ script); dmol3: no density file of this code checked yet (a Gaussian cube in e/Bohr^3 from any code works with the cp2k/ script)
- **Former paths:** `VASPtools/ChargeCount.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Uniform density: electron count and plane partition match N and N z_p on the grid. The same density as CHGCAR and as a cube gives the same electron counts. Not covered: CHGCAR files written by pymatgen from the model density, not by VASP. Tests: `tests/test_benchmarks.py::test_charge_count_uniform_density`, `tests/test_crosscode.py::test_density_cube_and_chgcar_agree`
- **Known issues:**
  - Assumes the c axis along z with a and b in the xy plane.
  - No unwrapping: an atom wrapped across the cell boundary can move the interface plane.
  - The plane index is floor(z_frac x N_z), as in the original, so the plane lies on the grid point at or below the midpoint.
- **Changed from the original script:**
  - Line 18 fixed: it read .species_string from numpy rows of frac_coords (AttributeError on every input); it now iterates over sites.
  - Reports electrons (grid sum / N_grid). The original printed the raw grid sum as 'Total charge'; the raw sums are still printed and saved, labelled as such.
  - Species and file names are options (defaults as before).
  - Reads a VASP CHGCAR or a Gaussian-cube density (QE pp.x, SIESTA, ORCA orca_plot, Gaussian cubegen; e/Bohr^3), and the structure from any format.
  - 2026-12-13: per-code scripts for CP2K (readers in compmattools/adapters; status per reader in the README formats table)

## charge_transfer

`compmattools/tools/charge_transfer.py` · python · charge-analysis · status: **validated**

Charge transfer across a metal/MoS2-type interface, for a series of systems, from the CHGCARs of the combined system and of the two isolated fragments in the same cell. Reports the plane-partitioned transfer dN_lower = N_below(AB) - N_below(A) - N_below(B) (and above), the original script's definition N_below(AB) - N_total(A), and a check of the electron count against NELECT.

- **Run:** `python vasp/charge_transfer.py --help   # same script in vasp/, qe/, siesta/, orca/, gaussian/`
- **Inputs:** Per system directory (default pattern '{m}-MoS2'): CHGCAR, CHGCAR.{m}, CHGCAR.MoS2, CONTCAR, OUTCAR (for NELECT). Patterns and species are options.; --metals: the list substituted for {m}.
- **Outputs:** Per system, to stdout; with --json, a summary keyed by system directory with dN_lower_e, dN_upper_e, original_definition_to_lower_e, original_definition_to_upper_e, N_total_change_e, N_AB_minus_NELECT_e and the electron counts.
- **Python packages:** numpy, pymatgen
- **External programs:** -
- **Status detail:** Rewritten in stage 2A from the documented purpose (the original stopped at an incomplete line). Checked on an analytic case (step densities): transfer of -2 / +2 electrons as constructed. Not yet checked on real CHGCARs.
- **Per code:** `vasp/charge_transfer.py`, `qe/charge_transfer.py`, `siesta/charge_transfer.py`, `orca/charge_transfer.py`, `gaussian/charge_transfer.py`, `cp2k/charge_transfer.py`
- **Not available for:** fhi-aims: no density file of this code checked yet (a Gaussian cube in e/Bohr^3 from any code works with the cp2k/ script); abinit: no density file of this code checked yet (a Gaussian cube in e/Bohr^3 from any code works with the cp2k/ script); castep: no density file of this code checked yet (a Gaussian cube in e/Bohr^3 from any code works with the cp2k/ script); dmol3: no density file of this code checked yet (a Gaussian cube in e/Bohr^3 from any code works with the cp2k/ script)
- **Former paths:** `VASPtools/ChargeTransfer.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Step densities with known transfer: dN = -2 / +2 electrons and conservation of the total. Not covered: Model densities; no real heterostructure. Tests: `tests/test_benchmarks.py::test_charge_transfer_step_densities`
- **Known issues:**
  - A plane partition is not a Bader or Hirshfeld partition; tails of one fragment's density across the plane count for the other.
  - Assumes the c axis along z, the same grid in all three CHGCARs, and no atoms wrapped across the cell boundary.
  - The plane-partitioned transfer dN is the recommended quantity (reported first, and named in the JSON under recommended_definition); the original definition is kept only for comparison with earlier results.
- **Changed from the original script:**
  - Rewritten from the documented purpose: the right-hand side of line 85 ('tran1=') was not recoverable; the variable was never used.
  - Electrons are grid sum / N_grid; the original divided grid sums by the cell volume, which does not give electrons.
  - Adds the plane-partitioned transfer of the density difference, alongside the original definition.
  - NELECT is read from the 'NELECT =' line of OUTCAR instead of pymatgen's Outcar parser, and compared with the integrated charge.
  - The interface uses fractional z (the original used Cartesian z divided by c_zz, the same thing when c is along z).
  - Densities may be CHGCARs or cubes (--ab-chgcar, --lower-chgcar, --upper-chgcar patterns); structure in any format; NELECT check only when an OUTCAR is present.
  - 2026-12-13: per-code scripts for CP2K (readers in compmattools/adapters; status per reader in the README formats table)

## chem_group_count

`compmattools/tools/chem_groups.py` · python · structure-analysis · status: **validated**

Count CH, CH2, CH3, CH4, hydroxyl and water groups in a structure from O-H and C-H neighbour cutoffs (minimum image over the 27 neighbouring cells), and list isolated atoms.

- **Run:** `python vasp/chem_groups.py --help   # same script in vasp/, qe/, siesta/, orca/, gaussian/`
- **Inputs:** POSCAR/CONTCAR-format file.
- **Outputs:** Group counts and atom indices on stdout.
- **Python packages:** numpy
- **External programs:** -
- **Status detail:** Validated on six known molecules.
- **Per code:** `vasp/chem_groups.py`, `qe/chem_groups.py`, `siesta/chem_groups.py`, `orca/chem_groups.py`, `gaussian/chem_groups.py`, `cp2k/chem_groups.py`, `fhi-aims/chem_groups.py`, `abinit/chem_groups.py`, `castep/chem_groups.py`, `dmol3/chem_groups.py`
- **Former paths:** `VASPtools/ChemGroupCount.py`
- **Validation (validation (nothing fitted)):** Methane, ethane, ethylene, benzene, methanol and water in one box: CH4 1, CH3 3, CH2 2, CH 6, hydroxyl 1, water 1, no isolated atoms. Not covered: Strained or reactive geometries near the 1.2 A cutoffs. Tests: `tests/test_analyses.py::test_chem_groups_known_molecules`
- **Changed from the original script:**
  - Reads any structure file the library reads (POSCAR/CONTCAR, QE pw.x input/output, SIESTA .XV/.STRUCT_OUT, ORCA and Gaussian output, CIF, xyz).
  - The POSCAR reader that assumed Cartesian coordinates is replaced by ASE (Direct and Cartesian, Selective dynamics handled). Checked on ORCA's dvb geometry: 6 CH, 2 CH2, 2 C without H.
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP, DMol3 (readers in compmattools/adapters; status per reader in the README formats table)

## diffusion_green_kubo

`compmattools/tools/diffusion_green_kubo.py` · python · molecular-dynamics · status: **validated**

Self-diffusion coefficient from a velocity autocorrelation function by the Green-Kubo relation D = (1/3) * integral of VACF dt (trapezoid rule), for every VACF* file in the working directory.

- **Run:** `python vasp/diffusion.py --help   # same script in vasp/, qe/, siesta/, orca/`
- **Inputs:** Files whose names start with VACF (configurable) in DIR: column 1 time lag (default unit fs, --time-unit-s), column 2 VACF in m^2/s^2.
- **Outputs:** diffusion_coefficients.csv (Crystal, Diffusion Coefficient (cm^2/s) to the last lag, D_plateau (cm^2/s), plateau_drift_rel, plateau_ok) and its .provenance.json; with --json, both D per file and the drift.
- **Python packages:** numpy, pandas
- **External programs:** -
- **Status detail:** Runs. On a code-generated Ornstein-Uhlenbeck VACF, 3 C0 exp(-g t) with C0 = 1e4 m^2/s^2 and g = 1e13 1/s, it returns D = C0/g = 1e-5 cm^2/s.
- **Per code:** `vasp/diffusion.py`, `qe/diffusion.py`, `siesta/diffusion.py`, `orca/diffusion.py`, `cp2k/diffusion.py`, `fhi-aims/diffusion.py`, `castep/diffusion.py`
- **Not available for:** gaussian: no VACF source: see vacf; abinit: no VACF source: see vacf; dmol3: no VACF source: see vacf
- **Former paths:** `VASPtools/DiffusionCoeff.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Ornstein-Uhlenbeck process: D = kT/(m g) from the exact exponential VACF (relative error < 1e-5) and from a VACF estimated on a simulated trajectory (within 5%). Not covered: Unit conventions of real VACF files (m^2/s^2, fs) are assumed, not checked. Tests: `tests/test_benchmarks.py::test_green_kubo_exponential_vacf`, `tests/test_benchmarks.py::test_green_kubo_from_simulated_ou_velocities`, `tests/test_crosscode.py::test_vacf_to_diffusion_ornstein_uhlenbeck`, `tests/test_transport.py::test_vacf_tool_end_to_end_then_green_kubo_reads_its_files`
- **Known issues:**
  - Unit assumption: the factor 1e4 converts m^2/s to cm^2/s, so the VACF column must be in m^2/s^2.
  - One VACF file has no statistical error; vacf_from_md --blocks gives one from the trajectory.
  - The drift check bounds the truncation bias only loosely (a 3-6 tau window: drift ~5 %, D ~1.6 % low).
  - The time step is taken from the first two rows; a warning is printed if the steps are not uniform.
- **Changed from the original script:**
  - Directory, file prefix, label prefix and time unit are arguments.
  - np.trapz replaced by numpy.trapezoid where available (same rule).
  - Files with a NaN result and files with non-uniform time steps are reported (the original collected NaN files but never showed them).
  - Files are processed in sorted order.
  - 2026-12-02: plateau of the running integral (--plateau-window, default last half of the lags) and its relative drift (--drift-tol); new CSV columns D_plateau (cm^2/s), plateau_drift_rel, plateau_ok; the original column (integral to the last lag) is unchanged. Bug fix: files <prefix>*.json (provenance records written by vacf_from_md next to the VACF files) were read as VACF data and stopped the run.
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, CASTEP (readers in compmattools/adapters; status per reader in the README formats table)

## elastic_properties

`compmattools/tools/elastic_properties.py` · python · mechanical-properties · status: **validated**

Read the 6x6 elastic tensor from the TOTAL ELASTIC MODULI block of an OUTCAR (kBar, divided by 10 to GPa) and compute Voigt, Reuss and Voigt-Reuss-Hill bulk and shear moduli and the isotropic Poisson ratio. Optional directional Young's modulus, linear compressibility and shear maps.

- **Run:** `python vasp/elastic.py --help   # same script in vasp/, qe/, siesta/`
- **Inputs:** OUTCAR from an IBRION = 6, ISIF >= 3 run (default ./OUTCAR).
- **Outputs:** Cij.csv (GPa, Voigt order xx yy zz yz xz xy, labelled) and output.csv in --outdir (default: the OUTCAR's directory), each with a .provenance.json; with --directional, YoungsModulus.eps and LinearCompress.eps; with --json, K_Voigt_GPa, K_Reuss_GPa, G_Voigt_GPa, G_Reuss_GPa, K_VRH_GPa, G_VRH_GPa, poisson_ratio_isotropic and Cij_GPa.
- **Python packages:** numpy, pandas, matplotlib
- **External programs:** -
- **Status detail:** moduli() validated by tests/test_elastic_moduli.py (closed forms). Directional maps checked on a cubic tensor (C11 = 240, C12 = 120, C44 = 90 GPa): E[100] = 160 GPa and E[111] = 227.4 GPa, the closed-form values. The OUTCAR reader was run only on analytic tensors in the OUTCAR block layout.
- **Per code:** `vasp/elastic.py`, `qe/elastic.py`, `siesta/elastic.py`, `cp2k/elastic.py`, `fhi-aims/elastic.py`, `abinit/elastic.py`, `castep/elastic.py`
- **Not available for:** orca: molecular code: no periodic cell; gaussian: molecular code: no periodic cell; dmol3: the DMol3 stress is not parsed yet
- **Former paths:** `VASPtools/ElasticProperties.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Voigt, Reuss and Hill moduli of isotropic and cubic tensors against closed forms; directional E[100], E[111] and the isotropic linear compressibility of a cubic crystal; component reordering from the OUTCAR labels. Stress-strain fit returns C exactly from strained cells written for QE and VASP and read back. Not covered: Not checked on a real VASP OUTCAR; the reader was run on tensors written in the OUTCAR block layout. Tests: `tests/test_elastic_moduli.py`, `tests/test_benchmarks.py::test_directional_young_modulus_cubic`, `tests/test_benchmarks.py::test_outcar_component_order_is_read_from_the_file`, `tests/test_crosscode.py::test_stiffness_fit_through_written_and_read_cells`
- **Known issues:**
  - The last TOTAL ELASTIC MODULI block in the file is read; the script stops unless it finds the 'Direction' header and 6 labelled rows.
- **Changed from the original script:**
  - G_Voigt formula corrected to ((C11+C22+C33) - (C12+C23+C31) + 3(C44+C55+C66))/15 (Hill 1952). The original had a factor 4 on the first two sums, which overestimates G_V by ((C11+C22+C33) - (C12+C23+C31))/5: for an isotropic tensor with K = 100 GPa and G = 50 GPa it gave G_V = 110 GPa, G_VRH = 80 GPa and Poisson ratio 0.184 instead of 50, 50 and 0.286. Every G_V, G_VRH and Poisson ratio computed with the old script is affected; K values are not.
  - np.float replaced by float (np.float was removed in NumPy 1.24; same meaning).
  - The summary table is built from an ordered list. The original built it from a Python set, which reorders the values, so the labels in output.csv could be attached to the wrong numbers.
  - OUTCAR path and output directory are arguments (were a placeholder plus a project sub-folder).
  - The directional maps, unreachable after sys.exit in the original, run with --directional; pylab.colorbar replaced by plt.colorbar, tick labels trimmed to the 6 ticks, and a stray imshow in the shear loop removed so that it runs on current matplotlib.
  - The tensor is reordered to Voigt order (xx, yy, zz, yz, xz, xy) from the component labels printed in the OUTCAR ('Direction' line and row labels), so the directional maps index the compliance correctly whatever order the file uses. Cij.csv is written in Voigt order with row and column labels. K and G do not depend on this order.
  - Directional maps redrawn: theta in [0, pi] and phi in [0, 2pi] with correct tick labels (the original plotted 0-2pi on both axes but labelled the 0-6 extent with 7 labels), colour bars with units (GPa, 1/TPa), labelled contours, shear modulus for chi = 0, pi/4, pi/2, 3pi/4. Saved as YoungsModulus, LinearCompress and ShearModulus .pdf/.png with caveats (were .eps, and the shear figure was never saved). Figures use the shared style (compmattools/style.py): --style editorial|modern|both, PDF + PNG, <stem>.caveats.txt and provenance per file.
  - --make-strains writes +-delta strained cells for VASP, QE or SIESTA; --from-stress fits C to sigma = C e from the reference and strained outputs of any of those codes (least squares; the fit quality is reported).
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP (readers in compmattools/adapters; status per reader in the README formats table)

## elastic_tensor_ml

`ml/ElasticTensorML.py` · python · machine-learning · status: **ok**

Random-forest regression of the bulk modulus K_VRH on matminer's elastic-tensor dataset (load_elastic_tensor), with magpie composition, oxidation-state and density features; prints train/test R^2 and RMSE and plots residuals.

- **Run:** `python ml/ElasticTensorML.py --seed 1 --test-size 0.2`
- **Inputs:** None: the matminer elastic-tensor dataset is downloaded on first use.
- **Outputs:** R2 and RMSE (GPa) on stdout; rf_regression_residuals.pdf and .png (residual histogram).
- **Python packages:** numpy, pandas, scikit-learn, matminer, matplotlib
- **External programs:** network access for the dataset download
- **Status detail:** Runs --help. Not run end to end (needs the matminer dataset download); the plot was not rendered.
- **Former paths:** `VASPtools/ElasticTensorML.py`
- **Known issues:**
  - The VASPtools README says cross-validation; the code does a single train/test split.
- **Changed from the original script:**
  - CompositionToOxidComposition is imported from matminer.featurizers.conversions (it moved there; the old import failed on matminer 0.9.2).
  - CompositionToOxidComposition now reads the 'composition' column it is meant to convert; the original passed 'composition_oxid', a column that does not exist yet at that point. Not run end to end, so unverified.
  - The residual plot uses matplotlib (PDF and PNG); the original used figrecipes, an old matminer plotting package that is not installed here (its availability was not checked).
  - Split size, seed and number of trees are arguments; unused imports removed.
  - Residual histogram in the shared style with the test RMSE in the legend and caveats. Figures use the shared style (compmattools/style.py): --style editorial|modern|both, PDF + PNG, <stem>.caveats.txt and provenance per file.

## generate_bilayers

`compmattools/tools/bilayers.py` · python · structure-generation · status: **validated**

Find commensurate supercells of two 2D layers with pymatgen's ZSLGenerator (Zur-McGill), or near-commensurate ones by a fallback search, pick one by strain and area, write the matched supercells and optionally a stacked bilayer, and log every candidate to CSV.

- **Run:** `python vasp/bilayers.py --help   # same script in vasp/, qe/, siesta/`
- **Inputs:** Substrate and film POSCARs (--substrate, --film; defaults POSCAR_WO3 and POSCAR_graphene). Every setting of the configuration block is also an option.
- **Outputs:** POSCAR_WO3_SC, POSCAR_graphene_SC, optional POSCAR_bilayer_check, bilayers_summary.csv.
- **Python packages:** numpy, pymatgen, ase
- **External programs:** -
- **Status detail:** Near-commensurate fallback validated; ZSL path not tested.
- **Per code:** `vasp/bilayers.py`, `qe/bilayers.py`, `siesta/bilayers.py`, `cp2k/bilayers.py`, `fhi-aims/bilayers.py`, `abinit/bilayers.py`, `castep/bilayers.py`, `dmol3/bilayers.py`
- **Not available for:** orca: molecular code: no periodic cell; gaussian: molecular code: no periodic cell
- **Former paths:** `VASPtools/GenerateBilayers.py`
- **Validation (validation (nothing fitted)):** Film a = 2.46 A on a substrate a = 4.92 A: the near-commensurate search returns the 2 x 2 / 1 x 1 cell with zero strain first. (Graphene-like 2.46 on 2.504 A gives 1.789 % strain, (2.504 - 2.46)/2.46.) Not covered: The ZSL path (pymatgen ZSLGenerator) and the written bilayer files are not checked here. Tests: `tests/test_analyses.py::test_bilayers_commensurate_fallback_finds_the_exact_match`
- **Known issues:**
  - Output names are fixed (POSCAR_WO3_SC, POSCAR_graphene_SC, POSCAR_bilayer_check) whatever the inputs.
- **Changed from the original script:**
  - All configuration-block settings are command-line options with the same defaults.
  - A missing ZSLGenerator is reported when the tool runs instead of calling sys.exit at import.
  - The CSV file name is read when the CSV is written, so --csv takes effect.
  - Reads any structure file the library reads (POSCAR/CONTCAR, QE pw.x input/output, SIESTA .XV/.STRUCT_OUT, ORCA and Gaussian output, CIF, xyz). Output written for the chosen code (--out-code).
  - 2026-12-02: bug fix in the near-commensurate fallback (best_near_commensurate). The max_cells budget was spent on the first two film matrices, so a 2 x 2 film cell was never tried: for an exact 2:1 lattice ratio it returned a cell with score 48.6 instead of 0. Matrices are now tried by increasing area and only pairs with areas within max_area_mismatch (default 10 %) count towards max_cells.
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP, DMol3 (readers in compmattools/adapters; status per reader in the README formats table)

## generate_structure_grid

`compmattools/tools/structure_grid.py` · python · structure-generation · status: **validated**

Two-atom orthorhombic cells (sites at 0 and 1/2,1/2,1/2) for every pair of the given elements and every combination of a, b, c; groups equivalent structures with StructureMatcher and prints their space groups; writes each structure (or one per group with --unique) as a POSCAR.

- **Run:** `python vasp/structure_grid.py --help   # same script in vasp/, qe/, siesta/`
- **Inputs:** --elements and --a/--b/--c values (Angstrom); defaults Si Si Li and 3, 4 as in the original.
- **Outputs:** <formula>_<spacegroup>_cell<i>.vasp files in --outdir ('/' in a space-group symbol is written as '_').
- **Python packages:** pymatgen
- **External programs:** -
- **Status detail:** Validated by symmetry.
- **Per code:** `vasp/structure_grid.py`, `qe/structure_grid.py`, `siesta/structure_grid.py`, `cp2k/structure_grid.py`, `fhi-aims/structure_grid.py`, `abinit/structure_grid.py`, `castep/structure_grid.py`, `dmol3/structure_grid.py`
- **Not available for:** orca: molecular code: no periodic cell; gaussian: molecular code: no periodic cell
- **Former paths:** `VASPtools/GenerateStructure.py`
- **Validation (validation (nothing fitted)):** Cell count n_a n_b n_c x pairs; cubic equal atoms Im-3m (229), cubic different atoms Pm-3m (221), tetragonal equal atoms I4/mmm (139). Not covered: Nothing beyond the two-atom body-centred cells the tool makes. Tests: `tests/test_analyses.py::test_structure_grid_symmetry_and_count`
- **Known issues:**
  - The cell is always orthogonal; there is no angle option.
- **Changed from the original script:**
  - The original crashed: it passed each StructureMatcher group (a list) to SpacegroupAnalyzer. Fixed by analysing the first structure of each group.
  - The angle loop was removed: the angles were never used, so it wrote 8 identical copies of every structure (now 48 files instead of 384 with the defaults).
  - '/' in space-group symbols (e.g. I4/mmm) is replaced by '_' in file names; it was read as a directory.
  - Elements, lattice constants and output directory are arguments; --unique writes one structure per group.
  - Reads any structure file the library reads (POSCAR/CONTCAR, QE pw.x input/output, SIESTA .XV/.STRUCT_OUT, ORCA and Gaussian output, CIF, xyz). Output written for the chosen code (--out-code).
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP, DMol3 (readers in compmattools/adapters; status per reader in the README formats table)

## mp_structures_ml

`ml/GenerateStructuresMLAnalysis.py` · python · machine-learning · status: **ok**

Fetch every Materials Project entry in a chemical system (default Si-Li-C-O) and write each structure as poscar_<i>.vasp; optionally a table of Materials Project id, formula, space group, lattice constants and crystal system.

- **Run:** `MP_API_KEY=... python ml/GenerateStructuresMLAnalysis.py --elements Si Li C O --outdir structures --table structures.csv`
- **Inputs:** Environment variable MP_API_KEY (your Materials Project key).; --elements: the chemical system.
- **Outputs:** poscar_<i>.vasp in --outdir; with --table, a CSV (lattice constants in Angstrom) and its .provenance.json.
- **Python packages:** pandas, matplotlib, pymatgen, mp-api, matminer
- **External programs:** network access to Materials Project
- **Status detail:** Runs --help. Not run against Materials Project here: it needs a key and network access, and mp-api does not import in the author's conda environment (emmet/pymatgen mismatch).
- **Former paths:** `VASPtools/GenerateStructuresMLAnalysis.py`
- **Known issues:**
  - The Materials Project id is taken from entry.material_id, entry.data['material_id'] or entry.entry_id, whichever exists; which one this mp-api version provides was not checked.
  - The VASPtools README promises JSON or CSV descriptor files; that draft code never ran and was removed (see changes).
- **Changed from the original script:**
  - The API key is read from the environment variable MP_API_KEY only; it is never a file value or an argument (two keys had been committed in the past).
  - Output directory and chemical system are arguments.
  - The unreachable code after sys.exit(-1) (draft phase-diagram and descriptor code with undefined names) was removed; it is in the git history up to commit d4eda9d.
  - The table built in the original but never saved can be written with --table.

## huang_rhys

`compmattools/tools/huang_rhys.py` · python · defects · status: **validated**

Huang-Rhys factor S and effective phonon energy for an optical transition: energy method (four single-point energies), displacement method (Delta Q between relaxed ground and excited states) and mode-resolved method (projection on phonon eigenvectors).

- **Run:** `python vasp/huang_rhys.py --help   # same script in vasp/, qe/, siesta/, orca/, gaussian/`
- **Inputs:** VASP: ground- and excited-state CONTCAR/OUTCAR, optional cross single-point OUTCARs, optional IBRION = 6 phonon OUTCAR. QE: the matching .out files and an optional dynmat output.
- **Outputs:** Summary on stdout; with --plot, configuration-coordinate diagram and spectral function figures.
- **Python packages:** numpy, matplotlib (optional, for --plot), ase (optional; built-in parsers otherwise)
- **External programs:** -
- **Status detail:** Command-line interface; --help works.
- **Per code:** `vasp/huang_rhys.py`, `qe/huang_rhys.py`, `siesta/huang_rhys.py`, `orca/huang_rhys.py`, `gaussian/huang_rhys.py`
- **Not available for:** cp2k: huang_rhys.py reads energies and phonon modes of VASP, QE, SIESTA, ORCA and Gaussian only; S and hw from elsewhere go straight into lineshape.py; fhi-aims: huang_rhys.py reads energies and phonon modes of VASP, QE, SIESTA, ORCA and Gaussian only; S and hw from elsewhere go straight into lineshape.py; abinit: huang_rhys.py reads energies and phonon modes of VASP, QE, SIESTA, ORCA and Gaussian only; S and hw from elsewhere go straight into lineshape.py; castep: huang_rhys.py reads energies and phonon modes of VASP, QE, SIESTA, ORCA and Gaussian only; S and hw from elsewhere go straight into lineshape.py; dmol3: huang_rhys.py reads energies and phonon modes of VASP, QE, SIESTA, ORCA and Gaussian only; S and hw from elsewhere go straight into lineshape.py
- **Former paths:** `VASPtools/Huang-Rhys.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Displaced harmonic oscillator (heteronuclear diatomic): S = w dQ^2/(2 hbar) from the displacement method, the energy method and the single-mode mode-resolved sum agree to 1e-10; hbar w_eff from equal curvatures is exact. Not covered: Formulas and unit conversions only. The VASP and QE parsers have not been run on real outputs; the phonon eigenvector convention of OUTCAR input is assumed (see known issues). The PL line shape is not computed by this tool. Tests: `tests/test_benchmarks.py::test_huang_rhys_displacement_equals_energy_method`, `tests/test_benchmarks.py::test_huang_rhys_mode_resolved_single_mode`, `tests/test_benchmarks.py::test_huang_rhys_omega_from_equal_curvature`
- **Known issues:**
  - Run with no subcommand, or with 'demo', it computes on random synthetic structures (np.random, seed 42). Those numbers are illustrative only and must never be reported as results.
  - The demo docstring says 215 atoms; the code uses N = 64.
  - The header calls the file auto-generated. No benchmark against a system with a known answer is in this repository: validate before production use.
  - To check on a real OUTCAR: read_phonons collects every 'f = ... THz' block in the file. If the OUTCAR prints both the dynamical-matrix eigenvectors and the eigenvectors 'after division by SQRT(mass)', modes would be read twice; and _mode_resolved_HR assumes Cartesian displacement patterns (it mass-weights them). Which block VASP prints and in which convention was not verified here.
- **Changed from the original script:**
  - --json writes ZPL_eV, S_abs_energy_method, S_em_energy_method, hbar_omega_eff_eV, delta_Q_amu05_A, S_displacement_method, S_mode_resolved_total and the mode arrays, with assumptions and provenance (vasp and qe subcommands; not the demo).
  - Figures (--plot) saved in the shared style as <out>_cc and <out>_spectral (.pdf/.png, caveats); the original only showed them. Configuration-coordinate diagram: the emission arrow now goes from the excited-state minimum down by E_em onto the ground-state surface (it ended at the height E_em, which is not an energy on that diagram); ZPL, E_abs, E_em and the relaxation energy are labelled without overlapping the curves. Spectral function: partial S_k sticks on their own axis (they are dimensionless; the density is in 1/eV).
  - Subcommands siesta, orca and gaussian: geometries and energies through compmattools.structures, normal modes from ORCA or Gaussian frequency outputs for the mode-resolved S_k.

## pl_lineshape

`compmattools/tools/pl_lineshape.py` · python · defects · status: **validated**

Photoluminescence (or absorption) line shape of a defect from partial Huang-Rhys factors with the generating function: phonon sideband, zero-phonon line, Debye-Waller factor, relaxation energy, temperature dependence; or from one effective mode.

- **Run:** `python vasp/lineshape.py --hr-json hr.json   # same script in every code folder; input from huang_rhys --json`
- **Inputs:** The JSON summary of huang_rhys (S_modes, hbar_omega_modes_eV, ZPL_eV) from any code, or --S, --hw, --zpl for one effective mode.
- **Outputs:** <out>.pdf/.png (spectrum and spectral function S(hw)), caveats, provenance; with --json, Debye-Waller factor, S, S(T), relaxation energy, ZPL, sideband peak and mean energies.
- **Python packages:** numpy, scipy, matplotlib
- **External programs:** -
- **Status detail:** Validated on closed forms (one-mode replicas at T = 0 and T > 0, moments, two-mode convolution).
- **Per code:** `vasp/lineshape.py`, `qe/lineshape.py`, `siesta/lineshape.py`, `orca/lineshape.py`, `gaussian/lineshape.py`, `cp2k/lineshape.py`, `fhi-aims/lineshape.py`, `abinit/lineshape.py`, `castep/lineshape.py`, `dmol3/lineshape.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** One mode at T = 0: replica weights equal exp(-S) S^n/n! within 1e-3; at 300 K they equal exp(-S(2nb+1)) ((nb+1)/nb)^(n/2) I_n(2S sqrt(nb(nb+1))); first moment E_ZPL - sum S_k hw_k within 1e-4 eV; Debye-Waller factor exp(-sum S_k(2n_k+1)); two modes give the convolution of the one-mode spectra; absorption mirrors emission; the tool reads a huang_rhys summary. Not covered: No measured spectrum and no real defect calculation here (the chain needs Delta-SCF and phonon runs). Tests: `tests/test_lineshape.py`
- **Known issues:**
  - Equal phonon frequencies in ground and excited state (no Duschinsky rotation or frequency change).
  - The mode broadening sigma and the line width gamma are parameters of the plot, not computed.
- **Changed from the original script:**
  - New in 2026-12-13 (stage C): completes the Delta-SCF/ZPL chain after huang_rhys.
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP, DMol3 (readers in compmattools/adapters; status per reader in the README formats table)

## umap_projection

`ml/UMAP.py` · python · machine-learning · status: **ok**

Standardise the first N feature columns of a CSV dataset and plot a 2D UMAP embedding coloured by a discrete class column. Defaults reproduce the original (ALMAP_test.csv, 49 features, classes L, AL1, AL2, AL3 in column HSE).

- **Run:** `python ml/UMAP.py ALMAP_test.csv --drop 'Unnamed: 0' Bilayer --n-features 49 --target HSE --classes L AL1 AL2 AL3`
- **Inputs:** CSV dataset (default ALMAP_test.csv); feature columns first, after the dropped columns.
- **Outputs:** umap.pdf and umap.png (stem set by --out), each with a .provenance.json.
- **Python packages:** pandas, scikit-learn, matplotlib, seaborn, umap-learn
- **External programs:** -
- **Status detail:** Restyled but not rendered here: umap-learn is not installed in either test environment.
- **Former paths:** `VASPtools/UMAP.py`
- **Known issues:**
  - Rows with any missing value are dropped before the embedding.
  - UMAP coordinates have no physical meaning; distances between clusters are not quantitative.
- **Changed from the original script:**
  - dropna(0) replaced by dropna(axis=0) (pandas 2 rejects the positional axis).
  - File, dropped columns, number of features, class column and labels, and seed are arguments.
  - A second scaled array of 50 columns, computed but unused, was removed.
  - The figure is saved (PDF and PNG); the original only showed it.
  - Scatter in the shared style, one colour per class with counts in the legend. Figures use the shared style (compmattools/style.py): --style editorial|modern|both, PDF + PNG, <stem>.caveats.txt and provenance per file.

## variables_correlations

`ml/VariablesCorrelations.py` · python · machine-learning · status: **ok**

For a materials dataset: histogram of bulk modulus, bulk modulus against element 'fractions', random-forest feature importance of those fractions with its test-set MSE and R2, and bulk modulus by space group. Defaults reproduce the original (dataframe.csv, Si C Li O, K_VRH).

- **Run:** `python ml/VariablesCorrelations.py dataframe.csv --elements Si C Li O --target K_VRH --outdir figs`
- **Inputs:** CSV with a formula column ('-'-separated parts), a bulk-modulus column in GPa and a space-group column.
- **Outputs:** BulkModDist, ConcSpaceGroup, ML and Correlations as PDF and PNG in --outdir, each with a .provenance.json; MSE, R2 and the correlation matrix to stdout.
- **Python packages:** pandas, matplotlib, seaborn, scikit-learn
- **External programs:** -
- **Status detail:** Restyled but not rendered here: seaborn is not installed in either test environment.
- **Former paths:** `VASPtools/VariablesCorrelations.py`
- **Known issues:**
  - The 'element fraction' counts substring occurrences in the string form of a list divided by the string length; it is not a stoichiometric fraction (e.g. 'C' also matches inside 'Cl').
  - The forest has no fixed seed by default (as in the original), so the importances vary between runs; use --seed.
- **Changed from the original script:**
  - The first df.corr() on the whole frame (unused, and a ValueError on pandas 2 with text columns) was removed; the correlation of the numeric columns is printed.
  - File, columns, elements and output directory are arguments.
  - MSE and R2, computed but never shown in the original, are printed.
  - Unused imports (adjustText, re, scipy.stats, pymatgen Composition) removed, so those packages are no longer needed.
  - Figures saved as PDF and PNG; the plots are no longer shown by default.
  - Shared style (--style editorial|modern); figures sized for a journal column, caveats with the fraction definition and the forest metrics.

## extract_defect_wfc

`legacy/vasp/extract_defect_wfc.py` · python · defects · status: **ok**

Identify in-gap defect bands for both spin channels from EIGENVAL (between the bulk-like VBM and CBM, found from occupations and exchange splitting) and drive VASPKIT task 511 to export their real-space pseudo-wavefunctions.

- **Run:** `cd <calc dir> && python /path/to/legacy/vasp/extract_defect_wfc.py`
- **Inputs:** EIGENVAL (spin-polarised), WAVECAR and POSCAR in the working directory.
- **Outputs:** <dirname>_band<N>_spin<S>_<orig>.vasp files and vaspkit_511.log.
- **Python packages:** pandas
- **External programs:** vaspkit (on PATH)
- **Superseded by:** [`orbital_cubes`](#orbital-cubes) (kept unchanged in legacy/)
- **Former paths:** `VASPtools/extract_defect_wfc.py`
- **Known issues:**
  - Only k-point 1 is used for band detection and extraction.
  - The VASPKIT task 511 menu sequence (VASPKIT_INPUT_TEMPLATE) is hard-coded and may differ between VASPKIT versions.

## freysoldt_nv

`compmattools/tools/freysoldt.py` · python · defects · status: **validated**

Charge-transition level eps(0/q) of a point defect with the Freysoldt (FNV) finite-size correction, for VASP, QE and SIESTA: pymatgen-analysis-defects on LOCPOT or cube potentials (any code), or doped on VASP directories (the original NV workflow). Reports the electrostatic and alignment terms per axis and an alignment figure.

- **Run:** `python qe/freysoldt.py --bulk-out bulk.out --neutral-out q0.out --charged-out qm1.out --bulk-pot bulk_v.cube --charged-pot qm1_v.cube --potential-unit Ry --charge -1 --dielectric 5.7   # VASP: also --bulk/--neutral/--charged with doped`
- **Inputs:** --bulk, --neutral, --charged: directories with vasprun.xml; the bulk and charged ones also with LOCPOT.; --dielectric: static dielectric constant (required; the original used 5.7 for diamond).
- **Outputs:** freysoldt_correction_NVm.pdf and .png (correction plot) with .provenance.json; with --json, E_corr_Freysoldt_qm1_eV, epsilon_0m_above_VBM_eV, gap_KS_bulk_eV and the energies.
- **Python packages:** numpy, matplotlib, pymatgen, pymatgen-analysis-defects (any code) or doped (VASP engine)
- **External programs:** -
- **Status detail:** Validated on analytic cases, on a QE-vs-VASP comparison of the same defect, and on a 64/216-atom supercell scaling of B_Si^- with real VASP outputs (unrelaxed, PBE).
- **Per code:** `vasp/freysoldt.py`, `qe/freysoldt.py`, `siesta/freysoldt.py`, `cp2k/freysoldt.py`
- **Not available for:** orca: molecular code: no periodic images, so no finite-size correction; gaussian: molecular code: no periodic images, so no finite-size correction; fhi-aims: no electrostatic-potential file of this code checked yet; abinit: no electrostatic-potential file of this code checked yet; castep: no electrostatic-potential file of this code checked yet; dmol3: no electrostatic-potential file of this code checked yet
- **Former paths:** `VASPtools/freysoldt_correction.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** FNV electrostatic term of a point charge in cubic cells (L = 8, 12 A) equals minus pymatgen's Ewald energy within 0.1 % and scales as q^2/eps; a defect potential equal to the model potential gives zero alignment; a constant 0.05 eV offset is recovered as the alignment; cube unit and sign conversion. Real files: B_Si^- in the same 8-atom Si cell, VASP LOCPOT vs QE pp.x cube (plot_num = 11, Ry): electrostatic term equal to 1e-6 eV; with potential sign +1 the QE alignment (0.683 eV) agrees with VASP (0.777 eV), sign -1 gives the opposite sign. So pp.x writes the potential energy of an electron, like LOCPOT. Supercell scaling, B_Si^- in Si (VASP 6.4.3, 8/64/216 atoms, unrelaxed): the electrostatic term scales as 1/L (2e-4); from 64 to 216 atoms eps(0/-) moves 0.101 eV uncorrected and 0.017 eV corrected (0.121 -> 0.104 eV above the VBM). Not covered: No real defect calculation of any code; the energy and VBM readers are those of compmattools.io (checked separately). The doped engine is not tested (doped does not import in either environment). Real-data tests run only with COMPMATTOOLS_VALIDATION_DATA pointing at the PI's validation runs (QE 7.4.1 and VASP 6.4.3 on setonix, SIESTA 5.4.2 on gadi, 2026-12-02); the data are not in the repository. Tests: `tests/test_freysoldt.py`, `tests/test_realdata.py::test_freysoldt_qe_cube_sign_and_units_against_vasp`, `tests/test_realdata.py::test_freysoldt_supercell_scaling_of_boron_in_silicon`
- **Known issues:**
  - A private doped function (_get_species_from_composition_diff) is replaced at run time. This depends on doped's internals and may break with other doped versions.
  - The VBM is the bulk Kohn-Sham VBM; the result inherits the functional's gap error.
  - The doped engine (VASP directories) handles only (0/-); the any-code engine takes --charge.
  - Cube potentials must be the potential energy of an electron in the stated unit. QE pp.x plot_num = 11 in Ry with sign +1 is checked against VASP; the SIESTA potential (VH grid) is not checked.
  - The scaling test uses an unrelaxed shallow acceptor; the neutral hole is delocalised in PBE, so the level itself is not a physical prediction, only the finite-size behaviour is tested.
- **Changed from the original script:**
  - The three directories and the dielectric constant are arguments (were placeholders and a fixed 5.7). The dielectric constant has no default, so a run on another material cannot silently use diamond's value.
  - doped is imported and patched only when the calculation runs, not at import.
  - Figure saved as PDF and PNG (was PNG only).
  - The doped correction plot is drawn under the shared style and saved with caveats (--style editorial|modern).
  - Any-code engine through pymatgen-analysis-defects (installed in the test venv with the PI's approval, 2026-12-01): potentials from VASP LOCPOT or cube files (QE pp.x, SIESTA) with a stated unit and sign, energies from any periodic code, bulk VBM from its eigenvalues, general charge q; alignment figure with the three axes.
  - 2026-12-13: per-code scripts for CP2K (readers in compmattools/adapters; status per reader in the README formats table)

## efnv

`compmattools/tools/efnv.py` · python · defects · status: **validated**

Extended FNV (Kumagai-Oba) finite-size correction of a charged point defect with an anisotropic dielectric tensor, from atomic-site potentials; optional transition level; implemented here (no pydefect/vise needed).

- **Run:** `python vasp/efnv.py --bulk bulk/OUTCAR --defect qm1/OUTCAR --charge -1 --dielectric 14.0`
- **Inputs:** Bulk and charged-defect VASP OUTCARs (site potentials) with their POSCAR/CONTCAR, charge, dielectric constant or tensor; optional neutral OUTCAR and bulk vasprun.xml for eps(0/q).
- **Outputs:** <out>.pdf/.png (site potentials vs distance, model, difference, excluded region), caveats, provenance; with --json, E_lat, alignment, E_corr, sites used, defect position, levels.
- **Python packages:** numpy, scipy, matplotlib, ase
- **External programs:** -
- **Status detail:** Validated on closed forms (anisotropic Ewald identity) and on a real VASP B_Si supercell series.
- **Per code:** `vasp/efnv.py`
- **Not available for:** qe: pw.x does not print atomic-site potentials; use freysoldt.py (planar averages of pp.x cubes); siesta: SIESTA does not print atomic-site potentials; use freysoldt.py (planar averages of cubes); orca: molecular code: no periodic images, so no finite-size correction; gaussian: molecular code: no periodic images, so no finite-size correction; cp2k: atomic-site potentials of this code are not read; use freysoldt.py where available; fhi-aims: atomic-site potentials of this code are not read; use freysoldt.py where available; abinit: atomic-site potentials of this code are not read; use freysoldt.py where available; castep: atomic-site potentials of this code are not read; use freysoldt.py where available; dmol3: atomic-site potentials of this code are not read; use freysoldt.py where available
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Point-charge lattice energy equals pymatgen's Ewald / eps (isotropic, 1e-9) and the transformed-lattice identity for an anisotropic tensor with off-diagonal terms in a non-orthogonal cell (1e-9); potential periodic and its r -> 0 limit gives 2 E_PC/q. Real VASP 6.4.3 B_Si^- (64, 216 atoms): lattice energy equals the FNV electrostatic term; corrected eps(0/-) changes by 1 meV from 64 to 216 atoms (FNV 17 meV, uncorrected 101 meV); eFNV and FNV agree within 2 meV at 216 atoms. Not covered: Relaxed defect geometries and anisotropic real materials not run here. Real-data tests need COMPMATTOOLS_VALIDATION_DATA. Tests: `tests/test_efnv.py`, `tests/test_realdata.py::test_efnv_supercell_scaling_of_boron_in_silicon`
- **Known issues:**
  - Site potentials from VASP only; QE and SIESTA do not print them (use freysoldt.py there).
  - pymatgen-analysis-defects' get_efnv_correction (the installed version) appears to take the bulk and defect site potentials from swapped structures; not run here because it needs pydefect. This tool does not use it.
- **Changed from the original script:**
  - New in 2026-12-13 (stage C).

## charged_defect_2d

`compmattools/tools/charged_defect_2d.py` · python · defects · status: **ok**

Finite-size correction of a charged defect in a slab or 2D material: Gaussian model charge in an anisotropic dielectric profile, periodic energy in Fourier space and isolated energy computed directly (not extrapolated), alignment with the in-plane averaged DFT potential.

- **Run:** `python vasp/defect_2d.py --bulk-pot pristine/LOCPOT --charged-pot qp1/LOCPOT --charge 1 --eps-par 4.5 --eps-perp 2.0 --thickness 3.3`
- **Inputs:** Pristine and charged-defect potentials (VASP LOCPOT or cube with unit and sign), charge, slab dielectric constants (or cell-averaged ones with the effective thickness), thickness, optional defect position and alignment window.
- **Outputs:** <out>.pdf/.png (DFT potential difference, model, difference, slab and alignment window), caveats, provenance; with --json, E_iso, E_per, E_lat, alignment, E_corr, dielectric constants used.
- **Python packages:** numpy, scipy, matplotlib, pymatgen (LOCPOT), ase (cube)
- **External programs:** -
- **Status detail:** Not validated for real 2D defects: the one real test (C_B(+) in hBN, VASP, 3x3/4x4/6x6) failed, the correction increases the size dependence (known_issues). The model energies themselves pass closed-form checks in tests/test_defects2d.py (Gaussian self-energy; Ewald Madelung minus width term to 2e-5 eV; half-space image charge; slab image series; periodic and isolated per-k kernels agree).
- **Per code:** `vasp/defect_2d.py`, `qe/defect_2d.py`, `siesta/defect_2d.py`, `cp2k/defect_2d.py`
- **Not available for:** orca: molecular code: no periodic images, so no finite-size correction; gaussian: molecular code: no periodic images, so no finite-size correction; fhi-aims: no electrostatic-potential file of this code checked yet; abinit: no electrostatic-potential file of this code checked yet; castep: no electrostatic-potential file of this code checked yet; dmol3: no electrostatic-potential file of this code checked yet
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Known issues:**
  - The effective slab thickness is a modelling choice; the out-of-plane constant derived from cell-averaged values is very sensitive to it.
  - For strongly screening slabs E_iso - E_per is not monotonic up to large cells (in-plane screening length): do not extrapolate from small cells; this tool computes E_iso directly.
  - FAILED real validation (2026-12-13): C_B(+) in monolayer hBN, unrelaxed, 3x3/4x4/6x6 with scaled vacuum, eps_inf from DFPT, t = 2.8-4.0 A: eps(+/0) moves 1.886 -> 2.062 eV uncorrected but 1.376 -> 1.788 eV corrected. The model matches the DFT potential in the vacuum (flat alignment) but its periodic energy rises with the cell while the DFT energy of the charged defect falls. Not settled: larger cells, an established 2D code on the same data, relaxed defects with eps_0. Data: CompMatTools-validation/gadi_20261213/hbn/RESULTS.md.
- **Changed from the original script:**
  - New in 2026-12-13 (stage C).
  - 2026-12-13: --eps-cell-c (height of the cell in which cell-averaged constants were computed): they were converted with the height of the analysed cell, wrong when they come from another cell (found on the hBN test).
  - 2026-12-13: per-code scripts for CP2K (readers in compmattools/adapters; status per reader in the README formats table)

## bilayer_info

`compmattools/tools/bilayer_info.py` · python · structure-analysis · status: **validated**

From a relaxed bilayer CONTCAR: vacuum thickness, double-layer thickness, and interlayer distance from k-means (k = 2) clustering of the z coordinates.

- **Run:** `python vasp/bilayer_info.py --help   # same script in vasp/, qe/, siesta/`
- **Inputs:** CONTCAR (default ./CONTCAR) in Direct coordinates.
- **Outputs:** Text on stdout.
- **Python packages:** numpy, pymatgen, scikit-learn
- **External programs:** -
- **Status detail:** Validated on a graphene bilayer.
- **Per code:** `vasp/bilayer_info.py`, `qe/bilayer_info.py`, `siesta/bilayer_info.py`, `cp2k/bilayer_info.py`, `fhi-aims/bilayer_info.py`, `abinit/bilayer_info.py`, `castep/bilayer_info.py`, `dmol3/bilayer_info.py`
- **Not available for:** orca: molecular code: no periodic cell; gaussian: molecular code: no periodic cell
- **Former paths:** `VASPtools/get_bilayer_info.py`
- **Validation (validation (nothing fitted)):** AB graphene bilayer, layers 3.35 A apart in a 25 A cell: interlayer 3.35, thickness 3.35, vacuum 21.65 A. Not covered: Bilayers of thick layers (the interlayer distance is between cluster centres, as documented). The test runs only where scikit-learn is installed (extra [ml]; not in CI). Tests: `tests/test_analyses.py::test_bilayer_info_graphene_ab`
- **Known issues:**
  - The interlayer distance is the separation of the two cluster centres (mean z of each layer), not the closest approach between layers.
  - Uses the z component of c (c along z).
- **Changed from the original script:**
  - File name and wrap threshold are arguments.
  - Reads any structure file the library reads (POSCAR/CONTCAR, QE pw.x input/output, SIESTA .XV/.STRUCT_OUT, ORCA and Gaussian output, CIF, xyz).
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP, DMol3 (readers in compmattools/adapters; status per reader in the README formats table)

## level_scheme_template

`templates/level_scheme_template.py` · python · plotting-template · status: **ok**

Vector-PDF Kohn-Sham level-scheme template: VB/CB continua as gradients, one column per spin channel, level bars with occupation arrows, optional excitation arrow and dimension bracket, panels in a grid. Drawn entirely from a Python dictionary.

- **Run:** `python templates/level_scheme_template.py --spec levels.json --out fig_levels   # or: import and call scheme_grid(specs)`
- **Inputs:** Without --spec: the built-in EXAMPLE (illustrative). With --spec: a JSON file of panels in the dictionary format of the module docstring.
- **Outputs:** <stem>.pdf and <stem>.png with .provenance.json (default level_scheme_example).
- **Python packages:** numpy, matplotlib
- **External programs:** -
- **Status detail:** Runs with the EXAMPLE and with a small JSON spec (layout check).
- **Former paths:** `VASPtools/level_scheme_template.py`
- **Known issues:**
  - The EXAMPLE energies only illustrate the layout. Do not cite them as results.
  - matplotlib.use('Agg') runs at import, so importing the module switches the caller's backend.
  - In the key strip the spin-down electron is drawn with an upward arrow.
  - Keeps its own paper style (it reproduces published figures); it does not follow --style.
- **Changed from the original script:**
  - --spec reads the figure description from JSON, so no source edit is needed; --out sets the file name.

## phonopy_thermal_compare

`compmattools/tools/thermal_properties.py` · python · phonons · status: **validated**

Compare Phonopy thermal properties (free energy, entropy, heat capacity, energy versus temperature) of several phases in one 2x2 figure; optionally report the values at chosen temperatures.

- **Run:** `python vasp/thermochemistry.py --help   # same script in vasp/, qe/, siesta/, orca/, gaussian/`
- **Inputs:** One directory per phase, each with thermal_properties.yaml from phonopy -t.; --labels: one label per directory.
- **Outputs:** phonopy_thermal_properties.pdf and .png (stem set by --out), each with a .provenance.json; with --json, F_kJ_mol, S_J_K_mol, Cv_J_K_mol, E_kJ_mol per phase at each --at-T temperature on the phonopy grid.
- **Python packages:** numpy, matplotlib, pyyaml
- **External programs:** -
- **Status detail:** Validated on an Einstein solid (phonopy) and cross-code molecular thermochemistry.
- **Per code:** `vasp/thermochemistry.py`, `qe/thermochemistry.py`, `siesta/thermochemistry.py`, `orca/thermochemistry.py`, `gaussian/thermochemistry.py`, `cp2k/thermochemistry.py`, `fhi-aims/thermochemistry.py`, `abinit/thermochemistry.py`, `castep/thermochemistry.py`
- **Not available for:** dmol3: phonopy has no DMol3 interface, and DMol3's own thermochemistry (.outmol) is not parsed
- **Former paths:** `VASPtools/multiple_phonopy.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Einstein solid through phonopy (one atom, on-site force constants): Cv, S, F, E at 300 K equal the closed form to 1e-4; a temperature off the grid is reported as null. Molecular mode: Gaussian vs ORCA thermochemistry. Not covered: The phonopy test runs only where phonopy is installed (not in CI). Tests: `tests/test_analyses.py::test_phonopy_thermal_properties_of_an_einstein_solid`, `tests/test_crosscode.py::test_thermochemistry_gaussian_vs_orca`
- **Known issues:**
  - Quantities are as stored in thermal_properties.yaml (kJ/mol, J/K/mol per mole of the phonopy unit cell); cells of different size are not normalised to a common formula unit.
  - A temperature not on the phonopy grid is reported as null, not interpolated.
- **Changed from the original script:**
  - Phase directories and labels are arguments (were five fixed project folders).
  - Any number of phases; colours and line styles cycle.
  - Default output stem is phonopy_thermal_properties (was phonopy_style_thermal_properties_5phases).
  - A missing or unreadable file is reported in the JSON summary, as well as printed.
  - 2x2 panel in the shared style with panel labels (a)-(d) and one dash pattern per phase. Figures use the shared style (compmattools/style.py): --style editorial|modern|both, PDF + PNG, <stem>.caveats.txt and provenance per file.
  - Molecular mode: ORCA or Gaussian frequency outputs give the program's thermochemistry (ZPE, H - E_el, TS, G - E_el) as a table, JSON and bar chart.
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP (readers in compmattools/adapters; status per reader in the README formats table)

## pdos_states_overlap

`legacy/vasp/pDOS-StatesOverlap.py` · python · electronic-structure · status: **ok**

For every directory below ROOT with a 'dos' sub-folder: plot per-atom element-resolved and element/orbital-resolved pDOS, and compute the overlap integral of every pair of element-orbital pDOS, integral rho1(E) rho2(E) dE between EMIN and EMAX around E_F (Simpson rule).

- **Run:** `python legacy/vasp/pDOS-StatesOverlap.py ROOT --emin -6 --emax 6`
- **Inputs:** ROOT directory (default .) containing sub-folders named 'dos' (configurable) with vasprun.xml.
- **Outputs:** Per dos directory: Element_spd_dos_normalized.pdf/.png, Element_dos_normalized.pdf/.png (with caveats), overlaps.csv, each with a .provenance.json.
- **Python packages:** matplotlib, pymatgen, scipy
- **External programs:** -
- **Status detail:** Runs --help in both test environments; not run on real outputs in this repository.
- **Superseded by:** [`dos_plot`](#dos-plot) (kept unchanged in legacy/)
- **Former paths:** `VASPtools/pDOS-StatesOverlap.py`
- **Known issues:**
  - The overlap uses only the first spin channel of each DOS; for spin-polarised runs the second channel is ignored.
  - The overlap is not normalised, so its value depends on the pDOS magnitude and units (states/eV squared times eV).
  - An error in one directory is printed and the crawl continues; check the log.
- **Changed from the original script:**
  - scipy.integrate.simps replaced by simpson (simps was removed in SciPy 1.14). For an even number of samples SciPy >= 1.11 uses a different end correction, so overlaps can differ slightly from runs with older SciPy.
  - Root directory, sub-folder name and energy window are arguments; the unused placeholder vasprun.xml read was removed.
  - File names fixed: the original wrote the element/orbital plot as Element_dos_normalized.png and then overwrote Element_spd_dos_normalized.png with the element plot, so the names were swapped.
  - Works with pymatgen plotters that return either pyplot or an Axes.
  - Per-atom pDOS figures drawn by compmattools.plotting in the shared style (--style editorial|modern), PDF and PNG with caveats; files without projected DOS are reported.

## pdos_element

`legacy/vasp/pDOS.py` · python · electronic-structure · status: **ok**

Total and element-projected DOS for one calculation with pymatgen's DosPlotter (Gaussian smearing 0.05 eV, window -10 to 10 eV around E_F).

- **Run:** `python legacy/vasp/pDOS.py vasprun.xml --emin -10 --emax 10 --sigma 0.05`
- **Inputs:** vasprun.xml (default ./vasprun.xml), LORBIT = 11.
- **Outputs:** <dirname>_pdos.pdf and .png (stem set by --out).
- **Python packages:** numpy, matplotlib, pymatgen
- **External programs:** -
- **Status detail:** Run on ASE's vasprun_dfpt.xml (total DOS only: that file has no projections); projection layout checked on test curves.
- **Superseded by:** [`dos_plot`](#dos-plot) (kept unchanged in legacy/)
- **Former paths:** `VASPtools/pDOS.py`
- **Changed from the original script:**
  - Energy window, smearing, stacking, title and output name are arguments.
  - Works with pymatgen plotters that return either pyplot or an Axes.
  - Figures are saved as PDF and PNG with a .provenance.json each; --no-plot skips them and --show opens a window.
  - Drawn by compmattools.plotting from the vasprun.xml densities with an extra Gaussian smearing (--sigma, default 0.05 eV), replacing pymatgen's DosPlotter; total DOS shaded, element projections as lines, spin down mirrored. Figures use the shared style (compmattools/style.py): --style editorial|modern|both, PDF + PNG, <stem>.caveats.txt and provenance per file.

## pdos_collect_plot

`legacy/vasp/pDOS_collect_plot.py` · python · electronic-structure · status: **ok**

For every sub-directory of ROOT with a vasprun.xml: element-projected DOS between EMIN and EMAX around E_F, divided by the largest element-projected density in that window (over all elements).

- **Run:** `python legacy/vasp/pDOS_collect_plot.py ROOT --emin -5 --emax 5`
- **Inputs:** ROOT (default .) whose sub-directories hold vasprun.xml.
- **Outputs:** normalized_pdos_<subdir>.pdf/.png in ROOT, with caveats and provenance.
- **Python packages:** matplotlib, pymatgen
- **External programs:** -
- **Status detail:** Not run on a vasprun.xml with projected DOS here (none available locally).
- **Superseded by:** [`dos_plot`](#dos-plot) (kept unchanged in legacy/)
- **Former paths:** `VASPtools/pDOS_collect_plot.py`
- **Changed from the original script:**
  - max_density is the maximum over all elements, as the comment in the code says; the original kept only the last element's maximum, so curves could exceed the y-limit of 1.
  - Energy window and root directory are arguments; the y-limit is 0-1.05 and the x label reads E - E_F (eV).
  - Shared style; figures saved as PDF and PNG with caveats (were PNG only). Files without projected DOS are reported and skipped.

## plot_bandstructure

`legacy/vasp/plot_bs.py` · python · electronic-structure · status: **ok**

Band structure of one calculation with pymatgen's BSPlotter, thicker lines, window -4 to 8 eV.

- **Run:** `python legacy/vasp/plot_bs.py vasprun.xml --kpoints KPOINTS --ylim -4 8 --style both`
- **Inputs:** Line-mode vasprun.xml and KPOINTS (defaults ./vasprun.xml, ./KPOINTS).
- **Outputs:** band_structure.pdf and .png (stem set by --out); band gap on stdout.
- **Python packages:** matplotlib, pymatgen
- **External programs:** -
- **Status detail:** Layout checked on analytic bands; not run on a real line-mode vasprun.xml here.
- **Superseded by:** [`band_structure`](#band-structure) (kept unchanged in legacy/)
- **Former paths:** `VASPtools/plot_bs.py`
- **Changed from the original script:**
  - Files, energy window, line width and output name are arguments.
  - Works with pymatgen plotters that return either pyplot or an Axes (the original needed the Axes version).
  - Figures are saved as PDF and PNG with a .provenance.json each; --no-plot skips them and --show opens a window.
  - Drawn by compmattools.plotting (no pymatgen BSPlotter): energies relative to the VBM when gapped (else E_F), gap shaded and labelled with its value and type, VBM/CBM marked. Figures use the shared style (compmattools/style.py): --style editorial|modern|both, PDF + PNG, <stem>.caveats.txt and provenance per file.

## plot_defect_levels

`legacy/vasp/plot_defect_levels.py` · python · defects · status: **ok**

Kohn-Sham eigenvalues per spin channel at k-point 1, referenced to an automatically detected bulk-like VBM, with occupation-aware styling to show in-gap defect states. The band window runs from VBM-1 to the highest LUMO + 1.

- **Run:** `python legacy/vasp/plot_defect_levels.py EIGENVAL --name NV --style both`
- **Inputs:** EIGENVAL (spin-polarised) in the working directory; OUTCAR optional (E-fermi printed only).
- **Outputs:** <name>_shifted.pdf/.png with caveats and provenance (was <name>_shifted.png).
- **Python packages:** numpy, pandas, matplotlib
- **External programs:** -
- **Status detail:** Layout checked on a hand-typed single-k-point EIGENVAL in the VASP layout; not run on a real defect calculation here.
- **Superseded by:** [`energy_levels`](#energy-levels) (kept unchanged in legacy/)
- **Former paths:** `VASPtools/plot_defect_levels.py`
- **Known issues:**
  - The VBM reference is the spin-down eigenvalue of the detected VBM band at k-point 1.
- **Changed from the original script:**
  - Command-line interface added (file names, k-point, band window, name, --style); the plot is the shared level diagram referenced to the detected bulk-like VBM. Figures use the shared style (compmattools/style.py): --style editorial|modern|both, PDF + PNG, <stem>.caveats.txt and provenance per file.
  - EIGENVAL files with several k-points are parsed (the blank line between k-point blocks is skipped); the original failed at the second k-point.

## plot_energy_levels

`legacy/vasp/plot_energy_levels.py` · python · electronic-structure · status: **ok**

Kohn-Sham eigenvalues per spin channel from EIGENVAL, referenced to a Fermi energy, with the value annotated on each level. Earlier, simpler version of plot_defect_levels.py.

- **Run:** `python legacy/vasp/plot_energy_levels.py EIGENVAL --outcar OUTCAR [--efermi -1.46] [--bands 1021 1025]`
- **Inputs:** Spin-polarised EIGENVAL (default ./EIGENVAL); OUTCAR for E-fermi unless --efermi is given.
- **Outputs:** <name>_vbm.pdf and .png (name defaults to the directory name).
- **Python packages:** numpy, pandas, matplotlib
- **External programs:** -
- **Status detail:** Runs on a code-generated two-k-point EIGENVAL. Prefer plot_defect_levels.py for defect levels.
- **Superseded by:** [`energy_levels`](#energy-levels) (kept unchanged in legacy/)
- **Former paths:** `VASPtools/plot_energy_levels.py`
- **Known issues:**
  - find_homo_lumo assumes a closed shell (HOMO = NELECT/2) and the spin-up channel only.
  - NELECT is read as an integer from line 6 of EIGENVAL; a fractional NELECT (charged cells) fails.
- **Changed from the original script:**
  - The energy reference is E-fermi from OUTCAR by default. The original read it and then overwrote it with -1.46 eV, a value for one calculation; --efermi -1.46 reproduces that.
  - The band window is an argument; the default is HOMO-2 to LUMO+2 (was fixed at 1021-1025).
  - EIGENVAL files with more than one k-point are parsed: the blank line between k-point blocks is skipped (the original failed at the second k-point).
  - Figures are saved as PDF and PNG with a .provenance.json each; --no-plot skips them and --show opens a window.
  - Drawn as a level diagram by compmattools.plotting (spin up and down side by side, thick bars occupied, degenerate levels side by side) at one k-point (--kpoint); the original scattered all k-points on band-number axes. Figures use the shared style (compmattools/style.py): --style editorial|modern|both, PDF + PNG, <stem>.caveats.txt and provenance per file.

## plot_pdos_template

`templates/plot_pdos_template.py` · python · plotting-template · status: **ok**

Publication pDOS for one or several systems: built-in vasprun.xml/DOSCAR parser, user-defined element/orbital groups, spin-mirrored panels, magnification shown in the legend, antiferromagnetic sublattices from OUTCAR moments, and band centre over an explicit, always-reported energy window.

- **Run:** `python templates/plot_pdos_template.py scf_dir --group "Cu 3d=Cu:d" --group "O 2p=O:p" --centre "Cu 3d" --centre-window -8 4 --out fig_pdos`
- **Inputs:** One or more calculation directories with vasprun.xml (LORBIT = 11), or DOSCAR + POSCAR; OUTCAR optional.
- **Outputs:** <out>.pdf and <out>.png; band centres on stdout and in the annotation; curves as CSV with --csv.
- **Python packages:** numpy, matplotlib
- **External programs:** -
- **Status detail:** Command-line interface; --help works. pymatgen is used if present but not required.
- **Former paths:** `VASPtools/plot_pdos_template.py`
- **Known issues:**
  - Help texts of the options are in Italian.

## bond_angle_histograms

`compmattools/tools/bond_histograms.py` · python · structure-analysis · status: **validated**

Gaussian-broadened histograms of interatomic distances per element pair (bond-length histograms, not a normalised g(r)) and, optionally, of ligand-centre-ligand bond angles, from a POSCAR/CONTCAR.

- **Run:** `python vasp/bond_histograms.py --help   # same script in vasp/, qe/, siesta/, orca/, gaussian/`
- **Inputs:** Structure file readable by pymatgen (default CONTCAR.txt, as in the original).
- **Outputs:** anaDistances.dat and anaDistances.pdf/.png; with --angles, anaAngles.dat and anaAngles.pdf/.png; a .provenance.json for each.
- **Python packages:** numpy, scipy, matplotlib, pymatgen
- **External programs:** -
- **Status detail:** Runs. Checked on cubic diamond (3x3x3, a = 3.567 A): the first-shell C-C histogram integrates to 432 pairs (216 x 4 / 2) and the C-C-C angle peaks at 109.45 degrees.
- **Per code:** `vasp/bond_histograms.py`, `qe/bond_histograms.py`, `siesta/bond_histograms.py`, `orca/bond_histograms.py`, `gaussian/bond_histograms.py`, `cp2k/bond_histograms.py`, `fhi-aims/bond_histograms.py`, `abinit/bond_histograms.py`, `castep/bond_histograms.py`, `dmol3/bond_histograms.py`
- **Former paths:** `VASPtools/radial_distr_funct.py`
- **Validation (validation (nothing fitted)):** Simple cubic and diamond: first-shell pair counts N z / 2 and peak positions at the nearest-neighbour distance; diamond C-C-C angle arccos(-1/3) with 6 angles per atom. Not covered: Perfect crystals only. Tests: `tests/test_benchmarks.py::test_bond_histogram_first_shell`, `tests/test_benchmarks.py::test_bond_angle_tetrahedral`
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
  - Shared style; axes in Angstrom and degrees with the histogram units stated (pairs per Angstrom, angles per degree). Figures use the shared style (compmattools/style.py): --style editorial|modern|both, PDF + PNG, <stem>.caveats.txt and provenance per file.
  - Reads any structure file the library reads (POSCAR/CONTCAR, QE pw.x input/output, SIESTA .XV/.STRUCT_OUT, ORCA and Gaussian output, CIF, xyz).
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP, DMol3 (readers in compmattools/adapters; status per reader in the README formats table)

## electronic_gap

`compmattools/tools/electronic_gap.py` · python · electronic-structure · status: **validated**

Band gap (periodic codes) or HOMO-LUMO gap (molecular codes) from any supported output, per spin and overall, with the smallest direct gap on the sampled k-points. One call can mix files from different codes.

- **Run:** `python vasp/gap.py --help   # same script in vasp/, qe/, siesta/, orca/, gaussian/`
- **Inputs:** VASP vasprun.xml, OUTCAR or EIGENVAL; QE pw.x output; SIESTA <label>.EIG (+ <label>.KP); ORCA output; Gaussian 16 log. Code detected from the file or set with --code.
- **Outputs:** Gaps to stdout; with --json, per file: gap_eV, HOMO_or_VBM_eV, LUMO_or_CBM_eV, E_F_eV, per-spin values and direct gaps.
- **Python packages:** numpy, pymatgen, ase
- **External programs:** -
- **Status detail:** Run on real outputs of every code: VASP (ASE and pymatgen test files; gaps equal pymatgen's), QE (pymatgen Si.pwscf.out), SIESTA (ASE siesta.EIG), ORCA 6.0 and Gaussian 16 (cclib dvb outputs; occupied counts equal the electron counts printed by the programs).
- **Per code:** `vasp/gap.py`, `qe/gap.py`, `siesta/gap.py`, `orca/gap.py`, `gaussian/gap.py`, `cp2k/gap.py`, `fhi-aims/gap.py`, `abinit/gap.py`, `castep/gap.py`, `dmol3/gap.py`
- **Former paths:** `multicode/electronic_gap.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Band edges and direct/indirect gaps of an analytic two-band model; on ASE's real VASP test file the gap equals pymatgen's independent get_band_gap. ORCA and Gaussian occupied-orbital counts equal the electron counts the programs print; QE k-points, weights and E_F as printed; VASP line-mode and spin-polarised gaps equal pymatgen's. Real files: SIESTA .EIG edges equal the .bands VBM and E_F. Not covered: Molecular gaps are orbital gaps of the method in the file; no comparison with experiment. QE metals and SIESTA files with .KP weights not tested. Real-data tests run only with COMPMATTOOLS_VALIDATION_DATA pointing at the PI's validation runs (QE 7.4.1 and VASP 6.4.3 on setonix, SIESTA 5.4.2 on gadi, 2026-12-02); the data are not in the repository. Tests: `tests/test_benchmarks.py::test_band_gap_from_two_band_model`, `tests/test_benchmarks.py::test_electronic_gap_cli_json`, `tests/test_io.py`, `tests/test_fixtures.py`, `tests/test_realdata.py::test_siesta_bands_and_eig_agree`
- **Known issues:**
  - Gap on the k-points in the file only.
  - QE pw.x output prints no occupations by default: occupied = E <= E_F. A run with only occupied bands (nbnd = NELEC/2, as in the Si test file) has no gap to report; the tool says so.
- **Changed from the original script:**
  - --recursive DIR collects every output of --code below DIR and --csv writes one row per file (the role of the legacy BandGap_collect_save.py, now for all codes).
  - 2026-12-02 (real outputs of QE, SIESTA and VASP): the QE reader handles calculation = 'bands' outputs (no Fermi level printed): the lowest N_el/2 bands are occupied, for spin-unpolarised runs with an even electron count; otherwise it stops with a message.
  - 2026-12-13 (adapter registry): reads every code with an eigenvalue adapter (FHI-aims, GPAW, cclib codes) and prints the reader's warnings under each result (e.g. an FHI-aims output that prints only the first k-point, where the gap is that of k-point 1: 1.13 instead of the printed 0.89 eV in ASE's Si relax.out).
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP, DMol3 (readers in compmattools/adapters; status per reader in the README formats table)

## dos_plot

`compmattools/tools/dos_plot.py` · python · electronic-structure · status: **validated**

Density of states for any supported code: total DOS from the eigenvalues (Gaussian broadening, k-point weights), with projected DOS where the code writes it (VASP vasprun.xml, QE projwfc.x files, SIESTA .PDOS). Gap shaded and labelled. For ORCA and Gaussian, the broadened orbital spectrum.

- **Run:** `python vasp/dos.py --help   # same script in vasp/, qe/, siesta/, orca/, gaussian/`
- **Inputs:** Eigenvalue file (as for electronic_gap).; Optional --pdos: vasprun.xml, a directory of QE *.pdos_atm#* files, or <label>.PDOS.
- **Outputs:** <out>.pdf/.png (both styles with --style both), <out>.caveats.txt, provenance; with --json, the reference, sigma and band edges.
- **Python packages:** numpy, matplotlib, pymatgen, ase
- **External programs:** -
- **Status detail:** Validated on closed-form densities of states.
- **Per code:** `vasp/dos.py`, `qe/dos.py`, `siesta/dos.py`, `orca/dos.py`, `gaussian/dos.py`, `cp2k/dos.py`, `fhi-aims/dos.py`, `abinit/dos.py`, `castep/dos.py`, `dmol3/dos.py`
- **Former paths:** `multicode/dos_plot.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** 1D band -2t cos(ka): broadened DOS at E = 0 equals 1/(2 pi t) within 1e-3; automatic reference = VBM and gap 2 delta for the gapped chain; overlap integral of two Gaussian projections (QE projwfc layout) equals the closed form to 1e-6. Real files: projected DOS integrated to E_F (x 2 spins) equals the QE Loewdin charges, the SIESTA Mulliken populations and the VASP 'total charge' table; vasprun.xml projections equal the DOSCAR columns. Not covered: Real projected-DOS files (VASP LORBIT, QE projwfc, SIESTA .PDOS) are not in the fixtures. Real-data tests run only with COMPMATTOOLS_VALIDATION_DATA pointing at the PI's validation runs (QE 7.4.1 and VASP 6.4.3 on setonix, SIESTA 5.4.2 on gadi, 2026-12-02); the data are not in the repository. Tests: `tests/test_analyses.py::test_dos_one_dimensional_chain_van_hove_free_value`, `tests/test_analyses.py::test_dos_overlap_integral_of_two_gaussian_projections`, `tests/test_realdata.py::test_qe_projected_dos_integrates_to_the_loewdin_charges`, `tests/test_realdata.py::test_siesta_pdos_integrates_to_the_mulliken_populations`, `tests/test_realdata.py::test_vasp_unpolarised_pdos_is_per_spin_and_matches_the_outcar_charges`, `tests/test_realdata.py::test_vasp_lorbit_element_pdos_equals_doscar_columns`
- **Known issues:**
  - The total DOS is Gaussian-broadened, not tetrahedron-integrated; peak heights depend on sigma and the k-mesh.
  - Projected DOS is drawn as written by the code, with that code's own smearing.
  - Projected DOS is in states/eV per spin for every code (QE and VASP unpolarised files are divided by 2).
- **Changed from the original script:**
  - --molecular-pdos: element-projected DOS for ORCA (Loewdin populations per MO) and Gaussian (SCPA from MO coefficients); --overlap: overlap integrals of every pair of projections per spin (the role of the legacy pDOS-StatesOverlap.py, now for all codes and both spins).
  - 2026-12-02 (real outputs of QE, SIESTA and VASP): bug fix: projected DOS units. QE projwfc.x and VASP count both spins in spin-unpolarised runs, SIESTA does not, and the library's total DOS is per spin: QE and VASP projections were drawn at twice the scale of the total. All readers now return states/eV per spin (QE and VASP unpolarised data divided by 2).
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP, DMol3 (readers in compmattools/adapters; status per reader in the README formats table)

## band_structure

`compmattools/tools/band_structure.py` · python · electronic-structure · status: **validated**

Band structure along a k-path for VASP, QE or SIESTA, with the gap shaded, VBM/CBM marked and the gap value and type (direct/indirect) printed; optional DOS side panel from any eigenvalue file on the same reference.

- **Run:** `python vasp/bands.py --help   # same script in vasp/, qe/, siesta/`
- **Inputs:** VASP line-mode vasprun.xml (+ KPOINTS for labels); QE pw.x 'bands' output (labels via --labels/--label-index); SIESTA <label>.bands (BandLines).; Optional --dos: eigenvalue file of the same system.
- **Outputs:** <out>.pdf/.png, caveats, provenance; with --json, reference, gap_eV, gap_kind, VBM/CBM energies and path ticks.
- **Python packages:** numpy, matplotlib, pymatgen, ase
- **External programs:** -
- **Status detail:** Validated on a closed-form chain (SIESTA format) and a real VASP band structure.
- **Per code:** `vasp/bands.py`, `qe/bands.py`, `siesta/bands.py`, `abinit/bands.py`, `castep/bands.py`
- **Not available for:** orca: molecular code: no k-points, so no band structure; use levels.py; gaussian: molecular code: no k-points, so no band structure; use levels.py; cp2k: k-point band-structure runs of CP2K are not parsed yet; fhi-aims: the band*.out files of FHI-aims are not parsed yet; dmol3: DMol3 band-structure files are not parsed yet
- **Former paths:** `multicode/band_structure.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Two-band ionic chain E = +-sqrt(delta^2 + 4t^2 cos^2(ka/2)) as a SIESTA .bands file: gap 2 delta, direct, VBM/CBM at +-delta, reference VBM, path labels. Real VASP Si band structure (pymatgen fixture): gap equals pymatgen's. Real files: QE Si bands run: gap, VBM at Gamma (= the scf highest occupied level) and CBM on Gamma-X equal an independent parse of the eigenvalues; SIESTA .bands and .EIG give the same E_F and VBM. Not covered: QE band paths are not checked on a real band-structure run (only an SCF output exists here). Real-data tests run only with COMPMATTOOLS_VALIDATION_DATA pointing at the PI's validation runs (QE 7.4.1 and VASP 6.4.3 on setonix, SIESTA 5.4.2 on gadi, 2026-12-02); the data are not in the repository. Tests: `tests/test_analyses.py::test_band_structure_ionic_chain_gap_and_edges`, `tests/test_fixtures.py`, `tests/test_realdata.py::test_qe_bands_run_gap_and_edges`, `tests/test_realdata.py::test_siesta_bands_and_eig_agree`
- **Known issues:**
  - ORCA and Gaussian have no band structure (molecular codes).
  - QE pw.x output does not name high-symmetry points; give them with --labels and --label-index.
  - The SIESTA .bands path coordinate is kept in the units SIESTA writes; the axis says so.
  - A QE pw.x output without 'Band Structure Calculation' is probably an SCF mesh; the tool prints a warning and puts it in the caveats.
- **Changed from the original script:**
  - --overlay: several band files of the same path, each aligned at its own VBM, with gaps in the legend (the role of the legacy BandStructuresPlotOverlap.py, now for VASP, QE and SIESTA).
  - 2026-12-02 (real outputs of QE, SIESTA and VASP): bug fixes. (1) With --no-plot the JSON had no gap, VBM or CBM (they were computed only while drawing); now plotting.band_info computes them without a figure. (2) The QE reader failed on calculation = 'bands' outputs, which print no Fermi level; the lowest N_el/2 bands are now taken as occupied (spin-unpolarised insulator, stated in the caveats). (3) The gap label is placed away from the VBM and CBM markers.
  - 2026-12-13: per-code scripts for ABINIT, CASTEP (readers in compmattools/adapters; status per reader in the README formats table)

## energy_levels

`compmattools/tools/energy_levels.py` · python · electronic-structure · status: **validated**

Kohn-Sham / molecular-orbital level diagram near the gap at one k-point, per spin, for any supported code: thick bars occupied, thin bars empty, degenerate levels side by side (xN), energies relative to the HOMO, E_F or a given value.

- **Run:** `python vasp/levels.py --help   # same script in vasp/, qe/, siesta/, orca/, gaussian/`
- **Inputs:** Eigenvalue file (as for electronic_gap).
- **Outputs:** <out>.pdf/.png, caveats, provenance; with --json, the levels and degenerate groups with occupations.
- **Python packages:** numpy, matplotlib, pymatgen, ase
- **External programs:** -
- **Status detail:** Validated on Hueckel benzene and a model defect.
- **Per code:** `vasp/levels.py`, `qe/levels.py`, `siesta/levels.py`, `orca/levels.py`, `gaussian/levels.py`, `cp2k/levels.py`, `fhi-aims/levels.py`, `abinit/levels.py`, `castep/levels.py`, `dmol3/levels.py`
- **Former paths:** `multicode/energy_levels.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Hueckel benzene: groups at -|b|, 0, 2|b|, 3|b| from the HOMO with degeneracies 1, 2, 2, 1 and gap 2|b|; model spin-polarised defect: --reference bulk-VBM returns the host VBM and the in-gap e and a1 groups. Not covered: Synthetic eigenvalues only (VASP EIGENVAL layout); real-file reading is tested in test_fixtures. Tests: `tests/test_analyses.py::test_energy_levels_huckel_benzene_degeneracies`, `tests/test_analyses.py::test_energy_levels_bulk_vbm_reference_on_a_model_defect`
- **Known issues:**
  - Levels within 0.01 eV are grouped as degenerate.
  - Periodic codes: grey regions mark energies beyond the levels drawn, not computed band edges.
  - Levels more than |--emin| (default 30 eV) below the reference are not shown.
- **Changed from the original script:**
  - --reference bulk-VBM: levels relative to the bulk-like VBM of a spin-polarised defect supercell (the role of the legacy plot_defect_levels.py, now for VASP, QE and SIESTA). The criterion pairs bands by index across spins, so it suits non-magnetic hosts.
  - 2026-12-13 (adapter registry): --emin (default -30 eV below the reference) leaves out core states, so all-electron codes (FHI-aims; ORCA/Gaussian cores) do not take the place of valence levels; the cut is stated in the caveats. Reads every code with an eigenvalue adapter (compmattools formats), including FHI-aims, GPAW and the cclib codes.
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, ABINIT, CASTEP, DMol3 (readers in compmattools/adapters; status per reader in the README formats table)

## vibrational_spectrum

`compmattools/tools/vibrational_spectrum.py` · python · spectroscopy · status: **validated**

IR (and Raman, when the code prints it) spectrum: Lorentzian-broadened sticks, strongest peaks labelled, intensities in each code's own units. VASP: IR intensities computed from the Born charges and dynamical-matrix eigenvectors in vasprun.xml.

- **Run:** `python vasp/vibrations.py --help   # same script in vasp/, qe/, orca/, gaussian/`
- **Inputs:** ORCA output with IR/RAMAN SPECTRUM; Gaussian 16 freq log; QE dynmat.x output; VASP vasprun.xml of an IBRION = 7/8 run with LEPSILON.
- **Outputs:** <out>.pdf/.png, caveats, provenance; with --json, the mode table and imaginary modes.
- **Python packages:** numpy, matplotlib
- **External programs:** -
- **Status detail:** Validated on a real Gaussian 16 output and the broadening area.
- **Per code:** `vasp/vibrations.py`, `qe/vibrations.py`, `orca/vibrations.py`, `gaussian/vibrations.py`
- **Not available for:** siesta: SIESTA's vibra writes frequencies and modes but no IR intensities; no reader here; cp2k: no vibrational (frequency and IR) reader for this code yet; fhi-aims: no vibrational (frequency and IR) reader for this code yet; abinit: no vibrational (frequency and IR) reader for this code yet; castep: no vibrational (frequency and IR) reader for this code yet; dmol3: no vibrational (frequency and IR) reader for this code yet
- **Former paths:** `multicode/vibrational_spectrum.py`
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Real Gaussian 16 divinylbenzene output: 3N-6 = 54 real modes, frequencies and IR intensities equal to the file's 'Frequencies --' and 'IR Inten' lines; Lorentzian broadening conserves the area. Real files: c-BN at Gamma: QE dynmat.x and VASP 6.4.3 IR intensities equal (Z*)^2/mu from the printed Born charges and masses; VASP frequencies equal the OUTCAR to 1e-5; VASP and QE agree on the TO frequency (0.8 %), eps_inf (1.9 %) and Z* (0.3 %). Not covered: QE dynmat and VASP Born-charge IR are not checked on real files here. Real-data tests run only with COMPMATTOOLS_VALIDATION_DATA pointing at the PI's validation runs (QE 7.4.1 and VASP 6.4.3 on setonix, SIESTA 5.4.2 on gadi, 2026-12-02); the data are not in the repository. Tests: `tests/test_analyses.py::test_vibrational_spectrum_modes_match_the_file`, `tests/test_benchmarks.py::test_lorentzian_spectrum_area`, `tests/test_realdata.py::test_qe_dynmat_ir_intensity_equals_born_charge_formula`, `tests/test_realdata.py::test_vasp6_dfpt_frequencies_and_ir_of_cubic_bn`, `tests/test_realdata.py::test_cubic_bn_vasp_and_qe_agree`
- **Known issues:**
  - SIESTA (vibra) is not supported: it prints no IR intensities.
  - Intensities from different codes are in different units and are not comparable on an absolute scale.
  - VASP <dynmat> eigenvalue unit by version: eV/(A^2 amu) for VASP 5 (5.4.1 checked), THz^2 for VASP >= 6 (6.4.3 checked); with an OUTCAR in the same folder the frequencies are checked against it.
- **Changed from the original script:**
  - 2026-12-02 (real outputs of QE, SIESTA and VASP): bug fixes. (1) VASP 6 writes the <dynmat> eigenvalues in THz^2, VASP 5 in eV/(A^2 amu): frequencies from VASP 6 files were 15.63 times too high (c-BN TO mode 16284 instead of 1041.6 cm^-1). The unit now follows the VASP version in vasprun.xml and is checked against an OUTCAR next to it; the IR intensities were not affected. (2) Acoustic modes at Gamma (|f| <= --zero-tol, default 5 cm^-1) were listed as imaginary; they are now zero modes. (3) The y-axis label gave the strongest single mode as the value of 1, but the curve is normalised to its own maximum, which differs when modes are degenerate or overlap; the axis now says 'normalised to the strongest band' and the title gives that band's intensity. Degenerate modes are one band (summed, 'f (xN)').
  - 2026-12-13 (adapter registry): reads the molecular codes handled by cclib (NWChem, Psi4, Q-Chem, Turbomole, ...), status 'delegated': the cclib mapping equals the own readers on Gaussian 16 and ORCA 5.0 files.

## vacf_from_md

`compmattools/tools/vacf_from_md.py` · python · molecular-dynamics · status: **validated**

Velocity autocorrelation and mean-square displacement from an MD trajectory of VASP, QE, SIESTA or ORCA; diffusion coefficient by Green-Kubo (plateau of the running integral) and by Einstein (MSD fit), each with a block standard error, and a three-panel figure.

- **Run:** `python vasp/vacf.py --help   # same script in vasp/, qe/, siesta/, orca/`
- **Inputs:** MD trajectory; --timestep (fs); --cell-from for xyz trajectories.
- **Outputs:** VACF_<species> (time fs, VACF m^2/s^2, the input of diffusion_green_kubo) and MSD_<species> (time fs, MSD A^2), each with provenance; figure <out-dir>/diffusion.pdf/.png with caveats; --json: per species D (Green-Kubo, Einstein), block standard errors, plateau drift, MSD curvature, flags.
- **Python packages:** numpy, ase
- **External programs:** -
- **Status detail:** Validated on the Ornstein-Uhlenbeck process (exact D). Not run on a real MD trajectory here.
- **Per code:** `vasp/vacf.py`, `qe/vacf.py`, `siesta/vacf.py`, `orca/vacf.py`, `cp2k/vacf.py`, `fhi-aims/vacf.py`, `castep/vacf.py`
- **Not available for:** gaussian: no reader for Gaussian ADMP/BOMD trajectories (ASE has none); abinit: ABINIT MD trajectories (_HIST.nc) are not read yet; dmol3: DMol3 MD trajectories are not read yet
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Ornstein-Uhlenbeck process (D = C0/g exact): FFT MSD equals the direct sum; Einstein fit on the exact MSD returns D and the intercept -6D/g; the running integral reaches D; over 20 independent runs (lag range 15 tau) the block standard errors describe the scatter (|z| < 2 in at least 14/20, no bias, no false flags); with a 6-tau lag range the Einstein bias is flagged in at least 14/20; end to end through an extxyz trajectory. Real files: Si8 MD of SIESTA (.ANI) and VASP (XDATCAR): <v^2> from finite differences equals the program's temperature with N_f = 3N - 3 within 1 % (ratios 0.9991 and 1.0001; with 3N they would be 0.874). Not covered: No real MD trajectory of any code; finite-difference and unwrapping errors are not separated from sampling error. Real-data tests run only with COMPMATTOOLS_VALIDATION_DATA pointing at the PI's validation runs (QE 7.4.1 and VASP 6.4.3 on setonix, SIESTA 5.4.2 on gadi, 2026-12-02); the data are not in the repository. Tests: `tests/test_crosscode.py::test_vacf_from_trajectory_ballistic`, `tests/test_crosscode.py::test_vacf_to_diffusion_ornstein_uhlenbeck`, `tests/test_transport.py`, `tests/test_realdata.py::test_siesta_md_velocities_reproduce_the_reported_temperature`, `tests/test_realdata.py::test_vasp_md_velocities_reproduce_the_reported_temperature`
- **Known issues:**
  - Velocities by finite differences: the frame interval must be short compared with the velocity correlation time.
  - Unwrapping assumes no atom moves more than half a cell between frames; no centre-of-mass drift correction.
  - Both windows are fractions of the lag range. With a lag range of a few velocity correlation times both D are biased low (exponential VACF, 6 tau: Green-Kubo ~1.6 %, Einstein ~7 %). The Einstein linearity flag catches the latter in most runs (17/20 in the test); the Green-Kubo drift flag does not catch a bias of ~2 %.
  - Green-Kubo and Einstein use the same trajectory: their agreement checks the numerical choices, not the sampling.
  - Block errors assume blocks longer than the correlation time; with fewer blocks the error of the error is large (5 blocks: a t distribution with 4 degrees of freedom).
- **Changed from the original script:**
  - 2026-12-02: Green-Kubo plateau (mean of the running integral over --plateau-window) with a drift check, Einstein D from a linear MSD fit (--fit-window) with a linearity check, standard errors over --blocks contiguous blocks (default 5), noise-aware flags (indicator above tolerance AND above two block standard errors), MSD file, three-panel figure. The old JSON key D_running_integral_cm2_s is kept. Numerics in compmattools/transport.py.
  - 2026-12-13: per-code scripts for CP2K, FHI-aims, CASTEP (readers in compmattools/adapters; status per reader in the README formats table)

## orbital_cubes

`compmattools/tools/orbital_cubes.py` · python · molecular-orbitals · status: **validated**

Orbital or band wavefunctions as volumetric files for any code: finds the HOMO/LUMO (or chosen, or defect) indices from the output and writes the post-processor inputs and a make_cubes.sh (VASPKIT 511, QE pp.x plot_num 7, SIESTA denchar, ORCA orca_plot, Gaussian formchk + cubegen); --run executes it.

- **Run:** `python vasp/orbitals.py --help   # same script in vasp/, qe/, siesta/, orca/, gaussian/`
- **Inputs:** Output with eigenvalues/occupations; the code's wavefunction files for the post-processor.
- **Outputs:** make_cubes.sh and input files in --out-dir; the cubes once run.
- **Python packages:** numpy
- **External programs:** vaspkit / pp.x / denchar / orca_plot / formchk + cubegen, depending on the code
- **Status detail:** Band selection and generated indices validated; post-processor runs not tested.
- **Per code:** `vasp/orbitals.py`, `qe/orbitals.py`, `siesta/orbitals.py`, `orca/orbitals.py`, `gaussian/orbitals.py`
- **Not available for:** cp2k: no post-processor input is written for this code yet; fhi-aims: no post-processor input is written for this code yet; abinit: no post-processor input is written for this code yet; castep: no post-processor input is written for this code yet; dmol3: no post-processor input is written for this code yet
- **Validation (validation (nothing fitted)):** Benzene HOMO/LUMO = bands 3/4; --defect selects exactly the in-gap bands of the model defect; the QE pp.x input carries kband and the ORCA orca_plot menu the 0-based MO index. Not covered: The post-processors themselves (VASPKIT, pp.x, denchar, orca_plot, cubegen) are not run; menu sequences depend on program versions. Tests: `tests/test_analyses.py::test_orbital_cubes_band_selection_and_generated_inputs`
- **Known issues:**
  - Menu sequences (VASPKIT, orca_plot) and input keywords depend on program versions; check them.
  - Gaussian beta orbitals are not handled (cubegen keyword varies by version).

## run_timings

`compmattools/tools/run_timings.py` · python · hpc-benchmarking · status: **validated**

Total wall time and core count of runs of any code (VASP, QE, SIESTA, ORCA, Gaussian), written as a CSV that the HPC speed-up scripts read.

- **Run:** `python vasp/timings.py --help   # same script in vasp/, qe/, siesta/, orca/, gaussian/`
- **Inputs:** Finished outputs of any code; --nodes per run; --cores to override.
- **Outputs:** timings.csv (File, Code, Number of CPUs, Number of Nodes, Wall Time) with provenance; --json.
- **Python packages:** -
- **External programs:** -
- **Status detail:** Validated on three real outputs.
- **Per code:** `vasp/timings.py`, `qe/timings.py`, `siesta/timings.py`, `orca/timings.py`, `gaussian/timings.py`, `cp2k/timings.py`, `abinit/timings.py`, `castep/timings.py`
- **Not available for:** fhi-aims: no output with the timing lines was available to check a reader; dmol3: no output with the timing lines was available to check a reader
- **Machine-readable output:** `--json FILE` (summary plus FILE.provenance.json)
- **Validation (validation (nothing fitted)):** Real Gaussian 16, ORCA 6 and QE outputs: the wall times equal those printed in the files (2.1 s, 7.985 s, 3.35 s) and the Gaussian core count is 1. Real files: SIESTA 5.4.2: wall time from the .times file and the process count. Not covered: VASP timing lines are checked only through the real-data runs. Real-data tests run only with COMPMATTOOLS_VALIDATION_DATA pointing at the PI's validation runs (QE 7.4.1 and VASP 6.4.3 on setonix, SIESTA 5.4.2 on gadi, 2026-12-02); the data are not in the repository. Tests: `tests/test_crosscode.py::test_run_timings_on_real_outputs`, `tests/test_realdata.py::test_siesta5_timings_from_the_times_file`
- **Known issues:**
  - Total wall time of the run, not of the SCF alone.
  - QE outputs without the MPI line give no core count; pass --cores.
- **Changed from the original script:**
  - 2026-12-02 (real outputs of QE, SIESTA and VASP): SIESTA 5 writes the total wall time to <label>.times ('Total elapsed wall-clock time'); the tool now reads it (SystemLabel from the .out). SIESTA 4 outputs are read as before.
  - 2026-12-13: per-code scripts for CP2K, ABINIT, CASTEP (readers in compmattools/adapters; status per reader in the README formats table)
