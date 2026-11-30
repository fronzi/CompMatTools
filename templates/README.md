# Figure templates

Paper-figure templates that read VASP output and keep their own published layout:

- `plot_pdos_template.py`: projected DOS panels with sublattices, band centres, magnified groups.
- `level_scheme_template.py`: Kohn-Sham level schemes in the format of the NV-/NX0 diamond paper;
  `--spec levels.json` takes the levels from any code.

For the same analyses on any code with the shared style, see the code folders (`dos.py`, `levels.py`).
