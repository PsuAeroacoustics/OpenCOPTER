# HART-II measurements

DLR's HART-II test data may not be redistributed, so they are not in this
repository. The comparison scripts (`compare_airloads.py`,
`compare_acoustics.py`, `plot_hart.py`) and `motion_fit.py` read them from this
directory, from `$HART2_DATA`, or from the directory given with `--data`.

1. Request the HART-II data from DLR (Institute of Flight Systems,
   Braunschweig), the organisers of the HART-II International Workshop.
2. Install the files from the directory or archive you received:

       python3 oc_fly/example/hart_ii/hart_data.py install PATH_TO_DLR_DATA

   This copies the files the scripts need, wherever they are in the
   directory or archive, into this directory.
3. Check which files are present:

       python3 oc_fly/example/hart_ii/hart_data.py check

`hart_data.py` lists every file and what reads it. Everything in this
directory except this README is ignored by git.
