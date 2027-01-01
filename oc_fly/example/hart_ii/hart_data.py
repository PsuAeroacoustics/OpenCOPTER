#!/usr/bin/env python3
"""The HART-II measurements the comparison scripts read, kept out of git.

DLR's HART-II data may not be redistributed, so this repository does not
track them. Get them from DLR (see data/README.md), then install them with

	python3 oc_fly/example/hart_ii/hart_data.py install SOURCE [--data DIR]

where SOURCE is a directory, or a .zip or .tar(.gz) archive, that holds the
files below anywhere inside it. They are copied flat into the data directory:
DIR, else $HART2_DATA, else data/ next to this script (ignored by git).

	python3 oc_fly/example/hart_ii/hart_data.py check [--data DIR]

lists which files are present.
"""

import argparse
import os
import shutil
import sys
import tarfile
import tempfile
import zipfile

HERE = os.path.dirname(os.path.realpath(__file__))

CASES = ("BL", "MN", "MV")

# File name -> what it is. Names are DLR's.
FILES = {}
for _case in CASES:
	FILES[f"flap.{_case}"] = f"{_case}: elastic flap of the four blades (motion_fit.py)"
	FILES[f"tors.{_case}"] = f"{_case}: elastic torsion of the four blades (motion_fit.py)"
	FILES[f"CnM2_{_case}_ca.tec"] = f"{_case}: M^2 c_n at 87% radius over one revolution (compare_airloads.py, plot_hart.py)"
	FILES[f"{_case.lower()}-contour-meas.tec"] = f"{_case}: BVISPL, LOWSPL and OASPL on the microphone traverse (compare_acoustics.py, plot_hart.py)"
	for _side in ("adv", "ret"):
		FILES[f"dnw_{_side}_{_case.lower()}53.tec"] = f"{_case}: PIV tip-vortex centre positions, {dict(adv='advancing', ret='retreating')[_side]} side (plot_hart.py)"
FILES["bl_adv-M11-th.tec"] = "optional, BL: microphone M11 (advancing side) pressure time history over one revolution (plot_hart.py spectra)"
FILES["bl_ret-M4-th.tec"] = "optional, BL: microphone M4 (retreating side) pressure time history over one revolution (plot_hart.py spectra)"
FILES["MN_M10_th_sa.csv"] = "optional, MN: microphone time histories, channel 10 is M10 (advancing side) (plot_hart.py spectra)"
FILES["MN_M6_th_sa.csv"] = "optional, MN: microphone time histories, channel 6 is M6 (retreating side) (plot_hart.py spectra)"
FILES["MV_M11_th_sa.csv"] = "optional, MV: microphone time histories, channel 11 is M11 (advancing side) (plot_hart.py spectra)"
FILES["MV_M5_th_sa.csv"] = "optional, MV: microphone time histories, channel 5 is M5 (retreating side) (plot_hart.py spectra)"


def data_dir(explicit=None):
	"""The data directory: explicit, else $HART2_DATA, else data/ next to this script."""
	return explicit or os.environ.get("HART2_DATA") or os.path.join(HERE, "data")


def data_path(name, explicit=None):
	"""Path of one measurement file, with instructions if it is missing."""
	path = os.path.join(data_dir(explicit), name)
	if not os.path.exists(path):
		sys.exit(f"Missing HART-II measurement file {path}.\n"
			f"The DLR data are not in the repository; see {os.path.join(HERE, 'data', 'README.md')}\n"
			f"and install them with: python3 {os.path.join(HERE, 'hart_data.py')} install SOURCE")
	return path


def _extract(source, into):
	if os.path.isdir(source):
		return source
	if zipfile.is_zipfile(source):
		with zipfile.ZipFile(source) as z:
			z.extractall(into)
		return into
	if tarfile.is_tarfile(source):
		with tarfile.open(source) as t:
			try:
				t.extractall(into, filter="data")
			except TypeError:  # Python before 3.12 has no extraction filters
				t.extractall(into)
		return into
	sys.exit(f"{source} is neither a directory nor a zip or tar archive.")


def install(source, explicit=None):
	target = data_dir(explicit)
	os.makedirs(target, exist_ok=True)
	with tempfile.TemporaryDirectory() as tmp:
		root = _extract(source, tmp)
		found = {}
		for dirpath, _, names in os.walk(root):
			for name in names:
				if name in FILES and name not in found:
					found[name] = os.path.join(dirpath, name)
		for name, path in sorted(found.items()):
			shutil.copy2(path, os.path.join(target, name))
	print(f"Installed {len(found)} of {len(FILES)} files into {target}")
	return check(explicit)


def check(explicit=None):
	target = data_dir(explicit)
	missing = [name for name in FILES if not os.path.exists(os.path.join(target, name))]
	for name, what in FILES.items():
		print(f"  {'missing' if name in missing else 'ok     '}  {name}: {what}")
	print(f"{len(FILES) - len(missing)} of {len(FILES)} files in {target}")
	# Optional files only enable extra plots; the comparisons need the rest.
	return 1 if any(not FILES[name].startswith("optional") for name in missing) else 0


def main():
	parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
	sub = parser.add_subparsers(dest="command", required=True)
	p_install = sub.add_parser("install", help="copy the files from a directory or archive into the data directory")
	p_install.add_argument("source")
	p_install.add_argument("--data", help="data directory (default: $HART2_DATA, else data/ next to this script)")
	p_check = sub.add_parser("check", help="list which files are present")
	p_check.add_argument("--data", help="data directory (default: $HART2_DATA, else data/ next to this script)")
	args = parser.parse_args()
	sys.exit(install(args.source, args.data) if args.command == "install" else check(args.data))


if __name__ == "__main__":
	main()
