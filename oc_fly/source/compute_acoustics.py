import sys
import os

sys.path.append(f'{os.path.dirname(os.path.realpath(__file__))}../../dependencies/OpenCOPTER')
sys.path.append(f'{os.path.dirname(os.path.realpath(__file__))}../../dependencies/wopwopd')

from libopencopter import *
from libwopwopd import *
import numpy as np


def compute_acoustics(case_list, rank):
	"""Run PSU-WOPWOP on cases whose decks compute_aero has already written.

	The parent process only knows each case's name and folder: the namelists
	stay in the child that ran the aerodynamics. exec_wopwop3 rewrites every
	case.nam from the in-memory namelist, which here is empty, so it would
	replace the deck with one WOPWOP rejects. Write only the case list and
	run wopwop3 on it.
	"""
	import subprocess
	case_list_name = f'cases_{rank}_0.nam'
	write_caselist_custom_name(case_list, './', case_list_name)
	result = subprocess.run(['wopwop3', case_list_name])
	if result.returncode != 0:
		raise RuntimeError(f"wopwop3 failed on {case_list_name} (exit status {result.returncode}).")

def l2_norm(_x1, _x2):

	x1 = np.asarray(_x1)
	x2 = np.asarray(_x2)

	return np.sqrt(np.sum((x1 - x2)**2.0)/float(len(_x1)))

def rms(_x):
	x = np.asarray(_x)
	return np.sqrt(np.sum(x**2.0)/float(len(_x)))
