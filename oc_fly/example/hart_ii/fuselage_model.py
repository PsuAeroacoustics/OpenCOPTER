#!/usr/bin/env python3
"""Make fuselage.vsp3, a smooth OpenVSP model of the HART-II test stand, and its panels, fuselage.obj.

	fuselage_model.py [--around N]

The stand is a round body with flat sides, a hump under the hub and a long
straight boom, in m from the rotor hub: x aft, y to the advancing side, z up.
This gives it ten rounded cross sections of round-number size, without the sting.
The boom is closed by a round end 0.8 m long that the real stand does not have,
so that the flow does not have to turn a sharp edge there. On top, around the
rotor shaft, stands the hub fairing: a short upright cylinder with sharp edges,
as van der Wall et al. draw the stand (NASA/CR-2015-218840, fig. 4). It is a
second component, and the two are joined where they meet. Needs OpenVSP's Python
module, openvsp.
"""
import argparse
import sys
from os import path

HERE = path.dirname(path.abspath(__file__))
sys.path.insert(0, path.join(HERE, "..", "..", "source"))

NOSE = (-1.2, -0.8)	# x and z of the nose, m
# x, width, top and bottom of each section, m, and the exponent of its superellipse:
# 2 is an ellipse, and larger ones are fuller, with flatter sides.
SECTIONS = [
	(-1.0, 0.46, -0.38, -1.17, 2.5),
	(-0.8, 0.515, -0.265, -1.25, 3.0),
	(-0.4, 0.52, -0.20, -1.28, 3.0),
	(0.0, 0.52, -0.20, -1.58, 3.0),
	(0.4, 0.53, -0.22, -1.37, 3.0),
	(0.7, 0.50, -0.57, -1.27, 2.0),
	(1.0, 0.49, -0.685, -1.235, 2.0),
	(2.0, 0.49, -0.685, -1.235, 2.0),
]
END = 0.8	# length of the round end, m
FAIRING = (0.48, -0.115, -0.40)	# diameter, top and bottom of the hub fairing, m; its bottom is inside the body

def build(around):
	import openvsp as vsp

	vsp.ClearVSPModel()
	geom = vsp.AddGeom("FUSELAGE")
	vsp.SetGeomName(geom, "HART-II stand")
	length = SECTIONS[-1][0] + END - NOSE[0]
	vsp.SetParmVal(geom, "Length", "Design", length)
	vsp.SetParmVal(geom, "X_Rel_Location", "XForm", NOSE[0])
	vsp.SetParmVal(geom, "Z_Rel_Location", "XForm", NOSE[1])
	vsp.SetParmVal(geom, "Tess_W", "Shape", around + 1)
	# Each section where it is put, not held between its neighbors while they move.
	vsp.SetParmVal(geom, "OrderPolicy", "Design", vsp.FUSE_FREE)

	# The round end: quarter ellipses through two more sections to a point.
	x, width, top, bottom, _ = SECTIONS[-1]
	middle, half = 0.5*(top + bottom), 0.5*(top - bottom)
	sections = SECTIONS + [(x + END*t, width*(1 - t*t)**0.5, middle + half*(1 - t*t)**0.5, middle - half*(1 - t*t)**0.5, 2.0) for t in (0.5, 0.8, 0.95)]

	surface = vsp.GetXSecSurf(geom, 0)
	while vsp.GetNumXSec(surface) < len(sections) + 2:
		vsp.InsertXSec(geom, 1, vsp.XS_SUPER_ELLIPSE)
	vsp.Update()
	for index, (x, width, top, bottom, exponent) in enumerate(sections, 1):
		vsp.ChangeXSecShape(surface, index, vsp.XS_SUPER_ELLIPSE)
		xsec = vsp.GetXSec(surface, index)
		vsp.SetParmVal(vsp.GetXSecParm(xsec, "XLocPercent"), (x - NOSE[0])/length)
		vsp.SetParmVal(vsp.GetXSecParm(xsec, "ZLocPercent"), (0.5*(top + bottom) - NOSE[1])/length)
		vsp.SetParmVal(vsp.GetXSecParm(xsec, "Super_Width"), width)
		vsp.SetParmVal(vsp.GetXSecParm(xsec, "Super_Height"), top - bottom)
		vsp.SetParmVal(vsp.GetXSecParm(xsec, "Super_M"), exponent)
		vsp.SetParmVal(vsp.GetXSecParm(xsec, "Super_N"), exponent)
		vsp.Update()
	for index in (0, len(sections) + 1):
		vsp.ChangeXSecShape(surface, index, vsp.XS_POINT)
	tail = vsp.GetXSec(surface, len(sections) + 1)
	vsp.SetParmVal(vsp.GetXSecParm(tail, "ZLocPercent"), (middle - NOSE[1])/length)
	# Round nose and end: the surface leaves each point at right angles to the axis.
	for index in (0, len(sections) + 1):
		xsec = vsp.GetXSec(surface, index)
		vsp.SetXSecContinuity(xsec, 1)
		vsp.SetXSecTanAngles(xsec, vsp.XSEC_BOTH_SIDES, 90, 90, 90, 90)
	vsp.Update()

	diameter, top, bottom = FAIRING
	fairing = vsp.AddGeom("FUSELAGE")
	vsp.SetGeomName(fairing, "hub fairing")
	vsp.SetParmVal(fairing, "Length", "Design", top - bottom)
	surface = vsp.GetXSecSurf(fairing, 0)
	while vsp.GetNumXSec(surface) > 2:
		vsp.CutXSec(fairing, 1)
	for index in (0, 1):
		vsp.ChangeXSecShape(surface, index, vsp.XS_CIRCLE)
		vsp.SetParmVal(vsp.GetXSecParm(vsp.GetXSec(surface, index), "Circle_Diameter"), diameter)
	for end in ("CapUMinOption", "CapUMaxOption"):
		vsp.SetParmVal(fairing, end, "EndCap", vsp.FLAT_END_CAP)
	# Its axis, x, turned to point up.
	vsp.SetParmVal(fairing, "Y_Rel_Rotation", "XForm", -90.0)
	vsp.SetParmVal(fairing, "Z_Rel_Location", "XForm", bottom)
	vsp.SetParmVal(fairing, "Tess_W", "Shape", around + 1)
	vsp.Update()
	return geom

if __name__ == "__main__":
	parser = argparse.ArgumentParser(description = __doc__.split("\n")[0])
	parser.add_argument("--around", type = int, default = 16, help = "panels around the fuselage, a multiple of 8 (default 16)")
	args = parser.parse_args()
	if args.around < 8 or args.around%8:
		parser.error("--around must be a multiple of 8")

	import openvsp as vsp
	from vsp_surface import read_vsp, write_obj

	build(args.around)
	model = path.join(HERE, "fuselage.vsp3")
	vsp.WriteVSPFile(model)
	corners = read_vsp(model)
	write_obj(path.join(HERE, "fuselage.obj"), corners, "HART-II test stand, m from the rotor hub: x aft, y to the advancing side, z up. "
		"Made by fuselage_model.py from fuselage.vsp3.")
	print(f"{model} and fuselage.obj: {len(corners)} panels")
