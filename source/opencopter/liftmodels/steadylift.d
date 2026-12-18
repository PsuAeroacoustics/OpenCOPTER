module opencopter.liftmodels.steadylift;

import opencopter.aircraft;
import opencopter.atmosphere;
import opencopter.inflow;
import opencopter.math;
import opencopter.memory;

import std.algorithm;
import std.array;
import std.math;
import std.typecons;

@nogc Chunk steady_sectional_model(immutable Chunk u_p, immutable Chunk u_t, immutable Chunk C_l, immutable Chunk chord) {

	version(LDC) pragma(inline, true);

	Chunk dC_L;

	import std.math : PI;

	immutable Chunk sigma_hat = chord[]/PI;

	immutable Chunk u_squared = u_p[]*u_p[] + u_t[]*u_t[];

	dC_L[] = 0.5*sigma_hat[]*u_squared[]*C_l[];

	return dC_L;
}

