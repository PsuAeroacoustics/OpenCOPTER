module opencopter.segments;

import opencopter.config : chunk_size;
import opencopter.memory : Chunk;
import opencopter.wake : InducedVelocities;

version(LDC) import ldc.attributes : fastmath; else private enum fastmath;

/++
 +	Vortex segments made ready for the Biot-Savart sum, for filaments that act
 +	on many points between changes.
 +
 +	compute_filament_induced_velocities smooths each segment with the one on
 +	either side: with d_j the three segments, m_j their middles and r_c their
 +	mean core, the velocity at p is
 +
 +		gamma/(4 pi) mean(d_j x (p - m_j)) / (mean(|p - m_j|^2) + r_c^2)^(3/2).
 +
 +	Both means are those about the mean middle m plus terms without p:
 +	mean(|p - m_j|^2) = |p - m|^2 + var(m_j), and mean(d_j x (p - m_j)) =
 +	mean(d_j) x (p - m) - mean(d_j x (m_j - m)). Those are kept here, so the
 +	velocity is the same to rounding for a third of the work. It is summed in
 +	single precision from an origin among the segments.
 +/
struct SegmentCache {
	/// The segments that start at one chunk of points.
	private static struct Block {
		/// Mean middle, from the origin.
		float[chunk_size] x, y, z;
		/// Mean segment, times gamma/(4 pi).
		float[chunk_size] dx, dy, dz;
		/// The mean of d_j x (m_j - m), times gamma/(4 pi).
		float[chunk_size] cx, cy, cz;
		/// Spread of the middles and the core, squared.
		float[chunk_size] core2;
	}
	private Block[] blocks;
	private double[3] origin = 0;

	/// Chunks held.
	@property size_t length() const { return blocks.length; }

	/// Drop the segments, keeping the memory.
	void clear() {
		blocks.length = 0;
		blocks.assumeSafeAppend;
	}

	/// Add a filament's segments, a block for each of its chunks.
	void put(FC)(auto ref FC chunks) {
		import std.math : isNaN, PI;

		// Elements that do not exist yet have no position.
		immutable size_t points = chunks.length*chunk_size;
		size_t n = 0;
		while(n < points && !isNaN(chunks[n/chunk_size].x[n%chunk_size])) n++;
		double[3] at(size_t i) {
			return [chunks[i/chunk_size].x[i%chunk_size], chunks[i/chunk_size].y[i%chunk_size], chunks[i/chunk_size].z[i%chunk_size]];
		}
		double core(size_t i) { return chunks[i/chunk_size].r_c[i%chunk_size]; }

		if(blocks.length == 0 && n > 0) origin = at(0);
		foreach(c; 0..chunks.length) {
			Block block;
			static foreach(field; ["x", "y", "z", "dx", "dy", "dz", "cx", "cy", "cz"]) __traits(getMember, block, field)[] = 0;
			block.core2[] = 1;
			foreach(k; 0..chunk_size) {
				immutable size_t i = c*chunk_size + k;
				// The oldest end of a filament still growing has no segment after its last.
				if(!(i + 1 < n && (i + 2 < n || n == points))) continue;
				immutable a = at(i), b = at(i + 1);
				immutable before = i > 0 ? at(i - 1) : a, after = i + 2 < n ? at(i + 2) : b;
				double[3][3] middle, d;
				double[3] m, mean_d, twist = 0;
				foreach(q; 0..3) {
					middle[0][q] = 0.5*(before[q] + a[q]);
					middle[1][q] = 0.5*(a[q] + b[q]);
					middle[2][q] = 0.5*(b[q] + after[q]);
					d[0][q] = a[q] - before[q];
					d[1][q] = b[q] - a[q];
					d[2][q] = after[q] - b[q];
					m[q] = (middle[0][q] + middle[1][q] + middle[2][q])/3;
					mean_d[q] = (d[0][q] + d[1][q] + d[2][q])/3;
				}
				double spread = 0;
				foreach(j; 0..3) {
					immutable double[3] e = [middle[j][0] - m[0], middle[j][1] - m[1], middle[j][2] - m[2]];
					spread += (e[0]*e[0] + e[1]*e[1] + e[2]*e[2])/3;
					twist[0] += (e[2]*d[j][1] - e[1]*d[j][2])/3;
					twist[1] += (e[0]*d[j][2] - e[2]*d[j][0])/3;
					twist[2] += (e[1]*d[j][0] - e[0]*d[j][1])/3;
				}
				immutable double r_c = (core(i > 0 ? i - 1 : i) + core(i) + core(i + 1))/3;
				immutable double g = chunks[c].gamma[k]/(4*PI);
				block.x[k] = m[0] - origin[0];
				block.y[k] = m[1] - origin[1];
				block.z[k] = m[2] - origin[2];
				block.dx[k] = g*mean_d[0];
				block.dy[k] = g*mean_d[1];
				block.dz[k] = g*mean_d[2];
				block.cx[k] = g*twist[0];
				block.cy[k] = g*twist[1];
				block.cz[k] = g*twist[2];
				block.core2[k] = spread + r_c*r_c;
			}
			blocks ~= block;
		}
	}

	/// The velocity of blocks first to stop at a chunk of points.
	InducedVelocities at(ref const Chunk x, ref const Chunk y, ref const Chunk z, size_t first = 0, size_t stop = size_t.max) const {
		InducedVelocities v;
		if(stop > blocks.length) stop = blocks.length;
		if(first > stop) first = stop;
		foreach(e; 0..chunk_size) {
			immutable u = sum(blocks[first..stop], x[e] - origin[0], y[e] - origin[1], z[e] - origin[2]);
			v.v_x[e] = u[0];
			v.v_y[e] = u[1];
			v.v_z[e] = u[2];
		}
		return v;
	}

	@fastmath private static float[3] sum(const Block[] blocks, float x, float y, float z) {
		import core.math : sqrt;
		float[chunk_size] v_x = 0, v_y = 0, v_z = 0;
		foreach(ref b; blocks) foreach(k; 0..chunk_size) {
			immutable float rx = x - b.x[k], ry = y - b.y[k], rz = z - b.z[k];
			immutable float r2 = rx*rx + ry*ry + rz*rz + b.core2[k];
			immutable float i3 = 1.0f/(r2*sqrt(r2));
			v_x[k] += i3*(rz*b.dy[k] - ry*b.dz[k] - b.cx[k]);
			v_y[k] += i3*(rx*b.dz[k] - rz*b.dx[k] - b.cy[k]);
			v_z[k] += i3*(ry*b.dx[k] - rx*b.dy[k] - b.cz[k]);
		}
		float[3] v = 0;
		foreach(k; 0..chunk_size) {
			v[0] += v_x[k];
			v[1] += v_y[k];
			v[2] += v_z[k];
		}
		return v;
	}
}

unittest {
	// Against compute_filament_induced_velocities: a full filament, one still
	// growing, and one far from the axes' origin, near the core and far off.
	import opencopter.bwi : BWIinputsChunk;
	import opencopter.wake : VortexFilament, compute_filament_induced_velocities;
	import std.math : abs, cos, fmax, isFinite, sin;
	enum size_t points = 5*chunk_size;
	immutable Chunk zero = 0.0;
	BWIinputsChunk[] no_bwi;
	foreach(length; [points, 3*chunk_size + 5, 2*chunk_size, 2*chunk_size + 1, 2, 1, 0]) foreach(offset; [0.0, 200.0]) {
		auto filament = VortexFilament(points);
		foreach(i; 0..points) {
			auto chunk = &filament.chunks[i/chunk_size];
			immutable double t = 0.12*i;
			immutable bool exists = i < length;
			chunk.x[i%chunk_size] = exists ? offset + cos(t) : double.nan;
			chunk.y[i%chunk_size] = exists ? sin(t) : double.nan;
			chunk.z[i%chunk_size] = exists ? -0.04*t : double.nan;
			chunk.gamma[i%chunk_size] = 0.01*(1.0 + 0.3*sin(3.0*t));
			chunk.r_c[i%chunk_size] = 0.01 + 1.0e-4*i;
		}
		SegmentCache cache;
		cache.put(filament.chunks);
		assert(cache.length == 5);
		Chunk x, y, z;
		foreach(e; 0..chunk_size) {
			x[e] = offset + 0.2 + 0.11*e;
			y[e] = 0.013*e;
			z[e] = 0.005;
		}
		foreach(first; [0UL, 1, 5]) foreach(stop; [3UL, size_t.max]) {
			if(first > stop || (first >= 5 && stop < 5)) continue;
			auto exact = compute_filament_induced_velocities(filament.chunks, x, y, z, first, no_bwi, zero, zero, zero, 0, false, stop);
			auto v = cache.at(x, y, z, first, stop);
			double size = 0, error = 0;
			foreach(e; 0..chunk_size) {
				assert(isFinite(v.v_x[e] + v.v_y[e] + v.v_z[e]) && isFinite(exact.v_x[e] + exact.v_y[e] + exact.v_z[e]));
				size = fmax(size, fmax(abs(exact.v_x[e]), fmax(abs(exact.v_y[e]), abs(exact.v_z[e]))));
				error = fmax(error, fmax(abs(v.v_x[e] - exact.v_x[e]), fmax(abs(v.v_y[e] - exact.v_y[e]), abs(v.v_z[e] - exact.v_z[e]))));
			}
			assert(error <= 2.0e-6*size, "cached segments");
		}
		cache.clear();
		assert(cache.length == 0);
	}
}
