module opencopter.math.trigonometry;

import std.traits;

import opencopter.math.sleef;

import core.simd;

/// An angle wrapped to [-pi, pi].
double wrap_angle(double a) @nogc nothrow @safe {
	import std.math : PI, remainder;
	return remainder(a, 2.0*PI);
}

@nogc T acos(T)(auto ref T vector) if(isStaticArray!T) {

	static import std.math;
	Unqual!T result;

	import std.stdio : writeln;

	//version(LDC) {
	static if(use_sleef) {
		version(D_AVX2) {
			pragma(msg, "avx2 cos");
			static if(T.length == 16) {
				result[0..4] = unpack_simd(Sleef_finz_acosd4_u10avx2(pack_simd(vector[0..4])));
				result[4..8] = unpack_simd(Sleef_finz_acosd4_u10avx2(pack_simd(vector[4..8])));
				result[8..12] = unpack_simd(Sleef_finz_acosd4_u10avx2(pack_simd(vector[8..12])));
				result[12..$] = unpack_simd(Sleef_finz_acosd4_u10avx2(pack_simd(vector[12..$])));
			} else static if(T.length == 8) {
				result[0..4] = unpack_simd(Sleef_finz_acosd4_u10avx2(pack_simd(vector[0..4])));
				result[4..$] = unpack_simd(Sleef_finz_acosd4_u10avx2(pack_simd(vector[4..$])));
			} else static if(T.length == 4) {
				result[] = unpack_simd(Sleef_finz_acosd4_u10avx2(pack_simd(vector)));
			}
		} else {
			version(D_AVX) {
				pragma(msg, "avx cos");
				static if(T.length == 16) {
					result[0..2] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[4..6])));
					result[6..8] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[6..8])));
					result[8..10] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[8..10])));
					result[10..12] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[10..12])));
					result[12..14] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[12..14])));
					result[14..$] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[14..$])));
				} else static if(T.length == 8) {
					result[0..2] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[4..6])));
					result[6..$] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[6..$])));
				} else static if(T.length == 4) {
					result[0..2] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[0..2])));
					result[2..$] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector[2..$])));
				} else static if(T.length == 2) {
					result[] = unpack_simd(Sleef_cinz_acosd2_u10sse4(pack_simd(vector)));
				}
			} else {
				version(X86_64) {
					pragma(msg, "sse cos");
					static if(T.length == 8) {
						result[0..2] = unpack_simd(Sleef_cinz_acosd2_u10sse2(pack_simd(vector[0..2])));
						result[2..4] = unpack_simd(Sleef_cinz_acosd2_u10sse2(pack_simd(vector[2..4])));
						result[4..6] = unpack_simd(Sleef_cinz_acosd2_u10sse2(pack_simd(vector[4..6])));
						result[6..$] = unpack_simd(Sleef_cinz_acosd2_u10sse2(pack_simd(vector[6..$])));

					} else static if(T.length == 4) {
						result[0..2] = unpack_simd(Sleef_cinz_acosd2_u10sse2(pack_simd(vector[0..2])));
						result[2..$] = unpack_simd(Sleef_cinz_acosd2_u10sse2(pack_simd(vector[2..$])));
					} else static if(T.length == 2) {
						result[] = unpack_simd(Sleef_cinz_acosd2_u10sse2(pack_simd(vector)));
					}
				} else {
					foreach(idx; 0..T.length) {
						result[idx] = std.math.acos(vector[idx]);
					}
				}	
			}
		}
	} else {
		foreach(idx; 0..T.length) {
			result[idx] = std.math.acos(vector[idx]);
		}
	}
	return result;
}

@nogc T cos(T)(auto ref T vector) if(isStaticArray!T) {

	static import std.math;
	Unqual!T result;

	import std.stdio : writeln;

	//version(LDC) {
	static if(use_sleef) {
		version(D_AVX2) {
			pragma(msg, "avx2 cos");
			static if(T.length == 16) {
				result[0..4] = unpack_simd(Sleef_finz_cosd4_u10avx2(pack_simd(vector[0..4])));
				result[4..8] = unpack_simd(Sleef_finz_cosd4_u10avx2(pack_simd(vector[4..8])));
				result[8..12] = unpack_simd(Sleef_finz_cosd4_u10avx2(pack_simd(vector[8..12])));
				result[12..$] = unpack_simd(Sleef_finz_cosd4_u10avx2(pack_simd(vector[12..$])));
			} else static if(T.length == 8) {
				result[0..4] = unpack_simd(Sleef_finz_cosd4_u10avx2(pack_simd(vector[0..4])));
				result[4..$] = unpack_simd(Sleef_finz_cosd4_u10avx2(pack_simd(vector[4..$])));
			} else static if(T.length == 4) {
				result[] = unpack_simd(Sleef_finz_cosd4_u10avx2(pack_simd(vector)));
			}
		} else {
			version(D_AVX) {
				pragma(msg, "avx cos");
				static if(T.length == 16) {
					result[0..2] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[4..6])));
					result[6..8] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[6..8])));
					result[8..10] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[8..10])));
					result[10..12] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[10..12])));
					result[12..14] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[12..14])));
					result[14..$] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[14..$])));
				} else static if(T.length == 8) {
					result[0..2] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[4..6])));
					result[6..$] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[6..$])));

				} else static if(T.length == 4) {
					result[0..2] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[0..2])));
					result[2..$] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector[2..$])));
				} else static if(T.length == 2) {
					result[] = unpack_simd(Sleef_cinz_cosd2_u10sse4(pack_simd(vector)));
				}

			} else {
				version(X86_64) {
					pragma(msg, "sse cos");
					static if(T.length == 8) {
						result[0..2] = unpack_simd(Sleef_cinz_cosd2_u10sse2(pack_simd(vector[0..2])));
						result[2..4] = unpack_simd(Sleef_cinz_cosd2_u10sse2(pack_simd(vector[2..4])));
						result[4..6] = unpack_simd(Sleef_cinz_cosd2_u10sse2(pack_simd(vector[4..6])));
						result[6..$] = unpack_simd(Sleef_cinz_cosd2_u10sse2(pack_simd(vector[6..$])));

					} else static if(T.length == 4) {
						result[0..2] = unpack_simd(Sleef_cinz_cosd2_u10sse2(pack_simd(vector[0..2])));
						result[2..$] = unpack_simd(Sleef_cinz_cosd2_u10sse2(pack_simd(vector[2..$])));
					} else static if(T.length == 2) {
						result[] = unpack_simd(Sleef_cinz_cosd2_u10sse2(pack_simd(vector)));
					}
				} else {
					foreach(idx; 0..T.length) {
						result[idx] = std.math.cos(vector[idx]);
					}
				}
				
			}
		}
	} else {
		foreach(idx; 0..T.length) {
			result[idx] = std.math.cos(vector[idx]);
		}
	}
	return result;
}

@nogc T[2] sincos(T)(auto ref T vector) if(isStaticArray!T) {

	static import std.math;
	Unqual!T[2] result;

	import std.stdio : writeln;

	//version(LDC) {
	static if(use_sleef) {
		version(D_AVX2) {
			pragma(msg, "avx2 sincos");
			static if(T.length == 16) {
				auto res1 = Sleef_finz_sincosd4_u10avx2(pack_simd(vector[0..4]));
				auto res2 = Sleef_finz_sincosd4_u10avx2(pack_simd(vector[4..8]));
				auto res3 = Sleef_finz_sincosd4_u10avx2(pack_simd(vector[8..12]));
				auto res4 = Sleef_finz_sincosd4_u10avx2(pack_simd(vector[12..$]));
				result[0][0..4] = unpack_simd(res1[0]);
				result[0][4..8] = unpack_simd(res2[0]);
				result[0][8..12] = unpack_simd(res3[0]);
				result[0][12..$] = unpack_simd(res4[0]);

				result[1][0..4] = unpack_simd(res1[1]);
				result[1][4..8] = unpack_simd(res2[1]);
				result[1][8..12] = unpack_simd(res3[1]);
				result[1][12..$] = unpack_simd(res4[1]);
			} else static if(T.length == 8) {
				auto res1 = Sleef_finz_sincosd4_u10avx2(pack_simd(vector[0..4]));
				auto res2 = Sleef_finz_sincosd4_u10avx2(pack_simd(vector[4..8]));
				result[0][0..4] = unpack_simd(res1[0]);
				result[0][4..8] = unpack_simd(res2[0]);

				result[1][0..4] = unpack_simd(res1[1]);
				result[1][4..8] = unpack_simd(res2[1]);

			} else static if(T.length == 4) {
				auto res = Sleef_finz_sincosd4_u10avx2(pack_simd(vector));

				result[0][] = unpack_simd(res[0]);
				result[1][] = unpack_simd(res[1]);
			}
		} else {
			version(D_AVX) {
				pragma(msg, "avx sincos");
				static if(T.length == 16) {
					auto res1 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[0..2]));
					auto res2 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[2..4]));
					auto res3 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[4..6]));
					auto res4 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[6..8]));
					auto res5 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[8..10]));
					auto res6 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[10..12]));
					auto res7 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[12..14]));
					auto res8 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[14..$]));

					result[0][0..2] = unpack_simd(res1[0]);
					result[0][2..4] = unpack_simd(res2[0]);
					result[0][4..6] = unpack_simd(res3[0]);
					result[0][6..8] = unpack_simd(res4[0]);
					result[0][8..10] = unpack_simd(res5[0]);
					result[0][10..12] = unpack_simd(res6[0]);
					result[0][12..14] = unpack_simd(res7[0]);
					result[0][14..$] = unpack_simd(res8[0]);

					result[1][0..2] = unpack_simd(res1[1]);
					result[1][2..4] = unpack_simd(res2[1]);
					result[1][4..6] = unpack_simd(res3[1]);
					result[1][6..8] = unpack_simd(res4[1]);
					result[1][8..10] = unpack_simd(res5[1]);
					result[1][10..12] = unpack_simd(res6[1]);
					result[1][12..14] = unpack_simd(res7[1]);
					result[1][14..$] = unpack_simd(res8[1]);
				} else static if(T.length == 8) {
					auto res1 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[0..2]));
					auto res2 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[2..4]));
					auto res3 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[4..6]));
					auto res4 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[6..8]));

					result[0][0..2] = unpack_simd(res1[0]);
					result[0][2..4] = unpack_simd(res2[0]);
					result[0][4..6] = unpack_simd(res3[0]);
					result[0][6..8] = unpack_simd(res4[0]);

					result[1][0..2] = unpack_simd(res1[1]);
					result[1][2..4] = unpack_simd(res2[1]);
					result[1][4..6] = unpack_simd(res3[1]);
					result[1][6..8] = unpack_simd(res4[1]);
				} else static if(T.length == 4) {
					auto res1 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[0..2]));
					auto res2 = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector[2..4]));

					result[0][0..2] = unpack_simd(res1[0]);
					result[0][2..4] = unpack_simd(res2[0]);

					result[1][0..2] = unpack_simd(res1[1]);
					result[1][2..4] = unpack_simd(res2[1]);
				} else static if(T.length == 2) {
					auto res = Sleef_cinz_sincosd2_u10sse4(pack_simd(vector));

					result[0][] = unpack_simd(res[0]);
					result[1][] = unpack_simd(res[1]);
				}

			} else {
				version(X86_64) {
					pragma(msg, "sse sincos");
					static if(T.length == 8) {
						auto res1 = Sleef_cinz_sincosd2_u10sse2(pack_simd(vector[0..2]));
						auto res2 = Sleef_cinz_sincosd2_u10sse2(pack_simd(vector[2..4]));
						auto res3 = Sleef_cinz_sincosd2_u10sse2(pack_simd(vector[4..6]));
						auto res4 = Sleef_cinz_sincosd2_u10sse2(pack_simd(vector[6..8]));

						result[0][0..2] = unpack_simd(res1[0]);
						result[0][2..4] = unpack_simd(res2[0]);
						result[0][4..6] = unpack_simd(res3[0]);
						result[0][6..8] = unpack_simd(res4[0]);

						result[1][0..2] = unpack_simd(res1[1]);
						result[1][2..4] = unpack_simd(res2[1]);
						result[1][4..6] = unpack_simd(res3[1]);
						result[1][6..8] = unpack_simd(res4[1]);

					} else static if(T.length == 4) {
						auto res1 = Sleef_cinz_sincosd2_u10sse2(pack_simd(vector[0..2]));
						auto res2 = Sleef_cinz_sincosd2_u10sse2(pack_simd(vector[2..4]));

						result[0][0..2] = unpack_simd(res1[0]);
						result[0][2..4] = unpack_simd(res2[0]);

						result[1][0..2] = unpack_simd(res1[1]);
						result[1][2..4] = unpack_simd(res2[1]);
					} else static if(T.length == 2) {
						auto res = Sleef_cinz_sincosd2_u10sse2(pack_simd(vector));

						result[0][] = unpack_simd(res[0]);
						result[1][] = unpack_simd(res[1]);
					}
				} else {
					foreach(idx; 0..T.length) {
						result[0][idx] = std.math.sin(vector[idx]);
						result[1][idx] = std.math.cos(vector[idx]);
					}
				}
			}
		}
	} else {
		foreach(idx; 0..T.length) {
			result[0][idx] = std.math.sin(vector[idx]);
			result[1][idx] = std.math.cos(vector[idx]);
		}
	}
	return result;
}

@nogc T sin(T)(auto ref T vector) if(isStaticArray!T) {
	static import std.math;
	Unqual!T result;

	import std.stdio : writeln;

	//version(LDC) {
	static if(use_sleef) {
		version(D_AVX2) {
			pragma(msg, "avx2 sin");
			static if(T.length == 16) {
				result[0..4] = unpack_simd(Sleef_finz_sind4_u10avx2(pack_simd(vector[0..4])));
				result[4..8] = unpack_simd(Sleef_finz_sind4_u10avx2(pack_simd(vector[4..8])));
				result[8..12] = unpack_simd(Sleef_finz_sind4_u10avx2(pack_simd(vector[8..12])));
				result[12..$] = unpack_simd(Sleef_finz_sind4_u10avx2(pack_simd(vector[12..$])));
			} else static if(T.length == 8) {
				result[0..4] = unpack_simd(Sleef_finz_sind4_u10avx2(pack_simd(vector[0..4])));
				result[4..$] = unpack_simd(Sleef_finz_sind4_u10avx2(pack_simd(vector[4..$])));
			} else static if(T.length == 4) {
				result[] = unpack_simd(Sleef_finz_sind4_u10avx2(pack_simd(vector)));
			}
		} else {
			version(D_AVX) {
				pragma(msg, "avx sin");
				static if(T.length == 16) {
					result[0..2] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[4..6])));
					result[6..8] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[6..8])));
					result[8..10] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[8..10])));
					result[10..12] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[10..12])));
					result[12..14] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[12..14])));
					result[14..$] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[14..$])));
				} else static if(T.length == 8) {
					result[0..2] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[4..6])));
					result[6..$] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[6..$])));
				} else static if(T.length == 4) {
					result[0..2] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[0..2])));
					result[2..$] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector[2..$])));
				} else static if(T.length == 2) {
					result[] = unpack_simd(Sleef_cinz_sind2_u10sse4(pack_simd(vector)));
				}
			} else {
				version(X86_64) {
					pragma(msg, "sse sin");
					static if(T.length == 8) {
						result[0..2] = unpack_simd(Sleef_cinz_sind2_u10sse2(pack_simd(vector[0..2])));
						result[2..4] = unpack_simd(Sleef_cinz_sind2_u10sse2(pack_simd(vector[2..4])));
						result[4..6] = unpack_simd(Sleef_cinz_sind2_u10sse2(pack_simd(vector[4..6])));
						result[6..$] = unpack_simd(Sleef_cinz_sind2_u10sse2(pack_simd(vector[6..$])));
					} else static if(T.length == 4) {
						result[0..2] = unpack_simd(Sleef_cinz_sind2_u10sse2(pack_simd(vector[0..2])));
						result[2..$] = unpack_simd(Sleef_cinz_sind2_u10sse2(pack_simd(vector[2..$])));
					} else static if(T.length == 2) {
						result[] = unpack_simd(Sleef_cinz_sind2_u10sse2(pack_simd(vector)));
					}
				} else {
					foreach(idx; 0..T.length) {
						result[idx] = std.math.sin(vector[idx]);
					}
				}
			}
		}
	} else {
		foreach(idx; 0..T.length) {
			result[idx] = std.math.sin(vector[idx]);
		}
	}
	return result;
}

@nogc T tan(T)(auto ref T vector) if(isStaticArray!T) {
	static import std.math;
	Unqual!T result;
	foreach(idx; 0..T.length) {
		result[idx] = std.math.tan(vector[idx]);
	}
	return result;
}

@nogc T atan(T)(auto ref T vector) if(isStaticArray!T) {
	static import std.math;
	Unqual!T result;

	import std.stdio : writeln;

	//version(LDC) {
	static if(use_sleef) {
		version(D_AVX2) {
			pragma(msg, "avx2 atan");
			static if(T.length == 16) {
				result[0..4] = unpack_simd(Sleef_finz_atand4_u10avx2(pack_simd(vector[0..4])));
				result[4..8] = unpack_simd(Sleef_finz_atand4_u10avx2(pack_simd(vector[4..8])));
				result[8..12] = unpack_simd(Sleef_finz_atand4_u10avx2(pack_simd(vector[8..12])));
				result[12..$] = unpack_simd(Sleef_finz_atand4_u10avx2(pack_simd(vector[12..$])));
			} else static if(T.length == 8) {
				result[0..4] = unpack_simd(Sleef_finz_atand4_u10avx2(pack_simd(vector[0..4])));
				result[4..$] = unpack_simd(Sleef_finz_atand4_u10avx2(pack_simd(vector[4..$])));
			} else static if(T.length == 4) {
				result[] = unpack_simd(Sleef_finz_atand4_u10avx2(pack_simd(vector)));
			}
		} else {
			version(D_AVX) {
				pragma(msg, "avx atan");
				static if(T.length == 16) {
					result[0..2] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[4..6])));
					result[6..8] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[6..8])));
					result[8..10] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[8..10])));
					result[10..12] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[10..12])));
					result[12..14] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[12..14])));
					result[14..$] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[14..$])));
				} else static if(T.length == 8) {
					result[0..2] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[4..6])));
					result[6..$] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[6..$])));
				} else static if(T.length == 4) {
					result[0..2] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[0..2])));
					result[2..$] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector[2..$])));
				} else static if(T.length == 2) {
					result[] = unpack_simd(Sleef_cinz_atand2_u10sse4(pack_simd(vector)));
				}
			} else {
				version(X86_64) {
					pragma(msg, "sse atan");
					static if(T.length == 8) {
						result[0..2] = unpack_simd(Sleef_cinz_atand2_u10sse2(pack_simd(vector[0..2])));
						result[2..4] = unpack_simd(Sleef_cinz_atand2_u10sse2(pack_simd(vector[2..4])));
						result[4..6] = unpack_simd(Sleef_cinz_atand2_u10sse2(pack_simd(vector[4..6])));
						result[6..$] = unpack_simd(Sleef_cinz_atand2_u10sse2(pack_simd(vector[6..$])));
					} else static if(T.length == 4) {
						result[0..2] = unpack_simd(Sleef_cinz_atand2_u10sse2(pack_simd(vector[0..2])));
						result[2..$] = unpack_simd(Sleef_cinz_atand2_u10sse2(pack_simd(vector[2..$])));
					} else static if(T.length == 2) {
						result[] = unpack_simd(Sleef_cinz_atand2_u10sse2(pack_simd(vector)));
					}
				} else {
					foreach(idx; 0..T.length) {
						result[idx] = std.math.atan(vector[idx]);
					}
				}
			}
		}
	} else {
		foreach(idx; 0..T.length) {
			result[idx] = std.math.atan(vector[idx]);
		}
	}
	return result;
}

@nogc T atan2(T)(auto ref T vector1, auto ref T vector2) if(isStaticArray!T) {
	static import std.math;
	Unqual!T result;

	import std.stdio : writeln;

	//version(LDC) {
	static if(use_sleef) {
		version(D_AVX2) {
			pragma(msg, "avx2 atan2");
			static if(T.length == 16) {
				result[0..4] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[0..4]), pack_simd(vector2[0..4])));
				result[4..8] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[4..8]), pack_simd(vector2[4..8])));
				result[8..12] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[8..12]), pack_simd(vector2[8..12])));
				result[12..$] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[12..$]), pack_simd(vector2[12..$])));
			} else static if(T.length == 8) {
				result[0..4] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[0..4]), pack_simd(vector2[0..4])));
				result[4..$] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[4..$]), pack_simd(vector2[4..$])));
			} else static if(T.length == 4) {
				result[] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1), pack_simd(vector2)));
			}
		} else {
			version(D_AVX) {
				pragma(msg, "avx atan2");
				static if(T.length == 16) {
					result[0..2] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[0..2]), pack_simd(vector2[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[2..4]), pack_simd(vector2[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[4..6]), pack_simd(vector2[4..6])));
					result[6..8] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[6..8]), pack_simd(vector2[6..8])));
					result[8..10] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[8..10]), pack_simd(vector2[8..10])));
					result[10..12] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[10..12]), pack_simd(vector2[10..12])));
					result[12..14] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[12..14]), pack_simd(vector2[12..14])));
					result[14..$] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[14..$]), pack_simd(vector2[14..$])));
				} else static if(T.length == 8) {
					result[0..2] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[0..2]), pack_simd(vector2[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[2..4]), pack_simd(vector2[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[4..6]), pack_simd(vector2[4..6])));
					result[6..$] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[6..$]), pack_simd(vector2[6..$])));
				} else static if(T.length == 4) {
					result[0..2] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[0..2]), pack_simd(vector2[0..2])));
					result[2..$] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[2..$]), pack_simd(vector2[2..$])));
				} else static if(T.length == 2) {
					result[] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1), pack_simd(vector2)));
				}
			} else {
				version(X86_64) {
					pragma(msg, "sse atan2");
					static if(T.length == 8) {
						result[0..2] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[0..2]), pack_simd(vector2[0..2])));
						result[2..4] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[2..4]), pack_simd(vector2[2..4])));
						result[4..6] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[4..6]), pack_simd(vector2[4..6])));
						result[6..$] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[6..$]), pack_simd(vector2[6..$])));
					} else static if(T.length == 4) {
						result[0..2] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[0..2]), pack_simd(vector2[0..2])));
						result[2..$] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[2..$]), pack_simd(vector2[2..$])));
					} else static if(T.length == 2) {
						result[] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1), pack_simd(vector2)));
					}
				} else {
					foreach(idx; 0..T.length) {
						result[idx] = std.math.atan2(vector1[idx], vector2[idx]);
					}
				}
			}
		}
	} else {
		foreach(idx; 0..T.length) {
			result[idx] = std.math.atan2(vector1[idx], vector2[idx]);
		}
	}
	return result;
}

@nogc T atan2(T)(immutable T vector1, immutable T vector2) if(isStaticArray!T) {
	static import std.math;
	Unqual!T result;

	import std.stdio : writeln;

	//version(LDC) {
	static if(use_sleef) {
		version(D_AVX2) {
			pragma(msg, "avx2 atan2");
			static if(T.length == 16) {
				result[0..4] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[0..4]), pack_simd(vector2[0..4])));
				result[4..8] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[4..8]), pack_simd(vector2[4..8])));
				result[8..12] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[8..12]), pack_simd(vector2[8..12])));
				result[12..$] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[12..$]), pack_simd(vector2[12..$])));
			} else static if(T.length == 8) {
				result[0..4] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[0..4]), pack_simd(vector2[0..4])));
				result[4..$] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1[4..$]), pack_simd(vector2[4..$])));
			} else static if(T.length == 4) {
				result[] = unpack_simd(Sleef_finz_atan2d4_u10avx2(pack_simd(vector1), pack_simd(vector2)));
			}
		} else {
			version(D_AVX) {
				pragma(msg, "avx atan2");
				static if(T.length == 16) {
					result[0..2] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[0..2]), pack_simd(vector2[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[2..4]), pack_simd(vector2[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[4..6]), pack_simd(vector2[4..6])));
					result[6..8] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[6..8]), pack_simd(vector2[6..8])));
					result[8..10] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[8..10]), pack_simd(vector2[8..10])));
					result[10..12] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[10..12]), pack_simd(vector2[10..12])));
					result[12..14] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[12..14]), pack_simd(vector2[12..14])));
					result[14..$] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[14..$]), pack_simd(vector2[14..$])));
				} else static if(T.length == 8) {
					result[0..2] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[0..2]), pack_simd(vector2[0..2])));
					result[2..4] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[2..4]), pack_simd(vector2[2..4])));
					result[4..6] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[4..6]), pack_simd(vector2[4..6])));
					result[6..$] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[6..$]), pack_simd(vector2[6..$])));
				} else static if(T.length == 4) {
					result[0..2] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[0..2]), pack_simd(vector2[0..2])));
					result[2..$] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1[2..$]), pack_simd(vector2[2..$])));
				} else static if(T.length == 2) {
					result[] = unpack_simd(Sleef_cinz_atan2d2_u10sse4(pack_simd(vector1), pack_simd(vector2)));
				}
			} else {
				version(X86_64) {
					pragma(msg, "sse atan2");
					static if(T.length == 8) {
						result[0..2] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[0..2]), pack_simd(vector2[0..2])));
						result[2..4] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[2..4]), pack_simd(vector2[2..4])));
						result[4..6] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[4..6]), pack_simd(vector2[4..6])));
						result[6..$] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[6..$]), pack_simd(vector2[6..$])));
					} else static if(T.length == 4) {
						result[0..2] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[0..2]), pack_simd(vector2[0..2])));
						result[2..$] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1[2..$]), pack_simd(vector2[2..$])));
					} else static if(T.length == 2) {
						result[] = unpack_simd(Sleef_cinz_atan2d2_u10sse2(pack_simd(vector1), pack_simd(vector2)));
					}
				} else {
					foreach(idx; 0..T.length) {
						result[idx] = std.math.atan2(vector1[idx], vector2[idx]);
					}
				}
			}
		}
	} else {
		foreach(idx; 0..T.length) {
			result[idx] = std.math.atan2(vector1[idx], vector2[idx]);
		}
	}
	return result;
}
