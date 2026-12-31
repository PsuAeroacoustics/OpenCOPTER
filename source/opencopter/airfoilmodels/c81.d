module opencopter.airfoilmodels.c81;

import opencopter.airfoilmodels;
import opencopter.config;
import opencopter.math;
import opencopter.memory;

import std.stdio;
import std.array;
import std.math;
import std.algorithm;
import std.range;
import std.conv;
import std.exception : enforce;

size_t findindx(double[] array, double query) {
    // find index of the greatest element less then query. Queries past the
    // last breakpoint use the last interval, mirroring how queries before the
    // first breakpoint use the first one.
    size_t indx = array.length >= 2 ? array.length - 2 : 0;
    foreach(i, ref a; array.enumerate) {
        if (a > query) {
            if(i > 0) {
                indx = i - 1;
            } else {
                indx = 0;
            }
            
            break;
        }
    }
    return indx;
}

final class Coefftable {
    double[] aoa;
    double[] mach;
    double[][] vals;
    double alpha_query;
    double mach_query;

    this(double[] aoa, double[] mach, double[][] vals)
    {
        enforce(aoa.length > 0 && mach.length > 0, "a C81 table needs an angle of attack and a Mach number");
        enforce(vals.length == aoa.length && vals.all!(row => row.length == mach.length), "a C81 table needs a value at every angle of attack and Mach number");
        // One Mach number, or one angle, holds at all.
        if(mach.length == 1) {
            mach = [mach[0], mach[0] + 1];
            vals = vals.map!(row => [row[0], row[0]]).array;
        }
        if(aoa.length == 1) {
            aoa = [aoa[0], aoa[0] + 1];
            vals = [vals[0], vals[0]];
        }
        this.aoa = aoa;
        this.mach = mach;
        this.vals = vals;
    }

    auto interpolation(double alpha_query, double mach_query) {
        alpha_query *= (180.0/PI);
        double val_req;
        if (canFind(aoa, alpha_query) && canFind(mach, mach_query)) {
            //debug writeln("Requaired Angle of attack and Mach number are in the file");
            immutable alpha_indx = countUntil(aoa[], alpha_query);
            immutable mach_indx = countUntil(mach[], mach_query);
            val_req = vals[alpha_indx][mach_indx];
        } else if (canFind(aoa, alpha_query)) {
            //debug writeln("Requaired Angle of attack is in the file");
            
            immutable alpha_indx = countUntil(aoa[], alpha_query);
            debug writeln(aoa[alpha_indx]);
            
            immutable mach_indx = findindx(mach[], mach_query);
            //debug writeln(mach[mach_indx], '\t', mach[mach_indx + 1]);

            //debug writeln(vals[alpha_indx][mach_indx + 1], "\t", vals[alpha_indx][mach_indx]);

            val_req = ((vals[alpha_indx][mach_indx + 1] - vals[alpha_indx][mach_indx]) /
                    (mach[mach_indx + 1] - mach[mach_indx])) * (mach_query - mach[mach_indx]) + vals[alpha_indx][mach_indx];
        } else if (canFind(mach, mach_query)) {
            //debug writeln("Requaired Mach number is in the file");
            
            immutable mach_indx = countUntil(mach[], mach_query);
            debug writeln(this.mach[mach_indx]);
            
            immutable alpha_indx = findindx(aoa, alpha_query);
            debug writeln(aoa[alpha_indx], aoa[alpha_indx + 1]);
            
            val_req = ((vals[alpha_indx + 1][mach_indx] - vals[alpha_indx][mach_indx]) /
                    (aoa[alpha_indx + 1] - aoa[alpha_indx])) * (alpha_query - aoa[alpha_indx]) + vals[alpha_indx][mach_indx];
        } else {
            //debug writeln("Interpolating through the data");
            
            immutable alpha_indx = findindx(aoa[], alpha_query);
            //debug writeln(aoa[alpha_indx], aoa[alpha_indx + 1]);
            
            immutable mach_indx = findindx(mach[], mach_query);
            //debug writeln(mach[mach_indx], mach[mach_indx + 1]);
            
            double val_intr1 = ((vals[alpha_indx + 1][mach_indx] - vals[alpha_indx][mach_indx]) /
                    (aoa[alpha_indx + 1] - aoa[alpha_indx])) * (alpha_query - aoa[alpha_indx]) + vals[alpha_indx][mach_indx];
            double val_intr2 = ((vals[alpha_indx + 1][mach_indx + 1] - vals[alpha_indx][mach_indx + 1]) /
                    (aoa[alpha_indx + 1] - aoa[alpha_indx])) * (alpha_query - aoa[alpha_indx]) + vals[alpha_indx][mach_indx + 1];
            
            val_req = ((val_intr2 - val_intr1) / (mach[mach_indx + 1] - mach[mach_indx])) * (mach_query - mach[mach_indx]) + val_intr1;
        }
        return val_req;
    }

    auto interpolation(Chunk alpha_query, Chunk mach_query) {
        Chunk val_req;
        foreach(i; 0..chunk_size) {
            val_req[i] = interpolation(alpha_query[i], mach_query[i]);
        }
        return val_req;
    }
}

class C81: AirfoilModel {

    string airfoilname;

    Coefftable CL;
    Coefftable CD;
    Coefftable CM;

    double zla;

    this(string airfoilname,
        double[] aoa_L, double[] mach_l, double[][] Cl,
        double[] aoa_D, double[] mach_d, double[][] Cd,
        double[] aoa_M, double[] mach_m, double[][] Cm)
    {

        this.airfoilname = airfoilname;
        this.CL = new Coefftable(aoa_L, mach_l, Cl);
        this.CD = new Coefftable(aoa_D, mach_d, Cd);
        // A deck without moments has none.
        this.CM = aoa_M.length == 0 || mach_m.length == 0 ? new Coefftable([0], [0], [[0]]) : new Coefftable(aoa_M, mach_m, Cm);

        import std.numeric : findRoot;

        auto f = (double a) => CL.interpolation(a, 0.1);

        zla = findRoot(f, -20*(PI/180.0), 10*(PI/180.0));
    }

    override double lift_curve_slope() {
        return 2.0*PI;
    }

    override double zero_lift_aoa() {
        return zla;
    }

    // A C81 deck tabulates its coefficients against Mach, transonic lift-slope
    // collapse included, so a Prandtl-Glauert factor must not be applied on top.
    override bool embeds_compressibility() {
        return true;
    }

    override Chunk get_Cl(Chunk alpha_query, Chunk mach_query) {
        return CL.interpolation(alpha_query, mach_query);
    }

    override Chunk get_Cd(Chunk alpha_query, Chunk mach_query) {
        return CD.interpolation(alpha_query, mach_query);
    }

    override double get_Cl(double alpha_query, double mach_query) {
        return CL.interpolation(alpha_query, mach_query);
    }

    override double get_Cd(double alpha_query, double mach_query) {
        return CD.interpolation(alpha_query, mach_query);
    }

    /++
     +  Mach number for the drag lookup with transonic tip relief: the deck's
     +  drag rise is delayed near the tip by looking the drag up at
     +  M - dmach, the same effective Mach the drag-divergence model sees.
     +  Lift is looked up at the true Mach. The relief never takes the lookup
     +  below the deck's first Mach breakpoint, where the table would
     +  extrapolate.
     +/
    private double relieved_mach(double mach, double tip_relief_dmach) {
        if(!(tip_relief_dmach > 0.0)) return mach;
        import std.algorithm : max, min;
        return max(mach - tip_relief_dmach, min(mach, CD.mach[0]));
    }

    override double get_Cd_at(double alpha_query, FlowConditions conditions) {
        return get_Cd(alpha_query, relieved_mach(conditions.mach, conditions.tip_relief_dmach));
    }

    override Chunk get_Cd_at(Chunk alpha_query, ref const ChunkFlowConditions conditions) {
        Chunk mach;
        foreach(i; 0..chunk_size) mach[i] = relieved_mach(conditions.mach[i], conditions.tip_relief_dmach[i]);
        return get_Cd(alpha_query, mach);
    }

    override Chunk get_Cm(Chunk alpha_query, Chunk mach_query) {
        return CM.interpolation(alpha_query, mach_query);
    }

    override double get_Cm(double alpha_query, double mach_query) {
        return CM.interpolation(alpha_query, mach_query);
    }
}

auto load_c81_file(string filename) {
    /*reads airfoil tabel from C81 formatted File*/
    bool multilinedata = false;
    auto file = File(filename, "r");
    debug writeln("file loaded");
    auto blade_param = to!(double[])(split(file.readln));
    //double nfoil = blade_param[0]; // number of airfoils
    double ithick = blade_param[1];
    // read past af xsections (unused)
    file.readln;
    //double[] xfoil = to!(double[])(split(file.readln)); // location of airfoil sections
    if (ithick == 0)
    {
        // read past thickness line (unused)
        file.readln;
        //double[] thickness = to!(double[])(split(file.readln)); // max thickness of airfoil at the section
    }
    // read past comment lines
    file.readln;
    file.readln;
    auto header = file.readln;
    //writeln(header[31..33]);
    string airfoilname = to!string(header[0 .. 30]);
    int nmach_l = to!int(header[30 .. 32]);
    int naoa_L = to!int(header[32 .. 34]);
    int nmach_d = to!int(header[34 .. 36]);
    int naoa_D = to!int(header[36 .. 38]);
    int nmach_m = to!int(header[38 .. 40]);
    int naoa_M = to!int(header[40 .. 42]);

    debug writeln("nmach_l: ", nmach_l, " naoa_L: ", naoa_L);
    debug writeln("nmach_d: ", nmach_d, " naoa_D: ", naoa_D);
    debug writeln("nmach_m: ", nmach_m, " naoa_M: ", naoa_M);

    // lift
    // if (nmach_l > 9)
    // {
    //     multilinedata = true;
    // }
    // read mach number
    double[] mach_l = to!(double[])(split(file.readln));
    multilinedata = mach_l.length < nmach_l;

    if (multilinedata)
    {
        mach_l = (mach_l ~ to!(double[])(split(file.readln)));
    }
    //writeln(mach_l[0]);
    // read alpha and Cl
    double[] aoa_L = new double[naoa_L];
    double[][] CL = new double[][](naoa_L, nmach_l);
    for (int i = 0; i < naoa_L; i++)
    {
        double[] line = split(file.readln).map!(x => to!double(x)).array;
        if (multilinedata)
        //if (line.length < (nmach_l + 1))
        {
            line = (line ~ split(file.readln).map!(x => to!double(x)).array);
        }
        aoa_L[i] = line[0];
        CL[i][0 .. $] = line[1 .. $];
    }
    //writeln(naoa_L);
    //writeln(CL[38][0..$]);
    //multilinedata = false;
    debug writeln("Read the Cl data successfully");
    debug writeln("aoa table: \n ", aoa_L);
    // Drag
    // if (nmach_d > 9)
    // {
    //     multilinedata = true;
    // }
    // read mach number
    double[] mach_d = to!(double[])(split(file.readln));
    multilinedata = mach_d.length < nmach_d;
    if (multilinedata)
    {
        mach_d = (mach_d ~ to!(double[])(split(file.readln)));
    }
    // read alpha and Cd
    double[] aoa_D = new double[naoa_D];
    double[][] CD = new double[][](naoa_D, nmach_d);
    for (int i = 0; i < naoa_D; i++)
    {
        double[] line = to!(double[])(split(file.readln));
        if (multilinedata)
        //if (line.length < (nmach_d + 1))
        {
            line = (line ~ to!(double[])(split(file.readln)));
        }
        aoa_D[i] = line[0];
        CD[i][0 .. $] = line[1 .. $];
    }
    multilinedata = false;
    debug writeln(naoa_D);
    debug writeln(CD.length);

    debug writeln("Read the Cd data successfully");
    // Moment
    // if (nmach_m > 9)
    // {
    //     debug writeln("Moment is multiline");
    //     multilinedata = true;
    // }
    // read mach number
    double[] mach_m = to!(double[])(split(file.readln));
    multilinedata = mach_m.length < nmach_m;
    if (multilinedata)
    {
        mach_m = (mach_m ~ to!(double[])(split(file.readln)));
    }
    // read alpha and Cm
    double[] aoa_M = new double[naoa_M];
    double[][] CM = new double[][](naoa_M, nmach_m);
    for (int i = 0; i < naoa_M; i++)
    {
        double[] line = to!(double[])(split(file.readln));
        if(multilinedata)
        //if (line.length < (nmach_m + 1))
        {
            line = (line ~ to!(double[])(split(file.readln)));
        }
        aoa_M[i] = line[0];
        CM[i][0 .. $] = line[1 .. $];
    }
    debug writeln("Read the Cm data successfully");
    return new C81(airfoilname,
        aoa_L, mach_l, CL,
        aoa_D, mach_d, CD,
        aoa_M, mach_m, CM
    );
}

unittest {
	// Past the last Mach breakpoint the lookup extrapolates from the last
	// interval, as it does before the first one.
	assert(findindx([0.0, 0.3, 0.5, 0.7], 0.8) == 2);
}

unittest {
	import std.math : isClose, PI;
	// A deck whose drag rises with Mach: tip relief looks the drag up at the
	// relieved Mach, leaves lift alone and stops at the first breakpoint.
	double[] aoa = [-10.0, 10.0];
	double[] mach = [0.3, 0.7, 0.9];
	double[][] cl = [[-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]];
	double[][] cd = [[0.01, 0.02, 0.10], [0.01, 0.02, 0.10]];
	auto deck = new C81("test", aoa, mach, cl, aoa, mach, cd, aoa, mach, cl);

	immutable alpha = 2.0*PI/180.0;
	assert(isClose(deck.get_Cd_at(alpha, FlowConditions(0.85, double.nan, 0.0)), 0.08));
	assert(isClose(deck.get_Cd_at(alpha, FlowConditions(0.85, double.nan, 0.08)), deck.get_Cd(alpha, 0.77)));
	assert(isClose(deck.get_Cl_at(alpha, FlowConditions(0.85, double.nan, 0.08)), deck.get_Cl(alpha, 0.85)));
	// Relief stops at the first breakpoint, and never raises the Mach.
	assert(isClose(deck.get_Cd_at(alpha, FlowConditions(0.32, double.nan, 0.08)), deck.get_Cd(alpha, 0.30)));
	assert(isClose(deck.get_Cd_at(alpha, FlowConditions(0.20, double.nan, 0.08)), deck.get_Cd(alpha, 0.20)));

	ChunkFlowConditions conditions;
	conditions.mach[] = 0.85;
	conditions.tip_relief_dmach[] = 0.08;
	Chunk alphas = alpha;
	immutable chunk_cd = deck.get_Cd_at(alphas, conditions);
	assert(isClose(chunk_cd[0], deck.get_Cd(alpha, 0.77)));
}

unittest {
	import std.exception : assertThrown;
	import std.math : isClose, PI;
	// One Mach number holds at all, and a deck may leave the moments out.
	double[] aoa = [-10.0, 10.0];
	auto deck = new C81("test", aoa, [0.3], [[-1.0], [1.0]], aoa, [0.3, 0.9], [[0.01, 0.03], [0.01, 0.03]], [], [], []);
	foreach(mach; [0.0, 0.3, 0.8]) assert(isClose(deck.get_Cl(5.0*PI/180.0, mach), 0.5));
	assert(isClose(deck.get_Cd(0.0, 0.6), 0.02));
	assert(deck.get_Cm(0.1, 0.5) == 0);
	assertThrown(new Coefftable(aoa, [0.3, 0.9], [[-1.0], [1.0]]));
}
