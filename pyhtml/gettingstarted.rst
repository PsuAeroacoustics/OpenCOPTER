
Dependencies
============

OpenCOPTER has a number of dependencies that need to be setup and installed first. Some of these are provided as git submodules and are largely transparent to the user. If you are cloning a fresh repository run:

::

	git clone --recurse-submodules https://github.com/PsuAeroacoustics/OpenCOPTER

If the repository is already cloned, but submodules were not cloned, run the following command to acquire the submodules:

::

	git submodule update --init --recursive

Setting up the remaining dependencies is described below.

Required Dependencies
---------------------

- The LLVM D Compiler (ldc) (https://github.com/ldc-developers/ldc)
- cmake 3.24 or greater and a C++23 compiler, for the C++ bindings and libNeuralFoil
- SLEEF (https://sleef.org/), except on Apple silicon
- On Linux, OpenBLAS (https://www.openblas.net/), Lapack and Lapacke. macOS has them in its Accelerate framework

On Linux, the script ``build_linux.sh`` creates an anaconda environment with all of these, and builds the library in it. Run ``./build_linux.sh --help`` for its options.

Linux (Ubuntu)
^^^^^^^^^^^^^^
Most of these dependencies can be obtained through the apt package manager on Ubuntu. Make sure the development version of the packages are installed:

::

	sudo apt install ldc
	sudo apt install libopenblas-dev
	sudo apt install liblapack-dev
	sudo apt install liblapacke-dev

The exception to this is SLEEF. As OpenCOPTER statically links SLEEF, when configuring it with cmake, make sure that the ``-DBUILD_SHARED_LIBS=OFF`` flag is passed to cmake. OpenCOPTER expects that SLEEF is installed in ``/usr/local/lib`` which is the default prefix on linux and macOS

macOS
^^^^^
Homebrew can be used to install most of these dependencies. The exception is SLEEF, which while there is a brew formula, it doesn't build the static library. This can be built the same way as the linux version. It is expected to be installed in ``/usr/local/lib`` on macOS as well.

Using Homebrew::

	brew install dub
	brew install ldc
	brew install cmake

Windows
^^^^^^^

Unfortunately OpenCOPTER does not support Windows natively at this time. Work is being done to get support going but for the time being, WSL and WSL2 can be used to run this code using the linux directions above.

Optional Dependencies
---------------------

- libvtk

Building the library with vtk support links libvtk through the ``dependencies/vtkd`` submodule. The anaconda environment provides VTK 9.2.6. Configurations with the ``-novtk`` suffix do not need it.

Example/Validation Project Dependencies
----------------------------------------

The example ``examples/python/example.py`` expects the following python packages to be installed:

- matplotlib
- numpy

The aircraft examples and the validation cases run through OC Fly, which needs numpy, scipy, mpi4py and json5, and our PSU-WOPWOP coupling library wopwopd. That is the submodule ``oc_fly/dependencies/wopwopd``, built like OpenCOPTER with the configuration for the same version of python; ``build_linux.sh`` builds it.

Building
========

Once all the dependencies have been installed, run the following command to build the library:

::

	dub build -c library-novtk -b release --compiler=ldc2

This command builds the library without vtk support as a portable release build using the ldc compiler. There are a number of different configurations and build types that can be used.

Build Types (`-b`)
-------------------

+------------------------------------+------------------------------------------------+
| Build Type                         | Description                                    |
+====================================+================================================+
| debug                              | Basic debug mode, no optimizations.            |
+------------------------------------+------------------------------------------------+
| release                            | Portable release build.                        |
|                                    | Non-CPU specific optimizations enabled         |
+------------------------------------+------------------------------------------------+
| release-native                     | Native release build. Optimizes for host CPU   |
+------------------------------------+------------------------------------------------+
| release-native-512                 | Native release build. Optimizes for host CPU,  |
|                                    | Encourages use of AVX512 instructions,         |
|                                    | suppressing compiler instruction heuristics    |
+------------------------------------+------------------------------------------------+
| release-generic-avx                | Portable release mode with AVX enabled         |
+------------------------------------+------------------------------------------------+
| release-generic-avx2               | Portable release mode with AVX2 enabled        |
+------------------------------------+------------------------------------------------+
| release-generic-avx512f            | Portable release mode with AVX512F enabled     |
+------------------------------------+------------------------------------------------+

OpenCOPTER has been designed so that the compilers auto-vectorizer can be judiciously employed. This means that there may be large performance gains by using the `-native` build types. However it is important to note that these builds will *not* be portable.

Configurations (`-c`)
---------------------

+-------------------------------+-----------------------------------------------------------------------------+
| Configuration                 | Description                                                                 |
+===============================+=============================================================================+
| library                       | Builds the dynamic library for use with other D code.                       |
|                               | No python wrappers included                                                 |
+-------------------------------+-----------------------------------------------------------------------------+
| library-novtk                 | Builds the dynamic library for use with other D code.                       |
|                               | Python wrappers and VTK support excluded                                    |
+-------------------------------+-----------------------------------------------------------------------------+
| library-python<version>       | Builds the dynamic library for use with other D code.                       |
|                               | Python wrappers are built for the specific version of python.               |
|                               | <version> is 33 to 39 or 310 to 314, for python 3.3 to 3.14                 |
+-------------------------------+-----------------------------------------------------------------------------+
| library-python<version>-novtk | Builds the dynamic library for use with other D code. VTK support excluded. |
|                               | Python wrappers are built for the specific version of python.               |
|                               | <version> is 33 to 39 or 310 to 314, for python 3.3 to 3.14                 |
+-------------------------------+-----------------------------------------------------------------------------+

**-novtk**

The configurations that have a `-novtk` suffix disable linking to the libvtk libraries and turns OpenCOPTER vtu* functions into no-ops. This ensures that no source code changes are required when building without libvtk support.

Running the Examples
====================

All that needs to be done to run the example after libopencopter has been built with python support is running the following command in the examples/python directory::

	python3 example.py

The examples in ``examples/c`` and ``examples/cpp`` are built with ``make`` in their folders.

The aircraft examples and validation cases are input files in ``oc_fly/example``. An aircraft whose geometry file names its parameters file runs from the top folder of the repository with::

	python3 oc_fly/oc_fly --aero -input_geom oc_fly/example/helinovi.json5

The README lists the examples, the inputs of OC Fly, and the validation cases with their results.
