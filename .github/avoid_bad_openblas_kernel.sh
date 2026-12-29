#!/usr/bin/env bash
# Ubuntu 22.04's OpenBLAS 0.3.20 returns wrong matrix inverses (dgetri) with its
# Cooperlake kernels, which it picks on some CI runner CPUs. If it would pick
# them here, make the job's later steps use the SkylakeX kernels instead.
set -euo pipefail

core=$(OPENBLAS_VERBOSE=2 python3 -c "import ctypes; ctypes.CDLL('libopenblas.so.0')" 2>&1)
echo "OpenBLAS picks: $core"
if [[ "$core" == *Cooperlake* ]]; then
	echo "Using the SkylakeX kernels instead"
	echo "OPENBLAS_CORETYPE=SkylakeX" >> "$GITHUB_ENV"
fi
