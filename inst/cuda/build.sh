#!/bin/bash
# Build the optional CUDA accelerator. NOT part of R CMD INSTALL -- Banksy
# installs and runs with no CUDA present, which is deliberate: the package has
# to work on Bioconductor, laptops and CPU clusters.
#
#   BANKSY_CUSPARSE_LIB -> libbanksyspmm.so    (cpp backend, cuSPARSE SpMM)
#
# -arch=sm_90 is required, not an optimisation: the kernels use atomicAdd on
# double, which is unavailable below compute capability 6.0 and is what the
# H200 (sm_90) provides. The rpath is required too -- without it the library
# loads on a login node and then fails on a compute node with
# "libcusparse.so.12 => not found".
set -euo pipefail
cd "$(dirname "$0")"
module load gcc/13.4.0 cuda/12.9.1
CUDA_HOME="${CUDA_HOME:-$(dirname $(dirname $(which nvcc)))}"
r_include="${1:-$(Rscript --vanilla -e 'cat(R.home("include"))')}"

nvcc -O2 -arch=sm_90 -shared -Xcompiler -fPIC -I"$r_include" \
    -o libbanksyspmm.so spmm_cusparse.cu \
    -lcusparse -lcudart -Xlinker "-rpath,${CUDA_HOME}/lib64"

echo "built:"
printf "  %-22s missing deps: %s\n" libbanksyspmm.so "$(ldd libbanksyspmm.so | grep -c 'not found')"
