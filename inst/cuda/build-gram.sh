#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
module load gcc/13.4.0 cuda/12.9.1
cuda_root=$(dirname "$(dirname "$(command -v nvcc)")")
r_include="${1:-$(Rscript --vanilla -e 'cat(R.home("include"))')}"
nvcc -O2 -arch=sm_90 -shared -Xcompiler -fPIC -I"$r_include" \
    -o libbanksygram.so gram_cuda.cu -lcublas -lcusolver -lcudart \
    -Xlinker "-rpath,$cuda_root/lib64"
