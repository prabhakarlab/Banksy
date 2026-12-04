#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <cusolverDn.h>
#define R_NO_REMAP
#include <Rinternals.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void check(cudaError_t status) {
    if (status != cudaSuccess)
        throw std::runtime_error(cudaGetErrorString(status));
}

void check(cublasStatus_t status) {
    if (status != CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("cuBLAS status " + std::to_string(int(status)));
}

void check(cusolverStatus_t status) {
    if (status != CUSOLVER_STATUS_SUCCESS)
        throw std::runtime_error("cuSOLVER status " + std::to_string(int(status)));
}

template<class T>
class Buffer {
public:
    explicit Buffer(size_t count) : count_(count) {
        if (count_) check(cudaMalloc(&ptr, count_ * sizeof(T)));
    }
    Buffer(const Buffer&) = delete;
    ~Buffer() { if (ptr) cudaFree(ptr); }

    void upload(const T* host) {
        if (count_) check(cudaMemcpy(ptr, host, count_ * sizeof(T), cudaMemcpyHostToDevice));
    }
    void download(T* host) const {
        check(cudaMemcpy(host, ptr, count_ * sizeof(T), cudaMemcpyDeviceToHost));
    }
    void zero() { check(cudaMemset(ptr, 0, count_ * sizeof(T))); }
    T* ptr = nullptr;

private:
    size_t count_;
};

class Blas {
public:
    Blas() { check(cublasCreate(&handle)); }
    ~Blas() { cublasDestroy(handle); }
    cublasHandle_t handle;
};

class Solver {
public:
    Solver() { check(cusolverDnCreate(&handle)); }
    ~Solver() { cusolverDnDestroy(handle); }
    cusolverDnHandle_t handle;
};

int sparse_entries(SEXP offsets) {
    return INTEGER(offsets)[XLENGTH(offsets) - 1];
}

struct SparseSample {
    SparseSample(SEXP x_indices, SEXP x_offsets, SEXP x_values,
                 SEXP w_indices, SEXP w_offsets, SEXP w_values)
        : xi(sparse_entries(x_offsets)), xp(XLENGTH(x_offsets)),
          wi(sparse_entries(w_offsets)), wp(XLENGTH(w_offsets)),
          xx(sparse_entries(x_offsets)), wx(sparse_entries(w_offsets)) {
        xi.upload(INTEGER(x_indices));
        xp.upload(INTEGER(x_offsets));
        xx.upload(REAL(x_values));
        wi.upload(INTEGER(w_indices));
        wp.upload(INTEGER(w_offsets));
        wx.upload(REAL(w_values));
    }

    Buffer<int> xi, xp, wi, wp;
    Buffer<double> xx, wx;
};

template<bool clip>
__global__ void form_blocks(const int* xi, const int* xp, const double* xx,
                            const int* wi, const int* wp, const double* wx,
                            int genes, int first, const double* mx, const double* sx,
                            const double* mh, const double* sh, double cap,
                            double* x_block, double* h_block) {
    const int cell = first + blockIdx.x;
    double* x = x_block + size_t(genes) * blockIdx.x;
    double* h = h_block + size_t(genes) * blockIdx.x;
    for (int row = threadIdx.x; row < genes; row += blockDim.x) {
        x[row] = 0.0;
        h[row] = 0.0;
    }
    __syncwarp();
    for (int p = xp[cell] + threadIdx.x; p < xp[cell + 1]; p += blockDim.x)
        x[xi[p]] = xx[p];

    // Each neighbor column has unique row indices.
    for (int edge = wp[cell]; edge < wp[cell + 1]; ++edge) {
        const int neighbor = wi[edge];
        const double weight = wx[edge];
        for (int p = xp[neighbor] + threadIdx.x; p < xp[neighbor + 1]; p += blockDim.x)
            h[xi[p]] += weight * xx[p];
        __syncwarp();
    }
    if (clip) {
        __syncwarp();
        for (int row = threadIdx.x; row < genes; row += blockDim.x) {
            x[row] = fmin((x[row] - mx[row]) / sx[row], cap);
            h[row] = fmin((h[row] - mh[row]) / sh[row], cap);
        }
    }
}

struct Moments {
    double x_sum, x_sq, h_sum, h_sq;

    __device__ void add(const Moments& other) {
        x_sum += other.x_sum;
        x_sq += other.x_sq;
        h_sum += other.h_sum;
        h_sq += other.h_sq;
    }
};

constexpr int moment_genes = 32;
constexpr int moment_threads = 8;
constexpr int moment_cells = 256;

__global__ void chunk_moments(const double* x, const double* h, int genes,
                             int cells, Moments* partials) {
    __shared__ Moments rows[moment_threads][moment_genes];
    const int gene = blockIdx.x * moment_genes + threadIdx.x;
    const int first = blockIdx.y * moment_cells;
    const int end = min(first + moment_cells, cells);
    Moments local{};
    if (gene < genes) {
        for (int cell = first + threadIdx.y; cell < end; cell += moment_threads) {
            const size_t index = size_t(cell) * genes + gene;
            const double a = x[index];
            const double b = h[index];
            local.x_sum += a;
            local.x_sq += a * a;
            local.h_sum += b;
            local.h_sq += b * b;
        }
    }
    rows[threadIdx.y][threadIdx.x] = local;
    __syncthreads();
    for (int stride = moment_threads / 2; stride > 0; stride /= 2) {
        if (threadIdx.y < stride)
            rows[threadIdx.y][threadIdx.x].add(rows[threadIdx.y + stride][threadIdx.x]);
        __syncthreads();
    }
    if (gene < genes && threadIdx.y == 0)
        partials[size_t(blockIdx.y) * genes + gene] = rows[0][threadIdx.x];
}

__device__ void add_compensated(double value, double& sum, double& correction) {
    const double adjusted = value - correction;
    const double updated = sum + adjusted;
    correction = (updated - sum) - adjusted;
    sum = updated;
}

__global__ void add_moments(const Moments* partials, int genes, int groups,
                            Moments* total, Moments* corrections) {
    const int gene = blockIdx.x * blockDim.x + threadIdx.x;
    if (gene >= genes) return;
    Moments local{};
    for (int group = 0; group < groups; ++group)
        local.add(partials[size_t(group) * genes + gene]);
    Moments& result = total[gene];
    Moments& correction = corrections[gene];
    add_compensated(local.x_sum, result.x_sum, correction.x_sum);
    add_compensated(local.x_sq, result.x_sq, correction.x_sq);
    add_compensated(local.h_sum, result.h_sum, correction.h_sum);
    add_compensated(local.h_sq, result.h_sq, correction.h_sq);
}

void moments(const SparseSample& sample, int cells, int genes, int chunk, SEXP out) {
    const int width = std::min({cells, chunk, 4096});
    const size_t block = size_t(genes) * width;
    const int groups = (width + moment_cells - 1) / moment_cells;
    Buffer<double> x(block), h(block);
    Buffer<Moments> partials(size_t(groups) * genes), total(genes), corrections(genes);
    total.zero();
    corrections.zero();
    for (int first = 0; first < cells; ) {
        const int count = std::min(width, cells - first);
        const int count_groups = (count + moment_cells - 1) / moment_cells;
        form_blocks<false><<<count, 32>>>(sample.xi.ptr, sample.xp.ptr, sample.xx.ptr,
            sample.wi.ptr, sample.wp.ptr, sample.wx.ptr, genes, first, nullptr, nullptr,
            nullptr, nullptr, 0, x.ptr, h.ptr);
        check(cudaGetLastError());
        const dim3 grid((genes + moment_genes - 1) / moment_genes, count_groups);
        chunk_moments<<<grid, dim3(moment_genes, moment_threads)>>>(
            x.ptr, h.ptr, genes, count, partials.ptr);
        check(cudaGetLastError());
        add_moments<<<(genes + 127) / 128, 128>>>(
            partials.ptr, genes, count_groups, total.ptr, corrections.ptr);
        check(cudaGetLastError());
        first += count;
    }
    std::vector<Moments> host(genes);
    total.download(host.data());
    double* x_sum = REAL(VECTOR_ELT(out, 0));
    double* x_sq = REAL(VECTOR_ELT(out, 1));
    double* h_sum = REAL(VECTOR_ELT(out, 2));
    double* h_sq = REAL(VECTOR_ELT(out, 3));
    for (int gene = 0; gene < genes; ++gene) {
        x_sum[gene] = host[gene].x_sum;
        x_sq[gene] = host[gene].x_sq;
        h_sum[gene] = host[gene].h_sum;
        h_sq[gene] = host[gene].h_sq;
    }
}

void delete_sample(SEXP pointer) {
    delete static_cast<SparseSample*>(R_ExternalPtrAddr(pointer));
    R_ClearExternalPtr(pointer);
}

struct GramAccumulator {
    GramAccumulator(int genes, int width, double cap, SEXP mx, SEXP sx, SEXP mh, SEXP sh)
        : genes(genes), width(width), cap(cap), clip(std::isfinite(cap)),
          x(size_t(genes) * width), h(size_t(genes) * width),
          own(size_t(genes) * genes), cross(size_t(genes) * genes), nbr(size_t(genes) * genes),
          h_sum(genes), ones(clip ? 0 : width),
          d_mx(clip ? genes : 0), d_sx(clip ? genes : 0),
          d_mh(clip ? genes : 0), d_sh(clip ? genes : 0) {
        own.zero();
        cross.zero();
        nbr.zero();
        h_sum.zero();
        if (clip) {
            d_mx.upload(REAL(mx));
            d_sx.upload(REAL(sx));
            d_mh.upload(REAL(mh));
            d_sh.upload(REAL(sh));
        } else {
            std::vector<double> unit(width, 1.0);
            ones.upload(unit.data());
        }
    }

    void add(const SparseSample& sample, int cells) {
        const double one = 1.0;
        for (int first = 0; first < cells; first += width) {
            const int count = std::min(width, cells - first);
            if (clip)
                form_blocks<true><<<count, 32>>>(sample.xi.ptr, sample.xp.ptr, sample.xx.ptr,
                    sample.wi.ptr, sample.wp.ptr, sample.wx.ptr, genes, first, d_mx.ptr, d_sx.ptr,
                    d_mh.ptr, d_sh.ptr, cap, x.ptr, h.ptr);
            else
                form_blocks<false><<<count, 32>>>(sample.xi.ptr, sample.xp.ptr, sample.xx.ptr,
                    sample.wi.ptr, sample.wp.ptr, sample.wx.ptr, genes, first, nullptr, nullptr,
                    nullptr, nullptr, cap, x.ptr, h.ptr);
            check(cudaGetLastError());
            check(cublasDsyrk(blas.handle, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N,
                genes, count, &one, x.ptr, genes, &one, own.ptr, genes));
            check(cublasDgemm(blas.handle, CUBLAS_OP_N, CUBLAS_OP_T, genes, genes,
                count, &one, x.ptr, genes, h.ptr, genes, &one, cross.ptr, genes));
            check(cublasDsyrk(blas.handle, CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N,
                genes, count, &one, h.ptr, genes, &one, nbr.ptr, genes));
            if (!clip)
                check(cublasDgemv(blas.handle, CUBLAS_OP_N, genes, count,
                    &one, h.ptr, genes, ones.ptr, 1, &one, h_sum.ptr, 1));
        }
    }

    void download(SEXP out) const {
        own.download(REAL(VECTOR_ELT(out, 0)));
        cross.download(REAL(VECTOR_ELT(out, 1)));
        nbr.download(REAL(VECTOR_ELT(out, 2)));
        h_sum.download(REAL(VECTOR_ELT(out, 3)));
    }

    void finish_tile() {
        if (tile) {
            check(cudaStreamSynchronize(nullptr));
            tile.reset();
        }
    }

    void add_tile(SEXP xi, SEXP xp, SEXP xx, SEXP wi, SEXP wp, SEXP wx) {
        // Let the CPU prepare the next tile while this tile runs on the GPU.
        finish_tile();
        tile = std::make_unique<SparseSample>(xi, xp, xx, wi, wp, wx);
        add(*tile, Rf_length(wp) - 1);
    }

    const int genes, width;
    const double cap;
    const bool clip;
    Buffer<double> x, h, own, cross, nbr, h_sum, ones, d_mx, d_sx, d_mh, d_sh;
    Blas blas;
    std::unique_ptr<SparseSample> tile;
};

void delete_accumulator(SEXP pointer) {
    delete static_cast<GramAccumulator*>(R_ExternalPtrAddr(pointer));
    R_ClearExternalPtr(pointer);
}

void accumulate(const SparseSample& sample, int cells, int genes, int chunk,
                SEXP mx, SEXP sx, SEXP mh, SEXP sh, double cap, SEXP out) {
    GramAccumulator accumulator(genes, std::min(cells, chunk), cap, mx, sx, mh, sh);
    accumulator.add(sample, cells);
    accumulator.download(out);
}

void project_clipped(SEXP xi, SEXP xp, SEXP xx, SEXP wi, SEXP wp, SEXP wx,
                     SEXP u, SEXP v, int chunk, SEXP mx, SEXP sx, SEXP mh,
                     SEXP sh, double cap, SEXP out) {
    const int genes = Rf_nrows(u);
    const int pcs = Rf_ncols(u);
    const int cells = Rf_length(wp) - 1;
    const int width = std::min(cells, chunk);
    const SparseSample sample(xi, xp, xx, wi, wp, wx);
    const size_t block = size_t(genes) * width;
    Buffer<double> x(block), h(block), scores(size_t(cells) * pcs);
    Buffer<double> d_u(XLENGTH(u)), d_v(XLENGTH(v));
    Buffer<double> d_mx(genes), d_sx(genes), d_mh(genes), d_sh(genes);
    d_u.upload(REAL(u));
    d_v.upload(REAL(v));
    d_mx.upload(REAL(mx));
    d_sx.upload(REAL(sx));
    d_mh.upload(REAL(mh));
    d_sh.upload(REAL(sh));

    const double one = 1.0, zero = 0.0;
    Blas blas;
    for (int first = 0; first < cells; ) {
        const int count = std::min(width, cells - first);
        form_blocks<true><<<count, 32>>>(sample.xi.ptr, sample.xp.ptr, sample.xx.ptr,
            sample.wi.ptr, sample.wp.ptr, sample.wx.ptr, genes, first, d_mx.ptr, d_sx.ptr,
            d_mh.ptr, d_sh.ptr, cap, x.ptr, h.ptr);
        check(cudaGetLastError());
        check(cublasDgemm(blas.handle, CUBLAS_OP_T, CUBLAS_OP_N, count, pcs, genes,
            &one, x.ptr, genes, d_u.ptr, genes, &zero, scores.ptr + first, cells));
        check(cublasDgemm(blas.handle, CUBLAS_OP_T, CUBLAS_OP_N, count, pcs, genes,
            &one, h.ptr, genes, d_v.ptr, genes, &one, scores.ptr + first, cells));
        first += count;
    }
    scores.download(REAL(out));
}

void eigen(SEXP gram, int npcs, SEXP out) {
    const int n = Rf_nrows(gram);
    const int first = n - npcs + 1;
    const auto vectors = CUSOLVER_EIG_MODE_VECTOR;
    const auto range = CUSOLVER_EIG_RANGE_I;
    const auto lower = CUBLAS_FILL_MODE_LOWER;
    Buffer<double> a(size_t(n) * n), values(n);
    Buffer<int> info(1);
    Solver solver;
    a.upload(REAL(gram));
    int found = 0, lwork = 0, status = 0;
    check(cusolverDnDsyevdx_bufferSize(solver.handle, vectors, range, lower, n,
        a.ptr, n, 0.0, 0.0, first, n, &found, values.ptr, &lwork));
    Buffer<double> work(lwork);
    check(cusolverDnDsyevdx(solver.handle, vectors, range, lower, n,
        a.ptr, n, 0.0, 0.0, first, n, &found, values.ptr, work.ptr, lwork, info.ptr));
    info.download(&status);
    if (status || found != npcs)
        throw std::runtime_error("status " + std::to_string(status) +
                                 ", found " + std::to_string(found));
    check(cudaMemcpy(REAL(VECTOR_ELT(out, 0)), values.ptr,
                    size_t(npcs) * sizeof(double), cudaMemcpyDeviceToHost));
    check(cudaMemcpy(REAL(VECTOR_ELT(out, 1)), a.ptr,
                    size_t(n) * npcs * sizeof(double), cudaMemcpyDeviceToHost));
}
} // namespace

extern "C" SEXP banksy_gram_cuda(SEXP xi, SEXP xp, SEXP xx, SEXP wi, SEXP wp,
    SEXP wx, SEXP genes, SEXP chunk, SEXP mx, SEXP sx, SEXP mh, SEXP sh,
    SEXP cap, SEXP out) {
    char msg[256];
    try {
        const SparseSample sample(xi, xp, xx, wi, wp, wx);
        accumulate(sample, Rf_length(wp) - 1, Rf_asInteger(genes), Rf_asInteger(chunk),
                   mx, sx, mh, sh, Rf_asReal(cap), out);
        return R_NilValue;
    } catch (const std::exception& err) {
        std::snprintf(msg, sizeof(msg), "%s", err.what());
    }
    Rf_error("Gram CUDA accumulation failed: %s", msg);
    return R_NilValue;
}

extern "C" SEXP banksy_gram_cuda_eigen(SEXP gram, SEXP npcs, SEXP out) {
    char msg[256];
    try {
        eigen(gram, Rf_asInteger(npcs), out);
        return R_NilValue;
    } catch (const std::exception& err) {
        std::snprintf(msg, sizeof(msg), "%s", err.what());
    }
    Rf_error("Gram CUDA eigendecomposition failed: %s", msg);
    return R_NilValue;
}

extern "C" SEXP banksy_gram_cuda_project_clipped(SEXP xi, SEXP xp, SEXP xx,
    SEXP wi, SEXP wp, SEXP wx, SEXP u, SEXP v, SEXP chunk, SEXP mx, SEXP sx,
    SEXP mh, SEXP sh, SEXP cap, SEXP out) {
    char msg[256];
    try {
        project_clipped(xi, xp, xx, wi, wp, wx, u, v, Rf_asInteger(chunk),
                        mx, sx, mh, sh, Rf_asReal(cap), out);
        return R_NilValue;
    } catch (const std::exception& err) {
        std::snprintf(msg, sizeof(msg), "%s", err.what());
    }
    Rf_error("Gram CUDA projection failed: %s", msg);
    return R_NilValue;
}

extern "C" SEXP banksy_gram_cuda_scale_sample(SEXP xi, SEXP xp, SEXP xx, SEXP wi, SEXP wp,
    SEXP wx, SEXP genes, SEXP chunk, SEXP out) {
    SEXP pointer = PROTECT(R_MakeExternalPtr(nullptr, R_NilValue, R_NilValue));
    char msg[256];
    try {
        auto sample = std::make_unique<SparseSample>(xi, xp, xx, wi, wp, wx);
        moments(*sample, Rf_length(wp) - 1, Rf_asInteger(genes), Rf_asInteger(chunk), out);
        R_SetExternalPtrAddr(pointer, sample.release());
        R_RegisterCFinalizerEx(pointer, delete_sample, FALSE);
        UNPROTECT(1);
        return pointer;
    } catch (const std::exception& err) {
        std::snprintf(msg, sizeof(msg), "%s", err.what());
    }
    UNPROTECT(1);
    Rf_error("Gram CUDA scaling failed: %s", msg);
    return R_NilValue;
}

extern "C" SEXP banksy_gram_cuda_free_sample(SEXP pointer) {
    delete_sample(pointer);
    return R_NilValue;
}

extern "C" SEXP banksy_gram_cuda_accumulate_sample(SEXP pointer, SEXP cells, SEXP genes,
    SEXP chunk, SEXP mx, SEXP sx, SEXP mh, SEXP sh, SEXP cap, SEXP out) {
    char msg[256];
    try {
        const auto* sample = static_cast<const SparseSample*>(R_ExternalPtrAddr(pointer));
        if (!sample) throw std::runtime_error("missing uploaded sample");
        accumulate(*sample, Rf_asInteger(cells), Rf_asInteger(genes), Rf_asInteger(chunk),
                   mx, sx, mh, sh, Rf_asReal(cap), out);
        return R_NilValue;
    } catch (const std::exception& err) {
        std::snprintf(msg, sizeof(msg), "%s", err.what());
    }
    Rf_error("Gram CUDA accumulation failed: %s", msg);
    return R_NilValue;
}

extern "C" SEXP banksy_gram_cuda_begin(SEXP genes, SEXP chunk, SEXP mx, SEXP sx,
    SEXP mh, SEXP sh, SEXP cap) {
    SEXP pointer = PROTECT(R_MakeExternalPtr(nullptr, R_NilValue, R_NilValue));
    char msg[256];
    try {
        auto accumulator = std::make_unique<GramAccumulator>(
            Rf_asInteger(genes), Rf_asInteger(chunk), Rf_asReal(cap), mx, sx, mh, sh);
        R_SetExternalPtrAddr(pointer, accumulator.release());
        R_RegisterCFinalizerEx(pointer, delete_accumulator, FALSE);
        UNPROTECT(1);
        return pointer;
    } catch (const std::exception& err) {
        std::snprintf(msg, sizeof(msg), "%s", err.what());
    }
    UNPROTECT(1);
    Rf_error("Gram CUDA accumulator setup failed: %s", msg);
    return R_NilValue;
}

extern "C" SEXP banksy_gram_cuda_add(SEXP pointer, SEXP xi, SEXP xp, SEXP xx,
    SEXP wi, SEXP wp, SEXP wx) {
    char msg[256];
    try {
        auto* accumulator = static_cast<GramAccumulator*>(R_ExternalPtrAddr(pointer));
        if (!accumulator) throw std::runtime_error("missing accumulator");
        accumulator->add_tile(xi, xp, xx, wi, wp, wx);
        return R_NilValue;
    } catch (const std::exception& err) {
        std::snprintf(msg, sizeof(msg), "%s", err.what());
    }
    Rf_error("Gram CUDA accumulator update failed: %s", msg);
    return R_NilValue;
}

extern "C" SEXP banksy_gram_cuda_end(SEXP pointer, SEXP out) {
    char msg[256];
    try {
        auto* accumulator = static_cast<GramAccumulator*>(R_ExternalPtrAddr(pointer));
        if (!accumulator) throw std::runtime_error("missing accumulator");
        accumulator->finish_tile();
        accumulator->download(out);
        return R_NilValue;
    } catch (const std::exception& err) {
        std::snprintf(msg, sizeof(msg), "%s", err.what());
    }
    Rf_error("Gram CUDA accumulator download failed: %s", msg);
    return R_NilValue;
}

extern "C" SEXP banksy_gram_cuda_free(SEXP pointer) {
    delete_accumulator(pointer);
    return R_NilValue;
}
