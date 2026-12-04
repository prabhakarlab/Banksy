// Optional cuSPARSE acceleration for the BANKSY lazy operator (cpp backend).
//
// The Krylov path spends ~282 iterations on sparse matvecs against X and W.
// Those are bandwidth-bound: measured 59 GB per matvec in 3.94 s at 25M on
// 8 CPUs, i.e. ~15 GB/s. An H200 has 4.8 TB/s of HBM, so moving the matvecs
// to the device is worth roughly two orders of magnitude -- provided the
// sparse operands stay RESIDENT.
//
// That residency is the whole point. A previous CUDA attempt was abandoned as
// "transfer-bound: 250 ms sparse CPU->GPU transfer vs ~5 ms matmul", because
// it shipped the sparse matrices every matvec. Here X and W are uploaded once
// at init and only the Lanczos vectors cross PCIe: n*k doubles per call, 200 MB
// at 25M, ~8 ms. Over 282 iterations that is seconds, not hours.
//
// Memory ceiling: the operator is ~2,344 B/cell, so 141 GB of HBM holds about
// 60M cells. Past that this path is unavailable and `bpcells` takes over.
//
// Not part of the R package build -- Banksy never links CUDA. Built by
// build.sh and dlopen'd only if BANKSY_CUSPARSE_LIB names the result.
//
// Layout note: a dgCMatrix's (i, p, x) for a ng x n_g matrix is exactly CSR
// for its transpose (n_g x ng). So each group is uploaded once as CSR for X^T
// and used with OP_NON_TRANSPOSE for the adjoint and OP_TRANSPOSE for the
// forward, avoiding any conversion.

#include <cuda_runtime.h>
#include <cusparse.h>
#include <cstdio>
#include <vector>

#define R_NO_REMAP
#include <Rinternals.h>

namespace {

struct Group {
    cusparseSpMatDescr_t Xt = nullptr;   // n_g x ng  (CSR of X^T)
    cusparseSpMatDescr_t Wt = nullptr;   // n_g x n_g (CSR of W^T)
    int *xp = nullptr, *xi = nullptr;  double *xv = nullptr;
    int *wp = nullptr, *wi = nullptr;  double *wv = nullptr;
    int *cid = nullptr;                  // 1-based global column indices
    int n_g = 0;
};

cusparseHandle_t      g_h = nullptr;
std::vector<Group>    g_grp;
int                   g_ng = 0, g_ncells = 0, g_k = 0;
double               *g_x = nullptr, *g_xg = nullptr, *g_wx = nullptr;
double               *g_own = nullptr, *g_h0 = nullptr, *g_out = nullptr;
void                 *g_buf = nullptr;  size_t g_bufsz = 0;
double               *g_mo = nullptr, *g_so = nullptr;
double               *g_mh = nullptr, *g_sh = nullptr;
double               *g_cs = nullptr, *g_tmp = nullptr;
int                   g_split = 0;

bool cu(cudaError_t e, const char* w) {
    if (e != cudaSuccess) { std::fprintf(stderr, "banksy-cusparse: %s: %s\n",
                                         w, cudaGetErrorString(e)); return false; }
    return true;
}

template <class T>
T* dev(const T* host, size_t n) {
    T* p = nullptr;
    if (!cu(cudaMalloc((void**)&p, n * sizeof(T)), "malloc")) return nullptr;
    if (!cu(cudaMemcpy(p, host, n * sizeof(T), cudaMemcpyHostToDevice), "H2D")) {
        cudaFree(p);
        return nullptr;
    }
    return p;
}

__global__ void gather_rows(const double* src, const int* cid, int n_g,
                            int k, int n_cells, double* dst) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    int total = n_g * k;
    for (; t < total; t += gridDim.x * blockDim.x) {
        int c = t % n_g, kk = t / n_g;
        dst[c + kk * n_g] = src[cid[c] - 1 + kk * n_cells];
    }
}

// colsums[kk] = sum_c x_g[c + kk*n_g]; one block per column.
__global__ void colsums(const double* xg, int n_g, int k, double* cs) {
    extern __shared__ double sh[];
    int kk = blockIdx.x;
    double acc = 0.0;
    for (int c = threadIdx.x; c < n_g; c += blockDim.x)
        acc += xg[c + kk * n_g];
    sh[threadIdx.x] = acc;
    __syncthreads();
    for (int s = blockDim.x / 2; s > 0; s >>= 1) {
        if (threadIdx.x < s) sh[threadIdx.x] += sh[threadIdx.x + s];
        __syncthreads();
    }
    if (threadIdx.x == 0) cs[kk] = sh[0];
}

// split_scale: (v - mu*cs[kk]) / sd, applied to one group's block before it
// is accumulated -- the scaling parameters vary by group, so this cannot be
// deferred until after the groups are summed.
__global__ void scale_accum(const double* src, const double* mu,
                            const double* sd, const double* cs,
                            int ng, int k, double* dst) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    int total = ng * k;
    for (; t < total; t += gridDim.x * blockDim.x) {
        int r = t % ng, kk = t / ng;
        dst[t] += (src[t] - mu[r] * cs[kk]) / sd[r];
    }
}

__global__ void accum_plain(const double* src, int n, double* dst) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    for (; t < n; t += gridDim.x * blockDim.x) dst[t] += src[t];
}

// dst = src / sd  (row-wise)
__global__ void div_rows(const double* src, const double* sd, int ng, int k,
                         double* dst) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    for (; t < ng * k; t += gridDim.x * blockDim.x)
        dst[t] = src[t] / sd[t % ng];
}

// d[kk] = sum_r mu[r] * us[r + kk*ng]
__global__ void weighted_colsums(const double* us, const double* mu, int ng,
                                 int k, double* d) {
    extern __shared__ double sh[];
    int kk = blockIdx.x;
    double acc = 0.0;
    for (int r = threadIdx.x; r < ng; r += blockDim.x)
        acc += mu[r] * us[r + kk * ng];
    sh[threadIdx.x] = acc;
    __syncthreads();
    for (int s = blockDim.x / 2; s > 0; s >>= 1) {
        if (threadIdx.x < s) sh[threadIdx.x] += sh[threadIdx.x + s];
        __syncthreads();
    }
    if (threadIdx.x == 0) d[kk] = sh[0];
}

// dst[cid[c], kk] += w * (src[c,kk] - d[kk])
__global__ void scatter_shift(const double* src, const int* cid, int n_g,
                              int k, int n_cells, const double* d, double w,
                              double* dst) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    for (; t < n_g * k; t += gridDim.x * blockDim.x) {
        int c = t % n_g, kk = t / n_g;
        atomicAdd(&dst[cid[c] - 1 + kk * n_cells], w * (src[t] - d[kk]));
    }
}

__global__ void scatter_add_rows(const double* src, const int* cid, int n_g,
                                 int k, int n_cells, double* dst) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    int total = n_g * k;
    for (; t < total; t += gridDim.x * blockDim.x) {
        int c = t % n_g, kk = t / n_g;
        atomicAdd(&dst[cid[c] - 1 + kk * n_cells], src[c + kk * n_g]);
    }
}

// C = op(A) * B  (+= if beta == 1), A sparse CSR, B/C dense column-major
bool spmm(cusparseOperation_t op, cusparseSpMatDescr_t A,
          const double* B, int bn, int bk, double* C, int cn, double beta) {
    cusparseDnMatDescr_t dB, dC;
    cusparseCreateDnMat(&dB, bn, bk, bn, (void*)B, CUDA_R_64F, CUSPARSE_ORDER_COL);
    cusparseCreateDnMat(&dC, cn, bk, cn, (void*)C, CUDA_R_64F, CUSPARSE_ORDER_COL);
    const double alpha = 1.0;
    size_t need = 0;
    cusparseSpMM_bufferSize(g_h, op, CUSPARSE_OPERATION_NON_TRANSPOSE,
                            &alpha, A, dB, &beta, dC, CUDA_R_64F,
                            CUSPARSE_SPMM_ALG_DEFAULT, &need);
    if (need > g_bufsz) {
        if (g_buf) cudaFree(g_buf);
        if (!cu(cudaMalloc(&g_buf, need), "spmm buffer")) return false;
        g_bufsz = need;
    }
    cusparseStatus_t st = cusparseSpMM(
        g_h, op, CUSPARSE_OPERATION_NON_TRANSPOSE, &alpha, A, dB, &beta, dC,
        CUDA_R_64F, CUSPARSE_SPMM_ALG_DEFAULT, g_buf);
    cusparseDestroyDnMat(dB); cusparseDestroyDnMat(dC);
    return st == CUSPARSE_STATUS_SUCCESS;
}

bool upload_group(Group& g, int cells, const int* cid,
                  const int* xi, const int* xp, const double* xv,
                  const int* wi, const int* wp, const double* wv) {
    int nnz_x = xp[cells], nnz_w = wp[cells];
    g.n_g = cells;
    g.xi = dev(xi, nnz_x); g.xv = dev(xv, nnz_x);
    g.xp = dev(xp, cells + 1);
    g.wi = dev(wi, nnz_w); g.wv = dev(wv, nnz_w);
    g.wp = dev(wp, cells + 1);
    g.cid = dev(cid, cells);
    if (!g.xi || !g.xv || !g.xp || !g.wi || !g.wv || !g.wp || !g.cid) return false;
    return cusparseCreateCsr(&g.Xt, cells, g_ng, nnz_x, g.xp, g.xi, g.xv,
                             CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I,
                             CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F) == CUSPARSE_STATUS_SUCCESS &&
           cusparseCreateCsr(&g.Wt, cells, cells, nnz_w, g.wp, g.wi, g.wv,
                             CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I,
                             CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F) == CUSPARSE_STATUS_SUCCESS;
}

template <class Upload>
int init_groups(int groups, int genes, int cells, int max_k, Upload upload) {
    if (cudaSetDevice(0) != cudaSuccess) return 99;
    if (cusparseCreate(&g_h) != CUSPARSE_STATUS_SUCCESS) return 1;
    g_ng = genes; g_ncells = cells; g_k = max_k;
    g_grp.resize(groups);
    size_t maxng = 0;
    for (int i = 0; i < groups; ++i) {
        if (!upload(i, g_grp[i])) return 2;
        if (static_cast<size_t>(g_grp[i].n_g) > maxng) maxng = g_grp[i].n_g;
    }
    if (!cu(cudaMalloc((void**)&g_x, (size_t)g_ncells * g_k * sizeof(double)), "x")) return 3;
    if (!cu(cudaMalloc((void**)&g_xg, maxng * g_k * sizeof(double)), "xg")) return 4;
    if (!cu(cudaMalloc((void**)&g_wx, maxng * g_k * sizeof(double)), "wx")) return 5;
    if (!cu(cudaMalloc((void**)&g_own, (size_t)g_ng * g_k * sizeof(double)), "own")) return 6;
    if (!cu(cudaMalloc((void**)&g_h0, (size_t)g_ng * g_k * sizeof(double)), "h0")) return 7;
    if (!cu(cudaMalloc((void**)&g_out, (size_t)g_ncells * g_k * sizeof(double)), "out")) return 8;
    return 0;
}

}  // namespace

extern "C" {

// Upload every group's X and W once. Returns 0 on success.
int banksy_sp_scaling(const int* split, const double* mu_own,
                      const double* sd_own, const double* mu_h0,
                      const double* sd_h0, const int* n_groups) {
    g_split = *split;
    if (!cu(cudaMalloc((void**)&g_cs, g_k * sizeof(double)), "cs")) return 30;
    if (!cu(cudaMalloc((void**)&g_tmp, (size_t)g_ng * g_k * sizeof(double)),
            "tmp")) return 31;
    if (!g_split) return 0;
    size_t n = (size_t)g_ng * (*n_groups);
    g_mo = dev(mu_own, n); g_so = dev(sd_own, n);
    g_mh = dev(mu_h0,  n); g_sh = dev(sd_h0,  n);
    return (g_mo && g_so && g_mh && g_sh) ? 0 : 32;
}

int banksy_sp_init(const int* n_groups, const int* ng, const int* n_cells,
                   const int* max_k,
                   const int* xi, const int* xp, const double* xv,
                   const int* wi, const int* wp, const double* wv,
                   const int* cid, const int* n_g_vec,
                   const int* nnz_x, const int* nnz_w) {
    size_t ox = 0, op = 0, ow = 0, owp = 0, oc = 0;
    return init_groups(*n_groups, *ng, *n_cells, *max_k, [&](int i, Group& g) {
        int cells = n_g_vec[i];
        bool ok = upload_group(g, cells, cid + oc, xi + ox, xp + op, xv + ox,
                               wi + ow, wp + owp, wv + ow);
        ox += nnz_x[i]; op += cells + 1;
        ow += nnz_w[i]; owp += cells + 1; oc += cells;
        return ok;
    });
}

SEXP banksy_sp_init_slots(SEXP genes, SEXP cells, SEXP max_k, SEXP x, SEXP w, SEXP groups) {
    SEXP xi = VECTOR_ELT(x, 0), xp = VECTOR_ELT(x, 1), xv = VECTOR_ELT(x, 2);
    SEXP wi = VECTOR_ELT(w, 0), wp = VECTOR_ELT(w, 1), wv = VECTOR_ELT(w, 2);
    int status = init_groups(Rf_length(groups), Rf_asInteger(genes), Rf_asInteger(cells),
                             Rf_asInteger(max_k), [&](int i, Group& g) {
        SEXP ids = VECTOR_ELT(groups, i);
        return upload_group(g, Rf_length(ids), INTEGER(ids),
            INTEGER(VECTOR_ELT(xi, i)), INTEGER(VECTOR_ELT(xp, i)), REAL(VECTOR_ELT(xv, i)),
            INTEGER(VECTOR_ELT(wi, i)), INTEGER(VECTOR_ELT(wp, i)), REAL(VECTOR_ELT(wv, i)));
    });
    return Rf_ScalarInteger(status);
}

// own/h0 (unscaled, lam = 1) for x [n_cells x k]; out is [2*ng x k].
int banksy_sp_forward(const double* x, const int* k_in, double* out) {
    const int k = *k_in;
    size_t xb = (size_t)g_ncells * k * sizeof(double);
    if (!cu(cudaMemcpy(g_x, x, xb, cudaMemcpyHostToDevice), "upload x")) return 10;
    cudaMemset(g_own, 0, (size_t)g_ng * k * sizeof(double));
    cudaMemset(g_h0,  0, (size_t)g_ng * k * sizeof(double));
    for (auto& G : g_grp) {
        int thr = 256, blk = (G.n_g * k + thr - 1) / thr;
        if (blk > 65535) blk = 65535;
        gather_rows<<<blk, thr>>>(g_x, G.cid, G.n_g, k, g_ncells, g_xg);
        cudaMemset(g_wx, 0, (size_t)G.n_g * k * sizeof(double));
        // Wx = W * x_g ; stored CSR is W^T, so transpose it back
        if (!spmm(CUSPARSE_OPERATION_TRANSPOSE, G.Wt, g_xg, G.n_g, k,
                  g_wx, G.n_g, 0.0)) return 11;
        int gi = (int)(&G - &g_grp[0]);
        int sblk = (g_ng * k + thr - 1) / thr; if (sblk > 65535) sblk = 65535;
        if (g_split) {
            // scaling parameters vary by group, so each group's block must be
            // centred and scaled before it joins the accumulator
            colsums<<<k, 256, 256 * sizeof(double)>>>(g_xg, G.n_g, k, g_cs);
            cudaMemset(g_tmp, 0, (size_t)g_ng * k * sizeof(double));
            if (!spmm(CUSPARSE_OPERATION_TRANSPOSE, G.Xt, g_xg, G.n_g, k,
                      g_tmp, g_ng, 0.0)) return 12;
            scale_accum<<<sblk, thr>>>(g_tmp, g_mo + (size_t)gi * g_ng,
                                       g_so + (size_t)gi * g_ng, g_cs,
                                       g_ng, k, g_own);
            cudaMemset(g_tmp, 0, (size_t)g_ng * k * sizeof(double));
            if (!spmm(CUSPARSE_OPERATION_TRANSPOSE, G.Xt, g_wx, G.n_g, k,
                      g_tmp, g_ng, 0.0)) return 13;
            scale_accum<<<sblk, thr>>>(g_tmp, g_mh + (size_t)gi * g_ng,
                                       g_sh + (size_t)gi * g_ng, g_cs,
                                       g_ng, k, g_h0);
        } else {
            // own += X * x_g ; stored CSR is X^T (n_g x ng)
            if (!spmm(CUSPARSE_OPERATION_TRANSPOSE, G.Xt, g_xg, G.n_g, k,
                      g_own, g_ng, 1.0)) return 12;
            // h0 += X * Wx
            if (!spmm(CUSPARSE_OPERATION_TRANSPOSE, G.Xt, g_wx, G.n_g, k,
                      g_h0, g_ng, 1.0)) return 13;
        }
    }
    size_t half = (size_t)g_ng * k * sizeof(double);
    if (!cu(cudaMemcpy(out, g_own, half, cudaMemcpyDeviceToHost), "own D2H")) return 14;
    if (!cu(cudaMemcpy(out + (size_t)g_ng * k, g_h0, half,
                       cudaMemcpyDeviceToHost), "h0 D2H")) return 15;
    return 0;
}

// result[n_cells x k] = X^T u_own + W^T X^T u_h0, both blocks unscaled.
int banksy_sp_adjoint(const double* u_own, const double* u_h0,
                      const int* k_in, const double* lam, double* out) {
    const int k = *k_in;
    size_t hb = (size_t)g_ng * k * sizeof(double);
    if (!cu(cudaMemcpy(g_own, u_own, hb, cudaMemcpyHostToDevice), "u_own")) return 20;
    if (!cu(cudaMemcpy(g_h0,  u_h0,  hb, cudaMemcpyHostToDevice), "u_h0")) return 21;
    cudaMemset(g_out, 0, (size_t)g_ncells * k * sizeof(double));
    const int thr = 256;
    for (size_t gi = 0; gi < g_grp.size(); ++gi) {
        Group& G = g_grp[gi];
        int gblk = (G.n_g * k + thr - 1) / thr; if (gblk > 65535) gblk = 65535;
        int sblk = (g_ng * k + thr - 1) / thr;  if (sblk > 65535) sblk = 65535;
        const double* mo = g_split ? g_mo + gi * (size_t)g_ng : nullptr;
        const double* so = g_split ? g_so + gi * (size_t)g_ng : nullptr;
        const double* mh = g_split ? g_mh + gi * (size_t)g_ng : nullptr;
        const double* sh = g_split ? g_sh + gi * (size_t)g_ng : nullptr;

        // own term: X_g^T (u_own / sd_g) - 1 * (mu_g . that)
        const double* src_o = g_own;
        if (g_split) {
            div_rows<<<sblk, thr>>>(g_own, so, g_ng, k, g_tmp);
            weighted_colsums<<<k, 256, 256 * sizeof(double)>>>(g_tmp, mo, g_ng, k, g_cs);
            src_o = g_tmp;
        } else {
            cudaMemset(g_cs, 0, k * sizeof(double));
        }
        if (!spmm(CUSPARSE_OPERATION_NON_TRANSPOSE, G.Xt, src_o, g_ng, k,
                  g_xg, G.n_g, 0.0)) return 22;
        scatter_shift<<<gblk, thr>>>(g_xg, G.cid, G.n_g, k, g_ncells,
                                     g_cs, lam[0], g_out);

        // h0 term: W_g^T X_g^T (u_h0 / sd_g) - 1 * (mu_g . that)
        const double* src_h = g_h0;
        if (g_split) {
            div_rows<<<sblk, thr>>>(g_h0, sh, g_ng, k, g_tmp);
            weighted_colsums<<<k, 256, 256 * sizeof(double)>>>(g_tmp, mh, g_ng, k, g_cs);
            src_h = g_tmp;
        } else {
            cudaMemset(g_cs, 0, k * sizeof(double));
        }
        if (!spmm(CUSPARSE_OPERATION_NON_TRANSPOSE, G.Xt, src_h, g_ng, k,
                  g_wx, G.n_g, 0.0)) return 23;
        if (!spmm(CUSPARSE_OPERATION_NON_TRANSPOSE, G.Wt, g_wx, G.n_g, k,
                  g_xg, G.n_g, 0.0)) return 24;
        scatter_shift<<<gblk, thr>>>(g_xg, G.cid, G.n_g, k, g_ncells,
                                     g_cs, lam[1], g_out);
    }
    if (!cu(cudaMemcpy(out, g_out, (size_t)g_ncells * k * sizeof(double),
                       cudaMemcpyDeviceToHost), "out D2H")) return 25;
    return 0;
}

int banksy_sp_free(void) {
    for (auto& G : g_grp) {
        if (G.Xt) cusparseDestroySpMat(G.Xt);
        if (G.Wt) cusparseDestroySpMat(G.Wt);
        cudaFree(G.xi); cudaFree(G.xp); cudaFree(G.xv);
        cudaFree(G.wi); cudaFree(G.wp); cudaFree(G.wv); cudaFree(G.cid);
    }
    g_grp.clear();
    cudaFree(g_mo); cudaFree(g_so); cudaFree(g_mh); cudaFree(g_sh);
    cudaFree(g_cs); cudaFree(g_tmp);
    g_mo = g_so = g_mh = g_sh = g_cs = g_tmp = nullptr;
    cudaFree(g_x); cudaFree(g_xg); cudaFree(g_wx);
    cudaFree(g_own); cudaFree(g_h0); cudaFree(g_out);
    if (g_buf) cudaFree(g_buf);
    g_x = g_xg = g_wx = g_own = g_h0 = g_out = nullptr; g_buf = nullptr;
    g_bufsz = 0;
    if (g_h) cusparseDestroy(g_h);
    g_h = nullptr;
    return 0;
}

}  // extern "C"
