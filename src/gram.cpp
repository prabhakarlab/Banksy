#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <climits>
#include <vector>

#include "banksy_omp.h"

using namespace Rcpp;

struct GramSample {
    const int* xi;
    const int* xp;
    const double* xx;
    const int* wi;
    const int* wp;
    const double* wx;
    int genes;

    void expression(int cell, double* dst) const {
        std::fill_n(dst, genes, 0.0);
        for (int p = xp[cell]; p < xp[cell + 1]; ++p) dst[xi[p]] = xx[p];
    }

    void neighborhood(int cell, double* dst) const {
        std::fill_n(dst, genes, 0.0);
        for (int edge = wp[cell]; edge < wp[cell + 1]; ++edge) {
            const int nbr = wi[edge];
            const double weight = wx[edge];
            for (int p = xp[nbr]; p < xp[nbr + 1]; ++p) dst[xi[p]] += xx[p] * weight;
        }
    }
};

static void clip_gram_column(double* x, const double* mu, const double* sd,
                             int genes, double cap) {
    for (int row = 0; row < genes; ++row)
        x[row] = std::min((x[row] - mu[row]) / sd[row], cap);
}

// [[Rcpp::export]]
NumericVector banksy_gram_core_sums(IntegerVector rows, NumericVector values,
                                   int entries, int genes) {
    NumericVector result(genes);
    const int* index = rows.begin();
    const double* x = values.begin();
    double* sums = result.begin();
    for (int i = 0; i < entries; ++i) sums[index[i]] += x[i];
    return result;
}

// [[Rcpp::export]]
List banksy_gram_moments(IntegerVector xi, IntegerVector xp, NumericVector xx,
                         IntegerVector wi, IntegerVector wp, NumericVector wx,
                         int genes) {
    const int cells = wp.size() - 1;
    const GramSample sample{xi.begin(), xp.begin(), xx.begin(),
                            wi.begin(), wp.begin(), wx.begin(), genes};
    const bool parallel = (long long)genes * cells >= omp_min_work();
    int threads = 1;
#ifdef _OPENMP
    if (parallel) threads = omp_get_max_threads();
#endif
    const size_t stride = 4 * size_t(genes);
    std::vector<long double> partial(size_t(threads) * stride, 0);
    #pragma omp parallel if (parallel)
    {
        int thread = 0;
#ifdef _OPENMP
        thread = omp_get_thread_num();
#endif
        long double* x_sum = partial.data() + size_t(thread) * stride;
        long double* x_sq = x_sum + genes;
        long double* h_sum = x_sq + genes;
        long double* h_sq = h_sum + genes;
        std::vector<double> h(genes);
        #pragma omp for schedule(static)
        for (int cell = 0; cell < cells; ++cell) {
            for (int p = sample.xp[cell]; p < sample.xp[cell + 1]; ++p) {
                const int row = sample.xi[p];
                const double val = sample.xx[p];
                x_sum[row] += val;
                x_sq[row] += val * val;
            }
            sample.neighborhood(cell, h.data());
            for (int row = 0; row < genes; ++row) {
                h_sum[row] += h[row];
                h_sq[row] += h[row] * h[row];
            }
        }
    }
    for (int thread = 1; thread < threads; ++thread)
        for (size_t i = 0; i < stride; ++i)
            partial[i] += partial[size_t(thread) * stride + i];
    return List::create(_["x_sum"] = NumericVector(partial.data(), partial.data() + genes),
                        _["x_sq"] = NumericVector(partial.data() + genes, partial.data() + 2L * genes),
                        _["h_sum"] = NumericVector(partial.data() + 2L * genes, partial.data() + 3L * genes),
                        _["h_sq"] = NumericVector(partial.data() + 3L * genes, partial.data() + stride));
}

static void accumulate_sparse_own_cross(const int* xi, const int* xp, const double* xx,
                                        int genes, int first, int count, const double* h,
                                        double* own, double* cross) {
    struct Entry {
        int cell;
        int index;
    };
    const int tile_cells = 256;
    std::vector<int> offsets(genes + 1), next(genes);
    std::vector<Entry> entries;
    for (int start = 0; start < count; start += tile_cells) {
        const int end = std::min(start + tile_cells, count);
        const int begin = xp[first + start];
        const int last = xp[first + end];
        entries.resize(last - begin);
        std::fill(offsets.begin(), offsets.end(), 0);
        for (int p = begin; p < last; ++p) ++offsets[xi[p] + 1];
        for (int row = 0; row < genes; ++row) {
            offsets[row + 1] += offsets[row];
            next[row] = offsets[row];
        }
        for (int cell = start; cell < end; ++cell)
            for (int p = xp[first + cell]; p < xp[first + cell + 1]; ++p)
                entries[next[xi[p]]++] = {cell, p};

        #pragma omp parallel for schedule(dynamic, 8) \
            if ((long long)genes * (last - begin) >= omp_min_work())
        for (int col = 0; col < genes; ++col) {
            double* a = own + size_t(genes) * col;
            double* b = cross + size_t(genes) * col;
            for (int slot = offsets[col]; slot < offsets[col + 1]; ++slot) {
                const Entry entry = entries[slot];
                const double value = xx[entry.index];
                const double* neighbor = h + size_t(genes) * entry.cell;
                for (int p = entry.index; p < xp[first + entry.cell + 1]; ++p)
                    a[xi[p]] += value * xx[p];
                #pragma omp simd
                for (int row = 0; row < genes; ++row)
                    b[row] += value * neighbor[row];
            }
        }
    }
}

// [[Rcpp::export]]
List banksy_gram_accumulate(IntegerVector xi, IntegerVector xp, NumericVector xx,
                            IntegerVector wi, IntegerVector wp, NumericVector wx,
                            int genes, int chunk_size, NumericVector x_mu,
                            NumericVector x_sd, NumericVector h_mu,
                            NumericVector h_sd, double cap,
                            Nullable<List> blocks = R_NilValue,
                            Nullable<NumericVector> density = R_NilValue) {
    const int cells = wp.size() - 1;
    const int width = std::min(cells, chunk_size);
    const bool clip = std::isfinite(cap);
    const double fill = density.isNotNull() ? as<double>(density.get()) :
        xp[cells] / (double(genes) * cells);
    const bool sparse = !clip && fill <= 0.04;
    const size_t block_size = size_t(genes) * width;
    std::vector<double> x_block(sparse ? 0 : block_size), h_block(block_size);
    const bool reuse = blocks.isNotNull();
    List output = reuse ? List(blocks.get()) : List::create(
        _["own"] = NumericMatrix(genes, genes), _["cross"] = NumericMatrix(genes, genes),
        _["nbr"] = NumericMatrix(genes, genes), _["h_sum"] = NumericVector(genes));
    NumericMatrix own = output["own"], cross = output["cross"], nbr = output["nbr"];
    NumericVector h_sum = output["h_sum"];
    const GramSample sample{xi.begin(), xp.begin(), xx.begin(),
                            wi.begin(), wp.begin(), wx.begin(), genes};
    const double* mx = x_mu.begin();
    const double* sx = x_sd.begin();
    const double* mh = h_mu.begin();
    const double* sh = h_sd.begin();
    const double one = 1.0;
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    std::vector<double> partial(size_t(genes) * threads, 0.0);

    for (int first = 0; first < cells; first += width) {
        const int count = std::min(width, cells - first);
        #pragma omp parallel if ((long long)genes * count >= omp_min_work())
        {
            int thread = 0;
#ifdef _OPENMP
            thread = omp_get_thread_num();
#endif
            double* sums = partial.data() + size_t(genes) * thread;
            #pragma omp for schedule(static)
            for (int col = 0; col < count; ++col) {
                const int cell = first + col;
                double* x = sparse ? nullptr : x_block.data() + size_t(genes) * col;
                double* h = h_block.data() + size_t(genes) * col;
                if (!sparse) sample.expression(cell, x);
                sample.neighborhood(cell, h);
                if (clip) {
                    clip_gram_column(x, mx, sx, genes, cap);
                    clip_gram_column(h, mh, sh, genes, cap);
                } else {
                    for (int row = 0; row < genes; ++row)
                        sums[row] += h[row];
                }
            }
        }
        if (sparse) {
            accumulate_sparse_own_cross(sample.xi, sample.xp, sample.xx, genes, first, count,
                                        h_block.data(), own.begin(), cross.begin());
        } else {
            F77_CALL(dsyrk)("L", "N", &genes, &count, &one, x_block.data(), &genes,
                            &one, own.begin(), &genes FCONE FCONE);
            const double* a = reuse ? h_block.data() : x_block.data();
            const double* b = reuse ? x_block.data() : h_block.data();
            F77_CALL(dgemm)("N", "T", &genes, &genes, &count, &one, a, &genes,
                            b, &genes, &one, cross.begin(), &genes FCONE FCONE);
        }
        F77_CALL(dsyrk)("L", "N", &genes, &count, &one, h_block.data(), &genes,
                        &one, nbr.begin(), &genes FCONE FCONE);
    }
    if (sparse && !reuse)
        for (int col = 0; col < genes; ++col)
            for (int row = 0; row < col; ++row)
                std::swap(cross(row, col), cross(col, row));
    for (int thread = 0; thread < threads; ++thread)
        for (int row = 0; row < genes; ++row)
            h_sum[row] += partial[size_t(genes) * thread + row];
    return output;
}

// [[Rcpp::export]]
NumericMatrix banksy_gram_standardize(NumericMatrix block, NumericVector a_mu,
                                      NumericVector a_sd, NumericVector b_mu,
                                      NumericVector b_sd, double cells, bool symmetric) {
    const int genes = block.nrow();
    double* values = block.begin();
    const double* ma = a_mu.begin();
    const double* sa = a_sd.begin();
    const double* mb = b_mu.begin();
    const double* sb = b_sd.begin();
    #pragma omp parallel for schedule(static) if ((long long)genes * genes >= omp_min_work())
    for (int col = 0; col < genes; ++col) {
        double* dst = values + size_t(genes) * col;
        for (int row = symmetric ? col : 0; row < genes; ++row)
            dst[row] = (dst[row] - cells * (ma[row] * mb[col])) / sa[row] / sb[col];
    }
    return block;
}

// [[Rcpp::export]]
NumericMatrix banksy_gram_matrix(NumericMatrix own, NumericMatrix cross,
                                 NumericMatrix nbr, NumericVector weights) {
    const int genes = own.nrow();
    const int n = 2 * genes;
    const double a = weights[0] * weights[0];
    const double b = weights[1] * weights[1];
    const double ab = weights[0] * weights[1];
    const double* x = own.begin();
    const double* xh = cross.begin();
    const double* h = nbr.begin();
    NumericMatrix gram(n, n);
    double* result = gram.begin();

    // The eigensolvers read the lower triangle.
    #pragma omp parallel for schedule(static) if ((long long)genes * genes >= omp_min_work())
    for (int col = 0; col < genes; ++col) {
        const size_t source = size_t(genes) * col;
        double* left = result + size_t(n) * col;
        double* right = result + size_t(n) * (genes + col) + genes;
        for (int row = col; row < genes; ++row) {
            left[row] = a * x[source + row];
            right[row] = b * h[source + row];
        }
        for (int row = 0; row < genes; ++row)
            left[genes + row] = ab * xh[col + size_t(genes) * row];
    }
    return gram;
}

// [[Rcpp::export]]
NumericMatrix banksy_gram_project_clipped(IntegerVector xi, IntegerVector xp, NumericVector xx,
                                         IntegerVector wi, IntegerVector wp, NumericVector wx,
                                         NumericMatrix own, NumericMatrix nbr, int chunk,
                                         NumericVector x_mu, NumericVector x_sd,
                                         NumericVector h_mu, NumericVector h_sd, double cap) {
    const int genes = own.nrow();
    const int pcs = own.ncol();
    const int cells = wp.size() - 1;
    const int width = std::min(cells, chunk);
    const GramSample sample{xi.begin(), xp.begin(), xx.begin(),
                            wi.begin(), wp.begin(), wx.begin(), genes};
    const double* mx = x_mu.begin();
    const double* sx = x_sd.begin();
    const double* mh = h_mu.begin();
    const double* sh = h_sd.begin();
    std::vector<double> x_block(size_t(genes) * width), h_block(size_t(genes) * width);
    NumericMatrix scores = no_init_matrix(cells, pcs);
    const double one = 1.0;
    const double zero = 0.0;

    for (int first = 0; first < cells; ) {
        const int count = std::min(width, cells - first);
        #pragma omp parallel for schedule(static) if ((long long)genes * count >= omp_min_work())
        for (int col = 0; col < count; ++col) {
            double* x = x_block.data() + size_t(genes) * col;
            double* h = h_block.data() + size_t(genes) * col;
            sample.expression(first + col, x);
            sample.neighborhood(first + col, h);
            clip_gram_column(x, mx, sx, genes, cap);
            clip_gram_column(h, mh, sh, genes, cap);
        }
        double* dst = scores.begin() + first;
        F77_CALL(dgemm)("T", "N", &count, &pcs, &genes, &one, x_block.data(), &genes,
                        own.begin(), &genes, &zero, dst, &cells FCONE FCONE);
        F77_CALL(dgemm)("T", "N", &count, &pcs, &genes, &one, h_block.data(), &genes,
                        nbr.begin(), &genes, &one, dst, &cells FCONE FCONE);
        first += count;
    }
    return scores;
}

// [[Rcpp::export]]
NumericMatrix banksy_gram_project(IntegerVector xi, IntegerVector xp, NumericVector xx,
                                 IntegerVector wi, IntegerVector wp, NumericVector wx,
                                 NumericMatrix own, NumericMatrix nbr, NumericVector offset) {
    const int pcs = own.nrow();
    const int cells = wp.size() - 1;
    NumericMatrix scores(pcs, cells);
    const int read_cells = xp.size() - 1;
    std::vector<double> projected(size_t(pcs) * read_cells);
    const int* x_rows = xi.begin();
    const int* x_cols = xp.begin();
    const double* x_vals = xx.begin();
    const int* w_rows = wi.begin();
    const int* w_cols = wp.begin();
    const double* w_vals = wx.begin();
    const double* u = own.begin();
    const double* v = nbr.begin();
    const double* center = offset.begin();
    double* result = scores.begin();

    #pragma omp parallel if ((long long)read_cells * pcs >= omp_min_work())
    {
        #pragma omp for schedule(dynamic, 64)
        for (int cell = 0; cell < read_cells; ++cell) {
            double* a = cell < cells ? result + size_t(pcs) * cell : nullptr;
            double* b = projected.data() + size_t(pcs) * cell;
            for (int entry = x_cols[cell]; entry < x_cols[cell + 1]; ++entry) {
                const size_t row = size_t(pcs) * x_rows[entry];
                const double value = x_vals[entry];
                if (a) {
                    for (int j = 0; j < pcs; ++j) a[j] += value * u[row + j];
                }
                for (int j = 0; j < pcs; ++j) b[j] += value * v[row + j];
            }
        }
        #pragma omp for schedule(static)
        for (int cell = 0; cell < cells; ++cell) {
            double* a = result + size_t(pcs) * cell;
            for (int edge = w_cols[cell]; edge < w_cols[cell + 1]; ++edge) {
                const double* b = projected.data() + size_t(pcs) * w_rows[edge];
                const double weight = w_vals[edge];
                for (int j = 0; j < pcs; ++j) a[j] += weight * b[j];
            }
            for (int j = 0; j < pcs; ++j) a[j] -= center[j];
        }
    }
    return scores;
}

// [[Rcpp::export]]
List banksy_gram_eigen(NumericMatrix gram, int npcs) {
    const int n = gram.nrow();
    const int first = n - npcs + 1;
    const double unused = 0;
    const double tol = 0;
    int found = 0, status = 0;
    NumericVector values(n);
    NumericMatrix vectors(n, npcs);
    std::vector<int> support(2 * npcs);
    int lwork = -1, liwork = -1, query_i = 0;
    double query_d = 0;
    F77_CALL(dsyevr)("V", "I", "L", &n, gram.begin(), &n, &unused, &unused,
                     &first, &n, &tol, &found, values.begin(), vectors.begin(),
                     &n, support.data(), &query_d, &lwork, &query_i, &liwork,
                     &status FCONE FCONE FCONE);
    if (status)
        stop("LAPACK workspace query failed (status %d)", status);
    lwork = static_cast<int>(query_d);
    liwork = query_i;
    std::vector<double> work(lwork);
    std::vector<int> iwork(liwork);
    F77_CALL(dsyevr)("V", "I", "L", &n, gram.begin(), &n, &unused, &unused,
                     &first, &n, &tol, &found, values.begin(), vectors.begin(),
                     &n, support.data(), work.data(), &lwork, iwork.data(), &liwork,
                     &status FCONE FCONE FCONE);
    if (status || found != npcs)
        stop("LAPACK eigendecomposition failed (status %d, found %d)", status, found);
    return List::create(_["values"] = values, _["vectors"] = vectors);
}

// [[Rcpp::export]]
List banksy_gram_median_weights(IntegerMatrix neighbors, NumericMatrix distances,
                               bool threaded = true) {
    const int cells = neighbors.nrow();
    const int k = neighbors.ncol();
    const long long edges = (long long)cells * k;
    if (edges > INT_MAX) stop("too many neighbor entries in one sample");
    IntegerVector i(edges), p((R_xlen_t)cells + 1);
    NumericVector x(edges);
    const int* ids = neighbors.begin();
    const double* ds = distances.begin();
    int* rows = i.begin();
    int* cols = p.begin();
    double* weights = x.begin();

    #pragma omp parallel if (threaded && edges >= omp_min_work())
    {
        std::vector<std::pair<int, double>> column(k);
        #pragma omp for schedule(static)
        for (int cell = 0; cell < cells; ++cell) {
            const int offset = cell * k;
            const double hi = ds[cell + size_t(cells) * (k / 2)];
            const double med = k % 2 ? hi :
                (hi + ds[cell + size_t(cells) * (k / 2 - 1)]) / 2;
            const double denominator = med * med;
            long double sum = 0;
            for (int rank = 0; rank < k; ++rank) {
                const size_t index = cell + size_t(cells) * rank;
                const double d = ds[index];
                const double wt = std::exp(-(d * d) / denominator);
                column[rank] = {ids[index] - 1, wt};
                sum += wt;
            }
            std::sort(column.begin(), column.end());
            for (int rank = 0; rank < k; ++rank) {
                rows[offset + rank] = column[rank].first;
                weights[offset + rank] = column[rank].second / double(sum);
            }
            cols[cell] = offset;
        }
    }
    cols[cells] = edges;
    return List::create(_["i"] = i, _["p"] = p, _["x"] = x);
}

// [[Rcpp::export]]
void banksy_gram_transpose(NumericMatrix block) {
    const int n = block.nrow();
    #pragma omp parallel for schedule(static, 16) if ((long long)n * n >= omp_min_work())
    for (int col = 0; col < n; ++col)
        for (int row = 0; row < col; ++row)
            std::swap(block(row, col), block(col, row));
}
