// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <vector>

#include "banksy_omp.h"

using namespace Rcpp;

namespace {
template <int storage>
struct TilePlan {
    const Matrix<storage>& coords;
    List cores;
    NumericMatrix lower, upper;
    int next = 0;

    TilePlan(const Matrix<storage>& coordinates, int tiles)
        : coords(coordinates), cores(tiles),
          lower(tiles, coords.ncol()), upper(tiles, coords.ncol()) {}

    void split(int* first, int* last, int count) {
        const int size = last - first;
        int axis = 0;
        double widest = -1.0;
        for (int dim = 0; dim < coords.ncol(); ++dim) {
            const auto* values = &coords(0, dim);
            double lo = values[*first - 1], hi = lo;
            for (const int* cell = first + 1; cell != last; ++cell) {
                const double value = values[*cell - 1];
                lo = std::min(lo, value);
                hi = std::max(hi, value);
            }
            if (count == 1) {
                lower(next, dim) = lo;
                upper(next, dim) = hi;
            }
            if (hi - lo > widest) {
                axis = dim;
                widest = hi - lo;
            }
        }
        if (count == 1) {
            std::sort(first, last);
            cores[next++] = IntegerVector(first, last);
            return;
        }
        const int left = count / 2;
        const int cut = static_cast<double>(size) * left / count;
        const auto* values = &coords(0, axis);
        std::nth_element(first, first + cut, last, [values](int a, int b) {
            const double x = values[a - 1], y = values[b - 1];
            return x < y || (x == y && a < b);
        });
        split(first, first + cut, left);
        split(first + cut, last, count - left);
    }
};

template <int storage>
List tile_plan(const Matrix<storage>& coords, int tiles) {
    TilePlan<storage> plan(coords, tiles);
    std::vector<int> cells(coords.nrow());
    std::iota(cells.begin(), cells.end(), 1);
    plan.split(cells.data(), cells.data() + cells.size(), tiles);
    return List::create(_["cores"] = plan.cores,
                        _["lower"] = plan.lower, _["upper"] = plan.upper);
}

template <int storage>
IntegerVector tile_box(const Matrix<storage>& coords, List cores,
                       NumericMatrix lower, NumericMatrix upper,
                       NumericVector lo, NumericVector hi) {
    std::vector<int> keep;
    for (int tile = 0; tile < lower.nrow(); ++tile) {
        bool intersects = true, contained = true;
        for (int axis = 0; axis < coords.ncol(); ++axis) {
            intersects &= lower(tile, axis) <= hi[axis] && upper(tile, axis) >= lo[axis];
            contained &= lower(tile, axis) >= lo[axis] && upper(tile, axis) <= hi[axis];
        }
        if (!intersects) continue;
        const IntegerVector core = cores[tile];
        if (contained) {
            keep.insert(keep.end(), core.begin(), core.end());
        } else {
            for (const int cell : core) {
                bool inside = true;
                for (int axis = 0; axis < coords.ncol(); ++axis) {
                    const double value = coords(cell - 1, axis);
                    if (value < lo[axis] || value > hi[axis]) {
                        inside = false;
                        break;
                    }
                }
                if (inside) keep.push_back(cell);
            }
        }
    }
    std::sort(keep.begin(), keep.end());
    return IntegerVector(keep.begin(), keep.end());
}

}  // namespace

// [[Rcpp::export]]
List banksy_tile_plan(SEXP coords, int tiles) {
    if (TYPEOF(coords) == INTSXP) return tile_plan(IntegerMatrix(coords), tiles);
    return tile_plan(NumericMatrix(coords), tiles);
}

// [[Rcpp::export]]
IntegerVector banksy_tile_box(SEXP coords, List cores, NumericMatrix lower,
                              NumericMatrix upper, NumericVector lo, NumericVector hi) {
    if (TYPEOF(coords) == INTSXP)
        return tile_box(IntegerMatrix(coords), cores, lower, upper, lo, hi);
    return tile_box(NumericMatrix(coords), cores, lower, upper, lo, hi);
}

// [[Rcpp::export]]
IntegerVector banksy_tile_accept(List neighbors, IntegerVector self,
                                IntegerVector query, IntegerVector keep,
                                NumericVector margin, double tolerance,
                                IntegerMatrix ids, NumericMatrix distances,
                                LogicalVector ties, bool global = false,
                                bool direct = false) {
    const IntegerMatrix found = neighbors["id"];
    const NumericMatrix ds = neighbors["dist"];
    const int k = ids.ncol();
    std::vector<int> pending;
    for (int i = 0; i < query.size(); ++i) {
        int skip = 0;
        while (skip < found.ncol() && found(i, skip) != self[i]) ++skip;
        const int kth = k - 1 + (skip < k);
        const int row = query[i] - 1;
        if (!global && ds(i, kth) + tolerance >= margin[i]) {
            pending.push_back(query[i]);
            continue;
        }
        for (int rank = 0; rank < k; ++rank) {
            const int col = rank + (rank >= skip);
            const int id = found(i, col);
            ids(row, rank) = global || direct ? id : keep[id - 1];
            distances(row, rank) = ds(i, col);
        }
        if (!global) {
            const int extra = k + (skip <= k);
            ties[row] = ds(i, kth) == ds(i, extra);
        }
    }
    return IntegerVector(pending.begin(), pending.end());
}

// [[Rcpp::export]]
IntegerVector banksy_tile_remap(IntegerMatrix neighbors, IntegerVector core) {
    std::unordered_map<int, int> index;
    index.reserve(core.size());
    for (int i = 0; i < core.size(); ++i) index.emplace(core[i], i + 1);
    std::vector<int> halo;
    for (const int id : neighbors) {
        if (index.find(id) == index.end()) {
            index.emplace(id, 0);
            halo.push_back(id);
        }
    }
    std::sort(halo.begin(), halo.end());
    for (size_t i = 0; i < halo.size(); ++i) index[halo[i]] = core.size() + i + 1;
    for (int& id : neighbors) id = index.at(id);
    return IntegerVector(halo.begin(), halo.end());
}
namespace {
using Neighbor = std::pair<double, int>;

struct TileTree {
    const double* axis[2];
    std::vector<int> order;

    TileTree(const NumericMatrix& coords, const IntegerVector& candidates)
        : axis{&coords(0, 0), &coords(0, 1)}, order(candidates.begin(), candidates.end()) {
        split(order.begin(), order.end(), 0);
    }

    using Index = std::vector<int>::iterator;

    void split(Index first, Index last, int dim) {
        if (last - first <= 16) return;
        auto middle = first + (last - first) / 2;
        const double* values = axis[dim];
        std::nth_element(first, middle, last,
            [values](int a, int b) { return values[a - 1] < values[b - 1]; });
        split(first, middle, 1 - dim);
        split(middle + 1, last, 1 - dim);
    }

    void visit(int cell, const double* point, std::vector<Neighbor>& nearest,
               size_t k) const {
        const double dx = axis[0][cell - 1] - point[0];
        const double dy = axis[1][cell - 1] - point[1];
        const double squared = dx * dx + dy * dy;
        if (nearest.size() == k && squared >= nearest.front().first) return;
        if (nearest.size() == k) {
            std::pop_heap(nearest.begin(), nearest.end());
            nearest.back() = {squared, cell};
        } else {
            nearest.emplace_back(squared, cell);
        }
        std::push_heap(nearest.begin(), nearest.end());
    }

    void search(Index first, Index last, int dim, const double* point,
                std::vector<Neighbor>& nearest, size_t k) const {
        if (last - first <= 16) {
            for (auto p = first; p != last; ++p) visit(*p, point, nearest, k);
            return;
        }
        auto middle = first + (last - first) / 2;
        const double delta = point[dim] - axis[dim][*middle - 1];
        visit(*middle, point, nearest, k);
        if (delta < 0) {
            search(first, middle, 1 - dim, point, nearest, k);
            if (nearest.size() < k || delta * delta <= nearest.front().first)
                search(middle + 1, last, 1 - dim, point, nearest, k);
        } else {
            search(middle + 1, last, 1 - dim, point, nearest, k);
            if (nearest.size() < k || delta * delta <= nearest.front().first)
                search(first, middle, 1 - dim, point, nearest, k);
        }
    }
};
}

// [[Rcpp::export]]
List banksy_tile_knn(NumericMatrix coords, IntegerVector candidates,
                     IntegerVector query, int k) {
    TileTree tree(coords, candidates);
    IntegerMatrix ids(query.size(), k);
    NumericMatrix distances(query.size(), k);
    const int n = query.size();
    const int* cells = query.begin();
    int* rows = ids.begin();
    double* values = distances.begin();
    auto first = tree.order.begin(), last = tree.order.end();
    #pragma omp parallel if (n >= 1000)
    {
        std::vector<Neighbor> nearest;
        nearest.reserve(k);
        #pragma omp for schedule(static)
        for (int i = 0; i < n; ++i) {
            const int cell = cells[i] - 1;
            const double point[] = {tree.axis[0][cell], tree.axis[1][cell]};
            nearest.clear();
            tree.search(first, last, 0, point, nearest, k);
            std::sort_heap(nearest.begin(), nearest.end());
            for (int rank = 0; rank < k; ++rank) {
                const R_xlen_t index = i + static_cast<R_xlen_t>(rank) * n;
                rows[index] = nearest[rank].second;
                values[index] = std::sqrt(nearest[rank].first);
            }
        }
    }
    return List::create(_["id"] = ids, _["dist"] = distances);
}

// [[Rcpp::export]]
void banksy_tile_scatter_weights(IntegerVector rows, NumericVector weights,
                                 List tile, IntegerVector core, int k) {
    const IntegerVector from_rows = tile["i"];
    const NumericVector from_weights = tile["x"];
    for (R_xlen_t i = 0; i < core.size(); ++i) {
        const R_xlen_t from = i * k;
        const R_xlen_t to = (static_cast<R_xlen_t>(core[i]) - 1) * k;
        std::copy_n(from_rows.begin() + from, k, rows.begin() + to);
        std::copy_n(from_weights.begin() + from, k, weights.begin() + to);
    }
}

// [[Rcpp::export]]
List banksy_tile_subset(IntegerVector i, IntegerVector p, NumericVector x,
                        IntegerVector cells, Nullable<List> buffer = R_NilValue) {
    const int n = cells.size();
    IntegerVector out_p(no_init(n + 1));
    out_p[0] = 0;
    R_xlen_t entries = 0;
    for (int col = 0; col < n; ++col) {
        const int source = cells[col] - 1;
        entries += p[source + 1] - p[source];
        if (entries > std::numeric_limits<int>::max())
            stop("expression tile exceeds the sparse matrix column pointer limit");
        out_p[col + 1] = entries;
    }
    List workspace = buffer.isNotNull() ? List(buffer.get()) : List::create(
        _["i"] = IntegerVector(no_init(entries)), _["x"] = NumericVector(no_init(entries)));
    IntegerVector out_i = workspace["i"];
    NumericVector out_x = workspace["x"];
    if (entries > out_i.size() || entries > out_x.size())
        stop("expression tile exceeds the allocated buffer");
    const int* cols = cells.begin();
    const int* src = p.begin();
    const int* dst = out_p.begin();
    const int* rows = i.begin();
    const double* values = x.begin();
    int* out_rows = out_i.begin();
    double* out_values = out_x.begin();
    #pragma omp parallel for schedule(static) if (entries >= omp_min_work())
    for (int col = 0; col < n; ++col) {
        const int first = src[cols[col] - 1];
        const int count = dst[col + 1] - dst[col];
        std::copy_n(rows + first, count, out_rows + dst[col]);
        std::copy_n(values + first, count, out_values + dst[col]);
    }
    return List::create(_["i"] = out_i, _["p"] = out_p, _["x"] = out_x);
}
