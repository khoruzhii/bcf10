// stabilizer.h
//
// Stabilizer order for Boolean cubic forms in the 10-variable catalogue.
//
// A form is encoded as (lo, hi): two U64 words containing the 120
// coefficients f_{ijk} (0 <= i < j < k < 10), packed in lexicographic order of
// triples.
//
// API:
//     int n = bcf10::st::dim(lo, hi);
//     U64 s = bcf10::st::order(lo, hi);
//
// dim()
//     returns the natural dimension.
// order()
//     returns the stabilizer order in the natural dimension.
//
// Single-header, C++20, self-contained.

#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace bcf10::st {

using U16 = std::uint16_t;
using U32 = std::uint32_t;
using U64 = std::uint64_t;

inline constexpr int N = 10;
inline constexpr int MAX_N = 10;
inline constexpr U64 HI_MASK = (U64(1) << 56) - 1;

struct Form {
    U64 lo = 0;
    U64 hi = 0;

    int bit(int i) const {
        return i < 64 ? int((lo >> i) & 1ULL) : int((hi >> (i - 64)) & 1ULL);
    }

    void set(int i) {
        if (i < 64) {
            lo |= U64(1) << i;
        } else {
            hi |= U64(1) << (i - 64);
        }
    }
};

namespace wh {

inline U64 mix(U64 a, U64 b) {
#ifdef __SIZEOF_INT128__
    __uint128_t r = __uint128_t(a) * b;
    return U64(r) ^ U64(r >> 64);
#else
    U64 ha = a >> 32;
    U64 la = U32(a);
    U64 hb = b >> 32;
    U64 lb = U32(b);
    U64 rh = ha * hb;
    U64 rm0 = ha * lb;
    U64 rm1 = hb * la;
    U64 rl = la * lb;
    U64 t = rl + (rm0 << 32);
    U64 c = t < rl;
    U64 lo = t + (rm1 << 32);
    c += lo < t;
    U64 hi = rh + (rm0 >> 32) + (rm1 >> 32) + c;
    return lo ^ hi;
#endif
}

inline U64 hash(U64 v) {
    return mix(v ^ 0x9e3779b97f4a7c15ULL, 0xe7037ed1a0b428dbULL);
}

inline U64 hash(const U64* data, std::size_t n) {
    U64 h = hash(U64(n));
    for (std::size_t i = 0; i < n; i++) h = mix(h ^ data[i], 0x9e3779b97f4a7c15ULL);
    return h;
}

} // namespace wh

inline U64 checked_mul(U64 a, U64 b) {
    if (b != 0 && a > std::numeric_limits<U64>::max() / b) {
        throw std::overflow_error("bcf10::st::order exceeds U64");
    }
    return a * b;
}

inline bool insert_echelon(U16* echelon, U16 v) {
    U16 x = v;
    while (x) {
        int p = std::countr_zero(U32(x));
        if (echelon[p] == 0) {
            echelon[p] = x;
            return true;
        }
        x ^= echelon[p];
    }
    return false;
}

inline int rank_rows(std::array<U16, MAX_N> rows, int n) {
    int rank = 0;
    for (int col = 0; col < n; col++) {
        int pivot = -1;
        for (int row = rank; row < n; row++) {
            if ((rows[row] >> col) & 1U) {
                pivot = row;
                break;
            }
        }
        if (pivot < 0) continue;
        std::swap(rows[rank], rows[pivot]);
        for (int row = 0; row < n; row++) {
            if (row != rank && ((rows[row] >> col) & 1U)) rows[row] ^= rows[rank];
        }
        rank++;
    }
    return rank;
}

struct Evaluator {
    int n = 0;
    int nv = 0;
    std::vector<std::array<U16, MAX_N>> contraction;
    std::vector<U16> value;

    void build(Form form, int dim) {
        n = dim;
        nv = (1 << n) - 1;
        contraction.assign(static_cast<std::size_t>(nv), {});

        std::array<std::array<U16, MAX_N>, MAX_N> basis{};
        int coeff = 0;
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                for (int k = j + 1; k < n; k++, coeff++) {
                    if (!form.bit(coeff)) continue;
                    basis[i][j] ^= U16(1) << k;
                    basis[i][k] ^= U16(1) << j;
                    basis[j][i] ^= U16(1) << k;
                    basis[j][k] ^= U16(1) << i;
                    basis[k][i] ^= U16(1) << j;
                    basis[k][j] ^= U16(1) << i;
                }
            }
        }

        for (int v = 1; v <= nv; v++) {
            int lsb = std::countr_zero(U32(v));
            int rest = v ^ (1 << lsb);
            auto& out = contraction[static_cast<std::size_t>(v - 1)];
            if (rest == 0) {
                out = basis[lsb];
            } else {
                const auto& base = basis[lsb];
                const auto& prev = contraction[static_cast<std::size_t>(rest - 1)];
                for (int row = 0; row < n; row++) out[row] = prev[row] ^ base[row];
            }
        }

        value.assign(static_cast<std::size_t>(nv) * static_cast<std::size_t>(nv + 1), 0);
        for (int u = 1; u <= nv; u++) {
            const auto& matrix = contraction[static_cast<std::size_t>(u - 1)];
            for (int v = 1; v <= nv; v++) {
                U16 out = 0;
                for (int row = 0; row < n; row++) {
                    if (std::popcount(U32(matrix[row] & U16(v))) & 1U) out |= U16(1) << row;
                }
                value[static_cast<std::size_t>(u - 1) * static_cast<std::size_t>(nv + 1) +
                      static_cast<std::size_t>(v)] = out;
            }
        }
    }

    U16 eval_vec(int u, int v) const {
        return value[static_cast<std::size_t>(u - 1) * static_cast<std::size_t>(nv + 1) +
                     static_cast<std::size_t>(v)];
    }

    int eval(int a, int b, int c) const {
        return std::popcount(U32(eval_vec(a, b) & U16(c))) & 1U;
    }
};

inline std::vector<U64> vertex_signatures(const Evaluator& eval) {
    std::vector<std::vector<U16>> neighbors(static_cast<std::size_t>(eval.nv));
    std::vector<U64> color(static_cast<std::size_t>(eval.nv));

    for (int v = 1; v <= eval.nv; v++) {
        auto& adj = neighbors[static_cast<std::size_t>(v - 1)];
        for (int u = 1; u <= eval.nv; u++) {
            if (u != v && eval.eval_vec(v, u) == 0) adj.push_back(U16(u - 1));
        }
        U64 seed[2] = {U64(adj.size()), U64(rank_rows(eval.contraction[static_cast<std::size_t>(v - 1)], eval.n))};
        color[static_cast<std::size_t>(v - 1)] = wh::hash(seed, 2);
    }

    std::vector<U64> next(static_cast<std::size_t>(eval.nv));
    std::vector<U64> incident;
    for (int round = 0; round < 8; round++) {
        bool changed = false;
        for (int v = 0; v < eval.nv; v++) {
            incident.clear();
            for (U16 u : neighbors[static_cast<std::size_t>(v)]) incident.push_back(color[static_cast<std::size_t>(u)]);
            std::sort(incident.begin(), incident.end());
            U64 h = wh::mix(color[static_cast<std::size_t>(v)], U64(incident.size()));
            for (U64 c : incident) h = wh::mix(h, c);
            next[static_cast<std::size_t>(v)] = h;
        }
        for (int v = 0; v < eval.nv; v++) {
            changed |= next[static_cast<std::size_t>(v)] != color[static_cast<std::size_t>(v)];
            color[static_cast<std::size_t>(v)] = next[static_cast<std::size_t>(v)];
        }
        if (!changed) break;
    }
    return color;
}

struct Search {
    struct Generator {
        int img[MAX_N]{};
    };

    int n = 0;
    int nv = 0;
    const Evaluator* eval = nullptr;
    const std::vector<U64>* signature = nullptr;
    int basis[MAX_N]{};
    int image[MAX_N]{};
    bool assigned[MAX_N]{};
    U16 echelon[MAX_N]{};
    int source_value[MAX_N][MAX_N][MAX_N]{};
    std::vector<int> candidates[MAX_N];
    U16 basis_decomp[MAX_N]{};
    std::vector<U16> decomp;

    void prepare_values() {
        for (int a = 0; a < n; a++) {
            for (int b = a + 1; b < n; b++) {
                for (int c = b + 1; c < n; c++) {
                    int value = eval->eval(basis[a], basis[b], basis[c]);
                    source_value[a][b][c] = value;
                    source_value[a][c][b] = value;
                    source_value[b][a][c] = value;
                    source_value[b][c][a] = value;
                    source_value[c][a][b] = value;
                    source_value[c][b][a] = value;
                }
            }
        }
    }

    void prepare_decomposition() {
        U16 rows[MAX_N]{};
        U16 transform[MAX_N]{};
        for (int i = 0; i < n; i++) {
            rows[i] = U16(basis[i]);
            transform[i] = U16(1) << i;
        }
        for (int col = 0; col < n; col++) {
            int pivot = col;
            while (pivot < n && ((rows[pivot] >> col) & 1U) == 0) pivot++;
            if (pivot != col) {
                std::swap(rows[pivot], rows[col]);
                std::swap(transform[pivot], transform[col]);
            }
            for (int row = 0; row < n; row++) {
                if (row != col && ((rows[row] >> col) & 1U)) {
                    rows[row] ^= rows[col];
                    transform[row] ^= transform[col];
                }
            }
        }
        for (int i = 0; i < n; i++) basis_decomp[i] = transform[i];

        decomp.assign(static_cast<std::size_t>(nv + 1), 0);
        for (int v = 1; v <= nv; v++) {
            U16 coeff = 0;
            for (int col = 0; col < n; col++) {
                if ((v >> col) & 1U) coeff ^= basis_decomp[col];
            }
            decomp[static_cast<std::size_t>(v)] = coeff;
        }
    }

    bool independent(U16 v) const {
        U16 x = v;
        while (x) {
            int p = std::countr_zero(U32(x));
            if (!echelon[p]) return true;
            x ^= echelon[p];
        }
        return false;
    }

    int push(U16 v) {
        U16 x = v;
        for (;;) {
            int p = std::countr_zero(U32(x));
            if (!echelon[p]) {
                echelon[p] = x;
                return p;
            }
            x ^= echelon[p];
        }
    }

    bool signature_ok(int pos, int img) const {
        if ((*signature)[static_cast<std::size_t>(basis[pos] - 1)] !=
            (*signature)[static_cast<std::size_t>(img - 1)]) {
            return false;
        }
        for (int a = 0; a < n; a++) {
            if (!assigned[a] || a == pos) continue;
            if ((*signature)[static_cast<std::size_t>((basis[a] ^ basis[pos]) - 1)] !=
                (*signature)[static_cast<std::size_t>((image[a] ^ img) - 1)]) {
                return false;
            }
        }
        for (int a = 0; a < n; a++) {
            if (!assigned[a] || a == pos) continue;
            for (int b = a + 1; b < n; b++) {
                if (!assigned[b] || b == pos) continue;
                if ((*signature)[static_cast<std::size_t>((basis[a] ^ basis[b] ^ basis[pos]) - 1)] !=
                    (*signature)[static_cast<std::size_t>((image[a] ^ image[b] ^ img) - 1)]) {
                    return false;
                }
            }
        }
        return true;
    }

    bool value_ok(int pos, int img) const {
        for (int a = 0; a < n; a++) {
            if (!assigned[a] || a == pos) continue;
            for (int b = a + 1; b < n; b++) {
                if (!assigned[b] || b == pos) continue;
                int i = a;
                int j = b;
                int k = pos;
                if (j > k) std::swap(j, k);
                if (i > j) std::swap(i, j);
                if (j > k) std::swap(j, k);
                if (source_value[i][j][k] != eval->eval(image[a], image[b], img)) return false;
            }
        }
        return true;
    }

    bool candidate_ok(int pos, int img) const {
        return independent(U16(img)) && signature_ok(pos, img) && value_ok(pos, img);
    }

    bool find_one() {
        int best_pos = -1;
        std::vector<int> best;
        for (int pos = 0; pos < n; pos++) {
            if (assigned[pos]) continue;
            std::vector<int> current;
            for (int img : candidates[pos]) {
                if (candidate_ok(pos, img)) current.push_back(img);
            }
            if (best_pos < 0 || current.size() < best.size()) {
                best_pos = pos;
                best = std::move(current);
                if (best.empty()) return false;
            }
        }
        if (best_pos < 0) return true;

        for (int img : best) {
            image[best_pos] = img;
            assigned[best_pos] = true;
            int pivot = push(U16(img));
            if (find_one()) return true;
            echelon[pivot] = 0;
            assigned[best_pos] = false;
        }
        return false;
    }

    int apply(const Generator& g, int v) const {
        U16 coeff = decomp[static_cast<std::size_t>(v)];
        int out = 0;
        for (int i = 0; i < n; i++) {
            if ((coeff >> i) & 1U) out ^= g.img[i];
        }
        return out;
    }

    void expand_orbit(std::vector<U64>& seen,
                      std::vector<int>& orbit,
                      const std::vector<Generator>& gens,
                      int fresh) const {
        std::size_t old_size = orbit.size();
        for (std::size_t i = 0; i < old_size; i++) {
            int w = apply(gens[static_cast<std::size_t>(fresh)], orbit[i] + 1) - 1;
            if (!((seen[static_cast<std::size_t>(w / 64)] >> (w % 64)) & 1ULL)) {
                seen[static_cast<std::size_t>(w / 64)] |= U64(1) << (w % 64);
                orbit.push_back(w);
            }
        }
        for (std::size_t i = old_size; i < orbit.size(); i++) {
            for (const auto& g : gens) {
                int w = apply(g, orbit[i] + 1) - 1;
                if (!((seen[static_cast<std::size_t>(w / 64)] >> (w % 64)) & 1ULL)) {
                    seen[static_cast<std::size_t>(w / 64)] |= U64(1) << (w % 64);
                    orbit.push_back(w);
                }
            }
        }
    }
};

inline void choose_basis(Search& search, const std::vector<std::vector<int>>& classes, const std::vector<int>& class_of) {
    std::vector<std::pair<int, int>> basis_order(static_cast<std::size_t>(search.nv));
    for (int v = 0; v < search.nv; v++) {
        basis_order[static_cast<std::size_t>(v)] = {
            int(classes[static_cast<std::size_t>(class_of[static_cast<std::size_t>(v)])].size()),
            v
        };
    }
    std::sort(basis_order.begin(), basis_order.end());

    U16 echelon[MAX_N]{};
    int nbasis = 0;
    for (auto [unused, v] : basis_order) {
        (void)unused;
        U16 copy[MAX_N]{};
        for (int i = 0; i < MAX_N; i++) copy[i] = echelon[i];
        if (!insert_echelon(copy, U16(v + 1))) continue;
        for (int i = 0; i < MAX_N; i++) echelon[i] = copy[i];
        search.basis[nbasis++] = v + 1;
        if (nbasis == search.n) break;
    }
}

inline U64 native_order(Form form, int n) {
    if (n == 0) return 1;

    Evaluator eval;
    eval.build(form, n);
    std::vector<U64> sig = vertex_signatures(eval);

    std::vector<std::pair<U64, int>> sorted(static_cast<std::size_t>(eval.nv));
    for (int v = 0; v < eval.nv; v++) sorted[static_cast<std::size_t>(v)] = {sig[static_cast<std::size_t>(v)], v};
    std::sort(sorted.begin(), sorted.end());

    std::vector<std::vector<int>> classes;
    std::vector<int> class_of(static_cast<std::size_t>(eval.nv));
    for (int i = 0; i < eval.nv;) {
        int j = i + 1;
        while (j < eval.nv && sorted[static_cast<std::size_t>(j)].first == sorted[static_cast<std::size_t>(i)].first) j++;
        int cls = int(classes.size());
        classes.push_back({});
        for (int k = i; k < j; k++) {
            int v = sorted[static_cast<std::size_t>(k)].second;
            classes[static_cast<std::size_t>(cls)].push_back(v);
            class_of[static_cast<std::size_t>(v)] = cls;
        }
        i = j;
    }

    Search search;
    search.n = n;
    search.nv = eval.nv;
    search.eval = &eval;
    search.signature = &sig;
    choose_basis(search, classes, class_of);
    search.prepare_values();
    search.prepare_decomposition();
    for (int d = 0; d < n; d++) {
        int cls = class_of[static_cast<std::size_t>(search.basis[d] - 1)];
        for (int v : classes[static_cast<std::size_t>(cls)]) search.candidates[d].push_back(v + 1);
    }

    U64 result = 1;
    int nw = (eval.nv + 63) / 64;
    for (int depth = 0; depth < n; depth++) {
        for (int i = 0; i < n; i++) {
            search.assigned[i] = i < depth;
            search.image[i] = search.basis[i];
            search.echelon[i] = 0;
        }
        for (int i = 0; i < depth; i++) search.push(U16(search.image[i]));

        int fixed = search.basis[depth] - 1;
        std::vector<U64> seen(static_cast<std::size_t>(nw), 0);
        std::vector<int> orbit{fixed};
        seen[static_cast<std::size_t>(fixed / 64)] |= U64(1) << (fixed % 64);

        std::vector<Search::Generator> gens;
        U16 base_echelon[MAX_N]{};
        for (int i = 0; i < n; i++) base_echelon[i] = search.echelon[i];

        for (int img : search.candidates[depth]) {
            int idx = img - 1;
            if ((seen[static_cast<std::size_t>(idx / 64)] >> (idx % 64)) & 1ULL) continue;
            for (int i = 0; i < n; i++) {
                search.echelon[i] = base_echelon[i];
                search.assigned[i] = i < depth;
                search.image[i] = search.basis[i];
            }
            if (!search.candidate_ok(depth, img)) continue;

            search.image[depth] = img;
            search.assigned[depth] = true;
            search.push(U16(img));
            if (search.find_one()) {
                Search::Generator g;
                for (int i = 0; i < n; i++) g.img[i] = search.image[i];
                gens.push_back(g);
                search.expand_orbit(seen, orbit, gens, int(gens.size()) - 1);
            }
        }
        result = checked_mul(result, U64(orbit.size()));
    }
    return result;
}

struct NaturalForm {
    int dim = 0;
    Form form{};
};

inline NaturalForm natural_form(Form form) {
    Evaluator ambient;
    ambient.build(form, N);

    U16 radical[MAX_N]{};
    int radical_dim = 0;
    for (int v = 1; v <= (1 << N) - 1; v++) {
        bool zero = true;
        for (U16 row : ambient.contraction[static_cast<std::size_t>(v - 1)]) {
            zero &= row == 0;
        }
        if (zero && insert_echelon(radical, U16(v))) radical_dim++;
    }

    NaturalForm out;
    out.dim = N - radical_dim;

    std::array<U16, MAX_N> basis{};
    U16 echelon[MAX_N]{};
    for (int i = 0; i < MAX_N; i++) echelon[i] = radical[i];
    for (int v = 1, z = 0; v <= (1 << N) - 1 && z < out.dim; v++) {
        U16 copy[MAX_N]{};
        for (int i = 0; i < MAX_N; i++) copy[i] = echelon[i];
        if (!insert_echelon(copy, U16(v))) continue;
        for (int i = 0; i < MAX_N; i++) echelon[i] = copy[i];
        basis[static_cast<std::size_t>(z++)] = U16(v);
    }

    int coeff = 0;
    for (int i = 0; i < out.dim; i++) {
        for (int j = i + 1; j < out.dim; j++) {
            for (int k = j + 1; k < out.dim; k++, coeff++) {
                if (ambient.eval(basis[static_cast<std::size_t>(i)],
                                 basis[static_cast<std::size_t>(j)],
                                 basis[static_cast<std::size_t>(k)])) {
                    out.form.set(coeff);
                }
            }
        }
    }
    return out;
}

inline int dim(U64 lo, U64 hi) {
    return natural_form(Form{lo, hi & HI_MASK}).dim;
}

inline U64 order(U64 lo, U64 hi) {
    NaturalForm natural = natural_form(Form{lo, hi & HI_MASK});
    return native_order(natural.form, natural.dim);
}

} // namespace bcf10::st
