// enumerator.h
//
// Exact coset weight enumerator for RM(2,10) inside RM(3,10).
//
// A cubic form is encoded as (lo, hi): two U64 words containing the 120
// coefficients f_{ijk} (0 <= i < j < k < 10), packed in lexicographic order of
// triples.
//
// API:
//     std::array<U64, 66> r =
//         bcf10::enu::compute_coset_weight_enumerator(lo, hi);
//
// The result stores one closest RM(2,10) correction in r[0], followed by the
// symmetric half of the coset weight enumerator in r[1]..r[65], for weights
// 0, 8, ..., 512.
//
// The computation splits F(x,t) = e(x) + q(x)t, enumerates representatives of
// RM*(2,9) modulo span(Delta(e), q), and uses FWHT to account for affine parts
// on the two t-slices.
//
// Single-header, C++20, single-threaded.

#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace bcf10::enu {

using U16 = std::uint16_t;
using U64 = std::uint64_t;

inline constexpr int N = 10;
inline constexpr int NPTS = 1 << N;
inline constexpr int QN = 9;
inline constexpr int QPTS = 1 << QN;
inline constexpr int QDIM = QN * (QN - 1) / 2;
inline constexpr int HALF_ENUM_BINS = 65;

inline int pair_index(int n, int a, int b) {
    if (a > b) std::swap(a, b);
    return a * (2 * n - a - 1) / 2 + (b - a - 1);
}

struct TripleIndex10 {
    int i[120]{};
    int j[120]{};
    int k[120]{};
};

inline TripleIndex10 build_triple_index10() {
    TripleIndex10 t{};
    int bit = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            for (int k = j + 1; k < N; k++, bit++) {
                t.i[bit] = i;
                t.j[bit] = j;
                t.k[bit] = k;
            }
        }
    }
    return t;
}

inline const TripleIndex10& triples10() {
    static const TripleIndex10 table = build_triple_index10();
    return table;
}

struct PairPositions9 {
    U16 pos[QDIM][128]{};
    int a[QDIM]{};
    int b[QDIM]{};
};

inline PairPositions9 build_pair_positions9() {
    PairPositions9 t{};
    int bit = 0;
    for (int a = 0; a < QN; a++) {
        for (int b = a + 1; b < QN; b++, bit++) {
            t.a[bit] = a;
            t.b[bit] = b;
            int npos = 0;
            for (int x = 0; x < QPTS; x++) {
                if (((x >> a) & 1) && ((x >> b) & 1)) {
                    t.pos[bit][npos++] = static_cast<U16>(x);
                }
            }
        }
    }
    return t;
}

inline const PairPositions9& qpos9() {
    static const PairPositions9 table = build_pair_positions9();
    return table;
}

struct Split {
    int var = -1;
    int local_to_global[QN]{};
    U64 e_lo = 0;
    U64 e_hi = 0;
    U64 q_bits = 0;
    std::array<std::int16_t, QPTS> base0{};
    std::array<std::int16_t, QPTS> base1{};
};

template <int LEN>
inline void fwht_stage512(std::int16_t* p) {
    for (int i = 0; i < QPTS; i += (LEN << 1)) {
        for (int j = 0; j < LEN; j++) {
            int x = p[i + j];
            int y = p[i + j + LEN];
            p[i + j] = static_cast<std::int16_t>(x + y);
            p[i + j + LEN] = static_cast<std::int16_t>(x - y);
        }
    }
}

inline void fwht512(std::array<std::int16_t, QPTS>& a) {
    std::int16_t* p = a.data();
    fwht_stage512<1>(p);
    fwht_stage512<2>(p);
    fwht_stage512<4>(p);
    fwht_stage512<8>(p);
    fwht_stage512<16>(p);
    fwht_stage512<32>(p);
    fwht_stage512<64>(p);
    fwht_stage512<128>(p);
    fwht_stage512<256>(p);
}

struct SparseEnum {
    std::array<std::pair<U16, U16>, QPTS + 1> items{};
    int size = 0;
};

struct AffineSpectrum {
    SparseEnum weights{};
    int best_abs = 0;
    U16 closest_distance = 0;
};

struct SpectrumScratch {
    std::array<U16, QPTS + 1> counts{};
    std::array<U16, QPTS + 1> touched{};
    int touched_size = 0;
};

inline void add_weight(SpectrumScratch& scratch, int weight) {
    U16& count = scratch.counts[static_cast<std::size_t>(weight)];
    if (count == 0) scratch.touched[static_cast<std::size_t>(scratch.touched_size++)] = static_cast<U16>(weight);
    count++;
}

inline AffineSpectrum affine_spectrum(const std::array<std::int16_t, QPTS>& signs,
                                      std::array<std::int16_t, QPTS>& walsh,
                                      SpectrumScratch& scratch) {
    walsh = signs;
    fwht512(walsh);

    int best_abs = 0;
    for (int a = 0; a < QPTS; a++) {
        int w = walsh[a];
        int aw = w >= 0 ? w : -w;
        best_abs = std::max(best_abs, aw);
        add_weight(scratch, 256 - w / 2);
        add_weight(scratch, 256 + w / 2);
    }

    AffineSpectrum out;
    out.best_abs = best_abs;
    out.closest_distance = static_cast<U16>(256 - best_abs / 2);
    for (int i = 0; i < scratch.touched_size; i++) {
        U16 w = scratch.touched[static_cast<std::size_t>(i)];
        U16 c = scratch.counts[static_cast<std::size_t>(w)];
        out.weights.items[static_cast<std::size_t>(out.weights.size++)] = {w, c};
        scratch.counts[static_cast<std::size_t>(w)] = 0;
    }
    scratch.touched_size = 0;
    return out;
}

inline U16 first_best_affine_mask(const std::array<std::int16_t, QPTS>& walsh, int best_abs) {
    for (int a = 0; a < QPTS; a++) {
        int w = walsh[a];
        int aw = w >= 0 ? w : -w;
        if (aw == best_abs) {
            return static_cast<U16>(a | (w < 0 ? (1 << QN) : 0));
        }
    }
    return 0;
}

inline void build_base_signs(Split& split) {
    int global_to_local[N]{};
    int next = 0;
    for (int v = 0; v < N; v++) {
        if (v == split.var) {
            global_to_local[v] = -1;
        } else {
            global_to_local[v] = next;
            split.local_to_global[next++] = v;
        }
    }

    std::array<std::array<int, 3>, 120> triples{};
    int ntriples = 0;
    const auto& ti = triples10();
    for (int bit = 0; bit < 120; bit++) {
        U64 coeff = bit < 64 ? ((split.e_lo >> bit) & 1ULL) : ((split.e_hi >> (bit - 64)) & 1ULL);
        if (!coeff) continue;
        triples[static_cast<std::size_t>(ntriples++)] = {
            global_to_local[ti.i[bit]],
            global_to_local[ti.j[bit]],
            global_to_local[ti.k[bit]]
        };
    }

    for (int x = 0; x < QPTS; x++) {
        int value = 0;
        for (int n = 0; n < ntriples; n++) {
            const auto& t = triples[static_cast<std::size_t>(n)];
            value ^= ((x >> t[0]) & 1) & ((x >> t[1]) & 1) & ((x >> t[2]) & 1);
        }
        split.base0[x] = value ? -1 : 1;
        split.base1[x] = split.base0[x];
    }

    const auto& qp = qpos9();
    for (int bit = 0; bit < QDIM; bit++) {
        if (!((split.q_bits >> bit) & 1ULL)) continue;
        for (int r = 0; r < 128; r++) {
            int pos = qp.pos[bit][r];
            split.base1[pos] = static_cast<std::int16_t>(-split.base1[pos]);
        }
    }
}

inline Split split_at_var(U64 lo, U64 hi, int var) {
    Split split;
    split.var = var;

    int global_to_local[N]{};
    int next = 0;
    for (int v = 0; v < N; v++) global_to_local[v] = (v == var) ? -1 : next++;

    const auto& ti = triples10();
    for (int bit = 0; bit < 120; bit++) {
        U64 coeff = bit < 64 ? ((lo >> bit) & 1ULL) : ((hi >> (bit - 64)) & 1ULL);
        if (!coeff) continue;

        int i = ti.i[bit];
        int j = ti.j[bit];
        int k = ti.k[bit];
        if (i == var || j == var || k == var) {
            int a = i;
            int b = j;
            if (a == var) {
                a = j;
                b = k;
            } else if (b == var) {
                a = i;
                b = k;
            }
            split.q_bits ^= U64(1) << pair_index(QN, global_to_local[a], global_to_local[b]);
        } else if (bit < 64) {
            split.e_lo |= U64(1) << bit;
        } else {
            split.e_hi |= U64(1) << (bit - 64);
        }
    }

    build_base_signs(split);
    return split;
}

inline std::array<U64, QN> derivative_generators(const Split& split) {
    std::array<int, N> global_to_local{};
    for (int i = 0; i < N; i++) global_to_local[static_cast<std::size_t>(i)] = -1;
    for (int i = 0; i < QN; i++) {
        global_to_local[static_cast<std::size_t>(split.local_to_global[i])] = i;
    }

    std::array<U64, QN> gens{};
    const auto& ti = triples10();
    for (int bit = 0; bit < 120; bit++) {
        U64 coeff = bit < 64 ? ((split.e_lo >> bit) & 1ULL) : ((split.e_hi >> (bit - 64)) & 1ULL);
        if (!coeff) continue;

        int a = global_to_local[static_cast<std::size_t>(ti.i[bit])];
        int b = global_to_local[static_cast<std::size_t>(ti.j[bit])];
        int c = global_to_local[static_cast<std::size_t>(ti.k[bit])];

        gens[static_cast<std::size_t>(a)] ^= U64(1) << pair_index(QN, b, c);
        gens[static_cast<std::size_t>(b)] ^= U64(1) << pair_index(QN, a, c);
        gens[static_cast<std::size_t>(c)] ^= U64(1) << pair_index(QN, a, b);
    }
    return gens;
}

struct QuotientSubspace {
    std::array<U64, QDIM> pivot{};
    std::array<U64, QDIM> basis{};
    std::array<int, QDIM> free_bits{};
    int rank = 0;
    int free_dim = 0;
};

inline void add_to_subspace(QuotientSubspace& subspace, U64 value) {
    U64 x = value;
    while (x) {
        int p = 63 - std::countl_zero(x);
        U64& pivot = subspace.pivot[static_cast<std::size_t>(p)];
        if (pivot == 0) {
            pivot = x;
            return;
        }
        x ^= pivot;
    }
}

inline QuotientSubspace build_quotient_subspace(const Split& split) {
    QuotientSubspace out;
    for (U64 g : derivative_generators(split)) {
        if (g != 0) add_to_subspace(out, g);
    }
    if (split.q_bits != 0) add_to_subspace(out, split.q_bits);

    bool is_pivot[QDIM]{};
    for (int p = QDIM - 1; p >= 0; p--) {
        U64 v = out.pivot[static_cast<std::size_t>(p)];
        if (v == 0) continue;
        out.basis[static_cast<std::size_t>(out.rank)] = v;
        is_pivot[p] = true;
        out.rank++;
    }
    for (int bit = 0; bit < QDIM; bit++) {
        if (!is_pivot[bit]) out.free_bits[static_cast<std::size_t>(out.free_dim++)] = bit;
    }
    return out;
}

struct PreparedSplit {
    Split split{};
    QuotientSubspace quotient{};
};

inline PreparedSplit prepare_split(U64 lo, U64 hi) {
    PreparedSplit best;
    int best_rank = -1;
    int best_terms = QDIM + 1;
    for (int var = 0; var < N; var++) {
        Split split = split_at_var(lo, hi, var);
        QuotientSubspace quotient = build_quotient_subspace(split);
        int terms = std::popcount(split.q_bits);
        if (quotient.rank > best_rank ||
            (quotient.rank == best_rank && terms < best_terms)) {
            best.split = std::move(split);
            best.quotient = std::move(quotient);
            best_rank = best.quotient.rank;
            best_terms = terms;
        }
    }
    return best;
}

inline void toggle_quadratic_bit(int bit,
                                 std::array<std::int16_t, QPTS>& cur0,
                                 std::array<std::int16_t, QPTS>& cur1) {
    const auto& qp = qpos9();
    for (int r = 0; r < 128; r++) {
        int pos = qp.pos[bit][r];
        cur0[pos] = static_cast<std::int16_t>(-cur0[pos]);
        cur1[pos] = static_cast<std::int16_t>(-cur1[pos]);
    }
}

inline U64 pack_rm2(const Split& split, U64 quadratic, U16 aff0, U16 aff1) {
    const auto& qp = qpos9();
    U64 out = 0;
    for (int bit = 0; bit < QDIM; bit++) {
        if (!((quadratic >> bit) & 1ULL)) continue;
        int a = split.local_to_global[qp.a[bit]];
        int b = split.local_to_global[qp.b[bit]];
        out |= U64(1) << pair_index(N, a, b);
    }

    for (int a = 0; a < QN; a++) {
        if ((aff0 >> a) & 1U) out |= U64(1) << (45 + split.local_to_global[a]);
    }
    if ((aff0 >> QN) & 1U) out |= U64(1) << 55;

    U16 delta = static_cast<U16>(aff0 ^ aff1);
    for (int a = 0; a < QN; a++) {
        if ((delta >> a) & 1U) {
            out |= U64(1) << pair_index(N, split.var, split.local_to_global[a]);
        }
    }
    if ((delta >> QN) & 1U) out |= U64(1) << (45 + split.var);
    return out;
}

inline void accumulate_half_convolution(const AffineSpectrum& e0,
                                        const AffineSpectrum& e1,
                                        U64 multiplier,
                                        std::array<U64, HALF_ENUM_BINS>& hist) {
    for (int a = 0; a < e0.weights.size; a++) {
        for (int b = 0; b < e1.weights.size; b++) {
            int w = e0.weights.items[static_cast<std::size_t>(a)].first +
                    e1.weights.items[static_cast<std::size_t>(b)].first;
            if (w > NPTS / 2 || (w & 7)) continue;
            U64 c = U64(e0.weights.items[static_cast<std::size_t>(a)].second) *
                    U64(e1.weights.items[static_cast<std::size_t>(b)].second);
            hist[static_cast<std::size_t>(w >> 3)] += multiplier * c;
        }
    }
}

struct Enumeration {
    std::array<U64, HALF_ENUM_BINS> hist{};
    U64 witness = 0;
    int distance = NPTS;
};

inline Enumeration enumerate_quotient(const Split& split, const QuotientSubspace& quotient) {
    Enumeration out;
    std::array<std::int16_t, QPTS> cur0 = split.base0;
    std::array<std::int16_t, QPTS> cur1 = split.base1;
    std::array<std::int16_t, QPTS> walsh0{};
    std::array<std::int16_t, QPTS> walsh1{};
    SpectrumScratch scratch0{};
    SpectrumScratch scratch1{};

    U64 quadratic = 0;
    U64 multiplier = U64(1) << quotient.rank;
    U64 total = U64(1) << quotient.free_dim;
    for (U64 step = 0; step < total; step++) {
        AffineSpectrum e0 = affine_spectrum(cur0, walsh0, scratch0);
        AffineSpectrum e1 = affine_spectrum(cur1, walsh1, scratch1);
        accumulate_half_convolution(e0, e1, multiplier, out.hist);

        int distance = int(e0.closest_distance) + int(e1.closest_distance);
        if (distance < out.distance) {
            U16 aff0 = first_best_affine_mask(walsh0, e0.best_abs);
            U16 aff1 = first_best_affine_mask(walsh1, e1.best_abs);
            out.distance = distance;
            out.witness = pack_rm2(split, quadratic, aff0, aff1);
        }

        if (step + 1 == total) break;
        int bit = quotient.free_bits[static_cast<std::size_t>(std::countr_zero(step + 1))];
        toggle_quadratic_bit(bit, cur0, cur1);
        quadratic ^= U64(1) << bit;
    }
    return out;
}

inline std::array<U64, 66> compute_coset_weight_enumerator(U64 lo, U64 hi) {
    PreparedSplit prepared = prepare_split(lo, hi);
    Enumeration enumeration = enumerate_quotient(prepared.split, prepared.quotient);

    std::array<U64, 66> out{};
    out[0] = enumeration.witness;
    for (int k = 0; k < HALF_ENUM_BINS; k++) {
        out[static_cast<std::size_t>(1 + k)] = enumeration.hist[static_cast<std::size_t>(k)];
    }
    return out;
}

} // namespace bcf10::enu
