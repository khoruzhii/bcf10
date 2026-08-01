// enumerator_tr11x7.cpp -- RM(2,11) coset enumerator for Tr_11(x^7).
//
// Evaluates the m=11 form discussed in
// "The Weight Distribution of the Third-Order Reed-Muller Code of Length 2048":
//
//     f(x) = Tr_11(x^7) over GF(2)[z]/(z^11 + z^2 + 1).
//
// In the polynomial basis this trace form has 86 cubic monomials.
//
// A 48-thread run takes about one hour, depending on the machine.
//
// Compile from the repository root:
//   g++ -std=c++20 -O3 -DNDEBUG -pthread -I src -I third_party \
//       exp/enumerator_tr11x7.cpp -o bin/enumerator_tr11x7
//
// Run:
//   bin/enumerator_tr11x7 --threads 48

#include "CLI11.hpp"
#include "fmt.h"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdio>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

using U16 = std::uint16_t;
using U64 = std::uint64_t;
using U128 = unsigned __int128;
using Clock = std::chrono::steady_clock;

constexpr int N = 11;
constexpr int NPTS = 1 << N;
constexpr int QN = 10;
constexpr int QPTS = 1 << QN;
constexpr int CUBIC_DIM = N * (N - 1) * (N - 2) / 6;
constexpr int Q_CUBIC_DIM = QN * (QN - 1) * (QN - 2) / 6;
constexpr int QDIM = QN * (QN - 1) / 2;
constexpr int HALF_ENUM_BINS = NPTS / 16 + 1;
constexpr int GF_POLY = 0x805;  // z^11 + z^2 + 1, including the z^11 bit.
struct Form11 {
    std::array<U64, 3> w{};
};

struct TripleIndex11 {
    int i[CUBIC_DIM]{};
    int j[CUBIC_DIM]{};
    int k[CUBIC_DIM]{};
};

struct TripleIndex10 {
    int i[Q_CUBIC_DIM]{};
    int j[Q_CUBIC_DIM]{};
    int k[Q_CUBIC_DIM]{};
    int idx[QN][QN][QN]{};
};

struct PairPositions10 {
    int idx[QN][QN]{};
    U16 weight[QDIM]{};
    U16 pos[QDIM][QPTS / 4]{};
};

TripleIndex11 build_triples11() {
    TripleIndex11 t{};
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

TripleIndex10 build_triples10() {
    TripleIndex10 t{};
    for (int i = 0; i < QN; i++) {
        for (int j = 0; j < QN; j++) {
            for (int k = 0; k < QN; k++) t.idx[i][j][k] = -1;
        }
    }
    int bit = 0;
    for (int i = 0; i < QN; i++) {
        for (int j = i + 1; j < QN; j++) {
            for (int k = j + 1; k < QN; k++, bit++) {
                t.i[bit] = i;
                t.j[bit] = j;
                t.k[bit] = k;
                t.idx[i][j][k] = bit;
            }
        }
    }
    return t;
}

PairPositions10 build_pair_positions10() {
    PairPositions10 t{};
    for (int i = 0; i < QN; i++) {
        for (int j = 0; j < QN; j++) t.idx[i][j] = -1;
    }
    int bit = 0;
    for (int a = 0; a < QN; a++) {
        for (int b = a + 1; b < QN; b++, bit++) {
            t.idx[a][b] = bit;
            t.idx[b][a] = bit;
            int npos = 0;
            for (int x = 0; x < QPTS; x++) {
                if (((x >> a) & 1) && ((x >> b) & 1)) {
                    t.pos[bit][npos++] = static_cast<U16>(x);
                }
            }
            t.weight[bit] = static_cast<U16>(npos);
        }
    }
    return t;
}

const TripleIndex11 TRIPLES11 = build_triples11();
const TripleIndex10 TRIPLES10 = build_triples10();
const PairPositions10 QPOS10 = build_pair_positions10();

int pair_bit10(int a, int b) {
    if (a > b) std::swap(a, b);
    return QPOS10.idx[a][b];
}

bool get_bit(const Form11& f, int bit) {
    return (f.w[static_cast<std::size_t>(bit / 64)] >> (bit % 64)) & 1ULL;
}

void set_bit(Form11& f, int bit) {
    f.w[static_cast<std::size_t>(bit / 64)] |= U64(1) << (bit % 64);
}

void set_bit120(U64& lo, U64& hi, int bit) {
    if (bit < 64) {
        lo |= U64(1) << bit;
    } else {
        hi |= U64(1) << (bit - 64);
    }
}

bool get_bit120(U64 lo, U64 hi, int bit) {
    return bit < 64 ? ((lo >> bit) & 1ULL) : ((hi >> (bit - 64)) & 1ULL);
}

U16 gf_mul(U16 a, U16 b) {
    int aa = a;
    int bb = b;
    int out = 0;
    while (bb) {
        if (bb & 1) out ^= aa;
        bb >>= 1;
        aa <<= 1;
        if (aa & NPTS) aa ^= GF_POLY;
    }
    return static_cast<U16>(out & (NPTS - 1));
}

U16 gf_pow(U16 a, int e) {
    U16 out = 1;
    while (e) {
        if (e & 1) out = gf_mul(out, a);
        a = gf_mul(a, a);
        e >>= 1;
    }
    return out;
}

int gf_trace(U16 a) {
    U16 y = a;
    U16 sum = 0;
    for (int i = 0; i < N; i++) {
        sum ^= y;
        y = gf_mul(y, y);
    }
    return sum & 1U;
}


Form11 trace_x7_form() {
    std::array<unsigned char, NPTS> values{};
    for (int x = 0; x < NPTS; x++) {
        values[static_cast<std::size_t>(x)] = static_cast<unsigned char>(gf_trace(gf_pow(static_cast<U16>(x), 7)));
    }

    for (int bit = 0; bit < N; bit++) {
        int step = 1 << bit;
        for (int mask = 0; mask < NPTS; mask++) {
            if (mask & step) values[static_cast<std::size_t>(mask)] ^= values[static_cast<std::size_t>(mask ^ step)];
        }
    }

    Form11 f;
    int coeff = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            for (int k = j + 1; k < N; k++, coeff++) {
                int mask = (1 << i) | (1 << j) | (1 << k);
                if (values[static_cast<std::size_t>(mask)]) set_bit(f, coeff);
            }
        }
    }
    return f;
}

int form_terms(const Form11& f) {
    return std::popcount(f.w[0]) + std::popcount(f.w[1]) + std::popcount(f.w[2]);
}

std::string decimal_u128(U128 x) {
    if (x == 0) return "0";
    std::string s;
    while (x) {
        s.push_back(static_cast<char>('0' + static_cast<int>(x % 10)));
        x /= 10;
    }
    std::reverse(s.begin(), s.end());
    return s;
}

struct Split {
    U64 e_lo = 0;
    U64 e_hi = 0;
    U64 q_bits = 0;
    int e_terms = 0;
    int q_terms = 0;
    std::array<std::int16_t, QPTS> base0{};
    std::array<std::int16_t, QPTS> base1{};
};

template <int LEN>
void fwht_stage1024(std::int16_t* p) {
    for (int i = 0; i < QPTS; i += (LEN << 1)) {
        for (int j = 0; j < LEN; j++) {
            int x = p[i + j];
            int y = p[i + j + LEN];
            p[i + j] = static_cast<std::int16_t>(x + y);
            p[i + j + LEN] = static_cast<std::int16_t>(x - y);
        }
    }
}

void fwht1024(std::array<std::int16_t, QPTS>& a) {
    std::int16_t* p = a.data();
    fwht_stage1024<1>(p);
    fwht_stage1024<2>(p);
    fwht_stage1024<4>(p);
    fwht_stage1024<8>(p);
    fwht_stage1024<16>(p);
    fwht_stage1024<32>(p);
    fwht_stage1024<64>(p);
    fwht_stage1024<128>(p);
    fwht_stage1024<256>(p);
    fwht_stage1024<512>(p);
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

void add_weight(SpectrumScratch& scratch, int weight) {
    U16& count = scratch.counts[static_cast<std::size_t>(weight)];
    if (count == 0) scratch.touched[static_cast<std::size_t>(scratch.touched_size++)] = static_cast<U16>(weight);
    count++;
}

AffineSpectrum affine_spectrum(const std::array<std::int16_t, QPTS>& signs,
                               std::array<std::int16_t, QPTS>& walsh,
                               SpectrumScratch& scratch) {
    walsh = signs;
    fwht1024(walsh);

    int best_abs = 0;
    for (int a = 0; a < QPTS; a++) {
        int w = walsh[static_cast<std::size_t>(a)];
        int aw = w >= 0 ? w : -w;
        best_abs = std::max(best_abs, aw);
        add_weight(scratch, 512 - w / 2);
        add_weight(scratch, 512 + w / 2);
    }

    AffineSpectrum out;
    out.best_abs = best_abs;
    out.closest_distance = static_cast<U16>(512 - best_abs / 2);
    for (int i = 0; i < scratch.touched_size; i++) {
        U16 w = scratch.touched[static_cast<std::size_t>(i)];
        U16 c = scratch.counts[static_cast<std::size_t>(w)];
        out.weights.items[static_cast<std::size_t>(out.weights.size++)] = {w, c};
        scratch.counts[static_cast<std::size_t>(w)] = 0;
    }
    scratch.touched_size = 0;
    return out;
}

void build_base_signs(Split& split) {
    const auto& ti = TRIPLES10;
    std::array<int, Q_CUBIC_DIM> masks{};
    int cubic_count = 0;
    for (int bit = 0; bit < Q_CUBIC_DIM; bit++) {
        if (!get_bit120(split.e_lo, split.e_hi, bit)) continue;
        masks[static_cast<std::size_t>(cubic_count++)] =
            (1 << ti.i[bit]) | (1 << ti.j[bit]) | (1 << ti.k[bit]);
    }

    for (int x = 0; x < QPTS; x++) {
        int value = 0;
        for (int i = 0; i < cubic_count; i++) {
            value ^= ((x & masks[static_cast<std::size_t>(i)]) == masks[static_cast<std::size_t>(i)]);
        }
        split.base0[static_cast<std::size_t>(x)] = value ? -1 : 1;
        split.base1[static_cast<std::size_t>(x)] = split.base0[static_cast<std::size_t>(x)];
    }

    const auto& qp = QPOS10;
    for (int bit = 0; bit < QDIM; bit++) {
        if (!((split.q_bits >> bit) & 1ULL)) continue;
        for (int r = 0; r < qp.weight[bit]; r++) {
            int pos = qp.pos[bit][r];
            split.base1[static_cast<std::size_t>(pos)] =
                static_cast<std::int16_t>(-split.base1[static_cast<std::size_t>(pos)]);
        }
    }
}

Split decompose_var(const Form11& f, int var) {
    Split s;

    int global_to_local[N]{};
    int next = 0;
    for (int v = 0; v < N; v++) {
        global_to_local[v] = v == var ? -1 : next++;
    }

    const auto& ti11 = TRIPLES11;
    const auto& ti10 = TRIPLES10;
    const auto& qp = QPOS10;
    for (int bit = 0; bit < CUBIC_DIM; bit++) {
        if (!get_bit(f, bit)) continue;

        int i = ti11.i[bit];
        int j = ti11.j[bit];
        int k = ti11.k[bit];
        if (i == var || j == var || k == var) {
            std::array<int, 2> rest{};
            int nrest = 0;
            if (i != var) rest[nrest++] = global_to_local[i];
            if (j != var) rest[nrest++] = global_to_local[j];
            if (k != var) rest[nrest++] = global_to_local[k];
            if (nrest != 2) throw std::runtime_error("internal split failure");
            if (rest[0] > rest[1]) std::swap(rest[0], rest[1]);
            s.q_bits ^= U64(1) << qp.idx[rest[0]][rest[1]];
            s.q_terms++;
        } else {
            int a = global_to_local[i];
            int b = global_to_local[j];
            int c = global_to_local[k];
            int local_bit = ti10.idx[a][b][c];
            if (local_bit < 0) throw std::runtime_error("internal local triple index failure");
            set_bit120(s.e_lo, s.e_hi, local_bit);
            s.e_terms++;
        }
    }

    build_base_signs(s);
    return s;
}

std::array<U64, QN> derivative_generators(const Split& split) {
    std::array<U64, QN> gens{};
    const auto& ti = TRIPLES10;
    for (int bit = 0; bit < Q_CUBIC_DIM; bit++) {
        if (!get_bit120(split.e_lo, split.e_hi, bit)) continue;

        int a = ti.i[bit];
        int b = ti.j[bit];
        int c = ti.k[bit];
        gens[static_cast<std::size_t>(a)] ^= U64(1) << pair_bit10(b, c);
        gens[static_cast<std::size_t>(b)] ^= U64(1) << pair_bit10(a, c);
        gens[static_cast<std::size_t>(c)] ^= U64(1) << pair_bit10(a, b);
    }
    return gens;
}

struct QuotientSubspace {
    std::array<U64, QDIM> pivot{};
    std::array<int, QDIM> free_bits{};
    int rank = 0;
    int free_dim = 0;
};

void add_to_subspace(QuotientSubspace& subspace, U64 value) {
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

QuotientSubspace build_quotient_subspace(const Split& split) {
    QuotientSubspace out;
    for (U64 g : derivative_generators(split)) {
        if (g != 0) add_to_subspace(out, g);
    }
    if (split.q_bits != 0) add_to_subspace(out, split.q_bits);

    bool is_pivot[QDIM]{};
    for (int p = QDIM - 1; p >= 0; p--) {
        U64 v = out.pivot[static_cast<std::size_t>(p)];
        if (v == 0) continue;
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

PreparedSplit prepare_split(const Form11& f) {
    PreparedSplit best;
    int best_rank = -1;
    int best_var = N;
    for (int var = 0; var < N; var++) {
        Split split = decompose_var(f, var);
        QuotientSubspace quotient = build_quotient_subspace(split);
        if (quotient.rank > best_rank ||
            (quotient.rank == best_rank && split.q_terms < best.split.q_terms) ||
            (quotient.rank == best_rank && split.q_terms == best.split.q_terms && var < best_var)) {
            best.split = std::move(split);
            best.quotient = std::move(quotient);
            best_rank = best.quotient.rank;
            best_var = var;
        }
    }
    return best;
}

U64 embed_free_bits(U64 x, const QuotientSubspace& quotient) {
    U64 out = 0;
    for (int i = 0; i < quotient.free_dim; i++) {
        if ((x >> i) & 1ULL) out |= U64(1) << quotient.free_bits[static_cast<std::size_t>(i)];
    }
    return out;
}

void apply_quadratic(const Split& split,
                     U64 quadratic,
                     std::array<std::int16_t, QPTS>& cur0,
                     std::array<std::int16_t, QPTS>& cur1) {
    cur0 = split.base0;
    cur1 = split.base1;
    const auto& qp = QPOS10;
    while (quadratic) {
        int bit = std::countr_zero(quadratic);
        quadratic &= quadratic - 1;
        for (int r = 0; r < qp.weight[bit]; r++) {
            int pos = qp.pos[bit][r];
            cur0[static_cast<std::size_t>(pos)] = static_cast<std::int16_t>(-cur0[static_cast<std::size_t>(pos)]);
            cur1[static_cast<std::size_t>(pos)] = static_cast<std::int16_t>(-cur1[static_cast<std::size_t>(pos)]);
        }
    }
}

void toggle_quadratic_bit(int bit,
                          std::array<std::int16_t, QPTS>& cur0,
                          std::array<std::int16_t, QPTS>& cur1) {
    const auto& qp = QPOS10;
    for (int r = 0; r < qp.weight[bit]; r++) {
        int pos = qp.pos[bit][r];
        cur0[static_cast<std::size_t>(pos)] = static_cast<std::int16_t>(-cur0[static_cast<std::size_t>(pos)]);
        cur1[static_cast<std::size_t>(pos)] = static_cast<std::int16_t>(-cur1[static_cast<std::size_t>(pos)]);
    }
}

void accumulate_half_convolution(const AffineSpectrum& e0,
                                 const AffineSpectrum& e1,
                                 U64 multiplier,
                                 std::array<U128, HALF_ENUM_BINS>& hist) {
    for (int a = 0; a < e0.weights.size; a++) {
        for (int b = 0; b < e1.weights.size; b++) {
            int w = e0.weights.items[static_cast<std::size_t>(a)].first +
                    e1.weights.items[static_cast<std::size_t>(b)].first;
            if (w > NPTS / 2 || (w & 7)) continue;
            U64 count = U64(e0.weights.items[static_cast<std::size_t>(a)].second) *
                        U64(e1.weights.items[static_cast<std::size_t>(b)].second);
            hist[static_cast<std::size_t>(w / 8)] += U128(multiplier) * U128(count);
        }
    }
}

struct alignas(64) WorkerResult {
    std::array<U128, HALF_ENUM_BINS> hist{};
    int best_distance = NPTS;
    U64 best_count = 0;
};

void record_best(WorkerResult& out, int distance) {
    if (distance < out.best_distance) {
        out.best_distance = distance;
        out.best_count = 1;
    } else if (distance == out.best_distance) {
        out.best_count++;
    }
}

void run_quotient_chunk(const Split& split,
                        const QuotientSubspace& quotient,
                        U64 begin,
                        U64 end,
                        WorkerResult& out) {
    if (begin >= end) return;

    std::array<std::int16_t, QPTS> cur0{};
    std::array<std::int16_t, QPTS> cur1{};
    std::array<std::int16_t, QPTS> walsh0{};
    std::array<std::int16_t, QPTS> walsh1{};
    SpectrumScratch scratch0{};
    SpectrumScratch scratch1{};

    U64 multiplier = U64(1) << quotient.rank;
    U64 gray = begin ^ (begin >> 1);
    apply_quadratic(split, embed_free_bits(gray, quotient), cur0, cur1);

    for (U64 step = begin; step < end; step++) {
        AffineSpectrum e0 = affine_spectrum(cur0, walsh0, scratch0);
        AffineSpectrum e1 = affine_spectrum(cur1, walsh1, scratch1);
        accumulate_half_convolution(e0, e1, multiplier, out.hist);
        record_best(out, int(e0.closest_distance) + int(e1.closest_distance));

        if (step + 1 == end) break;
        int bit = quotient.free_bits[static_cast<std::size_t>(std::countr_zero(step + 1))];
        toggle_quadratic_bit(bit, cur0, cur1);
    }
}

int min_weight_from_half_enum(const std::array<U128, HALF_ENUM_BINS>& half) {
    for (int t = 0; t < HALF_ENUM_BINS; t++) {
        if (half[static_cast<std::size_t>(t)] != 0) return 8 * t;
    }
    return NPTS;
}

U128 half_enum_coset_size(const std::array<U128, HALF_ENUM_BINS>& half) {
    U128 total = half[HALF_ENUM_BINS - 1];
    for (int t = 0; t + 1 < HALF_ENUM_BINS; t++) total += U128(2) * half[static_cast<std::size_t>(t)];
    return total;
}

struct ExactResult {
    std::array<U128, HALF_ENUM_BINS> weight_enum{};
    int min_weight = 0;
    int translation_rank = 0;
    int quotient_dim = 0;
    U64 quotient_representatives = 0;
    U64 best_representatives = 0;
    int threads = 0;
};

ExactResult compute_coset_weight_enumerator(const Form11& f, int threads) {
    threads = std::max(1, threads);

    PreparedSplit prepared = prepare_split(f);
    const Split& split = prepared.split;
    const QuotientSubspace& quotient = prepared.quotient;
    U64 quotient_representatives = U64(1) << quotient.free_dim;

    std::vector<WorkerResult> partials(static_cast<std::size_t>(threads));
    std::vector<std::thread> pool;
    pool.reserve(static_cast<std::size_t>(threads));
    for (int tid = 0; tid < threads; tid++) {
        U64 begin = (quotient_representatives * U64(tid)) / U64(threads);
        U64 end = (quotient_representatives * U64(tid + 1)) / U64(threads);
        pool.emplace_back([&, tid, begin, end]() {
            run_quotient_chunk(split, quotient, begin, end, partials[static_cast<std::size_t>(tid)]);
        });
    }
    for (auto& thread : pool) thread.join();

    ExactResult out;
    out.translation_rank = quotient.rank;
    out.quotient_dim = quotient.free_dim;
    out.quotient_representatives = quotient_representatives;
    out.threads = threads;

    int best_distance = NPTS;
    for (int tid = 0; tid < threads; tid++) {
        const WorkerResult& wr = partials[static_cast<std::size_t>(tid)];
        for (int t = 0; t < HALF_ENUM_BINS; t++) {
            out.weight_enum[static_cast<std::size_t>(t)] += wr.hist[static_cast<std::size_t>(t)];
        }
        if (wr.best_distance < best_distance) {
            best_distance = wr.best_distance;
            out.best_representatives = wr.best_count;
        } else if (wr.best_distance == best_distance) {
            out.best_representatives += wr.best_count;
        }
    }

    out.min_weight = min_weight_from_half_enum(out.weight_enum);
    if (out.min_weight != best_distance) throw std::runtime_error("min weight mismatch");
    if (half_enum_coset_size(out.weight_enum) != (U128(1) << 67)) throw std::runtime_error("coset size check failed");
    return out;
}

int default_threads() {
    unsigned int n = std::thread::hardware_concurrency();
    return n == 0 ? 1 : static_cast<int>(n);
}

void print_result(const ExactResult& result, double wall_s) {
    fmt::print("Computed in {} seconds.\n", static_cast<long long>(wall_s));

    fmt::print("\n");
    fmt::print("w     A_w\n");
    fmt::print("----  --------------------\n");
    for (int t = 0; t < HALF_ENUM_BINS; t++) {
        U128 count = result.weight_enum[static_cast<std::size_t>(t)];
        if (count != 0) fmt::print("{:>4}  {}\n", 8 * t, decimal_u128(count));
    }
}

int main(int argc, char** argv) {
    CLI::App app{"RM(2,11) coset enumerator for Tr_11(x^7)"};
    int threads = default_threads();

    app.add_option("-t,--threads", threads, "Worker threads")->check(CLI::PositiveNumber);
    CLI11_PARSE(app, argc, argv);

    try {
        Form11 f = trace_x7_form();
        int terms = form_terms(f);
        if (terms != 86) throw std::runtime_error("Tr_11(x^7) expansion does not have 86 terms");

        fmt::print("Started enumerating f(x)+RM(2,11) for f(x)=Tr_11(x^7).\n");
        std::fflush(stdout);

        auto t0 = Clock::now();
        ExactResult result = compute_coset_weight_enumerator(f, threads);
        auto t1 = Clock::now();
        double wall_s = std::chrono::duration<double>(t1 - t0).count();

        if (result.min_weight != 856) throw std::runtime_error("expected min weight 856");
        print_result(result, wall_s);
    } catch (const std::exception& e) {
        fmt::print(stderr, "ERROR: {}\n", e.what());
        return 1;
    }
    return 0;
}

