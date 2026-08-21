// lb_lvl5.cpp 
// 
// g++ -std=c++20 -O3 exp/lb_lvl5.cpp -o bin/lb_lvl5 && bin/lb_lvl5
// 
// m   LB  time, s
// --  --  -------
//  9  30  1.28
// 10  32  1.45
// 11  34  1.74

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

using U8 = std::uint8_t;
using U16 = std::uint16_t;
using U32 = std::uint32_t;
using U64 = std::uint64_t;
using Triple = std::array<int, 3>;

constexpr std::array<Triple, 12> CUBIC9 {{{0,3,6},{0,4,7},{0,5,8},{1,3,7},{1,4,6},{1,4,8},{1,5,6},{2,3,8},{2,4,6},{2,5,7},{2,5,8},{6,7,8 }}};
constexpr std::array<Triple, 12> CUBIC10{{{0,3,6},{0,4,7},{0,5,8},{1,3,7},{1,4,6},{1,4,8},{1,5,6},{2,3,8},{2,4,6},{2,5,7},{2,5,8},{7,8,9 }}};
constexpr std::array<Triple, 12> CUBIC11{{{0,3,6},{0,4,7},{0,5,8},{1,3,7},{1,4,6},{1,4,8},{1,5,6},{2,3,8},{2,4,6},{2,5,7},{2,5,8},{8,9,10}}};

template <int Variables>
class Checker {
    static constexpr int M = Variables;
    static constexpr int U_FIRST = 0;
    static constexpr int U_DIM = 6;
    static constexpr int QUADRATIC_DIM = M * (M - 1) / 2;
    static constexpr int P_DIM = M * (M - 1) * (M - 2) * (M - 3) / 24;
    static constexpr int P_DEGREE = M - 4;
    static constexpr int ROW_WORDS = (P_DIM + 63) / 64;
    static constexpr int Q_DIM = QUADRATIC_DIM - M;
    static constexpr int N_DIM = 12;
    static constexpr int LOCAL_DIM = U_DIM * (U_DIM - 1) / 2;
    static constexpr int TARGET_RANK = 10;
    static constexpr int BAD_RANK = TARGET_RANK - 2;
    static constexpr U16 FULL = (U16{1} << M) - 1;
    static constexpr U16 U_MASK = U16(((U16{1} << U_DIM) - 1) << U_FIRST);

    using Row = std::array<U64, ROW_WORDS>;

    static void set_bit(Row& row, int bit) {
        row[bit / 64] |= U64{1} << (bit % 64);
    }
    static void toggle_bit(Row& row, int bit) {
        row[bit / 64] ^= U64{1} << (bit % 64);
    }
    static bool get_bit(const Row& row, int bit) {
        return (row[bit / 64] >> (bit % 64)) & 1;
    }
    static bool empty(const Row& row) {
        return std::all_of(row.begin(), row.end(), [](U64 word) { return word == 0; });
    }
    static void xor_with(Row& a, const Row& b) {
        for (int word = 0; word < ROW_WORDS; word++) a[word] ^= b[word];
    }

    struct AffineSystem {
        std::array<Row, P_DIM> rows{};
        std::array<U8, P_DIM> targets{};
        std::array<U8, P_DIM> used{};
        bool consistent = true;

        void add(Row row, int target) {
            while (consistent) {
                int pivot = -1;
                for (int word = ROW_WORDS - 1; word >= 0; word--) {
                    if (!row[word]) continue;
                    pivot = 64 * word + 63 - std::countl_zero(row[word]);
                    break;
                }
                if (pivot < 0) {
                    if (target & 1) consistent = false;
                    return;
                }
                if (!used[pivot]) {
                    rows[pivot] = row;
                    targets[pivot] = U8(target & 1);
                    used[pivot] = 1;
                    return;
                }
                Checker::xor_with(row, rows[pivot]);
                target ^= targets[pivot];
            }
        }
    };

    const std::array<Triple, 12>& cubic_;
    std::array<U16, QUADRATIC_DIM> pair_masks_{};
    std::array<U16, P_DIM> p_masks_{};
    std::array<int, 1 << M> pair_index_{};
    std::array<int, 1 << M> p_index_{};

    std::vector<U64> q_basis_;
    std::vector<U64> n_basis_;
    std::array<int, LOCAL_DIM> local_p_{};
    std::array<std::array<std::pair<Row, U8>, Q_DIM>, N_DIM> n_constraints_{};

    static U16 variable(int i) {
        return U16{1} << i;
    }

    static U16 monomial(const Triple& term) {
        return variable(term[0]) | variable(term[1]) | variable(term[2]);
    }

    void build_monomials() {
        pair_index_.fill(-1);
        p_index_.fill(-1);

        int bit = 0;
        for (int i = 0; i < M; i++) {
            for (int j = i + 1; j < M; j++) {
                U16 mask = variable(i) | variable(j);
                pair_masks_[bit] = mask;
                pair_index_[mask] = bit++;
            }
        }

        bit = 0;
        for (int mask = 0; mask <= FULL; mask++) {
            if (std::popcount(U32(mask)) != P_DEGREE) continue;
            p_masks_[bit] = U16(mask);
            p_index_[mask] = bit++;
        }
        if (bit != P_DIM) throw std::runtime_error("bad parameter monomial count");
    }

    std::array<U16, QUADRATIC_DIM> contraction_columns() const {
        std::array<U16, QUADRATIC_DIM> columns{};
        for (const Triple& term : cubic_) {
            int a = term[0];
            int b = term[1];
            int c = term[2];
            columns[pair_index_[variable(a) | variable(b)]] ^= variable(c);
            columns[pair_index_[variable(a) | variable(c)]] ^= variable(b);
            columns[pair_index_[variable(b) | variable(c)]] ^= variable(a);
        }
        return columns;
    }

    static std::vector<U64> kernel_basis(const std::vector<std::pair<U16, U64>>& columns) {
        std::array<U16, M> pivot_values{};
        std::array<U64, M> pivot_combinations{};
        std::vector<U64> kernel;

        for (auto [value0, combination0] : columns) {
            U16 value = value0;
            U64 combination = combination0;
            while (value) {
                int pivot = std::bit_width(U32(value)) - 1;
                if (pivot_values[pivot]) {
                    value ^= pivot_values[pivot];
                    combination ^= pivot_combinations[pivot];
                } else {
                    pivot_values[pivot] = value;
                    pivot_combinations[pivot] = combination;
                    break;
                }
            }
            if (!value) kernel.push_back(combination);
        }
        return kernel;
    }

    std::pair<Row, U8> equation(U64 q, U64 r) const {
        Row row{};
        int target = 0;
        while (q) {
            int a = std::countr_zero(q);
            U64 rb = r;
            while (rb) {
                int b = std::countr_zero(rb);
                U16 product = pair_masks_[a] | pair_masks_[b];
                for (int p = 0; p < P_DIM; p++) {
                    if ((product | p_masks_[p]) == FULL) toggle_bit(row, p);
                }
                for (const Triple& term : cubic_) {
                    target ^= (product | (FULL ^ monomial(term))) == FULL;
                }
                rb &= rb - 1;
            }
            q &= q - 1;
        }
        return {row, U8(target)};
    }

    static std::vector<U16> matrix_kernel(std::array<U16, N_DIM> rows) {
        std::array<U16, N_DIM> pivots{};
        for (U16 row : rows) {
            U16 x = row;
            while (x) {
                int pivot = std::bit_width(U32(x)) - 1;
                if (pivots[pivot]) x ^= pivots[pivot];
                else {
                    pivots[pivot] = x;
                    break;
                }
            }
        }
        for (int pivot = 0; pivot < N_DIM; pivot++) {
            if (!pivots[pivot]) continue;
            for (int other = 0; other < N_DIM; other++) {
                if (other != pivot && pivots[other] && ((pivots[other] >> pivot) & 1)) {
                    pivots[other] ^= pivots[pivot];
                }
            }
        }

        std::vector<U16> kernel;
        for (int free = 0; free < N_DIM; free++) {
            if (pivots[free]) continue;
            U16 vector = U16{1} << free;
            for (int pivot = 0; pivot < N_DIM; pivot++) {
                if (pivots[pivot] && ((pivots[pivot] >> free) & 1)) {
                    vector ^= U16{1} << pivot;
                }
            }
            kernel.push_back(vector);
        }
        return kernel;
    }

    static U16 combine(const std::vector<U16>& basis, U16 coefficients) {
        U16 result = 0;
        while (coefficients) {
            int bit = std::countr_zero(coefficients);
            result ^= basis[bit];
            coefficients &= U16(coefficients - 1);
        }
        return result;
    }

    AffineSystem local_fibre(U16 assignment) const {
        AffineSystem system;
        for (int bit = 0; bit < LOCAL_DIM; bit++) {
            Row unit{};
            set_bit(unit, local_p_[bit]);
            system.add(unit, (assignment >> bit) & 1);
        }
        return system;
    }

    void add_radical_vector(AffineSystem& system, U16 q) const {
        for (int j = 0; j < Q_DIM; j++) {
            Row row{};
            int target = 0;
            U16 bits = q;
            while (bits) {
                int i = std::countr_zero(bits);
                xor_with(row, n_constraints_[i][j].first);
                target ^= n_constraints_[i][j].second;
                bits &= U16(bits - 1);
            }
            system.add(row, target);
        }
    }

    static std::vector<U16> canonical_basis(std::vector<U16> rows) {
        std::array<U16, N_DIM> pivots{};
        for (U16 row : rows) {
            U16 x = row;
            while (x) {
                int pivot = std::bit_width(U32(x)) - 1;
                if (pivots[pivot]) x ^= pivots[pivot];
                else {
                    pivots[pivot] = x;
                    break;
                }
            }
        }
        for (int pivot = 0; pivot < N_DIM; pivot++) {
            if (!pivots[pivot]) continue;
            for (int other = 0; other < N_DIM; other++) {
                if (other != pivot && pivots[other] && ((pivots[other] >> pivot) & 1)) {
                    pivots[other] ^= pivots[pivot];
                }
            }
        }
        std::vector<U16> basis;
        for (int pivot = N_DIM - 1; pivot >= 0; pivot--) {
            if (pivots[pivot]) basis.push_back(pivots[pivot]);
        }
        return basis;
    }

    static bool in_span(const std::vector<U16>& basis, U16 vector) {
        U16 x = vector;
        for (U16 row : basis) {
            int pivot = std::bit_width(U32(row)) - 1;
            if ((x >> pivot) & 1) x ^= row;
        }
        return x == 0;
    }

    bool close_fibre(const AffineSystem& system, const std::vector<U16>& radical,
                     int required, const std::vector<U16>& core,
                     std::set<std::vector<U16>>& closed) const {
        if (closed.contains(core)) return true;
        if (!system.consistent) {
            closed.insert(core);
            return true;
        }
        if (int(core.size()) == required) return false;

        const int hitting_dimension = int(radical.size()) - required + 1;
        std::vector<U16> hitting;
        std::vector<U16> span = core;
        for (int bit = 0;
             bit < int(radical.size()) && int(hitting.size()) < hitting_dimension; bit++) {
            U16 q = U16{1} << bit;
            if (in_span(span, q)) continue;
            hitting.push_back(q);
            span.push_back(q);
            span = canonical_basis(std::move(span));
        }
        if (int(hitting.size()) != hitting_dimension) {
            throw std::runtime_error("cannot construct hitting space");
        }

        for (int mask = 1; mask < (1 << hitting_dimension); mask++) {
            U16 q = combine(hitting, U16(mask));
            std::vector<U16> child = core;
            child.push_back(q);
            child = canonical_basis(std::move(child));
            AffineSystem child_system = system;
            add_radical_vector(child_system, combine(radical, q));
            if (!close_fibre(child_system, radical, required, child, closed)) {
                return false;
            }
        }

        closed.insert(core);
        return true;
    }

    void build_spaces() {
        auto columns = contraction_columns();

        std::vector<std::pair<U16, U64>> full_columns;
        for (int bit = 0; bit < QUADRATIC_DIM; bit++) {
            full_columns.push_back({columns[bit], U64{1} << bit});
        }
        q_basis_ = kernel_basis(full_columns);
        if (q_basis_.size() != Q_DIM) throw std::runtime_error("unexpected dim Q");

        std::vector<std::pair<U16, U64>> local_columns;
        for (int bit = 0; bit < QUADRATIC_DIM; bit++) {
            if ((pair_masks_[bit] & U_MASK) == pair_masks_[bit]) {
                local_columns.push_back({columns[bit], U64{1} << bit});
            }
        }
        n_basis_ = kernel_basis(local_columns);
        if (n_basis_.size() != N_DIM) throw std::runtime_error("unexpected dim N");

        int count = 0;
        for (U16 quartic = U_MASK; quartic; quartic = U16((quartic - 1) & U_MASK)) {
            if (std::popcount(U32(quartic)) == 4) {
                local_p_[count++] = p_index_[FULL ^ quartic];
            }
        }
        if (count != LOCAL_DIM) throw std::runtime_error("bad local coefficient count");

        for (U64 q : q_basis_) {
            U16 image = 0;
            U64 bits = q;
            while (bits) {
                int bit = std::countr_zero(bits);
                image ^= columns[bit];
                bits &= bits - 1;
            }
            if (image) throw std::runtime_error("invalid Q basis");
            auto [row, target] = equation(q, q);
            if (!empty(row) || target) throw std::runtime_error("b_p is not alternating");
        }

        for (int i = 0; i < N_DIM; i++) {
            for (int j = 0; j < Q_DIM; j++) {
                n_constraints_[i][j] = equation(n_basis_[i], q_basis_[j]);
            }
        }
    }

public:
    explicit Checker(const std::array<Triple, 12>& cubic) : cubic_(cubic) {}

    double run() {
        auto start = std::chrono::steady_clock::now();
        build_monomials();
        build_spaces();

        std::array<U16, N_DIM> matrix{};
        std::array<std::array<U16, N_DIM>, LOCAL_DIM> delta{};
        Row allowed{};
        for (int p : local_p_) set_bit(allowed, p);

        for (int i = 0; i < N_DIM; i++) {
            for (int j = i + 1; j < N_DIM; j++) {
                auto [row, target] = equation(n_basis_[i], n_basis_[j]);
                if (target) {
                    matrix[i] |= U16{1} << j;
                    matrix[j] |= U16{1} << i;
                }
                Row outside = row;
                for (int word = 0; word < ROW_WORDS; word++) {
                    outside[word] &= ~allowed[word];
                }
                if (!empty(outside)) {
                    throw std::runtime_error("restriction uses a nonlocal coefficient");
                }
                for (int p = 0; p < LOCAL_DIM; p++) {
                    if (!get_bit(row, local_p_[p])) continue;
                    delta[p][i] |= U16{1} << j;
                    delta[p][j] |= U16{1} << i;
                }
            }
        }

        U32 previous_gray = 0;

        for (U32 value = 0; value < (U32{1} << LOCAL_DIM); value++) {
            U32 gray = value ^ (value >> 1);
            if (value) {
                int changed = std::countr_zero(gray ^ previous_gray);
                for (int row = 0; row < N_DIM; row++) matrix[row] ^= delta[changed][row];
            }
            previous_gray = gray;

            std::vector<U16> radical = matrix_kernel(matrix);
            int rank = N_DIM - int(radical.size());
            if (rank >= TARGET_RANK) continue;
            if ((rank & 1) || rank > BAD_RANK) {
                throw std::runtime_error("invalid alternating rank");
            }
            const int required = N_DIM - (BAD_RANK + rank) / 2;
            std::set<std::vector<U16>> closed;
            if (!close_fibre(local_fibre(U16(gray)), radical, required, {}, closed)) {
                throw std::runtime_error("found a low-rank multiplier form");
            }
        }

        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }
};

int main() {
    const std::array<double, 3> times{
        Checker<9>(CUBIC9).run(),
        Checker<10>(CUBIC10).run(),
        Checker<11>(CUBIC11).run(),
    };

    std::cout << "m   LB  time, s\n"
                 "--  --  -------\n";
    for (int i = 0; i < 3; i++) {
        int m = 9 + i;
        std::cout << std::right << std::setw(2) << m << "  "
                  << std::setw(2) << 2 * m + 12 << "  "
                  << std::fixed << std::setprecision(2) << times[i] << '\n';
    }
}
