// lb_lvl6.cpp 
// 
// g++ -std=c++20 -O3 exp/lb_lvl6.cpp -o bin/lb_lvl6 && bin/lb_lvl6
// 
// m   LB  time, s
// --  --  -------
//  9  32  75.06

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using U8 = std::uint8_t;
using U16 = std::uint16_t;
using U32 = std::uint32_t;
using U64 = std::uint64_t;
using U128 = unsigned __int128;
using Triple = std::array<int, 3>;

constexpr int M = 9;
constexpr int U_FIRST = 0;
constexpr int U_DIM = 6;
constexpr int QUADRATIC_DIM = M * (M - 1) / 2;
constexpr int P_DIM = M * (M - 1) * (M - 2) * (M - 3) / 24;
constexpr int Q_DIM = QUADRATIC_DIM - M;
constexpr int W_DIM = 12;
constexpr int LOCAL_DIM = U_DIM * (U_DIM - 1) / 2;
constexpr U16 FULL = (U16{1} << M) - 1;
constexpr U16 U_MASK = U16(((U16{1} << U_DIM) - 1) << U_FIRST);
using Action = std::array<U16, W_DIM>;

constexpr std::array<Triple, 12> CUBIC{{
    {0, 3, 6}, {0, 4, 7}, {0, 5, 8},
    {1, 3, 7}, {1, 4, 6}, {1, 4, 8}, {1, 5, 6},
    {2, 3, 8}, {2, 4, 6}, {2, 5, 7}, {2, 5, 8},
    {6, 7, 8},
}};

constexpr std::array<std::array<U16, M>, 4> SYMMETRIES{{
    {{2, 5, 1, 8, 16, 32, 128, 256, 320}},
    {{8, 16, 32, 1, 2, 4, 64, 128, 256}},
    {{1, 2, 4, 9, 18, 36, 64, 128, 256}},
    {{2, 6, 7, 16, 48, 56, 64, 448, 128}},
}};

int high(U128 value) {
    U64 upper = U64(value >> 64);
    if (upper) return 64 + std::bit_width(upper) - 1;
    U64 lower = U64(value);
    return lower ? std::bit_width(lower) - 1 : -1;
}

int low(U128 value) {
    U64 lower = U64(value);
    return lower ? std::countr_zero(lower) : 64 + std::countr_zero(U64(value >> 64));
}

int parity(U128 value) {
    return (std::popcount(U64(value)) + std::popcount(U64(value >> 64))) & 1;
}

struct AffineSolution {
    U128 base = 0;
    std::vector<U128> directions;
};

struct AffineSystem {
    std::array<U128, P_DIM> rows{};
    U128 used = 0;
    U128 targets = 0;
    bool consistent = true;

    void add(U128 row, int target) {
        while (consistent) {
            int pivot = high(row);
            if (pivot < 0) {
                consistent = (target & 1) == 0;
                return;
            }
            if (((used >> pivot) & 1) == 0) {
                rows[pivot] = row;
                used |= U128{1} << pivot;
                if (target & 1) targets |= U128{1} << pivot;
                return;
            }
            row ^= rows[pivot];
            target ^= int((targets >> pivot) & 1);
        }
    }

    U128 solve(bool homogeneous, int free_variable = -1) const {
        U128 result = free_variable < 0 ? 0 : U128{1} << free_variable;
        for (int pivot = 0; pivot < P_DIM; pivot++) {
            if (((used >> pivot) & 1) == 0) continue;
            int target = homogeneous ? 0 : int((targets >> pivot) & 1);
            if (parity(rows[pivot] & result) != target) result ^= U128{1} << pivot;
        }
        return result;
    }

    AffineSolution finish() const {
        if (!consistent) throw std::runtime_error("inconsistent affine system");
        AffineSolution result;
        result.base = solve(false);
        for (int variable = 0; variable < P_DIM; variable++) {
            if (((used >> variable) & 1) == 0) {
                result.directions.push_back(solve(true, variable));
            }
        }
        return result;
    }
};

using Matrix = std::array<U32, Q_DIM>;
using Cross = std::array<U64, 3>;

struct MatrixSpace {
    Matrix base{};
    std::vector<Matrix> directions;
};

using AffineBit = U128;

struct U128Hash {
    std::size_t operator()(U128 value) const noexcept {
        U128 r = U128(U64(value) ^ 0x9e3779b97f4a7c15ULL) *
                 (U64(value >> 64) ^ 0xe7037ed1a0b428dbULL);
        return U64(r) ^ U64(r >> 64);
    }
};

using SparsePolynomial = std::unordered_set<U128, U128Hash>;

struct PolynomialSystem {
    int variables = 0;
    std::vector<SparsePolynomial> equations;
};

struct Branch {
    U16 restriction = 0;
    U8 rank = 0;
    U8 cross_rank = 0;
    std::vector<U16> radical_core;
};

class Checker {
    std::array<U16, QUADRATIC_DIM> pair_masks_{};
    std::array<U16, P_DIM> p_masks_{};
    std::array<int, U16{1} << M> pair_index_{};
    std::array<int, U16{1} << M> p_index_{};
    std::array<U16, CUBIC.size()> f_terms_{};
    std::array<std::array<U128, QUADRATIC_DIM>, QUADRATIC_DIM> primitive_rows_{};
    std::array<std::array<U8, QUADRATIC_DIM>, QUADRATIC_DIM> primitive_targets_{};

    std::vector<U64> q_basis_;
    std::vector<U64> w_basis_;
    std::vector<U32> w_coordinates_;
    std::array<int, LOCAL_DIM> local_p_{};
    std::array<std::array<std::pair<U128, U8>, Q_DIM>, Q_DIM> q_constraints_{};

    static U16 variable(int i) {
        return U16{1} << i;
    }

    static U16 monomial(const Triple& term) {
        return variable(term[0]) | variable(term[1]) | variable(term[2]);
    }

    template <class UInt>
    static std::vector<UInt> rref(std::vector<UInt> rows, int dimension) {
        std::vector<UInt> pivots(static_cast<std::size_t>(dimension));
        for (UInt row : rows) {
            while (row) {
                int pivot = std::bit_width(row) - 1;
                if (pivots[pivot]) row ^= pivots[pivot];
                else {
                    pivots[pivot] = row;
                    break;
                }
            }
        }
        for (int pivot = 0; pivot < dimension; pivot++) {
            if (!pivots[pivot]) continue;
            for (int other = 0; other < dimension; other++) {
                if (other != pivot && ((pivots[other] >> pivot) & 1)) {
                    pivots[other] ^= pivots[pivot];
                }
            }
        }
        return pivots;
    }

    static std::vector<U16> kernel(std::vector<U16> rows, int dimension) {
        std::vector<U16> pivots = rref(std::move(rows), dimension);
        std::vector<U16> result;
        for (int free = 0; free < dimension; free++) {
            if (pivots[free]) continue;
            U16 vector = U16{1} << free;
            for (int pivot = 0; pivot < dimension; pivot++) {
                if (pivots[pivot] && ((pivots[pivot] >> free) & 1)) {
                    vector ^= U16{1} << pivot;
                }
            }
            result.push_back(vector);
        }
        return result;
    }

    template <class UInt>
    static std::vector<UInt> basis(std::vector<UInt> rows, int dimension) {
        std::vector<UInt> pivots = rref(std::move(rows), dimension);
        std::vector<UInt> result;
        for (int pivot = dimension - 1; pivot >= 0; pivot--) {
            if (pivots[pivot]) result.push_back(pivots[pivot]);
        }
        return result;
    }

    template <class UInt>
    static std::vector<UInt> complement_basis(
        const std::vector<UInt>& vectors, int ambient_dimension, int count) {
        std::vector<UInt> result;
        std::vector<UInt> span = basis(vectors, ambient_dimension);
        for (int bit = 0; bit < ambient_dimension && int(result.size()) < count; bit++) {
            auto extended = span;
            extended.push_back(UInt{1} << bit);
            extended = basis(std::move(extended), ambient_dimension);
            if (extended.size() == span.size()) continue;
            result.push_back(UInt{1} << bit);
            span = std::move(extended);
        }
        if (int(result.size()) != count) throw std::runtime_error("cannot build complement");
        return result;
    }

    template <class Range, class Coefficients>
    static typename Range::value_type combine(
        const Range& vectors, Coefficients coefficients) {
        typename Range::value_type result = 0;
        while (coefficients) {
            int bit = std::countr_zero(coefficients);
            result ^= vectors[bit];
            coefficients &= Coefficients(coefficients - 1);
        }
        return result;
    }

    void build_monomials() {
        pair_index_.fill(-1);
        p_index_.fill(-1);
        int pair = 0;
        for (int i = 0; i < M; i++) {
            for (int j = i + 1; j < M; j++) {
                U16 mask = variable(i) | variable(j);
                pair_masks_[pair] = mask;
                pair_index_[mask] = pair++;
            }
        }
        int p = 0;
        for (U16 mask = 0; mask <= FULL; mask++) {
            if (std::popcount(U32(mask)) != 5) continue;
            p_masks_[p] = mask;
            p_index_[mask] = p++;
        }
        if (pair != QUADRATIC_DIM || p != P_DIM) {
            throw std::runtime_error("bad monomial indexing");
        }

        for (std::size_t i = 0; i < CUBIC.size(); i++) {
            f_terms_[i] = FULL ^ monomial(CUBIC[i]);
        }
        for (int i = 0; i < QUADRATIC_DIM; i++) {
            for (int j = 0; j < QUADRATIC_DIM; j++) {
                U16 product = pair_masks_[i] | pair_masks_[j];
                for (int bit = 0; bit < P_DIM; bit++) {
                    if ((product | p_masks_[bit]) == FULL) {
                        primitive_rows_[i][j] |= U128{1} << bit;
                    }
                }
                for (U16 term : f_terms_) {
                    primitive_targets_[i][j] ^= U8((product | term) == FULL);
                }
            }
        }
    }

    std::array<U16, QUADRATIC_DIM> contraction_columns() const {
        std::array<U16, QUADRATIC_DIM> columns{};
        for (const Triple& term : CUBIC) {
            int a = term[0];
            int b = term[1];
            int c = term[2];
            columns[pair_index_[variable(a) | variable(b)]] ^= variable(c);
            columns[pair_index_[variable(a) | variable(c)]] ^= variable(b);
            columns[pair_index_[variable(b) | variable(c)]] ^= variable(a);
        }
        return columns;
    }

    static std::vector<U64> relation_kernel(
        const std::vector<std::pair<U16, U64>>& columns) {
        std::array<U16, M> values{};
        std::array<U64, M> combinations{};
        std::vector<U64> result;
        for (auto [value, combination] : columns) {
            while (value) {
                int pivot = std::bit_width(U32(value)) - 1;
                if (values[pivot]) {
                    value ^= values[pivot];
                    combination ^= combinations[pivot];
                } else {
                    values[pivot] = value;
                    combinations[pivot] = combination;
                    break;
                }
            }
            if (!value) result.push_back(combination);
        }
        return result;
    }

    std::pair<U128, U8> equation(U64 q, U64 r) const {
        U128 row = 0;
        int target = 0;
        while (q) {
            int i = std::countr_zero(q);
            U64 bits = r;
            while (bits) {
                int j = std::countr_zero(bits);
                row ^= primitive_rows_[i][j];
                target ^= primitive_targets_[i][j];
                bits &= bits - 1;
            }
            q &= q - 1;
        }
        return {row, U8(target)};
    }

    void build_spaces() {
        auto columns = contraction_columns();
        std::vector<std::pair<U16, U64>> all;
        std::vector<std::pair<U16, U64>> local;
        for (int bit = 0; bit < QUADRATIC_DIM; bit++) {
            all.push_back({columns[bit], U64{1} << bit});
            if ((pair_masks_[bit] & U_MASK) == pair_masks_[bit]) {
                local.push_back({columns[bit], U64{1} << bit});
            }
        }
        q_basis_ = relation_kernel(all);
        w_basis_ = relation_kernel(local);
        if (q_basis_.size() != Q_DIM || w_basis_.size() != W_DIM) {
            throw std::runtime_error("unexpected multiplier-space dimensions");
        }

        int count = 0;
        for (U16 quartic = U_MASK; quartic; quartic = U16((quartic - 1) & U_MASK)) {
            if (std::popcount(U32(quartic)) == 4) {
                local_p_[count++] = p_index_[FULL ^ quartic];
            }
        }
        if (count != LOCAL_DIM) throw std::runtime_error("bad local parameter map");

        for (U64 q : q_basis_) {
            U16 contraction = 0;
            U64 bits = q;
            while (bits) {
                int bit = std::countr_zero(bits);
                contraction ^= columns[bit];
                bits &= bits - 1;
            }
            auto [row, target] = equation(q, q);
            if (contraction || row || target) throw std::runtime_error("invalid Q basis");
        }
        for (U64 q : w_basis_) w_coordinates_.push_back(q_coordinates(q));
        for (int i = 0; i < Q_DIM; i++) {
            for (int j = 0; j < Q_DIM; j++) {
                q_constraints_[i][j] = equation(q_basis_[i], q_basis_[j]);
            }
        }
    }

    static int restriction_rank(std::array<U16, W_DIM> rows) {
        auto pivots = rref(std::vector<U16>(rows.begin(), rows.end()), W_DIM);
        return std::count_if(pivots.begin(), pivots.end(), [](U16 row) { return row != 0; });
    }

    static U64 transform_quadratic(U64 quadratic, const std::array<U16, M>& rows) {
        U64 result = 0;
        while (quadratic) {
            int source = std::countr_zero(quadratic);
            int pair = 0;
            for (int i = 0; i < M; i++) {
                for (int j = i + 1; j < M; j++, pair++) {
                    if (pair != source) continue;
                    U16 left = rows[i];
                    while (left) {
                        int x = std::countr_zero(left);
                        left &= U16(left - 1);
                        U16 right = rows[j];
                        while (right) {
                            int y = std::countr_zero(right);
                            right &= U16(right - 1);
                            if (x == y) continue;
                            int lo = std::min(x, y);
                            int hi = std::max(x, y);
                            int target = lo * (2 * M - lo - 1) / 2 + hi - lo - 1;
                            result ^= U64{1} << target;
                        }
                    }
                }
            }
            quadratic &= quadratic - 1;
        }
        return result;
    }

    bool fixes_f(const std::array<U16, M>& rows) const {
        std::unordered_set<U16> transformed;
        for (U16 source : f_terms_) {
            std::unordered_set<U16> terms{0};
            while (source) {
                int input = std::countr_zero(source);
                source &= U16(source - 1);
                std::unordered_set<U16> next;
                U16 linear = rows[input];
                while (linear) {
                    U16 bit = U16{1} << std::countr_zero(linear);
                    linear &= U16(linear - 1);
                    for (U16 term : terms) {
                        if (term & bit) continue;
                        U16 product = term | bit;
                        if (!next.erase(product)) next.insert(product);
                    }
                }
                terms = std::move(next);
            }
            for (U16 term : terms) {
                if (std::popcount(U32(term)) != 6) continue;
                if (!transformed.erase(term)) transformed.insert(term);
            }
        }
        return transformed == std::unordered_set<U16>(f_terms_.begin(), f_terms_.end());
    }

    std::vector<Action> symmetry_actions() const {
        std::unordered_map<U64, U16> coordinates;
        for (U16 mask = 0; mask < (U16{1} << W_DIM); mask++) {
            U64 q = 0;
            for (int bit = 0; bit < W_DIM; bit++) {
                if ((mask >> bit) & 1) q ^= w_basis_[bit];
            }
            coordinates.emplace(q, mask);
        }

        std::vector<Action> actions;
        for (const auto& generator : SYMMETRIES) {
            if (!kernel(std::vector<U16>(generator.begin(), generator.end()), M).empty() ||
                !fixes_f(generator)) {
                throw std::runtime_error("invalid symmetry generator");
            }
            std::array<U16, W_DIM> action{};
            for (int bit = 0; bit < W_DIM; bit++) {
                auto it = coordinates.find(transform_quadratic(w_basis_[bit], generator));
                if (it == coordinates.end()) throw std::runtime_error("W is not invariant");
                action[bit] = it->second;
            }
            actions.push_back(action);
        }
        return actions;
    }

    static U16 apply(const Action& action, U16 vector) {
        return combine(action, vector);
    }

    static std::vector<U16> apply(const Action& action, const std::vector<U16>& vectors) {
        std::vector<U16> result;
        for (U16 vector : vectors) result.push_back(apply(action, vector));
        return basis(std::move(result), W_DIM);
    }

    static std::vector<U16> canonical(
        const std::vector<U16>& vectors, const std::vector<Action>& group) {
        std::vector<U16> result = basis(vectors, W_DIM);
        for (const Action& action : group) result = std::min(result, apply(action, vectors));
        return result;
    }

    AffineSystem local_fiber(U16 assignment) const {
        AffineSystem result;
        for (int bit = 0; bit < LOCAL_DIM; bit++) {
            result.add(U128{1} << local_p_[bit], (assignment >> bit) & 1);
        }
        return result;
    }

    void add_radical(AffineSystem& system, U16 q) const {
        add_radical(system, combine(w_coordinates_, q));
    }

    U32 q_coordinates(U64 q) const {
        std::array<U64, QUADRATIC_DIM> pivots{};
        std::array<U32, QUADRATIC_DIM> coordinates{};
        for (int bit = 0; bit < Q_DIM; bit++) {
            U64 value = q_basis_[bit];
            U32 coordinate = U32{1} << bit;
            while (value) {
                int pivot = std::bit_width(value) - 1;
                if (pivots[pivot]) {
                    value ^= pivots[pivot];
                    coordinate ^= coordinates[pivot];
                } else {
                    pivots[pivot] = value;
                    coordinates[pivot] = coordinate;
                    break;
                }
            }
        }
        U32 result = 0;
        while (q) {
            int pivot = std::bit_width(q) - 1;
            if (!pivots[pivot]) throw std::runtime_error("quadratic outside Q");
            q ^= pivots[pivot];
            result ^= coordinates[pivot];
        }
        return result;
    }

    void add_radical(AffineSystem& system, U32 q) const {
        for (int j = 0; j < Q_DIM; j++) {
            U128 row = 0;
            int target = 0;
            U32 bits = q;
            while (bits) {
                int i = std::countr_zero(bits);
                row ^= q_constraints_[i][j].first;
                target ^= q_constraints_[i][j].second;
                bits &= bits - 1;
            }
            system.add(row, target);
        }
    }

    static void add(Matrix& matrix, const Matrix& other) {
        for (int row = 0; row < Q_DIM; row++) matrix[row] ^= other[row];
    }

    static int matrix_high(const Matrix& matrix) {
        for (int row = Q_DIM - 1; row >= 0; row--) {
            if (matrix[row]) return Q_DIM * row + std::bit_width(matrix[row]) - 1;
        }
        return -1;
    }

    static int value(const Matrix& matrix, U32 q, U32 r) {
        U32 row = 0;
        while (q) {
            int bit = std::countr_zero(q);
            row ^= matrix[bit];
            q &= q - 1;
        }
        return std::popcount(row & r) & 1;
    }

    static Cross cross_vector(const Matrix& matrix, const std::vector<U32>& left,
                              const std::vector<U32>& right) {
        Cross result{};
        int bit = 0;
        for (U32 q : left) {
            for (U32 r : right) {
                if (value(matrix, q, r)) result[bit / 64] ^= U64{1} << (bit % 64);
                bit++;
            }
        }
        return result;
    }

    static std::pair<std::vector<Matrix>, std::vector<Matrix>> split_cross(
        const std::vector<Matrix>& directions, const std::vector<U32>& left,
        const std::vector<U32>& right) {
        int dimension = left.size() * right.size();
        std::vector<Matrix> pivots(static_cast<std::size_t>(dimension));
        std::vector<Cross> images(static_cast<std::size_t>(dimension));
        std::vector<U8> used(static_cast<std::size_t>(dimension));
        std::vector<Matrix> kernel;

        for (Matrix direction : directions) {
            Cross image = cross_vector(direction, left, right);
            while (true) {
                int pivot = -1;
                for (int word = 2; word >= 0; word--) {
                    if (image[word]) {
                        pivot = 64 * word + std::bit_width(image[word]) - 1;
                        break;
                    }
                }
                if (pivot < 0) {
                    kernel.push_back(std::move(direction));
                    break;
                }
                if (used[pivot]) {
                    for (int word = 0; word < 3; word++) image[word] ^= images[pivot][word];
                    add(direction, pivots[pivot]);
                } else {
                    used[pivot] = 1;
                    images[pivot] = image;
                    pivots[pivot] = direction;
                    break;
                }
            }
        }

        std::vector<Matrix> image;
        for (int pivot = 0; pivot < dimension; pivot++) {
            if (used[pivot]) image.push_back(pivots[pivot]);
        }
        return {std::move(image), std::move(kernel)};
    }

    Matrix matrix_from_p(U128 p, bool include_constant) const {
        Matrix result{};
        for (int i = 0; i < Q_DIM; i++) {
            for (int j = i + 1; j < Q_DIM; j++) {
                auto [row, target] = q_constraints_[i][j];
                int bit = parity(row & p) ^ (include_constant ? target : 0);
                if (!bit) continue;
                result[i] |= U32{1} << j;
                result[j] |= U32{1} << i;
            }
        }
        return result;
    }

    MatrixSpace matrix_space(const AffineSystem& system) const {
        AffineSolution solution = system.finish();
        MatrixSpace result;
        result.base = matrix_from_p(solution.base, true);

        std::array<Matrix, Q_DIM * Q_DIM> pivots{};
        std::array<U8, Q_DIM * Q_DIM> used{};
        for (U128 p : solution.directions) {
            Matrix direction = matrix_from_p(p, false);
            while (true) {
                int pivot = matrix_high(direction);
                if (pivot < 0) break;
                if (used[pivot]) add(direction, pivots[pivot]);
                else {
                    used[pivot] = 1;
                    pivots[pivot] = direction;
                    result.directions.push_back(std::move(direction));
                    break;
                }
            }
        }
        return result;
    }

    static U128 outside_vector(const Matrix& matrix, const std::vector<U32>& outside) {
        U128 result = 0;
        int bit = 0;
        for (int i = 0; i < int(outside.size()); i++) {
            for (int j = i + 1; j < int(outside.size()); j++, bit++) {
                if (value(matrix, outside[i], outside[j])) result ^= U128{1} << bit;
            }
        }
        return result;
    }

    static std::vector<U16> invert(std::vector<U16> rows) {
        int n = rows.size();
        std::vector<U32> augmented(static_cast<std::size_t>(n));
        for (int i = 0; i < n; i++) augmented[i] = rows[i] | ((U32{1} << i) << n);
        for (int column = 0; column < n; column++) {
            int pivot = column;
            while (pivot < n && ((augmented[pivot] >> column) & 1) == 0) pivot++;
            if (pivot == n) throw std::runtime_error("singular matrix");
            std::swap(augmented[column], augmented[pivot]);
            for (int row = 0; row < n; row++) {
                if (row != column && ((augmented[row] >> column) & 1)) {
                    augmented[row] ^= augmented[column];
                }
            }
        }
        std::vector<U16> result(static_cast<std::size_t>(n));
        for (int i = 0; i < n; i++) result[i] = U16(augmented[i] >> n);
        return result;
    }

    static U128 monomial(int affine_bit) {
        return affine_bit == 0 ? 0 : U128{1} << (affine_bit - 1);
    }

    static void toggle(SparsePolynomial& polynomial, U128 monomial) {
        auto [position, inserted] = polynomial.insert(monomial);
        if (!inserted) polynomial.erase(position);
    }

    static void add_product(SparsePolynomial& polynomial, AffineBit left,
                            AffineBit right) {
        while (left) {
            int x = low(left);
            left &= left - 1;
            AffineBit bits = right;
            while (bits) {
                int y = low(bits);
                bits &= bits - 1;
                toggle(polynomial, monomial(x) | monomial(y));
            }
        }
    }

    static void add_product(SparsePolynomial& polynomial, int variable,
                            AffineBit affine) {
        while (affine) {
            int bit = low(affine);
            affine &= affine - 1;
            toggle(polynomial, (U128{1} << variable) | monomial(bit));
        }
    }

    PolynomialSystem counterexample_system(
        const Branch& branch, const std::array<U16, W_DIM>& restriction) const {
        // Let A=b_p|_W have rank a and K=rad(A). Under rank(b_p)<=10, the
        // cross map from K has rank t<=(10-a)/2. The branch fixes its kernel.
        // After eliminating the nondegenerate part of A, the remaining form
        // has rank at most 10-a iff it has a symplectic Gram representation.
        int a = branch.rank;
        int t = branch.cross_rank;
        int residual_rank = 10 - a;
        int hyperbolic_pairs = residual_rank / 2;

        std::vector<U16> radical =
            kernel(std::vector<U16>(restriction.begin(), restriction.end()), W_DIM);
        std::vector<U16> span = basis(branch.radical_core, W_DIM);
        std::vector<U16> radical_complement;
        for (U16 q : radical) {
            if (int(radical_complement.size()) == t) break;
            auto extended = span;
            extended.push_back(q);
            extended = basis(std::move(extended), W_DIM);
            if (extended.size() == span.size()) continue;
            radical_complement.push_back(q);
            span = std::move(extended);
        }
        if (int(radical_complement.size()) != t) {
            throw std::runtime_error("cannot complement radical core");
        }

        std::vector<U16> nondegenerate;
        span = basis(radical, W_DIM);
        for (int bit = 0; bit < W_DIM && int(nondegenerate.size()) < a; bit++) {
            auto extended = span;
            extended.push_back(U16{1} << bit);
            extended = basis(std::move(extended), W_DIM);
            if (extended.size() == span.size()) continue;
            nondegenerate.push_back(U16{1} << bit);
            span = std::move(extended);
        }
        if (int(nondegenerate.size()) != a) throw std::runtime_error("cannot split W");

        std::vector<U16> symplectic(static_cast<std::size_t>(a));
        for (int i = 0; i < a; i++) {
            U16 row = 0;
            U16 q = nondegenerate[i];
            while (q) {
                int bit = std::countr_zero(q);
                row ^= restriction[bit];
                q &= U16(q - 1);
            }
            for (int j = 0; j < a; j++) {
                if (std::popcount(U32(row & nondegenerate[j])) & 1) {
                    symplectic[i] |= U16{1} << j;
                }
            }
        }
        std::vector<U16> symplectic_inverse = invert(std::move(symplectic));

        AffineSystem constraints = local_fiber(branch.restriction);
        for (U16 q : branch.radical_core) add_radical(constraints, q);
        MatrixSpace matrices = matrix_space(constraints);

        std::vector<U32> outside =
            complement_basis(w_coordinates_, Q_DIM, Q_DIM - W_DIM);

        std::vector<U32> cross_basis;
        for (U16 q : nondegenerate) cross_basis.push_back(combine(w_coordinates_, q));
        for (U16 q : radical_complement) {
            cross_basis.push_back(combine(w_coordinates_, q));
        }
        auto [cross_directions, d_directions] =
            split_cross(matrices.directions, cross_basis, outside);

        std::array<U128, 105> d_pivots{};
        std::array<U8, 105> d_used{};
        for (const Matrix& direction : d_directions) {
            U128 vector = outside_vector(direction, outside);
            while (vector) {
                int pivot = high(vector);
                if (d_used[pivot]) vector ^= d_pivots[pivot];
                else {
                    d_used[pivot] = 1;
                    d_pivots[pivot] = vector;
                    break;
                }
            }
            if (!vector) throw std::runtime_error("dependent outside direction");
        }
        for (int pivot = 0; pivot < 105; pivot++) {
            if (!d_used[pivot]) continue;
            for (int other = 0; other < 105; other++) {
                if (other != pivot && d_used[other] && ((d_pivots[other] >> pivot) & 1)) {
                    d_pivots[other] ^= d_pivots[pivot];
                }
            }
        }
        std::vector<int> free_d;
        for (int bit = 0; bit < 105; bit++) {
            if (!d_used[bit]) free_d.push_back(bit);
        }
        auto quotient = [&](U128 vector) {
            for (int pivot = 104; pivot >= 0; pivot--) {
                if (d_used[pivot] && ((vector >> pivot) & 1)) vector ^= d_pivots[pivot];
            }
            U128 result = 0;
            for (int bit = 0; bit < int(free_d.size()); bit++) {
                if ((vector >> free_d[bit]) & 1) result ^= U128{1} << bit;
            }
            return result;
        };
        std::array<std::vector<int>, 105> quotient_targets;
        for (int bit = 0; bit < 105; bit++) {
            U128 vector = quotient(U128{1} << bit);
            while (vector) {
                int target = high(vector);
                quotient_targets[bit].push_back(target);
                vector ^= U128{1} << target;
            }
        }

        int y_count = cross_directions.size();
        if (y_count >= 127) throw std::runtime_error("too many cross variables");
        std::vector<std::vector<AffineBit>> cross(
            cross_basis.size(), std::vector<AffineBit>(outside.size()));
        for (int i = 0; i < int(cross_basis.size()); i++) {
            for (int j = 0; j < int(outside.size()); j++) {
                AffineBit& bit = cross[i][j];
                bit = value(matrices.base, cross_basis[i], outside[j]);
                for (int y = 0; y < y_count; y++) {
                    if (value(cross_directions[y], cross_basis[i], outside[j])) {
                        bit ^= U128{1} << (1 + y);
                    }
                }
            }
        }

        int z_per_column = residual_rank - t;
        int variables = y_count + int(outside.size()) * z_per_column;
        auto z = [&](int column, int local) {
            return y_count + column * z_per_column + local;
        };
        PolynomialSystem result;
        result.variables = variables;
        result.equations.resize(free_d.size());
        auto distribute = [&](int raw, const auto& action) {
            for (int target : quotient_targets[raw]) action(result.equations[target]);
        };

        U128 base_d = outside_vector(matrices.base, outside);
        for (int raw = 0; raw < 105; raw++) {
            if ((base_d >> raw) & 1) distribute(raw, [&](auto& row) { toggle(row, 0); });
        }
        for (int y = 0; y < y_count; y++) {
            U128 direction = outside_vector(cross_directions[y], outside);
            for (int raw = 0; raw < 105; raw++) {
                if ((direction >> raw) & 1) {
                    distribute(raw, [&](auto& row) { toggle(row, U128{1} << y); });
                }
            }
        }

        int raw = 0;
        for (int first = 0; first < int(outside.size()); first++) {
            for (int second = first + 1; second < int(outside.size()); second++, raw++) {
                for (int i = 0; i < a; i++) {
                    for (int j = 0; j < a; j++) {
                        if ((symplectic_inverse[i] >> j) & 1) {
                            distribute(raw, [&](auto& row) {
                                add_product(row, cross[i][first], cross[j][second]);
                            });
                        }
                    }
                }
                for (int i = 0; i < t; i++) {
                    distribute(raw, [&](auto& row) {
                        add_product(row, z(first, i), cross[a + i][second]);
                        add_product(row, z(second, i), cross[a + i][first]);
                    });
                }
                int local = t;
                for (int pair = t; pair < hyperbolic_pairs; pair++) {
                    distribute(raw, [&](auto& row) {
                        toggle(row, (U128{1} << z(first, local)) |
                                        (U128{1} << z(second, local + 1)));
                        toggle(row, (U128{1} << z(first, local + 1)) |
                                        (U128{1} << z(second, local)));
                    });
                    local += 2;
                }
            }
        }

        result.equations.erase(
            std::remove_if(result.equations.begin(), result.equations.end(),
                           [](const auto& row) { return row.empty(); }),
            result.equations.end());
        return result;
    }

    template <class Range>
    static std::string key(const Range& vectors) {
        std::string result;
        result.reserve(2 * vectors.size());
        for (U16 vector : vectors) {
            result.push_back(char(vector));
            result.push_back(char(vector >> 8));
        }
        return result;
    }

    std::vector<std::vector<U16>> compatible_cores(
        const std::vector<U16>& radical, int codimension, AffineSystem fiber) const {
        int target_dimension = int(radical.size()) - codimension;
        std::vector<std::vector<U16>> result;
        std::unordered_set<std::string> visited;

        auto search = [&](auto&& self, std::vector<U16> core,
                          const AffineSystem& system) -> void {
            if (!visited.insert(key(core)).second) return;
            if (int(core.size()) == target_dimension) {
                result.push_back(std::move(core));
                return;
            }

            std::vector<U16> hitting;
            std::vector<U16> span = core;
            for (U16 q : radical) {
                auto extended = span;
                extended.push_back(q);
                extended = basis(std::move(extended), W_DIM);
                if (extended.size() == span.size()) continue;
                hitting.push_back(q);
                span = std::move(extended);
                if (int(hitting.size()) == codimension + 1) break;
            }
            if (int(hitting.size()) != codimension + 1) {
                throw std::runtime_error("cannot build hitting space");
            }

            for (U16 mask = 1; mask < (U16{1} << hitting.size()); mask++) {
                U16 q = combine(hitting, mask);
                std::vector<U16> child = core;
                child.push_back(q);
                child = basis(std::move(child), W_DIM);
                AffineSystem next = system;
                add_radical(next, q);
                if (next.consistent) self(self, std::move(child), next);
            }
        };
        search(search, {}, fiber);
        return result;
    }

    static bool polynomial_closure(
        PolynomialSystem system, int max_rounds = 6) {
        int variables = system.variables;
        std::vector<U128> monomials;
        for (int target_degree = 0; target_degree <= 3; target_degree++) {
            auto generate = [&](auto&& self, int next, int left, U128 monomial) -> void {
                if (left == 0) {
                    monomials.push_back(monomial);
                    return;
                }
                for (int variable = next; variable <= variables - left; variable++) {
                    self(self, variable + 1, left - 1,
                         monomial | (U128{1} << variable));
                }
            };
            generate(generate, 0, target_degree, 0);
        }

        std::unordered_map<U128, int, U128Hash> column_of;
        for (int column = 0; column < int(monomials.size()); column++) {
            column_of.emplace(monomials[column], column);
        }
        int retained_columns = 1 + variables + variables * (variables - 1) / 2;
        int words = (int(monomials.size()) + 63) / 64;
        std::vector<int> product_columns(std::size_t(variables * retained_columns));
        for (int variable = 0; variable < variables; variable++) {
            for (int source = 0; source < retained_columns; source++) {
                product_columns[variable * retained_columns + source] =
                    column_of.at(monomials[source] | (U128{1} << variable));
            }
        }

        auto toggle_bit = [](std::vector<U64>& row, int column) {
            row[column / 64] ^= U64{1} << (column % 64);
        };
        auto test = [](const std::vector<U64>& row, int column) {
            return (row[column / 64] >> (column % 64)) & 1;
        };
        auto add_row = [](std::vector<U64>& row, const std::vector<U64>& other,
                          int pivot) {
            for (int word = 0; word <= pivot / 64; word++) row[word] ^= other[word];
        };
        auto row_high = [](const std::vector<U64>& row, int limit) {
            for (int word = limit / 64; word >= 0; word--) {
                if (row[word]) return 64 * word + std::bit_width(row[word]) - 1;
            }
            return -1;
        };

        std::vector<std::vector<U64>> dense_equations;
        for (const SparsePolynomial& equation : system.equations) {
            std::vector<U64> row(static_cast<std::size_t>(words));
            for (U128 monomial : equation) toggle_bit(row, column_of.at(monomial));
            dense_equations.push_back(std::move(row));
        }

        for (int round = 1; round <= max_rounds; round++) {
            std::vector<int> pivot_index(monomials.size(), -1);
            std::vector<std::vector<U64>> pivots;
            auto insert = [&](std::vector<U64> row) {
                int pivot = row_high(row, int(monomials.size()) - 1);
                while (pivot >= 0) {
                    if (pivot == 0) return true;
                    if (pivot_index[pivot] >= 0) {
                        add_row(row, pivots[pivot_index[pivot]], pivot);
                        pivot = row_high(row, pivot - 1);
                    } else {
                        pivot_index[pivot] = int(pivots.size());
                        pivots.push_back(std::move(row));
                        return false;
                    }
                }
                return false;
            };

            for (const auto& equation : dense_equations) {
                if (insert(equation)) return true;
                for (int variable = 0; variable < variables; variable++) {
                    std::vector<U64> product(static_cast<std::size_t>(words));
                    for (int source = 0; source < retained_columns; source++) {
                        if (test(equation, source)) {
                            toggle_bit(product,
                                       product_columns[variable * retained_columns + source]);
                        }
                    }
                    if (insert(std::move(product))) {
                        return true;
                    }
                }
            }

            std::vector<int> low;
            for (int pivot = 1; pivot < retained_columns; pivot++) {
                if (pivot_index[pivot] >= 0) low.push_back(pivot);
            }
            for (int pivot : low) {
                const auto& row = pivots[pivot_index[pivot]];
                for (int other : low) {
                    if (other != pivot && test(pivots[pivot_index[other]], pivot)) {
                        add_row(pivots[pivot_index[other]], row, pivot);
                    }
                }
            }

            dense_equations.clear();
            for (int pivot : low) {
                dense_equations.push_back(std::move(pivots[pivot_index[pivot]]));
            }
        }
        return false;
    }

public:
    double run() {
        auto start = std::chrono::steady_clock::now();
        build_monomials();
        build_spaces();

        std::array<U16, W_DIM> restriction{};
        std::array<std::array<U16, W_DIM>, LOCAL_DIM> delta{};
        U128 local_parameters = 0;
        for (int p : local_p_) local_parameters |= U128{1} << p;
        for (int i = 0; i < W_DIM; i++) {
            for (int j = i + 1; j < W_DIM; j++) {
                auto [row, target] = equation(w_basis_[i], w_basis_[j]);
                if (target) {
                    restriction[i] |= U16{1} << j;
                    restriction[j] |= U16{1} << i;
                }
                if (row & ~local_parameters) {
                    throw std::runtime_error("restriction uses a nonlocal parameter");
                }
                for (int p = 0; p < LOCAL_DIM; p++) {
                    if (((row >> local_p_[p]) & 1) == 0) continue;
                    delta[p][i] |= U16{1} << j;
                    delta[p][j] |= U16{1} << i;
                }
            }
        }

        std::array<std::array<U16, W_DIM>, U32{1} << LOCAL_DIM> restrictions{};
        std::vector<Branch> branches;
        U16 zero_restriction = 0;
        U32 previous_gray = 0;

        for (U32 index = 0; index < (U32{1} << LOCAL_DIM); index++) {
            U32 gray = index ^ (index >> 1);
            if (index) {
                int changed = std::countr_zero(gray ^ previous_gray);
                for (int row = 0; row < W_DIM; row++) restriction[row] ^= delta[changed][row];
            }
            previous_gray = gray;
            restrictions[gray] = restriction;

            int a = restriction_rank(restriction);
            if (a == 0) zero_restriction = U16(gray);
            if (a != 10 && a != 8 && a != 6) continue;

            AffineSystem fiber = local_fiber(U16(gray));
            std::vector<U16> radical =
                kernel(std::vector<U16>(restriction.begin(), restriction.end()), W_DIM);
            int max_cross_rank = (10 - a) / 2;
            for (int t = 0; t <= max_cross_rank; t++) {
                for (std::vector<U16> core : compatible_cores(radical, t, fiber)) {
                    branches.push_back({U16(gray), U8(a), U8(t), std::move(core)});
                }
            }
        }

        auto bilinear = [](const std::array<U16, W_DIM>& matrix, U16 q, U16 r) {
            int result = 0;
            while (q) {
                int bit = std::countr_zero(q);
                result ^= std::popcount(U32(matrix[bit] & r)) & 1;
                q &= U16(q - 1);
            }
            return result;
        };
        auto pullback = [&](const std::array<U16, W_DIM>& matrix,
                            const std::array<U16, W_DIM>& action) {
            std::array<U16, W_DIM> result{};
            for (int i = 0; i < W_DIM; i++) {
                for (int j = i + 1; j < W_DIM; j++) {
                    if (!bilinear(matrix, action[i], action[j])) continue;
                    result[i] |= U16{1} << j;
                    result[j] |= U16{1} << i;
                }
            }
            return result;
        };

        std::unordered_map<std::string, U16> assignment_for_matrix;
        for (U32 assignment = 0; assignment < (U32{1} << LOCAL_DIM); assignment++) {
            assignment_for_matrix.emplace(key(restrictions[assignment]), U16(assignment));
        }
        if (assignment_for_matrix.size() != (U32{1} << LOCAL_DIM)) {
            throw std::runtime_error("restriction map is not injective");
        }

        auto actions = symmetry_actions();
        std::vector<Action> inverse_actions;
        for (const auto& action : actions) {
            std::array<U16, U32{1} << W_DIM> inverse_table{};
            for (U16 q = 0; q < (U16{1} << W_DIM); q++) inverse_table[apply(action, q)] = q;
            std::array<U16, W_DIM> inverse{};
            for (int bit = 0; bit < W_DIM; bit++) inverse[bit] = inverse_table[U16{1} << bit];
            inverse_actions.push_back(inverse);
        }

        auto transform_restriction = [&](U16 assignment, std::size_t generator) {
            auto matrix = pullback(restrictions[assignment], inverse_actions[generator]);
            auto it = assignment_for_matrix.find(key(matrix));
            if (it == assignment_for_matrix.end()) {
                throw std::runtime_error("transformed restriction outside family");
            }
            return it->second;
        };

        auto branch_key = [](const Branch& branch) {
            std::string result;
            result.push_back(char(branch.restriction));
            result.push_back(char(branch.restriction >> 8));
            result.push_back(char(branch.rank));
            result.push_back(char(branch.cross_rank));
            result += key(branch.radical_core);
            return result;
        };
        auto transform = [&](const Branch& branch, std::size_t generator) {
            return Branch{transform_restriction(branch.restriction, generator),
                          branch.rank, branch.cross_rank,
                          apply(actions[generator], branch.radical_core)};
        };

        std::unordered_map<std::string, Branch> unseen;
        for (Branch branch : branches) {
            branch.radical_core = basis(std::move(branch.radical_core), W_DIM);
            unseen.emplace(branch_key(branch), std::move(branch));
        }
        std::vector<Branch> representatives;
        while (!unseen.empty()) {
            std::vector<Branch> orbit{unseen.begin()->second};
            representatives.push_back(orbit.front());
            unseen.erase(unseen.begin());
            for (std::size_t position = 0; position < orbit.size(); position++) {
                for (std::size_t generator = 0; generator < actions.size(); generator++) {
                    Branch image = transform(orbit[position], generator);
                    auto it = unseen.find(branch_key(image));
                    if (it == unseen.end()) continue;
                    orbit.push_back(std::move(it->second));
                    unseen.erase(it);
                }
            }
        }

        AffineSystem zero_fiber = local_fiber(zero_restriction);
        std::vector<U16> zero_radical = kernel(
            std::vector<U16>(restrictions[zero_restriction].begin(),
                             restrictions[zero_restriction].end()),
            W_DIM);
        std::vector<std::vector<U16>> open_cores =
            compatible_cores(zero_radical, 5, zero_fiber);
        auto compose = [&](const Action& left, const Action& right) {
            Action result{};
            for (int bit = 0; bit < W_DIM; bit++) result[bit] = apply(left, right[bit]);
            return result;
        };
        Action identity{};
        for (int bit = 0; bit < W_DIM; bit++) identity[bit] = U16{1} << bit;
        std::vector<Action> group{identity};
        std::unordered_set<std::string> group_keys{key(identity)};
        for (std::size_t position = 0; position < group.size(); position++) {
            for (const auto& generator : actions) {
                auto image = compose(generator, group[position]);
                if (group_keys.insert(key(image)).second) group.push_back(image);
            }
        }
        std::unordered_map<std::string, std::vector<U16>> zero_orbits;
        for (const auto& core : open_cores) {
            std::vector<U16> representative = canonical(core, group);
            zero_orbits.emplace(key(representative), representative);
        }

        for (const auto& [orbit_key, representative] : zero_orbits) {
            (void)orbit_key;
            representatives.push_back({zero_restriction, 0, 5, representative});
        }

        for (const Branch& branch : representatives) {
            PolynomialSystem system =
                counterexample_system(branch, restrictions[branch.restriction]);
            if (!polynomial_closure(std::move(system))) {
                throw std::runtime_error("unresolved nonlinear branch");
            }
        }

        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }
};

int main() {
    Checker checker;
    double seconds = checker.run();
    std::cout << "m   LB  time, s\n"
                 "--  --  -------\n"
              << " 9  32  " << std::fixed << std::setprecision(2) << seconds << '\n';
}
