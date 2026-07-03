// thickness.cpp -- single-form monomial-count reduction by GL(10,2) moves.
//
// This is a small reproducible version of the sparse-representative heuristic
// used for the catalogue.  It is not a certificate of minimum thickness: it
// only tries to find a GL-equivalent form with fewer monomials.
//
// A natural extension is to replace the one-path greedy descent by a beam over
// improving moves, as in the RM(2,10) searches used for "The Weight Distribution
// of the Third-Order Reed--Muller Code of Length 2048".  That was not part of
// the sparse-representative pass used to obtain the catalogue forms, so this
// example intentionally keeps the approach described in "Classification of
// Boolean Cubic Forms in Ten Variables".
//
// The program starts from the hardcoded dense form below.
//
// Compile from the repository root:
//   g++ -std=c++20 -O3 -pthread -I src -I third_party exp/thickness.cpp -o bin/thickness.exe

#include "invariant.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>

using U16 = std::uint16_t;
using U64 = std::uint64_t;

namespace {

constexpr int N = 10;
constexpr int BCF10_DIM = 120;
constexpr int NPAIRS = N * (N - 1) / 2;
constexpr int BUDGET = 4000;
constexpr int KICK = 10;
constexpr int PLATEAU_BUDGET = 20;
constexpr U64 SEED = 0x4bcf10ULL;

struct Triple {
    int i;
    int j;
    int k;
};

constexpr const char* DEFAULT_FORM =
    "013+014+016+017+023+024+028+029+035+036+038+045+049+059+"
    "067+069+078+079+124+126+134+139+147+149+156+179+235+237+"
    "238+239+248+249+256+267+268+269+278+279+289+345+346+349+"
    "356+357+359+367+368+379+389+456+457+458+467+469+479+489+"
    "567+568+569+678+689+789";

constexpr std::array<Triple, BCF10_DIM> make_triples() {
    std::array<Triple, BCF10_DIM> triples{};
    int bit = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            for (int k = j + 1; k < N; k++) {
                triples[bit++] = {i, j, k};
            }
        }
    }
    return triples;
}

constexpr auto TRIPLES = make_triples();

struct Form {
    U64 lo = 0;
    U64 hi = 0;

    int bit(int b) const {
        return b < 64 ? int((lo >> b) & 1ULL) : int((hi >> (b - 64)) & 1ULL);
    }

    void set(int b) {
        if (b < 64) {
            lo |= U64(1) << b;
        } else {
            hi |= U64(1) << (b - 64);
        }
    }

    void flip(int b) {
        if (b < 64) {
            lo ^= U64(1) << b;
        } else {
            hi ^= U64(1) << (b - 64);
        }
    }
};

bool operator==(Form a, Form b) {
    return a.lo == b.lo && a.hi == b.hi;
}

struct Matrix {
    std::array<U16, N> rows{};

    static Matrix identity() {
        Matrix A;
        for (int i = 0; i < N; i++) A.rows[i] = U16(1U << i);
        return A;
    }
};

struct Context {
    int pair_to_p[NPAIRS]{};
    int pair_to_q[NPAIRS]{};
    int pair_idx[N][N]{};
    U64 not_mask[N]{};
    int triple_bit[N][NPAIRS]{};

    Context() {
        for (auto& row : pair_idx) std::fill(std::begin(row), std::end(row), -1);
        for (auto& row : triple_bit) std::fill(std::begin(row), std::end(row), -1);

        int b = 0;
        for (int p = 0; p < N; p++) {
            for (int q = p + 1; q < N; q++) {
                pair_to_p[b] = p;
                pair_to_q[b] = q;
                pair_idx[p][q] = pair_idx[q][p] = b++;
            }
        }

        for (int v = 0; v < N; v++) {
            U64 mask = (U64(1) << NPAIRS) - 1;
            for (int u = 0; u < N; u++) {
                if (u != v) mask &= ~(U64(1) << pair_idx[v][u]);
            }
            not_mask[v] = mask;
        }

        for (int v = 0; v < N; v++) {
            for (int pb = 0; pb < NPAIRS; pb++) {
                int p = pair_to_p[pb];
                int q = pair_to_q[pb];
                if (p != v && q != v) triple_bit[v][pb] = triple_index(v, p, q);
            }
        }
    }

    static int triple_index(int a, int b, int c) {
        if (a > b) std::swap(a, b);
        if (b > c) std::swap(b, c);
        if (a > b) std::swap(a, b);
        for (int bit = 0; bit < BCF10_DIM; bit++) {
            if (TRIPLES[bit].i == a && TRIPLES[bit].j == b && TRIPLES[bit].k == c) return bit;
        }
        throw std::runtime_error("invalid triple");
    }
};

int triple_index(int a, int b, int c) {
    return Context::triple_index(a, b, c);
}

int weight(Form f) {
    return std::popcount(f.lo) + std::popcount(f.hi);
}

std::string hex64(U64 x) {
    std::ostringstream out;
    out << std::hex << std::setw(16) << std::setfill('0') << x;
    return out.str();
}

std::string form_text(Form f) {
    std::ostringstream out;
    bool first = true;
    for (int bit = 0; bit < BCF10_DIM; bit++) {
        if (!f.bit(bit)) continue;
        if (!first) out << '+';
        out << TRIPLES[bit].i << TRIPLES[bit].j << TRIPLES[bit].k;
        first = false;
    }
    return first ? std::string("0") : out.str();
}

Form parse_form(std::string text) {
    text.erase(std::remove_if(text.begin(), text.end(), [](unsigned char c) {
        return c == ' ' || c == '\t' || c == '\r' || c == '\n';
    }), text.end());

    Form f;
    if (text.empty() || text == "0") return f;

    std::stringstream ss(text);
    std::string tok;
    while (std::getline(ss, tok, '+')) {
        if (tok.size() != 3) throw std::runtime_error("bad monomial: " + tok);
        int a = tok[0] - '0';
        int b = tok[1] - '0';
        int c = tok[2] - '0';
        if (a < 0 || a >= N || b < 0 || b >= N || c < 0 || c >= N) {
            throw std::runtime_error("bad variable in monomial: " + tok);
        }
        if (a == b || a == c || b == c) throw std::runtime_error("repeated variable in monomial: " + tok);
        f.flip(triple_index(a, b, c));
    }
    return f;
}

std::string linear_form_text(U16 row) {
    std::ostringstream out;
    bool first = true;
    for (int i = 0; i < N; i++) {
        if (((row >> i) & 1U) == 0) continue;
        if (!first) out << '+';
        out << 'x' << i;
        first = false;
    }
    return first ? std::string("0") : out.str();
}

int matrix_rank(Matrix A) {
    int rank = 0;
    for (int col = 0; col < N; col++) {
        int pivot = -1;
        for (int row = rank; row < N; row++) {
            if ((A.rows[row] >> col) & 1U) {
                pivot = row;
                break;
            }
        }
        if (pivot < 0) continue;
        std::swap(A.rows[rank], A.rows[pivot]);
        for (int row = 0; row < N; row++) {
            if (row != rank && ((A.rows[row] >> col) & 1U)) A.rows[row] ^= A.rows[rank];
        }
        rank++;
    }
    return rank;
}

int det3_rows(U16 a, U16 b, U16 c, int i, int j, int k) {
    int ai = (a >> i) & 1U, aj = (a >> j) & 1U, ak = (a >> k) & 1U;
    int bi = (b >> i) & 1U, bj = (b >> j) & 1U, bk = (b >> k) & 1U;
    int ci = (c >> i) & 1U, cj = (c >> j) & 1U, ck = (c >> k) & 1U;
    return (ai & ((bj & ck) ^ (bk & cj))) ^
           (aj & ((bi & ck) ^ (bk & ci))) ^
           (ak & ((bi & cj) ^ (bj & ci)));
}

Form pullback(Form f, const Matrix& A) {
    std::array<int, BCF10_DIM> active{};
    int nactive = 0;
    for (int bit = 0; bit < BCF10_DIM; bit++) {
        if (f.bit(bit)) active[nactive++] = bit;
    }

    Form out;
    for (int out_bit = 0; out_bit < BCF10_DIM; out_bit++) {
        Triple out_term = TRIPLES[out_bit];
        int value = 0;
        for (int q = 0; q < nactive; q++) {
            Triple in_term = TRIPLES[active[q]];
            value ^= det3_rows(
                A.rows[out_term.i], A.rows[out_term.j], A.rows[out_term.k],
                in_term.i, in_term.j, in_term.k
            );
        }
        if (value) out.set(out_bit);
    }
    return out;
}

void build_slices(const Context& ctx, Form f, U64 slices[N]) {
    for (int v = 0; v < N; v++) slices[v] = 0;
    for (int bit = 0; bit < BCF10_DIM; bit++) {
        if (!f.bit(bit)) continue;
        Triple t = TRIPLES[bit];
        slices[t.i] |= U64(1) << ctx.pair_idx[t.j][t.k];
        slices[t.j] |= U64(1) << ctx.pair_idx[t.i][t.k];
        slices[t.k] |= U64(1) << ctx.pair_idx[t.i][t.j];
    }
}

void apply_transvection(const Context& ctx, Form& f, Matrix& A, int src, int dst) {
    for (int pb = 0; pb < NPAIRS; pb++) {
        int sb = ctx.triple_bit[src][pb];
        int db = ctx.triple_bit[dst][pb];
        if (sb >= 0 && db >= 0 && f.bit(sb)) f.flip(db);
    }
    A.rows[dst] ^= A.rows[src];
}

void scramble(const Context& ctx, Form& f, Matrix& A, int steps, std::mt19937_64& rng) {
    for (int i = 0; i < steps; i++) {
        int src = int(rng() % N);
        int dst = int(rng() % (N - 1));
        if (dst >= src) dst++;
        apply_transvection(ctx, f, A, src, dst);
    }
}

int descend(const Context& ctx, Form& f, Matrix& A, std::mt19937_64& rng, int plateau_budget) {
    int current_weight = weight(f);

    constexpr int TABU_CAP = 8;
    int tabu_src[TABU_CAP]{};
    int tabu_dst[TABU_CAP]{};
    int tabu_len = 0;
    int tabu_pos = 0;
    int plateau_left = plateau_budget;

    auto is_tabu = [&](int src, int dst) {
        for (int i = 0; i < tabu_len; i++) {
            if (tabu_src[i] == src && tabu_dst[i] == dst) return true;
        }
        return false;
    };

    auto push_tabu = [&](int src, int dst) {
        tabu_src[tabu_pos] = src;
        tabu_dst[tabu_pos] = dst;
        tabu_pos = (tabu_pos + 1) % TABU_CAP;
        if (tabu_len < TABU_CAP) tabu_len++;
    };

    auto reset_tabu = [&](int src, int dst) {
        tabu_src[0] = src;
        tabu_dst[0] = dst;
        tabu_len = 1;
        tabu_pos = 1;
    };

    U64 slices[N]{};
    for (;;) {
        build_slices(ctx, f, slices);

        int best_delta = 1;
        int improving[90][2]{};
        int neutral[90][2]{};
        int ni = 0;
        int nn = 0;

        for (int src = 0; src < N; src++) {
            for (int dst = 0; dst < N; dst++) {
                if (src == dst || is_tabu(src, dst)) continue;
                U64 restricted_src = slices[src] & ctx.not_mask[dst];
                U64 restricted_dst = slices[dst] & ctx.not_mask[src];
                int delta = int(std::popcount(restricted_src)) -
                            2 * int(std::popcount(restricted_src & restricted_dst));

                if (delta < 0) {
                    if (delta < best_delta) {
                        best_delta = delta;
                        ni = 0;
                    }
                    if (delta == best_delta) {
                        improving[ni][0] = src;
                        improving[ni][1] = dst;
                        ni++;
                    }
                } else if (delta == 0) {
                    neutral[nn][0] = src;
                    neutral[nn][1] = dst;
                    nn++;
                }
            }
        }

        if (ni > 0) {
            int choice = ni == 1 ? 0 : int(rng() % ni);
            apply_transvection(ctx, f, A, improving[choice][0], improving[choice][1]);
            current_weight += best_delta;
            reset_tabu(improving[choice][0], improving[choice][1]);
            plateau_left = plateau_budget;
            continue;
        }

        if (nn > 0 && plateau_left > 0) {
            int choice = nn == 1 ? 0 : int(rng() % nn);
            apply_transvection(ctx, f, A, neutral[choice][0], neutral[choice][1]);
            push_tabu(neutral[choice][0], neutral[choice][1]);
            plateau_left--;
            continue;
        }

        break;
    }

    return current_weight;
}

struct ReduceResult {
    Form form;
    Matrix matrix;
    int weight = 0;
};

ReduceResult reduce_form(const Context& ctx, Form input, int budget, int kick, int plateau_budget, U64 seed) {
    std::mt19937_64 rng(seed);

    ReduceResult best{input, Matrix::identity(), weight(input)};
    Form last_form = input;
    Matrix last_matrix = Matrix::identity();

    for (int r = 0; r < budget; r++) {
        Form candidate = (r == 0) ? input : last_form;
        Matrix candidate_matrix = (r == 0) ? Matrix::identity() : last_matrix;

        if (r > 0 && kick > 0) scramble(ctx, candidate, candidate_matrix, kick, rng);

        int candidate_weight = descend(ctx, candidate, candidate_matrix, rng, plateau_budget);
        last_form = candidate;
        last_matrix = candidate_matrix;

        if (candidate_weight < best.weight) {
            best.form = candidate;
            best.matrix = candidate_matrix;
            best.weight = candidate_weight;
        }
    }

    return best;
}

void print_row(const std::string& name, const std::string& value) {
    std::cout << std::left << std::setw(27) << name << "  " << value << "\n";
}

void print_matrix(const Matrix& A) {
    std::cout << "\nGL(10,2) change of variables y = A x\n";
    for (int i = 0; i < N; i++) {
        std::cout << "  y" << i << " = " << linear_form_text(A.rows[i]) << "\n";
    }
}

} // namespace

int main() {
    Context ctx;
    Form input = parse_form(DEFAULT_FORM);

    ReduceResult result = reduce_form(ctx, input, BUDGET, KICK, PLATEAU_BUDGET, SEED);

    U64 input_hash = bcf10::inv::hash(input.lo, input.hi);
    U64 final_hash = bcf10::inv::hash(result.form.lo, result.form.hi);
    Form pulled = pullback(input, result.matrix);

    bool rank_ok = matrix_rank(result.matrix) == N;
    bool pullback_ok = pulled == result.form;
    bool hash_ok = input_hash == final_hash;

    if (!rank_ok) throw std::runtime_error("internal check failed: A is not in GL(10,2)");
    if (!pullback_ok) throw std::runtime_error("internal check failed: pullback(input,A) != final form");

    std::cout << "search parameters\n";
    print_row("budget", std::to_string(BUDGET));
    print_row("kick", std::to_string(KICK));
    print_row("plateau", std::to_string(PLATEAU_BUDGET));

    std::cout << "\nresult\n";
    print_row("input weight", std::to_string(weight(input)));
    print_row("final weight", std::to_string(result.weight));
    if (hash_ok) {
        print_row("invariant hash", hex64(input_hash));
    } else {
        print_row("input hash", hex64(input_hash));
        print_row("final hash", hex64(final_hash));
        std::cout << std::flush;
        throw std::runtime_error("internal check failed: invariant hashes do not match");
    }

    std::cout << "\n";
    print_row("input form f(x)", form_text(input));
    print_row("final form f'(x)=f(Ax)", form_text(result.form));

    print_matrix(result.matrix);

    return 0;
}
