// heuristic_ub_r6m10.h -- heuristic upper-bound search for RM(6,10) in RM(7,10).
//
// The search state is the residual truth table E = f + g.  A move flips the
// indicator of an affine 4-flat A in F_2^10.  Since 1_A is a product of six
// affine linear forms, every move stays inside the same RM(6,10) coset.
//
// Candidate moves are sampled as affine spans of five points from supp(E).
// The public API returns a packed RM(6,10) correction.
//
// Form bits encode degree-7 monomials by cubic-complement order: bit ijk
// means the product of all variables except x_i, x_j, x_k.  Thus
// dual_from_cubic(f) is an identity map on the packed words.
//
// Public API:
//   using Form = std::array<uint64_t, 2>;
//   using Correction = std::array<uint64_t, 14>;
//   Form dual_from_cubic(Form f);
//   Correction find(Form g, int w = 16, int i = 2048, int k = 1);
//   int weight(Form g, Correction p);

#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <vector>

namespace bcf10::ub6::detail {

using U16 = std::uint16_t;
using U64 = std::uint64_t;

static constexpr int N = 10;
static constexpr int NPTS = 1 << N;
static constexpr int NWORDS = NPTS / 64;
using Residual = std::array<U64, NWORDS>;

inline int weight(const U64 tt[NWORDS]) {
    int w = 0;
    for (int i = 0; i < NWORDS; i++) w += std::popcount(tt[i]);
    return w;
}

inline int weight(const Residual& tt) {
    return weight(tt.data());
}

inline void xor_points(U64 tt[NWORDS], const std::array<U16, 16>& pts) {
    for (int i = 0; i < 16; i++) {
        const int x = pts[static_cast<std::size_t>(i)];
        tt[x >> 6] ^= U64(1) << (x & 63);
    }
}

struct Rng {
    U64 state = 1;

    explicit Rng(U64 seed) : state(seed == 0 ? 1 : seed) {}

    U64 next() {
        U64 x = state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        state = x;
        return x * 0x2545F4914F6CDD1DULL;
    }

    int uniform(int n) {
        assert(n > 0);
        return static_cast<int>(next() % static_cast<U64>(n));
    }
};

inline U64 splitmix64(U64 x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

struct Move {
    int overlap = 0;
    std::array<U16, 16> pts{};
};

struct BeamNode {
    Residual residual{};
    int weight = NPTS;
};

struct BeamCandidate {
    int parent = 0;
    int weight = NPTS;
    Move move{};
};

inline int support_points(const U64 r[NWORDS], int supp[NPTS]) {
    int n = 0;
    for (int word = 0; word < NWORDS; word++) {
        U64 bits = r[word];
        while (bits) {
            supp[n++] = (word << 6) + static_cast<int>(std::countr_zero(bits));
            bits &= bits - 1;
        }
    }
    return n;
}

inline bool basis4_from_diffs(int v0,
                              int v1,
                              int v2,
                              int v3,
                              std::array<int, 4>& basis) {
    const int v01 = v0 ^ v1;
    const int v02 = v0 ^ v2;
    const int v03 = v0 ^ v3;
    const int v12 = v1 ^ v2;
    const int v13 = v1 ^ v3;
    const int v23 = v2 ^ v3;
    const int v012 = v01 ^ v2;
    const int v013 = v01 ^ v3;
    const int v023 = v02 ^ v3;
    const int v123 = v12 ^ v3;
    const int v0123 = v012 ^ v3;

    if (v0 == 0 || v1 == 0 || v2 == 0 || v3 == 0) return false;
    if (v01 == 0 || v02 == 0 || v03 == 0 || v12 == 0 || v13 == 0 || v23 == 0) return false;
    if (v012 == 0 || v013 == 0 || v023 == 0 || v123 == 0 || v0123 == 0) return false;

    basis[0] = v0;
    basis[1] = v1;
    basis[2] = v2;
    basis[3] = v3;
    return true;
}

inline void flat4_points(int base,
                         const std::array<int, 4>& basis,
                         std::array<U16, 16>& pts) {
    const int b0 = basis[0];
    const int b1 = basis[1];
    const int b2 = basis[2];
    const int b3 = basis[3];
    pts[0] = static_cast<U16>(base);
    pts[1] = static_cast<U16>(base ^ b0);
    pts[2] = static_cast<U16>(base ^ b1);
    pts[3] = static_cast<U16>(base ^ b0 ^ b1);
    pts[4] = static_cast<U16>(base ^ b2);
    pts[5] = static_cast<U16>(base ^ b0 ^ b2);
    pts[6] = static_cast<U16>(base ^ b1 ^ b2);
    pts[7] = static_cast<U16>(base ^ b0 ^ b1 ^ b2);
    pts[8] = static_cast<U16>(base ^ b3);
    pts[9] = static_cast<U16>(base ^ b0 ^ b3);
    pts[10] = static_cast<U16>(base ^ b1 ^ b3);
    pts[11] = static_cast<U16>(base ^ b0 ^ b1 ^ b3);
    pts[12] = static_cast<U16>(base ^ b2 ^ b3);
    pts[13] = static_cast<U16>(base ^ b0 ^ b2 ^ b3);
    pts[14] = static_cast<U16>(base ^ b1 ^ b2 ^ b3);
    pts[15] = static_cast<U16>(base ^ b0 ^ b1 ^ b2 ^ b3);
}

inline int overlap_points(const U64 r[NWORDS], const std::array<U16, 16>& pts) {
    int ov = 0;
    for (int i = 0; i < 16; i++) {
        const int x = pts[static_cast<std::size_t>(i)];
        ov += static_cast<int>((r[x >> 6] >> (x & 63)) & 1ULL);
    }
    return ov;
}

inline bool sample_support_flat(const U64 r[NWORDS],
                                const int supp[NPTS],
                                int supp_size,
                                int tries,
                                Rng& rng,
                                Move& move) {
    if (supp_size < 5) return false;
    int idx[5];
    for (int t = 0; t < tries; t++) {
        idx[0] = rng.uniform(supp_size);
        bool distinct = true;
        for (int i = 1; i < 5; i++) {
            bool ok = false;
            for (int retry = 0; retry < 16 && !ok; retry++) {
                const int x = rng.uniform(supp_size);
                ok = true;
                for (int j = 0; j < i; j++) ok = ok && x != idx[j];
                if (ok) idx[i] = x;
            }
            distinct = distinct && ok;
        }
        if (!distinct) continue;

        const int base = supp[idx[0]];
        std::array<int, 4> basis{};
        if (!basis4_from_diffs(supp[idx[1]] ^ base,
                               supp[idx[2]] ^ base,
                               supp[idx[3]] ^ base,
                               supp[idx[4]] ^ base,
                               basis)) {
            continue;
        }

        flat4_points(base, basis, move.pts);
        move.overlap = overlap_points(r, move.pts);
        return true;
    }
    return false;
}

inline bool random_support_flat(const U64 r[NWORDS], Rng& rng, Move& move) {
    int supp[NPTS];
    const int n = support_points(r, supp);
    return sample_support_flat(r, supp, n, 128, rng, move);
}

inline void apply_move(U64 r[NWORDS], const Move& move, int& w) {
    xor_points(r, move.pts);
    w += 16 - 2 * move.overlap;
}

inline bool candidate_better(const BeamCandidate& a, const BeamCandidate& b) {
    if (a.weight != b.weight) return a.weight < b.weight;
    if (a.move.overlap != b.move.overlap) return a.move.overlap > b.move.overlap;
    return a.parent < b.parent;
}

inline bool node_better(const BeamNode& a, const BeamNode& b) {
    if (a.weight != b.weight) return a.weight < b.weight;
    return a.residual < b.residual;
}

inline void offer_candidate(std::vector<BeamCandidate>& top,
                            int limit,
                            const BeamCandidate& cand) {
    if (limit <= 0) return;
    if (static_cast<int>(top.size()) < limit) {
        top.push_back(cand);
        return;
    }
    auto worst = std::max_element(top.begin(), top.end(), candidate_better);
    if (worst != top.end() && candidate_better(cand, *worst)) *worst = cand;
}

inline void collect_candidates(const U64 r[NWORDS],
                               int cur_weight,
                               int parent,
                               int samples,
                               int limit,
                               Rng& rng,
                               std::vector<BeamCandidate>& top) {
    int supp[NPTS];
    const int n = support_points(r, supp);
    if (n < 5) return;

    for (int t = 0; t < samples; t++) {
        Move move;
        if (!sample_support_flat(r, supp, n, 1, rng, move)) continue;
        if (move.overlap < 9) continue;
        offer_candidate(top, limit,
                        BeamCandidate{parent, cur_weight + 16 - 2 * move.overlap, move});
    }
}

inline int beam_descent(U64 r[NWORDS],
                        int start_weight,
                        int width,
                        int samples,
                        Rng& rng) {
    assert(width >= 1);
    assert(samples >= 1);

    BeamNode root;
    std::copy(r, r + NWORDS, root.residual.begin());
    root.weight = start_weight;

    std::vector<BeamNode> beam{root};
    std::vector<BeamNode> next;
    std::vector<BeamCandidate> candidates;
    beam.reserve(static_cast<std::size_t>(width));
    next.reserve(static_cast<std::size_t>(width));
    candidates.reserve(static_cast<std::size_t>(width));

    BeamNode best = root;
    for (;;) {
        candidates.clear();
        for (int i = 0; i < static_cast<int>(beam.size()); i++) {
            collect_candidates(beam[static_cast<std::size_t>(i)].residual.data(),
                               beam[static_cast<std::size_t>(i)].weight,
                               i, samples, width, rng, candidates);
        }
        if (candidates.empty()) break;
        std::sort(candidates.begin(), candidates.end(), candidate_better);
        if (static_cast<int>(candidates.size()) > width) {
            candidates.resize(static_cast<std::size_t>(width));
        }

        next.clear();
        for (const auto& cand : candidates) {
            BeamNode child = beam[static_cast<std::size_t>(cand.parent)];
            int child_weight = child.weight;
            apply_move(child.residual.data(), cand.move, child_weight);
            child.weight = child_weight;
            next.push_back(child);
            if (node_better(child, best)) best = child;
        }
        beam.swap(next);
    }

    std::copy(best.residual.begin(), best.residual.end(), r);
    return best.weight;
}

inline Residual beam(const U64 residual[NWORDS],
                     int width,
                     int samples,
                     std::mt19937_64& rng) {
    Residual out;
    std::copy(residual, residual + NWORDS, out.begin());
    Rng fast(splitmix64(rng()));
    beam_descent(out.data(), weight(out), width, samples, fast);
    return out;
}

inline Residual beam(const Residual& residual,
                     int width,
                     int samples,
                     std::mt19937_64& rng) {
    return beam(residual.data(), width, samples, rng);
}

inline Residual greedy(const U64 residual[NWORDS],
                       int samples,
                       std::mt19937_64& rng) {
    return beam(residual, /*width=*/1, samples, rng);
}

inline Residual greedy(const Residual& residual,
                       int samples,
                       std::mt19937_64& rng) {
    return greedy(residual.data(), samples, rng);
}

inline Residual ibeam(const U64 residual[NWORDS],
                      int width,
                      int budget,
                      int kick,
                      int samples,
                      std::mt19937_64& rng,
                      int target = -1) {
    assert(width >= 1);
    assert(budget >= 0);
    assert(kick >= 0);

    Rng fast(splitmix64(rng()));
    Residual last;
    std::copy(residual, residual + NWORDS, last.begin());
    int last_weight = beam_descent(last.data(), weight(last), width, samples, fast);
    Residual best = last;
    int best_weight = last_weight;
    if (target >= 0 && best_weight <= target) return best;

    for (int iter = 0; iter < budget; iter++) {
        Residual cur = last;
        int cur_weight = last_weight;
        for (int k = 0; k < kick; k++) {
            Move move;
            if (!random_support_flat(cur.data(), fast, move)) break;
            apply_move(cur.data(), move, cur_weight);
        }

        cur_weight = beam_descent(cur.data(), cur_weight, width, samples, fast);
        last = cur;
        last_weight = cur_weight;

        if (cur_weight < best_weight) {
            best = cur;
            best_weight = cur_weight;
            if (target >= 0 && best_weight <= target) return best;
        }
    }
    return best;
}

inline Residual ibeam(const Residual& residual,
                      int width,
                      int budget,
                      int kick,
                      int samples,
                      std::mt19937_64& rng,
                      int target = -1) {
    return ibeam(residual.data(), width, budget, kick, samples, rng, target);
}

inline Residual ils(const U64 residual[NWORDS],
                    int budget,
                    int kick,
                    int samples,
                    std::mt19937_64& rng,
                    int target = -1) {
    return ibeam(residual, /*width=*/1, budget, kick, samples, rng, target);
}

inline Residual ils(const Residual& residual,
                    int budget,
                    int kick,
                    int samples,
                    std::mt19937_64& rng,
                    int target = -1) {
    return ils(residual.data(), budget, kick, samples, rng, target);
}

}  // namespace bcf10::ub6::detail
namespace bcf10::ub6 {

using U64 = std::uint64_t;
using Form = std::array<U64, 2>;
using Correction = std::array<U64, 14>;

}  // namespace bcf10::ub6

namespace bcf10::ub6::detail {

inline constexpr int RM6_DIM = 848;
inline constexpr int SAMPLES = 2048;

struct MonomialIndex {
    std::array<int, NPTS> mask_to_bit{};
    std::array<U16, RM6_DIM> bit_to_mask{};
};

inline MonomialIndex build_monomials() {
    MonomialIndex out;
    out.mask_to_bit.fill(-1);

    int bit = 0;
    out.mask_to_bit[0] = bit;
    out.bit_to_mask[static_cast<std::size_t>(bit++)] = 0;

    for (int degree = 1; degree <= 6; degree++) {
        std::array<int, 6> comb{};
        for (int i = 0; i < degree; i++) comb[static_cast<std::size_t>(i)] = i;

        for (;;) {
            int mask = 0;
            for (int i = 0; i < degree; i++) mask |= 1 << comb[static_cast<std::size_t>(i)];
            out.mask_to_bit[static_cast<std::size_t>(mask)] = bit;
            out.bit_to_mask[static_cast<std::size_t>(bit++)] = static_cast<U16>(mask);

            int pos = degree - 1;
            while (pos >= 0 && comb[static_cast<std::size_t>(pos)] == N - degree + pos) pos--;
            if (pos < 0) break;
            comb[static_cast<std::size_t>(pos)]++;
            for (int i = pos + 1; i < degree; i++) {
                comb[static_cast<std::size_t>(i)] = comb[static_cast<std::size_t>(i - 1)] + 1;
            }
        }
    }

    return out;
}

inline const MonomialIndex MONOMIALS = build_monomials();

inline bool form_bit(const Form& f, int b) {
    return b < 64 ? ((f[0] >> b) & 1ULL) != 0 : ((f[1] >> (b - 64)) & 1ULL) != 0;
}

inline bool correction_bit(const Correction& p, int b) {
    return ((p[static_cast<std::size_t>(b >> 6)] >> (b & 63)) & 1ULL) != 0;
}

inline void flip_correction_bit(Correction& p, int b) {
    p[static_cast<std::size_t>(b >> 6)] ^= U64(1) << (b & 63);
}

inline void xor_correction(Correction& dst, const Correction& src) {
    for (std::size_t i = 0; i < dst.size(); i++) dst[i] ^= src[i];
}

inline U64 mix64(U64 x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

inline U64 seed_for(const Form& g, int w, int i, int k) {
    U64 seed = 0x20260517D6D7ULL;
    seed ^= mix64(g[0]);
    seed ^= mix64(g[1] + 0x9E3779B97F4A7C15ULL);
    seed ^= mix64(U64(w) | (U64(i) << 16) | (U64(k) << 48));
    return seed;
}

inline void truth_table(const Form& g, U64 out[NWORDS]) {
    std::fill(out, out + NWORDS, U64(0));
    constexpr int all = (1 << N) - 1;

    int b = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            for (int k = j + 1; k < N; k++, b++) {
                if (!form_bit(g, b)) continue;
                const int fixed = all ^ ((1 << i) | (1 << j) | (1 << k));
                const int vars[3] = {i, j, k};
                for (int free_mask = 0; free_mask < 8; free_mask++) {
                    int x = fixed;
                    for (int p = 0; p < 3; p++) {
                        if ((free_mask >> p) & 1) x |= 1 << vars[p];
                    }
                    out[x >> 6] ^= U64(1) << (x & 63);
                }
            }
        }
    }
}

inline Correction flat_correction(const Move& move) {
    std::array<unsigned char, NPTS> anf{};
    for (U16 x : move.pts) anf[static_cast<std::size_t>(x)] ^= 1;

    for (int bit = 0; bit < N; bit++) {
        const int step = 1 << bit;
        for (int mask = 0; mask < NPTS; mask++) {
            if (mask & step) anf[static_cast<std::size_t>(mask)] ^= anf[static_cast<std::size_t>(mask ^ step)];
        }
    }

    Correction out{};
    for (int mask = 0; mask < NPTS; mask++) {
        if (!anf[static_cast<std::size_t>(mask)]) continue;
        const int b = MONOMIALS.mask_to_bit[static_cast<std::size_t>(mask)];
        if (b < 0) throw std::logic_error("affine 4-flat indicator has degree above 6");
        flip_correction_bit(out, b);
    }
    return out;
}

inline void apply_correction(U64 residual[NWORDS], const Correction& p) {
    for (int b = 0; b < RM6_DIM; b++) {
        if (!correction_bit(p, b)) continue;
        const int monomial = MONOMIALS.bit_to_mask[static_cast<std::size_t>(b)];
        for (int x = 0; x < NPTS; x++) {
            if ((x & monomial) == monomial) residual[x >> 6] ^= U64(1) << (x & 63);
        }
    }
}

inline int form_weight(Form g, Correction p) {
    Residual residual{};
    truth_table(g, residual.data());
    apply_correction(residual.data(), p);
    return weight(residual);
}

struct Node {
    Residual residual{};
    Correction correction{};
    int weight = NPTS;
};

inline bool node_better(const Node& a, const Node& b) {
    if (a.weight != b.weight) return a.weight < b.weight;
    return a.correction < b.correction;
}

inline void apply_tracked_move(Node& node, const Move& move) {
    apply_move(node.residual.data(), move, node.weight);
    xor_correction(node.correction, flat_correction(move));
}

inline void beam_descent_tracked(Node& node, int width, Rng& rng) {
    std::vector<Node> beam{node};
    std::vector<Node> next;
    std::vector<BeamCandidate> candidates;
    beam.reserve(static_cast<std::size_t>(width));
    next.reserve(static_cast<std::size_t>(width));
    candidates.reserve(static_cast<std::size_t>(width));

    Node best = node;
    for (;;) {
        candidates.clear();
        for (int i = 0; i < static_cast<int>(beam.size()); i++) {
            collect_candidates(beam[static_cast<std::size_t>(i)].residual.data(),
                               beam[static_cast<std::size_t>(i)].weight,
                               i, SAMPLES, width, rng, candidates);
        }
        if (candidates.empty()) break;
        std::sort(candidates.begin(), candidates.end(), candidate_better);
        if (static_cast<int>(candidates.size()) > width) candidates.resize(static_cast<std::size_t>(width));

        next.clear();
        for (const BeamCandidate& cand : candidates) {
            Node child = beam[static_cast<std::size_t>(cand.parent)];
            apply_tracked_move(child, cand.move);
            next.push_back(child);
            if (node_better(child, best)) best = child;
        }
        beam.swap(next);
    }

    node = best;
}

inline Correction find_form(Form g, int w, int i, int k) {
    if (w < 1) throw std::invalid_argument("w must be positive");
    if (i < 0 || k < 0) throw std::invalid_argument("i and k must be nonnegative");

    Rng rng(splitmix64(seed_for(g, w, i, k)));

    Node last;
    truth_table(g, last.residual.data());
    last.weight = weight(last.residual);

    beam_descent_tracked(last, w, rng);
    Node best = last;
    if (best.weight <= 32) return best.correction;

    for (int iter = 0; iter < i; iter++) {
        Node cur = last;
        for (int j = 0; j < k; j++) {
            Move move;
            if (!random_support_flat(cur.residual.data(), rng, move)) break;
            apply_tracked_move(cur, move);
        }

        beam_descent_tracked(cur, w, rng);
        last = cur;
        if (node_better(cur, best)) {
            best = cur;
            if (best.weight <= 32) return best.correction;
        }
    }

    return best.correction;
}

}  // namespace bcf10::ub6::detail

namespace bcf10::ub6 {

inline Form dual_from_cubic(Form f) {
    return f;
}

inline Correction find(Form g, int w = 16, int i = 2048, int k = 1) {
    return detail::find_form(g, w, i, k);
}

inline int weight(Form g, Correction p) {
    return detail::form_weight(g, p);
}

}  // namespace bcf10::ub6

