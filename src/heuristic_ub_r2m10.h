// heuristic_ub_r2m10.h -- heuristic upper-bound search for RM(2,10) in RM(3,10).
//
// Search bits are the 45 quadratic and 10 linear coefficients. The constant
// term is optimized implicitly at local optima. find() returns q_packed:
//   bits  0..44 : quadratic terms x_i*x_j, lexicographic i<j
//   bits 45..54 : linear terms x_0..x_9
//   bit      55 : constant term
//
// Public API:
//   using Form = std::array<uint64_t, 2>;
//   using Correction = std::array<uint64_t, 1>;
//   Correction find(Form f, int tau = 3, int w = 64, int i = 24, int k = 1);
//   int weight(Form f, Correction q);

#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

namespace bcf10::ub2::detail {

using U16 = uint16_t;
using U64 = uint64_t;

static constexpr int N = 10;
static constexpr int NPTS = 1 << N;
static constexpr int NWORDS = NPTS / 64;
static constexpr int NQ = N * (N - 1) / 2;
static constexpr int NBITS = NQ + N;
static constexpr int NPAIRS = NBITS * (NBITS - 1) / 2;
static constexpr int CONSTANT_BIT = NBITS;
static constexpr U64 CONSTANT_MASK = U64(1) << CONSTANT_BIT;

static constexpr U64 SEARCH_MASK = CONSTANT_MASK - 1;

inline U64 without_constant(U64 q) {
    return q & SEARCH_MASK;
}

inline U64 with_best_constant(U64 search_q, int z0) {
    U64 q = without_constant(search_q);
    if (z0 < 0) q |= CONSTANT_MASK;
    return q;
}

inline int eval_q_bit(U64 q, int x) {
    int y = static_cast<int>((q >> CONSTANT_BIT) & 1);

    int qb = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++, qb++) {
            if ((q >> qb) & 1) y ^= ((x >> i) & 1) & ((x >> j) & 1);
        }
    }

    for (int i = 0; i < N; i++) {
        if ((q >> (NQ + i)) & 1) y ^= (x >> i) & 1;
    }

    return y;
}

inline int distance_to_q(const U64 f_tt[NWORDS], U64 q) {
    int d = 0;
    for (int x = 0; x < NPTS; x++) {
        int f = static_cast<int>((f_tt[x / 64] >> (x % 64)) & 1);
        d += f ^ eval_q_bit(q, x);
    }
    return d;
}

struct Context {
    U16 support_mask[NBITS]{};
    U16 pair_index[NBITS][NBITS]{};

    void init() {
        int b = 0;
        for (int i = 0; i < N; i++) {
            for (int j = i + 1; j < N; j++) {
                support_mask[b++] = static_cast<U16>((1 << i) | (1 << j));
            }
        }
        for (int i = 0; i < N; i++) {
            support_mask[b++] = static_cast<U16>(1 << i);
        }

        int p = 0;
        for (int b1 = 0; b1 < NBITS; b1++) {
            for (int b2 = b1 + 1; b2 < NBITS; b2++) {
                pair_index[b1][b2] = pair_index[b2][b1] = static_cast<U16>(p);
                p++;
            }
        }
    }
};

struct State {
    struct BeamMove {
        int score = 0;
        int b1 = -1;
        int b2 = -1;
        int b3 = -1;
        int b4 = -1;
    };

    struct BeamNode {
        std::array<int, NPTS> z{};
        U64 q = 0;  // search bits only
        int score = 0;
    };

    struct BeamCandidate {
        int score = 0;
        int parent = 0;
        U64 q = 0;  // search bits only
        BeamMove move{};
    };

    const Context* ctx = nullptr;
    int16_t s[NPTS]{};

    void init(const Context& search_ctx, const U64 f_tt[NWORDS]) {
        ctx = &search_ctx;
        for (int x = 0; x < NPTS; x++) {
            bool bit = ((f_tt[x / 64] >> (x % 64)) & 1) != 0;
            s[x] = bit ? -1 : 1;
        }
    }

    void superset_sums(int z[NPTS]) const {
        for (int x = 0; x < NPTS; x++) z[x] = s[x];
        for (int bit = 0; bit < N; bit++) {
            int step = 1 << bit;
            for (int mask = 0; mask < NPTS; mask++) {
                if ((mask & step) == 0) z[mask] += z[mask | step];
            }
        }
    }

    static void apply_z_flip(int z[NPTS], int support) {
        int free_mask = (NPTS - 1) ^ support;
        if ((support & (support - 1)) == 0) {
            for (int base = free_mask;; base = (base - 1) & free_mask) {
                int high = base | support;
                int v = z[high];
                z[base] -= 2 * v;
                z[high] = -v;
                if (base == 0) break;
            }
        } else {
            int a = support & -support;
            int b = support ^ a;
            for (int base = free_mask;; base = (base - 1) & free_mask) {
                int high = base | support;
                int v = z[high];
                z[base] -= 2 * v;
                z[base | a] -= 2 * v;
                z[base | b] -= 2 * v;
                z[high] = -v;
                if (base == 0) break;
            }
        }
    }

    static int candidate_score_from_delta(int z0, int delta) {
        return std::abs(z0 - 2 * delta);
    }

    static void flip_search_bit(int z[NPTS], const Context& search_ctx, U64& q, int b) {
        q ^= U64(1) << b;
        apply_z_flip(z, search_ctx.support_mask[b]);
    }

    U64 greedy(int r) const {
        int z[NPTS];
        superset_sums(z);
        return greedy_z(z, r, 0);
    }

    U64 greedy_z(int z[NPTS], int r, U64 start_q) const {
        assert(r >= 1 && r <= 4);
        start_q = without_constant(start_q);
        if (r == 1) return greedy1_z(z, start_q);
        if (r == 2) return greedy2_z(z, start_q);
        if (r == 3) return greedy3_z(z, start_q);
        return greedy4_z(z, start_q);
    }

    U64 greedy1_z(int z[NPTS], U64 q) const {
        int cur_score = std::abs(z[0]);
        for (;;) {
            const int z0 = z[0];
            int best_b = -1;
            int best_score = cur_score;

            for (int b = 0; b < NBITS; b++) {
                int score = candidate_score_from_delta(z0, z[ctx->support_mask[b]]);
                if (score > best_score) {
                    best_score = score;
                    best_b = b;
                }
            }

            if (best_b < 0) return with_best_constant(q, z[0]);

            flip_search_bit(z, *ctx, q, best_b);
            cur_score = std::abs(z[0]);
        }
    }

    U64 greedy2_z(int z[NPTS], U64 q) const {
        int single_delta[NBITS];
        int cur_score = std::abs(z[0]);

        for (;;) {
            const int z0 = z[0];
            int best_b1 = -1;
            int best_b2 = -1;
            int best_score = cur_score;

            for (int b = 0; b < NBITS; b++) {
                single_delta[b] = z[ctx->support_mask[b]];
                int score = candidate_score_from_delta(z0, single_delta[b]);
                if (score > best_score) {
                    best_score = score;
                    best_b1 = b;
                    best_b2 = -1;
                }
            }

            for (int b1 = 0; b1 < NBITS; b1++) {
                int m1 = ctx->support_mask[b1];
                int z1 = single_delta[b1];
                for (int b2 = b1 + 1; b2 < NBITS; b2++) {
                    int m2 = ctx->support_mask[b2];
                    int delta = z1 + single_delta[b2] - 2 * z[m1 | m2];
                    int score = candidate_score_from_delta(z0, delta);
                    if (score > best_score) {
                        best_score = score;
                        best_b1 = b1;
                        best_b2 = b2;
                    }
                }
            }

            if (best_b1 < 0) return with_best_constant(q, z[0]);

            flip_search_bit(z, *ctx, q, best_b1);
            if (best_b2 >= 0) flip_search_bit(z, *ctx, q, best_b2);
            cur_score = std::abs(z[0]);
        }
    }

    U64 greedy3_z(int z[NPTS], U64 q) const {
        int single_delta[NBITS];
        int pair_delta[NPAIRS];
        int cur_score = std::abs(z[0]);

        for (;;) {
            const int z0 = z[0];
            int best_b1 = -1;
            int best_b2 = -1;
            int best_b3 = -1;
            int best_score = cur_score;

            for (int b = 0; b < NBITS; b++) {
                single_delta[b] = z[ctx->support_mask[b]];
                int score = candidate_score_from_delta(z0, single_delta[b]);
                if (score > best_score) {
                    best_score = score;
                    best_b1 = b;
                    best_b2 = -1;
                    best_b3 = -1;
                }
            }

            int pair_pos = 0;
            for (int b1 = 0; b1 < NBITS; b1++) {
                int m1 = ctx->support_mask[b1];
                int z1 = single_delta[b1];
                for (int b2 = b1 + 1; b2 < NBITS; b2++) {
                    int m2 = ctx->support_mask[b2];
                    int delta = z1 + single_delta[b2] - 2 * z[m1 | m2];
                    pair_delta[pair_pos++] = delta;
                    int score = candidate_score_from_delta(z0, delta);
                    if (score > best_score) {
                        best_score = score;
                        best_b1 = b1;
                        best_b2 = b2;
                        best_b3 = -1;
                    }
                }
            }

            pair_pos = 0;
            for (int b1 = 0; b1 < NBITS; b1++) {
                int m1 = ctx->support_mask[b1];
                for (int b2 = b1 + 1; b2 < NBITS; b2++) {
                    int m2 = ctx->support_mask[b2];
                    int m12 = m1 | m2;
                    int delta12 = pair_delta[pair_pos++];
                    int triple_base = delta12 - single_delta[b1] - single_delta[b2];
                    for (int b3 = b2 + 1; b3 < NBITS; b3++) {
                        int m3 = ctx->support_mask[b3];
                        int delta = triple_base
                            + pair_delta[ctx->pair_index[b1][b3]]
                            + pair_delta[ctx->pair_index[b2][b3]]
                            - single_delta[b3]
                            + 4 * z[m12 | m3];
                        int score = candidate_score_from_delta(z0, delta);
                        if (score > best_score) {
                            best_score = score;
                            best_b1 = b1;
                            best_b2 = b2;
                            best_b3 = b3;
                        }
                    }
                }
            }

            if (best_b1 < 0) return with_best_constant(q, z[0]);

            flip_search_bit(z, *ctx, q, best_b1);
            if (best_b2 >= 0) flip_search_bit(z, *ctx, q, best_b2);
            if (best_b3 >= 0) flip_search_bit(z, *ctx, q, best_b3);
            cur_score = std::abs(z[0]);
        }
    }

    int triple_delta_from_pairs(const int z[NPTS], const int single_delta[NBITS],
                                const int pair_delta[NPAIRS],
                                int b1, int b2, int b3) const {
        int m = ctx->support_mask[b1] | ctx->support_mask[b2] | ctx->support_mask[b3];
        return pair_delta[ctx->pair_index[b1][b2]]
            + pair_delta[ctx->pair_index[b1][b3]]
            + pair_delta[ctx->pair_index[b2][b3]]
            - single_delta[b1] - single_delta[b2] - single_delta[b3]
            + 4 * z[m];
    }

    U64 greedy4_z(int z[NPTS], U64 q) const {
        int single_delta[NBITS];
        int pair_delta[NPAIRS];
        int cur_score = std::abs(z[0]);

        for (;;) {
            const int z0 = z[0];
            int best_b1 = -1;
            int best_b2 = -1;
            int best_b3 = -1;
            int best_b4 = -1;
            int best_score = cur_score;

            for (int b = 0; b < NBITS; b++) {
                single_delta[b] = z[ctx->support_mask[b]];
                int score = candidate_score_from_delta(z0, single_delta[b]);
                if (score > best_score) {
                    best_score = score;
                    best_b1 = b;
                    best_b2 = -1;
                    best_b3 = -1;
                    best_b4 = -1;
                }
            }

            int pair_pos = 0;
            for (int b1 = 0; b1 < NBITS; b1++) {
                int m1 = ctx->support_mask[b1];
                int z1 = single_delta[b1];
                for (int b2 = b1 + 1; b2 < NBITS; b2++) {
                    int m2 = ctx->support_mask[b2];
                    int delta = z1 + single_delta[b2] - 2 * z[m1 | m2];
                    pair_delta[pair_pos++] = delta;
                    int score = candidate_score_from_delta(z0, delta);
                    if (score > best_score) {
                        best_score = score;
                        best_b1 = b1;
                        best_b2 = b2;
                        best_b3 = -1;
                        best_b4 = -1;
                    }
                }
            }

            for (int b1 = 0; b1 < NBITS; b1++) {
                int m1 = ctx->support_mask[b1];
                for (int b2 = b1 + 1; b2 < NBITS; b2++) {
                    int m2 = ctx->support_mask[b2];
                    int m12 = m1 | m2;
                    int delta12 = pair_delta[ctx->pair_index[b1][b2]];
                    for (int b3 = b2 + 1; b3 < NBITS; b3++) {
                        int m3 = ctx->support_mask[b3];
                        int m123 = m12 | m3;
                        int delta123 = triple_delta_from_pairs(z, single_delta, pair_delta,
                                                               b1, b2, b3);
                        int score = candidate_score_from_delta(z0, delta123);
                        if (score > best_score) {
                            best_score = score;
                            best_b1 = b1;
                            best_b2 = b2;
                            best_b3 = b3;
                            best_b4 = -1;
                        }

                        int pair_sum123 = delta12
                            + pair_delta[ctx->pair_index[b1][b3]]
                            + pair_delta[ctx->pair_index[b2][b3]];
                        int single_sum123 = single_delta[b1] + single_delta[b2] + single_delta[b3];
                        for (int b4 = b3 + 1; b4 < NBITS; b4++) {
                            int delta124 = triple_delta_from_pairs(z, single_delta, pair_delta,
                                                                   b1, b2, b4);
                            int delta134 = triple_delta_from_pairs(z, single_delta, pair_delta,
                                                                   b1, b3, b4);
                            int delta234 = triple_delta_from_pairs(z, single_delta, pair_delta,
                                                                   b2, b3, b4);
                            int pair_sum = pair_sum123
                                + pair_delta[ctx->pair_index[b1][b4]]
                                + pair_delta[ctx->pair_index[b2][b4]]
                                + pair_delta[ctx->pair_index[b3][b4]];
                            int single_sum = single_sum123 + single_delta[b4];
                            int delta = delta123 + delta124 + delta134 + delta234
                                - pair_sum + single_sum
                                - 8 * z[m123 | ctx->support_mask[b4]];
                            score = candidate_score_from_delta(z0, delta);
                            if (score > best_score) {
                                best_score = score;
                                best_b1 = b1;
                                best_b2 = b2;
                                best_b3 = b3;
                                best_b4 = b4;
                            }
                        }
                    }
                }
            }

            if (best_b1 < 0) return with_best_constant(q, z[0]);

            flip_search_bit(z, *ctx, q, best_b1);
            if (best_b2 >= 0) flip_search_bit(z, *ctx, q, best_b2);
            if (best_b3 >= 0) flip_search_bit(z, *ctx, q, best_b3);
            if (best_b4 >= 0) flip_search_bit(z, *ctx, q, best_b4);
            cur_score = std::abs(z[0]);
        }
    }

    static bool candidate_better(const BeamCandidate& a, const BeamCandidate& b) {
        if (a.score != b.score) return a.score > b.score;
        if (a.q != b.q) return a.q < b.q;
        return a.parent < b.parent;
    }

    static U64 beam_move_q(const BeamMove& mv) {
        U64 q = U64(1) << mv.b1;
        if (mv.b2 >= 0) q ^= U64(1) << mv.b2;
        if (mv.b3 >= 0) q ^= U64(1) << mv.b3;
        if (mv.b4 >= 0) q ^= U64(1) << mv.b4;
        return q;
    }

    static void offer_beam_candidate(std::vector<BeamCandidate>& top, int limit,
                                     const BeamCandidate& cand) {
        if (limit <= 0) return;
        for (auto& old : top) {
            if (old.q == cand.q) {
                if (cand.score > old.score) old = cand;
                return;
            }
        }
        if (static_cast<int>(top.size()) < limit) {
            top.push_back(cand);
            return;
        }
        int worst = 0;
        for (int i = 1; i < limit; i++) {
            if (candidate_better(top[static_cast<size_t>(worst)], top[static_cast<size_t>(i)])) {
                worst = i;
            }
        }
        if (candidate_better(cand, top[static_cast<size_t>(worst)])) {
            top[static_cast<size_t>(worst)] = cand;
        }
    }

    void collect_beam_candidates(const BeamNode& node, int parent, int r, int limit,
                                 std::vector<BeamCandidate>& top) const {
        int single_delta[NBITS];
        int pair_delta[NPAIRS];
        const int* z = node.z.data();
        const int z0 = z[0];

        for (int b = 0; b < NBITS; b++) {
            single_delta[b] = z[ctx->support_mask[b]];
            int score = candidate_score_from_delta(z0, single_delta[b]);
            if (score > node.score) {
                BeamMove mv{score, b, -1, -1, -1};
                offer_beam_candidate(top, limit,
                                     BeamCandidate{score, parent, node.q ^ beam_move_q(mv), mv});
            }
        }
        if (r <= 1) return;

        int pair_pos = 0;
        for (int b1 = 0; b1 < NBITS; b1++) {
            int m1 = ctx->support_mask[b1];
            int z1 = single_delta[b1];
            for (int b2 = b1 + 1; b2 < NBITS; b2++) {
                int m2 = ctx->support_mask[b2];
                int delta = z1 + single_delta[b2] - 2 * z[m1 | m2];
                pair_delta[pair_pos++] = delta;
                int score = candidate_score_from_delta(z0, delta);
                if (score > node.score) {
                    BeamMove mv{score, b1, b2, -1, -1};
                    offer_beam_candidate(top, limit,
                                         BeamCandidate{score, parent, node.q ^ beam_move_q(mv), mv});
                }
            }
        }
        if (r <= 2) return;

        pair_pos = 0;
        for (int b1 = 0; b1 < NBITS; b1++) {
            int m1 = ctx->support_mask[b1];
            for (int b2 = b1 + 1; b2 < NBITS; b2++) {
                int m2 = ctx->support_mask[b2];
                int m12 = m1 | m2;
                int delta12 = pair_delta[pair_pos++];
                int triple_base = delta12 - single_delta[b1] - single_delta[b2];
                for (int b3 = b2 + 1; b3 < NBITS; b3++) {
                    int m3 = ctx->support_mask[b3];
                    int delta = triple_base
                        + pair_delta[ctx->pair_index[b1][b3]]
                        + pair_delta[ctx->pair_index[b2][b3]]
                        - single_delta[b3]
                        + 4 * z[m12 | m3];
                    int score = candidate_score_from_delta(z0, delta);
                    if (score > node.score) {
                        BeamMove mv{score, b1, b2, b3, -1};
                        offer_beam_candidate(top, limit,
                                             BeamCandidate{score, parent, node.q ^ beam_move_q(mv), mv});
                    }
                }
            }
        }
        if (r <= 3) return;

        for (int b1 = 0; b1 < NBITS; b1++) {
            int m1 = ctx->support_mask[b1];
            for (int b2 = b1 + 1; b2 < NBITS; b2++) {
                int m2 = ctx->support_mask[b2];
                int m12 = m1 | m2;
                int delta12 = pair_delta[ctx->pair_index[b1][b2]];
                for (int b3 = b2 + 1; b3 < NBITS; b3++) {
                    int m3 = ctx->support_mask[b3];
                    int m123 = m12 | m3;
                    int delta123 = triple_delta_from_pairs(z, single_delta, pair_delta,
                                                           b1, b2, b3);
                    int pair_sum123 = delta12
                        + pair_delta[ctx->pair_index[b1][b3]]
                        + pair_delta[ctx->pair_index[b2][b3]];
                    int single_sum123 = single_delta[b1] + single_delta[b2] + single_delta[b3];
                    for (int b4 = b3 + 1; b4 < NBITS; b4++) {
                        int delta124 = triple_delta_from_pairs(z, single_delta, pair_delta,
                                                               b1, b2, b4);
                        int delta134 = triple_delta_from_pairs(z, single_delta, pair_delta,
                                                               b1, b3, b4);
                        int delta234 = triple_delta_from_pairs(z, single_delta, pair_delta,
                                                               b2, b3, b4);
                        int pair_sum = pair_sum123
                            + pair_delta[ctx->pair_index[b1][b4]]
                            + pair_delta[ctx->pair_index[b2][b4]]
                            + pair_delta[ctx->pair_index[b3][b4]];
                        int single_sum = single_sum123 + single_delta[b4];
                        int delta = delta123 + delta124 + delta134 + delta234
                            - pair_sum + single_sum
                            - 8 * z[m123 | ctx->support_mask[b4]];
                        int score = candidate_score_from_delta(z0, delta);
                        if (score > node.score) {
                            BeamMove mv{score, b1, b2, b3, b4};
                            offer_beam_candidate(top, limit,
                                                 BeamCandidate{score, parent,
                                                               node.q ^ beam_move_q(mv), mv});
                        }
                    }
                }
            }
        }
    }

    void apply_beam_move(int z[NPTS], const BeamMove& mv) const {
        apply_z_flip(z, ctx->support_mask[mv.b1]);
        if (mv.b2 >= 0) apply_z_flip(z, ctx->support_mask[mv.b2]);
        if (mv.b3 >= 0) apply_z_flip(z, ctx->support_mask[mv.b3]);
        if (mv.b4 >= 0) apply_z_flip(z, ctx->support_mask[mv.b4]);
    }

    void z_for_q(U64 q, int z[NPTS]) const {
        superset_sums(z);
        U64 cur = 0;
        q = without_constant(q);
        for (int b = 0; b < NBITS; b++) {
            if ((q >> b) & 1) flip_search_bit(z, *ctx, cur, b);
        }
    }

    U64 beam_z(const int start_z[NPTS], int r, int width, U64 start_q) const {
        assert(r >= 1 && r <= 4);
        assert(width >= 1);

        BeamNode root;
        std::copy(start_z, start_z + NPTS, root.z.begin());
        root.q = without_constant(start_q);
        root.score = std::abs(root.z[0]);

        int best_score = root.score;
        U64 best_q = root.q;
        int best_z0 = root.z[0];

        std::vector<BeamNode> beam_nodes;
        std::vector<BeamNode> next;
        std::vector<BeamCandidate> candidates;
        beam_nodes.reserve(static_cast<size_t>(width));
        next.reserve(static_cast<size_t>(width));
        candidates.reserve(static_cast<size_t>(width));
        beam_nodes.push_back(root);

        for (;;) {
            candidates.clear();
            for (int i = 0; i < static_cast<int>(beam_nodes.size()); i++) {
                collect_beam_candidates(beam_nodes[static_cast<size_t>(i)], i, r, width, candidates);
            }

            if (candidates.empty()) break;
            std::sort(candidates.begin(), candidates.end(), candidate_better);

            next.clear();
            for (const auto& cand : candidates) {
                BeamNode child;
                child.z = beam_nodes[static_cast<size_t>(cand.parent)].z;
                apply_beam_move(child.z.data(), cand.move);
                child.q = cand.q;
                child.score = std::abs(child.z[0]);
                if (child.score > best_score) {
                    best_score = child.score;
                    best_q = child.q;
                    best_z0 = child.z[0];
                }
                next.push_back(std::move(child));
            }
            beam_nodes.swap(next);
        }

        return with_best_constant(best_q, best_z0);
    }

    U64 beam(int r, int width) const {
        int z[NPTS];
        superset_sums(z);
        return beam_z(z, r, width, 0);
    }

    static void random_r_flip_z(const Context& search_ctx, int z[NPTS], int r,
                                std::mt19937_64& rng, U64& q) {
        assert(r >= 1 && r <= 4);
        int bits[4];
        for (int i = 0; i < r; i++) {
            for (;;) {
                int b = static_cast<int>(rng() % NBITS);
                bool used = false;
                for (int j = 0; j < i; j++) used = used || bits[j] == b;
                if (!used) {
                    bits[i] = b;
                    break;
                }
            }
        }
        for (int i = 0; i < r; i++) {
            flip_search_bit(z, search_ctx, q, bits[i]);
        }
    }

    U64 ils(int r, int budget, int kick, std::mt19937_64& rng) const {
        assert(r >= 1 && r <= 4);
        assert(budget >= 0);
        assert(kick >= 0);

        int z[NPTS];
        superset_sums(z);
        U64 best_q = greedy_z(z, r, 0);
        int best_score = std::abs(z[0]);
        U64 last_q = without_constant(best_q);

        int last_z[NPTS];
        std::copy(z, z + NPTS, last_z);

        for (int iter = 0; iter < budget; iter++) {
            std::copy(last_z, last_z + NPTS, z);
            U64 q = last_q;
            for (int k = 0; k < kick; k++) random_r_flip_z(*ctx, z, r, rng, q);
            U64 cand_q = greedy_z(z, r, q);
            int cand_score = std::abs(z[0]);
            std::copy(z, z + NPTS, last_z);
            last_q = without_constant(cand_q);
            if (cand_score > best_score) {
                best_score = cand_score;
                best_q = cand_q;
            }
        }

        return best_q;
    }

    U64 ibeam(int r, int width, int budget, int kick, std::mt19937_64& rng) const {
        assert(r >= 1 && r <= 4);
        assert(width >= 1);
        assert(budget >= 0);
        assert(kick >= 0);

        int z[NPTS];
        superset_sums(z);
        U64 best_q = beam_z(z, r, width, 0);

        int last_z[NPTS];
        z_for_q(best_q, last_z);
        int best_score = std::abs(last_z[0]);
        U64 last_q = without_constant(best_q);

        for (int iter = 0; iter < budget; iter++) {
            std::copy(last_z, last_z + NPTS, z);
            U64 q = last_q;
            for (int k = 0; k < kick; k++) random_r_flip_z(*ctx, z, r, rng, q);
            U64 cand_q = beam_z(z, r, width, q);
            z_for_q(cand_q, last_z);
            int cand_score = std::abs(last_z[0]);
            last_q = without_constant(cand_q);
            if (cand_score > best_score) {
                best_score = cand_score;
                best_q = cand_q;
            }
        }

        return best_q;
    }
};

inline U64 greedy(const Context& ctx, const U64 f_tt[NWORDS], int r) {
    State st;
    st.init(ctx, f_tt);
    return st.greedy(r);
}

inline U64 beam(const Context& ctx, const U64 f_tt[NWORDS], int r, int width) {
    State st;
    st.init(ctx, f_tt);
    return st.beam(r, width);
}

inline U64 ils(const Context& ctx, const U64 f_tt[NWORDS], int r, int budget,
               int kick, std::mt19937_64& rng) {
    State st;
    st.init(ctx, f_tt);
    return st.ils(r, budget, kick, rng);
}

inline U64 ibeam(const Context& ctx, const U64 f_tt[NWORDS], int r, int width,
                 int budget, int kick, std::mt19937_64& rng) {
    State st;
    st.init(ctx, f_tt);
    return st.ibeam(r, width, budget, kick, rng);
}

}  // namespace bcf10::ub2::detail
namespace bcf10::ub2 {

using U64 = std::uint64_t;
using Form = std::array<U64, 2>;
using Correction = std::array<U64, 1>;

}  // namespace bcf10::ub2

namespace bcf10::ub2::detail {

inline bool form_bit(const Form& f, int b) {
    return b < 64 ? ((f[0] >> b) & 1ULL) != 0 : ((f[1] >> (b - 64)) & 1ULL) != 0;
}

inline U64 mix64(U64 x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

inline U64 seed_for(const Form& f, int tau, int w, int i, int k) {
    U64 seed = 0x20260511D2D3ULL;
    seed ^= mix64(f[0]);
    seed ^= mix64(f[1] + 0x9E3779B97F4A7C15ULL);
    seed ^= mix64(U64(tau) | (U64(w) << 8) | (U64(i) << 24) | (U64(k) << 48));
    return seed;
}

inline void truth_table(const Form& f, U64 out[NWORDS]) {
    std::fill(out, out + NWORDS, U64(0));
    int b = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            for (int k = j + 1; k < N; k++, b++) {
                if (!form_bit(f, b)) continue;
                const int mask = (1 << i) | (1 << j) | (1 << k);
                for (int x = 0; x < NPTS; x++) {
                    if ((x & mask) == mask) out[x >> 6] ^= U64(1) << (x & 63);
                }
            }
        }
    }
}

inline Correction find_form(Form f, int tau, int w, int i, int k) {
    if (tau < 1 || tau > 4) throw std::invalid_argument("tau must be in [1,4]");
    if (w < 1) throw std::invalid_argument("w must be positive");
    if (i < 0 || k < 0) throw std::invalid_argument("i and k must be nonnegative");

    U64 tt[NWORDS]{};
    truth_table(f, tt);

    Context ctx;
    ctx.init();
    State state;
    state.init(ctx, tt);
    std::mt19937_64 rng(seed_for(f, tau, w, i, k));
    return Correction{state.ibeam(tau, w, i, k, rng)};
}

inline int form_weight(Form f, Correction q) {
    U64 tt[NWORDS]{};
    truth_table(f, tt);
    return distance_to_q(tt, q[0]);
}

}  // namespace bcf10::ub2::detail

namespace bcf10::ub2 {

inline Correction find(Form f, int tau = 3, int w = 64, int i = 24, int k = 1) {
    return detail::find_form(f, tau, w, i, k);
}

inline int weight(Form f, Correction q) {
    return detail::form_weight(f, q);
}

}  // namespace bcf10::ub2

