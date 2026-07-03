// gi.h
//
// Single-header canonical labeling and canonical hash for dense undirected simple graphs.
//
// Public API:
//   std::vector<int> gi::canon(int n, std::span<const uint64_t> edge);
//   uint64_t gi::hash(int n, std::span<const uint64_t> edge);
// 
//   std::vector<int> gi::canon(int n, std::span<const uint64_t> edge, std::span<const uint64_t> vertex_color);
//   uint64_t gi::hash(int n, std::span<const uint64_t> edge, std::span<const uint64_t> vertex_color);
//
// Input format:
//   edge encodes the upper triangle without diagonal in lexicographic order of pairs:
//     (0,1), (0,2), ..., (0,n-1), (1,2), ..., (n-2,n-1)
//   Bit value 1 means that the edge is present.
//
// Result of canon():
//   p[old_v] = new_v
//   where new_v is the canonical vertex number of old_v.
//
// Licensing notice:
//   This file contains an adapted, single-header implementation derived from
//   parts of nauty 2.9.3 by Brendan D. McKay and collaborators.
//   The derived portions remain under the Apache License, Version 2.0.

#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace gi {
namespace detail {

using U64 = std::uint64_t;
using I32 = std::int32_t;
using Count = std::size_t;

constexpr int WORD_BITS = 64;
constexpr int OPEN_CELL = 2000000002;
constexpr int RC_SALT = 27421;
constexpr int RC_MOD = 32767;
constexpr int BRUTE_FORCE_N = 8;
constexpr bool ENABLE_BLOCK_CUT = true;
constexpr int BLOCK_SHELL_RADIUS = 3;
constexpr int ROOT_SHELL_RADIUS = 4;

namespace wh {

inline U64 mix(U64 a, U64 b) {
#ifdef __SIZEOF_INT128__
    const __uint128_t p = static_cast<__uint128_t>(a) * static_cast<__uint128_t>(b);
    return static_cast<U64>(p) ^ static_cast<U64>(p >> 64);
#else
    const U64 ah = a >> 32, al = static_cast<std::uint32_t>(a);
    const U64 bh = b >> 32, bl = static_cast<std::uint32_t>(b);
    const U64 hh = ah * bh, hl = ah * bl, lh = al * bh, ll = al * bl;
    const U64 t0 = ll + (hl << 32);
    U64 carry = t0 < ll ? 1 : 0;
    const U64 lo = t0 + (lh << 32);
    if (lo < t0) ++carry;
    const U64 hi = hh + (hl >> 32) + (lh >> 32) + carry;
    return lo ^ hi;
#endif
}

inline U64 hash(U64 v) { return mix(v ^ 0x9e3779b97f4a7c15ULL, 0xe7037ed1a0b428dbULL); }
inline U64 hash(const U64* data, size_t n) {
    U64 h = hash(static_cast<U64>(n));
    for (size_t i = 0; i < n; ++i) h = mix(h ^ data[i], 0x9e3779b97f4a7c15ULL);
    return h;
}
inline U64 hash(const I32* data, size_t n) {
    U64 h = hash(static_cast<U64>(n));
    for (size_t i = 0; i < n; ++i) h = mix(h ^ static_cast<std::uint32_t>(data[i]), 0x9e3779b97f4a7c15ULL);
    return h;
}

} // namespace wh

namespace hash_tag {

constexpr U64 articulation_message = 0xa7f1d4c38b2e9d61ULL;
constexpr U64 articulation_message_size = 0x243f6a8885a308d3ULL;
constexpr U64 center_edge_articulation = 0x1c69b3f74ac4ae35ULL;
constexpr U64 center_edge_block = 0x8d58ac26afe12b41ULL;
constexpr U64 center_edge_mix = 0x13198a2e03707344ULL;
constexpr U64 block_base_color = 0x4d1f8a6c3b2e9175ULL;
constexpr U64 block_parent_articulation = 0x7f4a7c159e3779b9ULL;
constexpr U64 block_child_message = 0x6f3dcc9b1234ab57ULL;

} // namespace hash_tag

inline Count expected_edge_words(int n) {
    const Count bits = static_cast<Count>(n) * static_cast<Count>(n - 1) / 2;
    return (bits + 63u) >> 6u;
}

inline Count packed_edge_index(int n, int u, int v) {
    if (u > v) std::swap(u, v);
    return static_cast<Count>(u) * static_cast<Count>(2 * n - u - 1) / 2u + static_cast<Count>(v - u - 1);
}

inline bool packed_edge_get(std::span<const U64> edge, int n, int u, int v) {
    const Count idx = packed_edge_index(n, u, v);
    return ((edge[idx >> 6u] >> (idx & 63u)) & 1ULL) != 0ULL;
}

inline void packed_edge_set(std::span<U64> edge, int n, int u, int v) {
    const Count idx = packed_edge_index(n, u, v);
    edge[idx >> 6u] |= U64(1) << (idx & 63u);
}

inline Count words_for_vertex_set(int n) { return n <= 0 ? 0 : static_cast<Count>(((n - 1) >> 6) + 1); }
inline int word_index(int bit) { return bit >> 6; }
inline int bit_index(int bit) { return bit & 63; }
inline int first_vertex_in_word(int word) { return word << 6; }
inline U64 bit_mask(int local_bit) { return 1ULL << (63 - local_bit); }
inline U64 bits_after(int local_bit) { return local_bit >= 63 ? 0ULL : (0x7fffffffffffffffULL >> local_bit); }
inline void clear_set(U64* set, Count words) { if (words) std::fill_n(set, words, 0ULL); }
inline void set_bit(U64* set, int vertex) { set[word_index(vertex)] |= bit_mask(bit_index(vertex)); }
inline void clear_bit(U64* set, int vertex) { set[word_index(vertex)] &= ~bit_mask(bit_index(vertex)); }
inline bool test_bit(const U64* set, int vertex) { return (set[word_index(vertex)] & bit_mask(bit_index(vertex))) != 0ULL; }

inline int next_set_bit(const U64* set, Count words, int previous) {
    if (!words) return -1;
    Count w = previous < 0 ? 0 : static_cast<Count>(word_index(previous));
    U64 bits = previous < 0 ? set[0] : (set[w] & bits_after(bit_index(previous)));
    for (;;) {
        if (bits) return first_vertex_in_word(static_cast<int>(w)) + std::countl_zero(bits);
        if (++w == words) return -1;
        bits = set[w];
    }
}

struct RootSignature {
    U64 extra_hash = 0;
    int vertex = 0;
};

struct GraphStorage {
    int n = 0;
    Count words = 0;
    std::vector<U64> adjacency;
    std::vector<U64> canonical_rows;

    explicit GraphStorage(int vertex_count)
        : n(vertex_count),
          words(words_for_vertex_set(vertex_count)),
          adjacency(static_cast<Count>(vertex_count) * words, 0ULL),
          canonical_rows(static_cast<Count>(vertex_count) * words, 0ULL) {}

    U64* row(int v) { return adjacency.data() + static_cast<Count>(v) * words; }
    const U64* row(int v) const { return adjacency.data() + static_cast<Count>(v) * words; }
    U64* canonical_row(int v) { return canonical_rows.data() + static_cast<Count>(v) * words; }
    const U64* canonical_row(int v) const { return canonical_rows.data() + static_cast<Count>(v) * words; }

    void add_edge(int u, int v) {
        set_bit(row(u), v);
        set_bit(row(v), u);
    }
};

struct Scratch {
    std::vector<int> inverse_labels;
    std::vector<int> automorphism;
    std::vector<int> degree_cache;
    std::vector<int> split_score;
    std::vector<int> visited;
    std::vector<int> buckets;
    std::vector<int> reorder_buffer;
    std::vector<U64> set_buffer;
    std::vector<Count> sparse_indices;
    std::vector<U64> sparse_masks;
    std::vector<U64> fixed_vertices;
    std::vector<int> first_leaf_order;
    std::vector<int> best_order;
    std::vector<short> first_codes;
    std::vector<short> best_codes;
    std::vector<int> first_target_cells;
    std::vector<U64> active_cells;
    std::vector<U64> prune_storage;
    std::vector<U64> target_cells;
    std::vector<RootSignature> root_signatures;

    Scratch(int n, Count words)
        : inverse_labels(n),
          automorphism(n),
          degree_cache(n),
          split_score(n),
          visited(n),
          buckets(static_cast<Count>(n) + 2u),
          reorder_buffer(n),
          set_buffer(words),
          sparse_indices(words),
          sparse_masks(words),
          fixed_vertices(words),
          first_leaf_order(n),
          best_order(n),
          first_codes(static_cast<Count>(n) + 2u),
          best_codes(static_cast<Count>(n) + 2u),
          first_target_cells(static_cast<Count>(n) + 2u),
          active_cells(words),
          prune_storage(static_cast<Count>(2) * static_cast<Count>(std::max(500, n)) * words, 0ULL),
          target_cells(static_cast<Count>(n + 2) * words, 0ULL),
          root_signatures(n) {}
};

struct SearchState {
    std::vector<int> orbit_representative;
    Count prune_used = 0;
    int orbit_count = 0;

    // These fields track how the current branch compares to the first leaf
    // and to the current best leaf while refinement/search walks the tree.
    int first_common_ancestor = 0;
    int best_common_ancestor = 0;
    int noncheap_level = 0;
    int all_same_level = 0;
    int equal_first_level = 0;
    int equal_best_level = 0;
    int best_compare = 0;
    int best_same_rows = 0;
    int best_leaf_level = 0;
    int coset_vertex = 0;
    bool request_short_prune = false;

    explicit SearchState(int n) : orbit_representative(n) {}
};

class Canonicalizer {
public:
    explicit Canonicalizer(int n) : graph_(n), scratch_(n, graph_.words), search_(n) {}

    void load(std::span<const U64> packed_edges) {
        if (packed_edges.empty()) return;

        Count word = 0;
        U64 bits = packed_edges[0];
        int shift = 0;
        for (int u = 0; u < graph_.n; ++u) {
            for (int v = u + 1; v < graph_.n; ++v) {
                if (bits & (1ULL << shift)) graph_.add_edge(u, v);
                if (++shift == WORD_BITS) {
                    shift = 0;
                    bits = ++word < packed_edges.size() ? packed_edges[word] : 0ULL;
                }
            }
        }
    }

    void run() {
        std::vector<int> labels(static_cast<Count>(graph_.n));
        std::vector<int> partition(static_cast<Count>(graph_.n));
        int cell_count = 0;
        build_root_partition(labels.data(), partition.data(), &cell_count);
        initialize_search();
        first_path(labels.data(), partition.data(), 1, cell_count);
        write_best_graph(scratch_.best_order.data(), search_.best_same_rows);
    }

    void set_root_colors(std::span<const U64> colors) {
        extra_root_hash_cache_.assign(colors.begin(), colors.end());
        if (extra_root_hash_cache_.size() < static_cast<Count>(graph_.n)) {
            extra_root_hash_cache_.resize(static_cast<Count>(graph_.n), 0ULL);
        }
    }

    std::vector<int> canonical_permutation() const {
        std::vector<int> out(graph_.n, 0);
        for (int new_v = 0; new_v < graph_.n; ++new_v) out[scratch_.best_order[new_v]] = new_v;
        return out;
    }

    std::vector<U64> canonical_edge() const {
        std::vector<U64> edge(expected_edge_words(graph_.n), 0ULL);
        Count word = 0;
        int shift = 0;
        for (int u = 0; u < graph_.n; ++u) {
            const U64* row = graph_.canonical_row(u);
            for (int v = u + 1; v < graph_.n; ++v) {
                if (test_bit(row, v)) edge[word] |= 1ULL << shift;
                if (++shift == WORD_BITS) {
                    shift = 0;
                    ++word;
                }
            }
        }
        return edge;
    }

private:
    GraphStorage graph_;
    Scratch scratch_;
    SearchState search_;
    std::vector<U64> extra_root_hash_cache_;

    U64* target_cell_buffer(int level) { return scratch_.target_cells.data() + static_cast<Count>(level) * graph_.words; }

    U64* reserve_prune_pair() {
        if (search_.prune_used == scratch_.prune_storage.size()) search_.prune_used -= static_cast<Count>(2) * graph_.words;
        U64* slot = scratch_.prune_storage.data() + search_.prune_used;
        search_.prune_used += static_cast<Count>(2) * graph_.words;
        return slot;
    }

    void apply_pending_short_prune(U64* target_cell) {
        if (!search_.request_short_prune) return;
        search_.request_short_prune = false;
        short_prune(target_cell, scratch_.prune_storage.data() + search_.prune_used - graph_.words);
    }

    void permute_set(const U64* src, U64* dst, const int* old_to_new) {
        clear_set(dst, graph_.words);
        for (Count word = 0; word < graph_.words; ++word) {
            U64 bits = src[word];
            while (bits) {
                const int local = std::countl_zero(bits);
                bits ^= bit_mask(local);
                set_bit(dst, old_to_new[first_vertex_in_word(static_cast<int>(word)) + local]);
            }
        }
    }

    void build_inverse(const int* labels) {
        for (int i = 0; i < graph_.n; ++i) scratch_.inverse_labels[labels[i]] = i;
    }

    int join_orbits(const int* mapping) {
        int roots = 0;
        for (int v = 0; v < graph_.n; ++v) {
            if (mapping[v] == v) continue;
            int a = search_.orbit_representative[v];
            while (search_.orbit_representative[a] != a) a = search_.orbit_representative[a];
            int b = search_.orbit_representative[mapping[v]];
            while (search_.orbit_representative[b] != b) b = search_.orbit_representative[b];
            if (a < b) search_.orbit_representative[b] = a;
            else if (a > b) search_.orbit_representative[a] = b;
        }
        for (int v = 0; v < graph_.n; ++v) {
            search_.orbit_representative[v] = search_.orbit_representative[search_.orbit_representative[v]];
            if (search_.orbit_representative[v] == v) ++roots;
        }
        return roots;
    }

    void extract_permutation_sets(const int* permutation, U64* fixed, U64* cycle_minimums) {
        clear_set(fixed, graph_.words);
        clear_set(cycle_minimums, graph_.words);
        std::fill(scratch_.visited.begin(), scratch_.visited.end(), 0);

        for (int v = 0; v < graph_.n; ++v) {
            if (permutation[v] == v) {
                set_bit(fixed, v);
                set_bit(cycle_minimums, v);
                continue;
            }
            if (scratch_.visited[v]) continue;
            int x = v;
            do {
                const int prev = x;
                x = permutation[x];
                scratch_.visited[prev] = 1;
            } while (x != v);
            set_bit(cycle_minimums, v);
        }
    }

    void extract_partition_sets(const int* labels, const int* partition, int level, U64* fixed, U64* cell_minimums) {
        clear_set(fixed, graph_.words);
        clear_set(cell_minimums, graph_.words);

        for (int i = 0; i < graph_.n; ++i) {
            if (partition[i] <= level) {
                set_bit(fixed, labels[i]);
                set_bit(cell_minimums, labels[i]);
                continue;
            }
            int cell_min = labels[i];
            do {
                if (labels[++i] < cell_min) cell_min = labels[i];
            } while (partition[i] > level);
            set_bit(cell_minimums, cell_min);
        }
    }

    void short_prune(U64* target_cell, const U64* allowed) {
        for (Count i = 0; i < graph_.words; ++i) target_cell[i] &= allowed[i];
    }

    void long_prune(U64* target_cell, const U64* fixed, const U64* begin, const U64* end) {
        const U64* cur = begin;
        while (cur < end) {
            Count i = 0;
            for (; i < graph_.words; ++i) {
                if ((fixed[i] & ~cur[i]) != 0ULL) break;
            }
            cur += graph_.words;
            if (i == graph_.words) {
                for (i = 0; i < graph_.words; ++i) target_cell[i] &= cur[i];
            }
            cur += graph_.words;
        }
    }

    void individualize(int* labels, int* partition, int level, int cell_start, int vertex) {
        clear_set(scratch_.active_cells.data(), graph_.words);
        set_bit(scratch_.active_cells.data(), cell_start);

        int i = cell_start;
        int carry = vertex;
        do {
            const int next = labels[i];
            labels[i++] = carry;
            carry = next;
        } while (carry != vertex);
        partition[cell_start] = level;
    }

    bool is_automorphism(const int* permutation) const {
        for (int v = 0; v < graph_.n; ++v) {
            const U64* row = graph_.row(v);
            const U64* mapped_row = graph_.row(permutation[v]);
            int u = v;
            while ((u = next_set_bit(row, graph_.words, u)) >= 0) {
                if (!test_bit(mapped_row, permutation[u])) return false;
            }
        }
        return true;
    }

    int compare_with_best_graph(const int* labels, int* same_rows) {
        build_inverse(labels);
        for (int row_index = 0; row_index < graph_.n; ++row_index) {
            permute_set(graph_.row(labels[row_index]), scratch_.set_buffer.data(), scratch_.inverse_labels.data());
            const U64* best_row = graph_.canonical_row(row_index);
            for (Count w = 0; w < graph_.words; ++w) {
                if (scratch_.set_buffer[w] < best_row[w]) {
                    *same_rows = row_index;
                    return -1;
                }
                if (scratch_.set_buffer[w] > best_row[w]) {
                    *same_rows = row_index;
                    return 1;
                }
            }
        }
        *same_rows = graph_.n;
        return 0;
    }

    void write_best_graph(const int* labels, int same_rows) {
        build_inverse(labels);
        for (int row_index = same_rows; row_index < graph_.n; ++row_index) {
            permute_set(graph_.row(labels[row_index]), graph_.canonical_row(row_index), scratch_.inverse_labels.data());
        }
    }

    bool cheap_automorphism_possible(const int* partition, int level) const {
        int singletons = graph_.n;
        int nonsingleton_cells = 0;
        for (int i = 0; i < graph_.n; ++i) {
            --singletons;
            if (partition[i] > level) {
                ++nonsingleton_cells;
                while (partition[++i] > level) {}
            }
        }
        return singletons <= nonsingleton_cells + 1 || singletons <= 4;
    }

    int splitter_intersection_size(const U64* row, const U64* splitter_mask, const Count* sparse_indices, const U64* sparse_masks, Count sparse_count, bool sparse) const {
        int out = 0;
        if (sparse) {
            for (Count i = 0; i < sparse_count; ++i) out += std::popcount(row[sparse_indices[i]] & sparse_masks[i]);
            return out;
        }
        for (Count i = 0; i < graph_.words; ++i) out += std::popcount(row[i] & splitter_mask[i]);
        return out;
    }

    void refine(int* labels, int* partition, int level, int* cell_count, U64* active_cells, int* code) {
        long refine_code = *cell_count;
        int hint = 0;

        while (*cell_count < graph_.n) {
            int splitter_start = hint;
            if (!test_bit(active_cells, splitter_start)) {
                splitter_start = next_set_bit(active_cells, graph_.words, splitter_start);
                if (splitter_start < 0) {
                    splitter_start = next_set_bit(active_cells, graph_.words, -1);
                    if (splitter_start < 0) break;
                }
            }
            clear_bit(active_cells, splitter_start);

            int splitter_end = splitter_start;
            while (partition[splitter_end] > level) ++splitter_end;
            refine_code = ((refine_code ^ RC_SALT) + splitter_start + splitter_end) & RC_MOD;

            if (splitter_start == splitter_end) {
                const U64* splitter_row = graph_.row(labels[splitter_start]);
                for (int cell_start = 0; cell_start < graph_.n;) {
                    int cell_end = cell_start;
                    while (partition[cell_end] > level) ++cell_end;
                    if (cell_start != cell_end) {
                        int left = cell_start, right = cell_end;
                        while (left <= right) {
                            const int vertex = labels[left];
                            if (test_bit(splitter_row, vertex)) ++left;
                            else {
                                labels[left] = labels[right];
                                labels[right--] = vertex;
                            }
                        }
                        if (right >= cell_start && left <= cell_end) {
                            partition[right] = level;
                            refine_code = ((refine_code ^ RC_SALT) + right) & RC_MOD;
                            ++*cell_count;
                            if (test_bit(active_cells, cell_start) || (right - cell_start) >= (cell_end - left)) {
                                set_bit(active_cells, left);
                                if (left == cell_end) hint = left;
                            } else {
                                set_bit(active_cells, cell_start);
                                if (right == cell_start) hint = cell_start;
                            }
                        }
                    }
                    cell_start = cell_end + 1;
                }
                continue;
            }

            clear_set(scratch_.set_buffer.data(), graph_.words);
            for (int i = splitter_start; i <= splitter_end; ++i) set_bit(scratch_.set_buffer.data(), labels[i]);
            refine_code = ((refine_code ^ RC_SALT) + (splitter_end - splitter_start + 1)) & RC_MOD;

            Count sparse_count = 0;
            for (Count word = 0; word < graph_.words; ++word) {
                if (!scratch_.set_buffer[word]) continue;
                scratch_.sparse_indices[sparse_count] = word;
                scratch_.sparse_masks[sparse_count++] = scratch_.set_buffer[word];
            }
            const bool use_sparse = sparse_count < graph_.words;

            for (int cell_start = 0; cell_start < graph_.n;) {
                int cell_end = cell_start;
                while (partition[cell_end] > level) ++cell_end;
                if (cell_start != cell_end) {
                    int i = cell_start;
                    int score = splitter_intersection_size(graph_.row(labels[i]), scratch_.set_buffer.data(), scratch_.sparse_indices.data(), scratch_.sparse_masks.data(), sparse_count, use_sparse);
                    scratch_.split_score[i] = score;
                    int bucket_min = score, bucket_max = score;
                    scratch_.buckets[score] = 1;

                    while (++i <= cell_end) {
                        score = splitter_intersection_size(graph_.row(labels[i]), scratch_.set_buffer.data(), scratch_.sparse_indices.data(), scratch_.sparse_masks.data(), sparse_count, use_sparse);
                        while (bucket_min > score) scratch_.buckets[--bucket_min] = 0;
                        while (bucket_max < score) scratch_.buckets[++bucket_max] = 0;
                        ++scratch_.buckets[score];
                        scratch_.split_score[i] = score;
                    }

                    if (bucket_min == bucket_max) {
                        refine_code = ((refine_code ^ RC_SALT) + bucket_min + cell_start) & RC_MOD;
                    } else {
                        int next_piece_start = cell_start;
                        int largest_piece_start = cell_start;
                        int largest_piece_size = -1;

                        for (i = bucket_min; i <= bucket_max; ++i) {
                            if (!scratch_.buckets[i]) continue;
                            const int piece_end = next_piece_start + scratch_.buckets[i];
                            scratch_.buckets[i] = next_piece_start;
                            refine_code = ((refine_code ^ RC_SALT) + i + next_piece_start) & RC_MOD;

                            if (piece_end - next_piece_start > largest_piece_size) {
                                largest_piece_size = piece_end - next_piece_start;
                                largest_piece_start = next_piece_start;
                            }
                            if (next_piece_start != cell_start) {
                                set_bit(active_cells, next_piece_start);
                                if (piece_end - next_piece_start == 1) hint = next_piece_start;
                                ++*cell_count;
                            }
                            if (piece_end <= cell_end) partition[piece_end - 1] = level;
                            next_piece_start = piece_end;
                        }

                        for (i = cell_start; i <= cell_end; ++i) scratch_.reorder_buffer[scratch_.buckets[scratch_.split_score[i]]++] = labels[i];
                        for (i = cell_start; i <= cell_end; ++i) labels[i] = scratch_.reorder_buffer[i];

                        if (!test_bit(active_cells, cell_start)) {
                            set_bit(active_cells, cell_start);
                            clear_bit(active_cells, largest_piece_start);
                        }
                    }
                }
                cell_start = cell_end + 1;
            }
        }

        refine_code = ((refine_code ^ RC_SALT) + *cell_count) & RC_MOD;
        *code = static_cast<int>(refine_code % RC_MOD);
    }

    int choose_smallest_cell(const int* partition, int level) const {
        int best = graph_.n;
        int best_size = graph_.n + 1;
        for (int cell_start = 0; cell_start < graph_.n;) {
            int cell_end = cell_start;
            while (partition[cell_end] > level) ++cell_end;
            const int size = cell_end - cell_start + 1;
            if (size > 1 && size < best_size) {
                best = cell_start;
                best_size = size;
                if (best_size == 2) break;
            }
            cell_start = cell_end + 1;
        }
        return best == graph_.n ? 0 : best;
    }

    int choose_target_cell(const int* partition, int level, int hint) {
        if (hint >= 0 && partition[hint] > level && (hint == 0 || partition[hint - 1] <= level)) return hint;
        return choose_smallest_cell(partition, level);
    }

    void build_target_cell(int* labels, int* partition, int level, U64* target_cell, int* size, int* start, int hint) {
        const int cell_start = choose_target_cell(partition, level, hint);
        int cell_end = cell_start + 1;
        while (partition[cell_end] > level) ++cell_end;
        *size = cell_end - cell_start + 1;
        *start = cell_start;
        clear_set(target_cell, graph_.words);
        for (int i = cell_start; i <= cell_end; ++i) set_bit(target_cell, labels[i]);
    }

    void record_first_leaf(const int* labels, int level) {
        search_.first_common_ancestor = level;
        search_.all_same_level = level;
        search_.equal_first_level = level;
        scratch_.first_codes[static_cast<Count>(level) + 1u] = RC_MOD;
        scratch_.first_target_cells[static_cast<Count>(level) + 1u] = -1;
        std::copy(labels, labels + graph_.n, scratch_.first_leaf_order.begin());

        search_.best_leaf_level = level;
        search_.equal_best_level = level;
        search_.best_common_ancestor = level;
        search_.best_compare = 0;
        search_.best_same_rows = 0;
        std::copy(labels, labels + graph_.n, scratch_.best_order.begin());
        for (int i = 0; i <= level; ++i) scratch_.best_codes[static_cast<Count>(i)] = scratch_.first_codes[static_cast<Count>(i)];
        scratch_.best_codes[static_cast<Count>(level) + 1u] = RC_MOD;
    }

    void recover_partition(int* partition, int level) {
        for (int i = 0; i < graph_.n; ++i) if (partition[i] > level) partition[i] = OPEN_CELL;
        if (level < search_.noncheap_level) search_.noncheap_level = level + 1;
        if (level < search_.equal_first_level) search_.equal_first_level = level;
        if (level < search_.best_common_ancestor) search_.best_common_ancestor = level;
        if (level <= search_.equal_best_level) {
            search_.equal_best_level = level;
            search_.best_compare = 0;
        }
    }

    int process_node(int* labels, int* partition, int level, int cell_count) {
        enum class NodeKind { continue_search, automorphism_of_first, automorphism_of_best, better_than_best, worse_than_best };
        NodeKind kind = NodeKind::continue_search;

        if (search_.equal_first_level != level && search_.best_compare < 0) {
            kind = NodeKind::worse_than_best;
        } else if (cell_count == graph_.n) {
            if (search_.equal_first_level == level) {
                for (int i = 0; i < graph_.n; ++i) scratch_.automorphism[scratch_.first_leaf_order[i]] = labels[i];
                if (search_.first_common_ancestor >= search_.noncheap_level || is_automorphism(scratch_.automorphism.data())) kind = NodeKind::automorphism_of_first;
            }

            if (kind == NodeKind::continue_search) {
                int same_rows = 0;
                if (!search_.best_compare) {
                    if (level < search_.best_leaf_level) search_.best_compare = 1;
                    else {
                        write_best_graph(scratch_.best_order.data(), search_.best_same_rows);
                        search_.best_same_rows = graph_.n;
                        search_.best_compare = compare_with_best_graph(labels, &same_rows);
                    }
                }

                if (!search_.best_compare) {
                    for (int i = 0; i < graph_.n; ++i) scratch_.automorphism[scratch_.best_order[i]] = labels[i];
                    kind = NodeKind::automorphism_of_best;
                } else if (search_.best_compare > 0) {
                    kind = NodeKind::better_than_best;
                } else {
                    kind = NodeKind::worse_than_best;
                }

                if (kind == NodeKind::better_than_best) {
                    std::copy(labels, labels + graph_.n, scratch_.best_order.begin());
                    search_.best_leaf_level = level;
                    search_.equal_best_level = level;
                    search_.best_common_ancestor = level;
                    search_.best_compare = 0;
                    scratch_.best_codes[static_cast<Count>(level) + 1u] = RC_MOD;
                    search_.best_same_rows = same_rows;
                }
            }
        }

        switch (kind) {
            case NodeKind::continue_search:
            case NodeKind::better_than_best:
                return level;

            case NodeKind::automorphism_of_first: {
                U64* prune_pair = reserve_prune_pair();
                extract_permutation_sets(scratch_.automorphism.data(), prune_pair, prune_pair + graph_.words);
                search_.orbit_count = join_orbits(scratch_.automorphism.data());
                return search_.first_common_ancestor;
            }

            case NodeKind::automorphism_of_best: {
                U64* prune_pair = reserve_prune_pair();
                extract_permutation_sets(scratch_.automorphism.data(), prune_pair, prune_pair + graph_.words);
                const int previous_orbit_count = search_.orbit_count;
                search_.orbit_count = join_orbits(scratch_.automorphism.data());
                if (search_.orbit_count == previous_orbit_count) {
                    if (search_.best_common_ancestor != search_.first_common_ancestor) search_.request_short_prune = true;
                    return search_.best_common_ancestor;
                }
                if (search_.orbit_representative[search_.coset_vertex] < search_.coset_vertex) return search_.first_common_ancestor;
                if (search_.best_common_ancestor != search_.first_common_ancestor) search_.request_short_prune = true;
                return search_.best_common_ancestor;
            }

            case NodeKind::worse_than_best:
                break;
        }

        bool can_use_partition_prune = false;
        if (level != search_.noncheap_level) {
            can_use_partition_prune = true;
            U64* prune_pair = reserve_prune_pair();
            extract_partition_sets(labels, partition, search_.noncheap_level, prune_pair, prune_pair + graph_.words);
        }

        const int save = search_.all_same_level > search_.equal_best_level ? search_.all_same_level - 1 : search_.equal_best_level;
        const int backtrack_level = search_.noncheap_level <= save ? search_.noncheap_level - 1 : save;
        if (can_use_partition_prune && backtrack_level != search_.first_common_ancestor) search_.request_short_prune = true;
        return backtrack_level;
    }

    int explore_other_branch(int* labels, int* partition, int level, int cell_count) {
        U64* target_cell = target_cell_buffer(level);

        int refine_code = 0;
        refine(labels, partition, level, &cell_count, scratch_.active_cells.data(), &refine_code);
        const short code = static_cast<short>(refine_code);

        if (search_.equal_first_level == level - 1 && code == scratch_.first_codes[static_cast<Count>(level)]) search_.equal_first_level = level;
        if (search_.equal_best_level == level - 1) {
            if (code < scratch_.best_codes[static_cast<Count>(level)]) search_.best_compare = -1;
            else if (code > scratch_.best_codes[static_cast<Count>(level)]) search_.best_compare = 1;
            else {
                search_.best_compare = 0;
                search_.equal_best_level = level;
            }
        }
        if (search_.best_compare > 0) scratch_.best_codes[static_cast<Count>(level)] = code;

        int target_start = -1, target_size = 0;
        bool have_target_cell = false;
        if (cell_count < graph_.n && (search_.equal_first_level == level || search_.best_compare >= 0)) {
            if (search_.best_compare < 0) {
                build_target_cell(labels, partition, level, target_cell, &target_size, &target_start, scratch_.first_target_cells[static_cast<Count>(level)]);
                if (target_start != scratch_.first_target_cells[static_cast<Count>(level)]) search_.equal_first_level = level - 1;
            } else {
                build_target_cell(labels, partition, level, target_cell, &target_size, &target_start, -1);
            }
            have_target_cell = true;
        }

        const int decision = process_node(labels, partition, level, cell_count);
        if (decision < level) return decision;
        if (!have_target_cell) return level - 1;
        apply_pending_short_prune(target_cell);

        if (!cheap_automorphism_possible(partition, level)) search_.noncheap_level = level + 1;

        const int first_vertex = next_set_bit(target_cell, graph_.words, -1);
        for (int vertex = first_vertex; vertex >= 0; vertex = next_set_bit(target_cell, graph_.words, vertex)) {
            individualize(labels, partition, level + 1, target_start, vertex);
            set_bit(scratch_.fixed_vertices.data(), vertex);
            const int next_level = explore_other_branch(labels, partition, level + 1, cell_count + 1);
            clear_bit(scratch_.fixed_vertices.data(), vertex);
            if (next_level < level) return next_level;

            apply_pending_short_prune(target_cell);
            if (vertex == first_vertex) {
                long_prune(target_cell, scratch_.fixed_vertices.data(), scratch_.prune_storage.data(), scratch_.prune_storage.data() + search_.prune_used);
            }
            recover_partition(partition, level);
        }
        return level - 1;
    }

    int first_path(int* labels, int* partition, int level, int cell_count) {
        U64* target_cell = target_cell_buffer(level);

        int refine_code = 0;
        refine(labels, partition, level, &cell_count, scratch_.active_cells.data(), &refine_code);
        scratch_.first_codes[static_cast<Count>(level)] = static_cast<short>(refine_code);

        int target_start = -1, target_size = 0;
        if (cell_count != graph_.n) build_target_cell(labels, partition, level, target_cell, &target_size, &target_start, -1);
        scratch_.first_target_cells[static_cast<Count>(level)] = target_start;

        if (cell_count == graph_.n) {
            record_first_leaf(labels, level);
            return level - 1;
        }

        if (search_.noncheap_level >= level && !cheap_automorphism_possible(partition, level)) search_.noncheap_level = level + 1;

        int orbit_hits = 0;
        const int first_vertex = next_set_bit(target_cell, graph_.words, -1);
        for (int vertex = first_vertex; vertex >= 0; vertex = next_set_bit(target_cell, graph_.words, vertex)) {
            if (search_.orbit_representative[vertex] == vertex) {
                individualize(labels, partition, level + 1, target_start, vertex);
                set_bit(scratch_.fixed_vertices.data(), vertex);
                search_.coset_vertex = vertex;

                int next_level = 0;
                if (vertex == first_vertex) {
                    next_level = first_path(labels, partition, level + 1, cell_count + 1);
                    search_.first_common_ancestor = level;
                } else {
                    next_level = explore_other_branch(labels, partition, level + 1, cell_count + 1);
                }

                clear_bit(scratch_.fixed_vertices.data(), vertex);
                if (next_level < level) return next_level;
                if (search_.request_short_prune) {
                    search_.request_short_prune = false;
                    short_prune(target_cell, scratch_.prune_storage.data() + search_.prune_used - graph_.words);
                }
                recover_partition(partition, level);
            }
            if (search_.orbit_representative[vertex] == first_vertex) ++orbit_hits;
        }

        if (target_size == orbit_hits && search_.all_same_level == level + 1) --search_.all_same_level;
        return level - 1;
    }

    void compute_degree_cache() {
        for (int v = 0; v < graph_.n; ++v) {
            int degree = 0;
            for (Count w = 0; w < graph_.words; ++w) degree += std::popcount(graph_.row(v)[w]);
            scratch_.degree_cache[static_cast<Count>(v)] = degree;
        }
    }

    void compute_triangle_counts(std::vector<U64>& out) const {
        out.assign(static_cast<Count>(graph_.n), 0ULL);
        for (int v = 0; v < graph_.n; ++v) {
            U64 twice = 0;
            const U64* row_v = graph_.row(v);
            for (int u = next_set_bit(row_v, graph_.words, -1); u >= 0; u = next_set_bit(row_v, graph_.words, u)) {
                const U64* row_u = graph_.row(u);
                for (Count w = 0; w < graph_.words; ++w) twice += static_cast<U64>(std::popcount(row_v[w] & row_u[w]));
            }
            out[static_cast<Count>(v)] = twice / 2;
        }
    }

    void compute_shell_profile_hash(std::vector<U64>& out) const {
        out.assign(static_cast<Count>(graph_.n), 0ULL);
        std::vector<int> mark(static_cast<Count>(graph_.n), -1);
        std::vector<int> dist(static_cast<Count>(graph_.n), -1);
        std::deque<int> q;

        for (int src = 0; src < graph_.n; ++src) {
            std::array<U64, ROOT_SHELL_RADIUS + 2> shells{};
            q.clear();
            q.push_back(src);
            mark[static_cast<Count>(src)] = src;
            dist[static_cast<Count>(src)] = 0;
            U64 seen = 1;

            while (!q.empty()) {
                const int v = q.front();
                q.pop_front();
                const int dv = dist[static_cast<Count>(v)];
                if (dv == ROOT_SHELL_RADIUS) continue;
                const U64* row = graph_.row(v);
                for (int u = next_set_bit(row, graph_.words, -1); u >= 0; u = next_set_bit(row, graph_.words, u)) {
                    if (mark[static_cast<Count>(u)] == src) continue;
                    mark[static_cast<Count>(u)] = src;
                    dist[static_cast<Count>(u)] = dv + 1;
                    ++seen;
                    ++shells[static_cast<size_t>(dv + 1)];
                    q.push_back(u);
                }
            }
            shells[ROOT_SHELL_RADIUS + 1] = static_cast<U64>(graph_.n) - seen;
            out[static_cast<Count>(src)] = wh::hash(shells.data(), shells.size());
        }
    }

    void compute_full_shell_profile_hash(std::vector<U64>& out) const {
        out.assign(static_cast<Count>(graph_.n), 0ULL);
        std::vector<int> mark(static_cast<Count>(graph_.n), -1);
        std::vector<int> dist(static_cast<Count>(graph_.n), -1);
        std::deque<int> q;

        for (int src = 0; src < graph_.n; ++src) {
            std::vector<U64> shells(1, 1ULL);
            q.clear();
            q.push_back(src);
            mark[static_cast<Count>(src)] = src;
            dist[static_cast<Count>(src)] = 0;
            U64 seen = 1;
            int max_dist = 0;

            while (!q.empty()) {
                const int v = q.front();
                q.pop_front();
                const int dv = dist[static_cast<Count>(v)];
                const U64* row = graph_.row(v);
                for (int u = next_set_bit(row, graph_.words, -1); u >= 0; u = next_set_bit(row, graph_.words, u)) {
                    if (mark[static_cast<Count>(u)] == src) continue;
                    mark[static_cast<Count>(u)] = src;
                    dist[static_cast<Count>(u)] = dv + 1;
                    ++seen;
                    max_dist = std::max(max_dist, dv + 1);
                    if (shells.size() <= static_cast<Count>(dv + 1)) shells.resize(static_cast<Count>(dv + 2), 0ULL);
                    ++shells[static_cast<Count>(dv + 1)];
                    q.push_back(u);
                }
            }

            shells.push_back(static_cast<U64>(graph_.n) - seen);
            shells.push_back(static_cast<U64>(max_dist));
            out[static_cast<Count>(src)] = wh::hash(shells.data(), shells.size());
        }
    }

    void compute_wl_root_hash(std::vector<U64>& out) const {
        std::vector<U64> triangles(static_cast<Count>(graph_.n));
        std::vector<U64> shells(static_cast<Count>(graph_.n));
        compute_triangle_counts(triangles);
        compute_shell_profile_hash(shells);
        std::vector<U64> full_shells(static_cast<Count>(graph_.n));
        compute_full_shell_profile_hash(full_shells);

        out.resize(static_cast<Count>(graph_.n));
        std::vector<U64> next(static_cast<Count>(graph_.n), 0ULL);
        std::vector<U64> neighbors;
        int max_degree = 0;
        for (int deg : scratch_.degree_cache) max_degree = std::max(max_degree, deg);
        neighbors.reserve(static_cast<size_t>(std::max(1, max_degree)));

        for (int v = 0; v < graph_.n; ++v) {
            U64 h = 0;
            const U64 local[4] = {
                static_cast<U64>(scratch_.degree_cache[static_cast<Count>(v)]),
                triangles[static_cast<Count>(v)],
                shells[static_cast<Count>(v)],
                full_shells[static_cast<Count>(v)],
            };
            h = wh::hash(local, std::size(local));
            if (extra_root_hash_cache_.size() >= static_cast<Count>(graph_.n)) {
                h = wh::mix(h ^ extra_root_hash_cache_[static_cast<Count>(v)], 0x9e3779b97f4a7c15ULL);
            }
            out[static_cast<Count>(v)] = h;
        }

        for (int iter = 0; iter < 64; ++iter) {
            bool changed = false;
            for (int v = 0; v < graph_.n; ++v) {
                neighbors.clear();
                const U64* row = graph_.row(v);
                for (int u = next_set_bit(row, graph_.words, -1); u >= 0; u = next_set_bit(row, graph_.words, u)) {
                    neighbors.push_back(out[static_cast<Count>(u)]);
                }
                std::sort(neighbors.begin(), neighbors.end());
                U64 h = wh::mix(out[static_cast<Count>(v)], static_cast<U64>(neighbors.size()));
                for (U64 c : neighbors) h = wh::mix(h ^ c, 0x9e3779b97f4a7c15ULL);
                next[static_cast<Count>(v)] = h;
            }
            for (int v = 0; v < graph_.n; ++v) {
                if (next[static_cast<Count>(v)] != out[static_cast<Count>(v)]) changed = true;
                out[static_cast<Count>(v)] = next[static_cast<Count>(v)];
            }
            if (!changed) break;
        }
    }

    void build_root_partition(int* labels, int* partition, int* cell_count_out) {
        std::vector<U64> root_hash(static_cast<Count>(graph_.n));
        compute_degree_cache();
        compute_wl_root_hash(root_hash);

        for (int v = 0; v < graph_.n; ++v) {
            scratch_.root_signatures[static_cast<Count>(v)] = RootSignature{root_hash[static_cast<Count>(v)], v};
        }

        std::sort(scratch_.root_signatures.begin(), scratch_.root_signatures.end(), [](const RootSignature& a, const RootSignature& b) {
            if (a.extra_hash != b.extra_hash) return a.extra_hash < b.extra_hash;
            return a.vertex < b.vertex;
        });

        clear_set(scratch_.active_cells.data(), graph_.words);
        int cell_count = 0;
        for (int i = 0; i < graph_.n; ++i) {
            labels[i] = scratch_.root_signatures[static_cast<Count>(i)].vertex;
            const bool end_of_cell =
                i + 1 == graph_.n ||
                scratch_.root_signatures[static_cast<Count>(i)].extra_hash != scratch_.root_signatures[static_cast<Count>(i + 1)].extra_hash;
            partition[i] = end_of_cell ? 0 : OPEN_CELL;
            if (i == 0 || partition[i - 1] == 0) {
                set_bit(scratch_.active_cells.data(), i);
                ++cell_count;
            }
        }
        *cell_count_out = cell_count;
    }

    void initialize_search() {
        for (int i = 0; i < graph_.n; ++i) search_.orbit_representative[i] = i;
        search_.orbit_count = graph_.n;
        clear_set(scratch_.fixed_vertices.data(), graph_.words);
        search_.noncheap_level = 1;
        search_.equal_best_level = -1;
        search_.prune_used = 0;
        search_.request_short_prune = false;
    }
};

struct CanonicalForm {
    std::vector<int> permutation;
    std::vector<U64> edge;
    std::vector<U64> colors;
};

struct BlockCutBlock {
    std::vector<int> vertices;
    std::vector<int> articulation_vertices;
    std::vector<U64> edge;
    std::vector<int> local_of_vertex;
};

struct BlockCutTree {
    std::vector<U64> base_colors;
    std::vector<int> articulation_vertices;
    std::vector<int> articulation_node_of_vertex;
    std::vector<BlockCutBlock> blocks;
    std::vector<std::vector<int>> adjacency;
};

struct CanonicalComponent {
    std::vector<int> vertices;
    CanonicalForm form;
    int stable_id = 0;
};

inline int compare_u64_lex(std::span<const U64> a, std::span<const U64> b) {
    const Count limit = std::min(a.size(), b.size());
    for (Count i = 0; i < limit; ++i) {
        if (a[i] < b[i]) return -1;
        if (a[i] > b[i]) return 1;
    }
    if (a.size() < b.size()) return -1;
    if (a.size() > b.size()) return 1;
    return 0;
}

inline int compare_canonical_form_lex(const CanonicalForm& a, const CanonicalForm& b) {
    const int color_cmp = compare_u64_lex(a.colors, b.colors);
    if (color_cmp) return color_cmp;
    return compare_u64_lex(a.edge, b.edge);
}

inline std::vector<U64> permute_edge(int n, std::span<const U64> edge, std::span<const int> permutation) {
    std::vector<U64> out(expected_edge_words(n), 0ULL);
    for (int u = 0; u < n; ++u) {
        for (int v = u + 1; v < n; ++v) {
            if (packed_edge_get(edge, n, u, v)) packed_edge_set(out, n, permutation[static_cast<Count>(u)], permutation[static_cast<Count>(v)]);
        }
    }
    return out;
}

inline std::vector<U64> permute_colors(std::span<const U64> colors, std::span<const int> permutation) {
    if (colors.empty()) return {};
    std::vector<U64> out(colors.size(), 0ULL);
    for (Count old_v = 0; old_v < colors.size(); ++old_v) out[static_cast<Count>(permutation[old_v])] = colors[old_v];
    return out;
}

inline U64 hash_canonical_form(int n, std::span<const U64> edge, std::span<const U64> colors) {
    U64 state = wh::mix(wh::hash(static_cast<U64>(n)), 0x9e3779b97f4a7c15ULL ^ static_cast<U64>(edge.size()));
    for (U64 word : edge) state = wh::mix(state ^ word, 0x9e3779b97f4a7c15ULL);
    if (!colors.empty()) {
        state = wh::mix(state ^ wh::hash(colors.data(), colors.size()), 0xe7037ed1a0b428dbULL);
    }
    return state;
}

inline std::vector<std::vector<int>> connected_components_edge(int n, std::span<const U64> edge) {
    std::vector<std::vector<int>> components;
    std::vector<char> seen(static_cast<Count>(n), 0);
    std::deque<int> queue;

    for (int source = 0; source < n; ++source) {
        if (seen[static_cast<Count>(source)]) continue;
        seen[static_cast<Count>(source)] = 1;
        queue.push_back(source);
        components.emplace_back();
        auto& component = components.back();

        while (!queue.empty()) {
            const int v = queue.front();
            queue.pop_front();
            component.push_back(v);
            for (int u = 0; u < n; ++u) {
                if (u == v || seen[static_cast<Count>(u)]) continue;
                if (!packed_edge_get(edge, n, v, u)) continue;
                seen[static_cast<Count>(u)] = 1;
                queue.push_back(u);
            }
        }
    }
    return components;
}

inline std::vector<std::vector<int>> adjacency_lists_edge(int n, std::span<const U64> edge) {
    std::vector<std::vector<int>> adjacency(static_cast<Count>(n));
    for (int u = 0; u < n; ++u) {
        for (int v = u + 1; v < n; ++v) {
            if (!packed_edge_get(edge, n, u, v)) continue;
            adjacency[static_cast<Count>(u)].push_back(v);
            adjacency[static_cast<Count>(v)].push_back(u);
        }
    }
    return adjacency;
}

inline std::vector<U64> induced_edge(int n, std::span<const U64> edge, std::span<const int> vertices) {
    const int m = static_cast<int>(vertices.size());
    std::vector<U64> out(expected_edge_words(m), 0ULL);
    for (int i = 0; i < m; ++i) {
        for (int j = i + 1; j < m; ++j) {
            if (packed_edge_get(edge, n, vertices[static_cast<Count>(i)], vertices[static_cast<Count>(j)])) {
                packed_edge_set(out, m, i, j);
            }
        }
    }
    return out;
}

inline std::vector<U64> induced_values(std::span<const U64> values, std::span<const int> vertices) {
    if (values.empty()) return {};
    std::vector<U64> out(vertices.size(), 0ULL);
    for (Count i = 0; i < vertices.size(); ++i) out[i] = values[static_cast<Count>(vertices[i])];
    return out;
}

inline BlockCutTree build_block_cut_tree(int n, std::span<const U64> edge, std::span<const U64> colors) {
    BlockCutTree out;
    out.base_colors.assign(colors.begin(), colors.end());
    if (out.base_colors.empty()) out.base_colors.assign(static_cast<Count>(n), 0ULL);

    const auto adjacency = adjacency_lists_edge(n, edge);
    std::vector<int> disc(static_cast<Count>(n), -1);
    std::vector<int> low(static_cast<Count>(n), -1);
    std::vector<int> parent(static_cast<Count>(n), -1);
    std::vector<char> is_articulation(static_cast<Count>(n), 0);
    std::vector<char> in_block(static_cast<Count>(n), 0);
    std::vector<std::pair<int, int>> edge_stack;
    int timer = 0;

    auto emit_block = [&](int stop_u, int stop_v) {
        if (edge_stack.empty()) return;
        std::vector<int> vertices;
        for (;;) {
            const auto [a, b] = edge_stack.back();
            edge_stack.pop_back();
            if (!in_block[static_cast<Count>(a)]) {
                in_block[static_cast<Count>(a)] = 1;
                vertices.push_back(a);
            }
            if (!in_block[static_cast<Count>(b)]) {
                in_block[static_cast<Count>(b)] = 1;
                vertices.push_back(b);
            }
            if (a == stop_u && b == stop_v) break;
        }
        for (int v : vertices) in_block[static_cast<Count>(v)] = 0;
        std::sort(vertices.begin(), vertices.end());

        BlockCutBlock block;
        block.vertices = std::move(vertices);
        block.edge = induced_edge(n, edge, block.vertices);
        block.local_of_vertex.assign(static_cast<Count>(n), -1);
        for (int i = 0; i < static_cast<int>(block.vertices.size()); ++i) {
            block.local_of_vertex[static_cast<Count>(block.vertices[static_cast<Count>(i)])] = i;
        }
        out.blocks.push_back(std::move(block));
    };

    auto dfs = [&](auto&& self, int u) -> void {
        disc[static_cast<Count>(u)] = low[static_cast<Count>(u)] = ++timer;
        int child_count = 0;
        for (int v : adjacency[static_cast<Count>(u)]) {
            if (disc[static_cast<Count>(v)] == -1) {
                parent[static_cast<Count>(v)] = u;
                ++child_count;
                edge_stack.push_back({u, v});
                self(self, v);
                low[static_cast<Count>(u)] = std::min(low[static_cast<Count>(u)], low[static_cast<Count>(v)]);
                const bool split = (parent[static_cast<Count>(u)] == -1 && child_count > 1) ||
                                   (parent[static_cast<Count>(u)] != -1 &&
                                    low[static_cast<Count>(v)] >= disc[static_cast<Count>(u)]);
                if (split) {
                    is_articulation[static_cast<Count>(u)] = 1;
                    emit_block(u, v);
                }
            } else if (v != parent[static_cast<Count>(u)] && disc[static_cast<Count>(v)] < disc[static_cast<Count>(u)]) {
                edge_stack.push_back({u, v});
                low[static_cast<Count>(u)] = std::min(low[static_cast<Count>(u)], disc[static_cast<Count>(v)]);
            }
        }
    };

    for (int source = 0; source < n; ++source) {
        if (disc[static_cast<Count>(source)] != -1) continue;
        dfs(dfs, source);
        if (!edge_stack.empty()) {
            const auto [a, b] = edge_stack.front();
            emit_block(a, b);
            edge_stack.clear();
        }
    }

    out.articulation_node_of_vertex.assign(static_cast<Count>(n), -1);
    for (int v = 0; v < n; ++v) {
        if (!is_articulation[static_cast<Count>(v)]) continue;
        out.articulation_node_of_vertex[static_cast<Count>(v)] = static_cast<int>(out.articulation_vertices.size());
        out.articulation_vertices.push_back(v);
    }

    const int art_count = static_cast<int>(out.articulation_vertices.size());
    out.adjacency.assign(static_cast<Count>(art_count + static_cast<int>(out.blocks.size())), {});
    for (int bi = 0; bi < static_cast<int>(out.blocks.size()); ++bi) {
        BlockCutBlock& block = out.blocks[static_cast<Count>(bi)];
        for (int v : block.vertices) {
            const int art_id = out.articulation_node_of_vertex[static_cast<Count>(v)];
            if (art_id < 0) continue;
            block.articulation_vertices.push_back(v);
            const int block_node = art_count + bi;
            out.adjacency[static_cast<Count>(art_id)].push_back(block_node);
            out.adjacency[static_cast<Count>(block_node)].push_back(art_id);
        }
        std::sort(block.articulation_vertices.begin(), block.articulation_vertices.end());
    }
    return out;
}

inline std::vector<int> tree_centers(const std::vector<std::vector<int>>& adjacency) {
    const int n = static_cast<int>(adjacency.size());
    if (n <= 1) return n == 0 ? std::vector<int>{} : std::vector<int>{0};

    std::vector<int> degree(static_cast<Count>(n), 0);
    std::vector<int> leaves;
    leaves.reserve(static_cast<Count>(n));
    for (int i = 0; i < n; ++i) {
        degree[static_cast<Count>(i)] = static_cast<int>(adjacency[static_cast<Count>(i)].size());
        if (degree[static_cast<Count>(i)] <= 1) leaves.push_back(i);
    }

    int remaining = n;
    while (remaining > 2) {
        std::vector<int> next_leaves;
        for (int leaf : leaves) {
            --remaining;
            for (int neighbor : adjacency[static_cast<Count>(leaf)]) {
                if (--degree[static_cast<Count>(neighbor)] == 1) next_leaves.push_back(neighbor);
            }
        }
        leaves.swap(next_leaves);
    }

    std::sort(leaves.begin(), leaves.end());
    return leaves;
}

inline U64 mix_tag(U64 value, U64 tag, U64 mul) { return wh::mix(value ^ tag, mul); }

inline U64 hash_articulation_message(U64 base_color, std::vector<U64> child_messages) {
    std::sort(child_messages.begin(), child_messages.end());
    U64 state = mix_tag(base_color, hash_tag::articulation_message, 0x9e3779b97f4a7c15ULL);
    state = wh::mix(state ^ wh::hash(child_messages.data(), child_messages.size()), 0xe7037ed1a0b428dbULL);
    return wh::mix(state ^ static_cast<U64>(child_messages.size()), hash_tag::articulation_message_size);
}

inline U64 hash_center_edge(U64 articulation_side, U64 block_side) {
    U64 state = mix_tag(articulation_side, hash_tag::center_edge_articulation, 0xe7037ed1a0b428dbULL);
    return wh::mix(state ^ mix_tag(block_side, hash_tag::center_edge_block, 0x9e3779b97f4a7c15ULL),
                   hash_tag::center_edge_mix);
}

inline void build_color_classes(std::span<const U64> colors, std::vector<U64>& unique_colors, std::vector<int>& color_class) {
    unique_colors.assign(colors.begin(), colors.end());
    std::sort(unique_colors.begin(), unique_colors.end());
    unique_colors.erase(std::unique(unique_colors.begin(), unique_colors.end()), unique_colors.end());

    color_class.resize(colors.size());
    for (Count v = 0; v < colors.size(); ++v) {
        color_class[v] = static_cast<int>(std::lower_bound(unique_colors.begin(), unique_colors.end(), colors[v]) -
                                          unique_colors.begin());
    }
}

inline std::vector<U64> augment_block_colors_by_shell_profile(
    int n,
    std::span<const U64> edge,
    std::span<const U64> colors) {
    if (n <= BRUTE_FORCE_N || colors.empty() || BLOCK_SHELL_RADIUS <= 0) {
        return std::vector<U64>(colors.begin(), colors.end());
    }

    std::vector<U64> unique_colors;
    std::vector<int> color_class;
    build_color_classes(colors, unique_colors, color_class);

    const auto adj = adjacency_lists_edge(n, edge);
    std::vector<U64> augmented(static_cast<Count>(n), 0ULL);
    std::vector<int> dist(static_cast<Count>(n), -1);
    std::deque<int> queue;
    std::vector<U64> signature(static_cast<Count>(BLOCK_SHELL_RADIUS + 2) * unique_colors.size(), 0ULL);

    for (int source = 0; source < n; ++source) {
        std::fill(dist.begin(), dist.end(), -1);
        dist[static_cast<Count>(source)] = 0;
        queue.clear();
        queue.push_back(source);

        while (!queue.empty()) {
            const int v = queue.front();
            queue.pop_front();
            if (dist[static_cast<Count>(v)] >= BLOCK_SHELL_RADIUS) continue;
            for (int u : adj[static_cast<Count>(v)]) {
                if (dist[static_cast<Count>(u)] != -1) continue;
                dist[static_cast<Count>(u)] = dist[static_cast<Count>(v)] + 1;
                queue.push_back(u);
            }
        }

        std::fill(signature.begin(), signature.end(), 0ULL);
        for (int v = 0; v < n; ++v) {
            int bucket = dist[static_cast<Count>(v)];
            if (bucket < 0) bucket = BLOCK_SHELL_RADIUS + 1;
            const Count offset = static_cast<Count>(bucket) * unique_colors.size();
            ++signature[offset + static_cast<Count>(color_class[static_cast<Count>(v)])];
        }

        const U64 shell_hash = wh::hash(signature.data(), signature.size());
        augmented[static_cast<Count>(source)] = wh::mix(colors[static_cast<Count>(source)] ^ shell_hash, 0x9e3779b97f4a7c15ULL);
    }
    return augmented;
}

inline CanonicalForm canonicalize_bruteforce(int n, std::span<const U64> edge, std::span<const U64> colors) {
    CanonicalForm best;
    best.permutation.resize(static_cast<Count>(n));
    std::iota(best.permutation.begin(), best.permutation.end(), 0);
    best.edge = permute_edge(n, edge, best.permutation);
    best.colors = permute_colors(colors, best.permutation);

    std::vector<int> permutation = best.permutation;
    while (std::next_permutation(permutation.begin(), permutation.end())) {
        CanonicalForm candidate;
        candidate.permutation = permutation;
        candidate.edge = permute_edge(n, edge, candidate.permutation);
        candidate.colors = permute_colors(colors, candidate.permutation);
        if (compare_canonical_form_lex(candidate, best) < 0) best = std::move(candidate);
    }
    return best;
}

inline CanonicalForm canonicalize_connected_component_base(int n, std::span<const U64> edge, std::span<const U64> colors) {
    if (n <= BRUTE_FORCE_N) return canonicalize_bruteforce(n, edge, colors);

    Canonicalizer canonicalizer(n);
    canonicalizer.load(edge);
    if (!colors.empty()) canonicalizer.set_root_colors(colors);
    canonicalizer.run();

    CanonicalForm out;
    out.permutation = canonicalizer.canonical_permutation();
    out.edge = canonicalizer.canonical_edge();
    out.colors = permute_colors(colors, out.permutation);
    return out;
}

inline U64 hash_connected_component_base(int n, std::span<const U64> edge, std::span<const U64> colors) {
    if (n <= 1) return hash_canonical_form(n, {}, colors);
    const CanonicalForm form = canonicalize_connected_component_base(n, edge, colors);
    return hash_canonical_form(n, form.edge, form.colors);
}

inline std::vector<U64> build_block_root_colors(
    const BlockCutTree& block_cut,
    const BlockCutBlock& block,
    std::span<const U64> child_messages_by_articulation,
    int parent_articulation_vertex) {
    std::vector<U64> colors(block.vertices.size(), 0ULL);
    for (int i = 0; i < static_cast<int>(block.vertices.size()); ++i) {
        const int v = block.vertices[static_cast<Count>(i)];
        colors[static_cast<Count>(i)] =
            mix_tag(block_cut.base_colors[static_cast<Count>(v)], hash_tag::block_base_color, 0x9e3779b97f4a7c15ULL);
    }

    for (int av : block.articulation_vertices) {
        const int local = block.local_of_vertex[static_cast<Count>(av)];
        if (av == parent_articulation_vertex) {
            colors[static_cast<Count>(local)] = hash_tag::block_parent_articulation;
        } else {
            const int art_id = block_cut.articulation_node_of_vertex[static_cast<Count>(av)];
            colors[static_cast<Count>(local)] = mix_tag(child_messages_by_articulation[static_cast<Count>(art_id)],
                                                        hash_tag::block_child_message, 0xe7037ed1a0b428dbULL);
        }
    }

    if (block.articulation_vertices.size() >= 32u) {
        colors = augment_block_colors_by_shell_profile(static_cast<int>(block.vertices.size()), block.edge, colors);
    }
    return colors;
}

inline U64 hash_block_rooted(
    const BlockCutTree& block_cut,
    int block_index,
    std::span<const U64> child_messages_by_articulation,
    int parent_articulation_vertex) {
    const BlockCutBlock& block = block_cut.blocks[static_cast<Count>(block_index)];
    std::vector<U64> colors =
        build_block_root_colors(block_cut, block, child_messages_by_articulation, parent_articulation_vertex);
    return hash_connected_component_base(static_cast<int>(block.vertices.size()), block.edge, colors);
}

struct BlockCutMessageContext {
    const BlockCutTree& block_cut;
    std::vector<std::vector<U64>> message_cache;
    std::vector<std::vector<char>> message_ready;

    explicit BlockCutMessageContext(const BlockCutTree& bc)
        : block_cut(bc),
          message_cache(bc.adjacency.size()),
          message_ready(bc.adjacency.size()) {
        for (Count i = 0; i < bc.adjacency.size(); ++i) {
            message_cache[i].assign(bc.adjacency[i].size(), 0ULL);
            message_ready[i].assign(bc.adjacency[i].size(), 0);
        }
    }

    int parent_slot(int node, int parent) const {
        const auto& adj = block_cut.adjacency[static_cast<Count>(node)];
        for (int i = 0; i < static_cast<int>(adj.size()); ++i) {
            if (adj[static_cast<Count>(i)] == parent) return i;
        }
        return -1;
    }

    U64 message(int node, int parent) {
        if (parent >= 0) {
            const int slot = parent_slot(node, parent);
            if (slot >= 0 && message_ready[static_cast<Count>(node)][static_cast<Count>(slot)]) {
                return message_cache[static_cast<Count>(node)][static_cast<Count>(slot)];
            }
            const U64 value = compute_message(node, parent);
            if (slot >= 0) {
                message_ready[static_cast<Count>(node)][static_cast<Count>(slot)] = 1;
                message_cache[static_cast<Count>(node)][static_cast<Count>(slot)] = value;
            }
            return value;
        }
        return compute_message(node, parent);
    }

    U64 compute_message(int node, int parent) {
        const int art_count = static_cast<int>(block_cut.articulation_vertices.size());
        if (node < art_count) {
            std::vector<U64> child_messages;
            for (int y : block_cut.adjacency[static_cast<Count>(node)]) {
                if (y == parent) continue;
                child_messages.push_back(message(y, node));
            }
            const int v = block_cut.articulation_vertices[static_cast<Count>(node)];
            return hash_articulation_message(block_cut.base_colors[static_cast<Count>(v)], std::move(child_messages));
        }

        const int block_index = node - art_count;
        std::vector<U64> child_messages_by_articulation(static_cast<Count>(art_count), 0ULL);
        for (int y : block_cut.adjacency[static_cast<Count>(node)]) {
            if (y == parent) continue;
            child_messages_by_articulation[static_cast<Count>(y)] = message(y, node);
        }
        int parent_articulation_vertex = -1;
        if (parent >= 0 && parent < art_count) {
            parent_articulation_vertex = block_cut.articulation_vertices[static_cast<Count>(parent)];
        }
        return hash_block_rooted(block_cut, block_index, child_messages_by_articulation, parent_articulation_vertex);
    }
};

inline U64 hash_connected_component_treewise(int n, std::span<const U64> edge, std::span<const U64> colors) {
    if (!ENABLE_BLOCK_CUT || n <= 1) {
        return hash_connected_component_base(n, edge, colors);
    }

    const BlockCutTree block_cut = build_block_cut_tree(n, edge, colors);
    if (block_cut.blocks.empty()) {
        return hash_connected_component_base(n, edge, colors);
    }
    if (block_cut.adjacency.size() <= 1) {
        return hash_connected_component_base(n, edge, colors);
    }

    const int art_count = static_cast<int>(block_cut.articulation_vertices.size());
    const std::vector<int> centers = tree_centers(block_cut.adjacency);
    BlockCutMessageContext ctx(block_cut);

    if (centers.size() == 1) return ctx.message(centers[0], -1);

    int a = centers[0];
    int b = centers[1];
    if (a >= art_count && b < art_count) std::swap(a, b);
    const U64 articulation_side = a < art_count ? ctx.message(a, b) : ctx.message(b, a);
    const U64 block_side = a < art_count ? ctx.message(b, a) : ctx.message(a, b);
    return hash_center_edge(articulation_side, block_side);
}

inline U64 hash_graph_componentwise_treewise(int n, std::span<const U64> edge, std::span<const U64> colors) {
    if (n <= 1) return hash_canonical_form(n, {}, colors);

    const auto components = connected_components_edge(n, edge);
    if (components.size() <= 1) return hash_connected_component_treewise(n, edge, colors);

    std::vector<std::pair<int, U64>> component_hashes;
    component_hashes.reserve(components.size());
    for (const auto& vertices : components) {
        const int m = static_cast<int>(vertices.size());
        auto component_edge = induced_edge(n, edge, vertices);
        auto component_colors = induced_values(colors, vertices);
        component_hashes.push_back({m, hash_connected_component_treewise(m, component_edge, component_colors)});
    }

    std::sort(component_hashes.begin(), component_hashes.end(), [](const auto& a, const auto& b) {
        if (a.first != b.first) return a.first < b.first;
        return a.second < b.second;
    });

    U64 state = wh::hash(static_cast<U64>(n));
    for (const auto& [size, component_hash] : component_hashes) {
        state = wh::mix(state ^ wh::hash(static_cast<U64>(size)), 0x9e3779b97f4a7c15ULL);
        state = wh::mix(state ^ component_hash, 0xe7037ed1a0b428dbULL);
    }
    return state;
}

inline CanonicalForm canonical_form_from_order(
    int n,
    std::span<const U64> edge,
    std::span<const U64> colors,
    std::span<const int> ordered_vertices) {
    CanonicalForm out;
    out.permutation.assign(static_cast<Count>(n), 0);
    for (int new_v = 0; new_v < n; ++new_v) {
        out.permutation[static_cast<Count>(ordered_vertices[static_cast<Count>(new_v)])] = new_v;
    }
    out.edge = permute_edge(n, edge, out.permutation);
    out.colors = permute_colors(colors, out.permutation);
    return out;
}

inline void append_block_cut_articulation_order(
    const BlockCutTree& block_cut,
    BlockCutMessageContext& ctx,
    int art_node,
    int parent_block_node,
    bool include_self,
    std::vector<int>& out);

inline void append_block_cut_block_order(
    const BlockCutTree& block_cut,
    BlockCutMessageContext& ctx,
    int block_node,
    int parent_art_node,
    std::vector<int>& out) {
    const int art_count = static_cast<int>(block_cut.articulation_vertices.size());
    const int block_index = block_node - art_count;
    const BlockCutBlock& block = block_cut.blocks[static_cast<Count>(block_index)];

    const int parent_articulation_vertex =
        parent_art_node >= 0 ? block_cut.articulation_vertices[static_cast<Count>(parent_art_node)] : -1;
    std::vector<U64> child_messages_by_articulation(static_cast<Count>(art_count), 0ULL);
    for (int av : block.articulation_vertices) {
        if (av == parent_articulation_vertex) continue;
        const int art_id = block_cut.articulation_node_of_vertex[static_cast<Count>(av)];
        child_messages_by_articulation[static_cast<Count>(art_id)] = ctx.message(art_id, block_node);
    }
    std::vector<U64> colors =
        build_block_root_colors(block_cut, block, child_messages_by_articulation, parent_articulation_vertex);

    const CanonicalForm form =
        canonicalize_connected_component_base(static_cast<int>(block.vertices.size()), block.edge, colors);
    std::vector<int> old_local_of_new(static_cast<Count>(block.vertices.size()), 0);
    for (int old_local = 0; old_local < static_cast<int>(block.vertices.size()); ++old_local) {
        old_local_of_new[static_cast<Count>(form.permutation[static_cast<Count>(old_local)])] = old_local;
    }

    for (int new_local = 0; new_local < static_cast<int>(block.vertices.size()); ++new_local) {
        const int old_local = old_local_of_new[static_cast<Count>(new_local)];
        const int v = block.vertices[static_cast<Count>(old_local)];
        if (v == parent_articulation_vertex) continue;
        out.push_back(v);
        const int art_node = block_cut.articulation_node_of_vertex[static_cast<Count>(v)];
        if (art_node >= 0) append_block_cut_articulation_order(block_cut, ctx, art_node, block_node, false, out);
    }
}

inline void append_block_cut_articulation_order(
    const BlockCutTree& block_cut,
    BlockCutMessageContext& ctx,
    int art_node,
    int parent_block_node,
    bool include_self,
    std::vector<int>& out) {
    if (include_self) {
        out.push_back(block_cut.articulation_vertices[static_cast<Count>(art_node)]);
    }

    struct ChildBlock {
        U64 key = 0;
        int node = -1;
    };
    std::vector<ChildBlock> children;
    for (int y : block_cut.adjacency[static_cast<Count>(art_node)]) {
        if (y == parent_block_node) continue;
        children.push_back({ctx.message(y, art_node), y});
    }
    std::sort(children.begin(), children.end(), [](const ChildBlock& a, const ChildBlock& b) {
        if (a.key != b.key) return a.key < b.key;
        return a.node < b.node;
    });

    for (const ChildBlock& child : children) {
        append_block_cut_block_order(block_cut, ctx, child.node, art_node, out);
    }
}

inline CanonicalForm canonicalize_connected_component_treewise(
    int n,
    std::span<const U64> edge,
    std::span<const U64> colors) {
    if (!ENABLE_BLOCK_CUT || n <= 1) return canonicalize_connected_component_base(n, edge, colors);

    const BlockCutTree block_cut = build_block_cut_tree(n, edge, colors);
    if (block_cut.blocks.empty() || block_cut.adjacency.size() <= 1) {
        return canonicalize_connected_component_base(n, edge, colors);
    }

    const int art_count = static_cast<int>(block_cut.articulation_vertices.size());
    const std::vector<int> centers = tree_centers(block_cut.adjacency);

    CanonicalForm best;
    bool have_best = false;
    for (int root : centers) {
        BlockCutMessageContext ctx(block_cut);
        std::vector<int> ordered_vertices;
        ordered_vertices.reserve(static_cast<Count>(n));
        if (root < art_count) append_block_cut_articulation_order(block_cut, ctx, root, -1, true, ordered_vertices);
        else append_block_cut_block_order(block_cut, ctx, root, -1, ordered_vertices);

        if (static_cast<int>(ordered_vertices.size()) != n) {
            return canonicalize_connected_component_base(n, edge, colors);
        }

        CanonicalForm candidate = canonical_form_from_order(n, edge, colors, ordered_vertices);
        if (!have_best || compare_canonical_form_lex(candidate, best) < 0) {
            best = std::move(candidate);
            have_best = true;
        }
    }

    if (!have_best) return canonicalize_connected_component_base(n, edge, colors);
    return best;
}

inline void write_component_block(std::span<U64> out_edge, int n, int base, int m, std::span<const U64> component_edge) {
    for (int u = 0; u < m; ++u) {
        for (int v = u + 1; v < m; ++v) {
            if (packed_edge_get(component_edge, m, u, v)) packed_edge_set(out_edge, n, base + u, base + v);
        }
    }
}

inline CanonicalForm canonicalize_graph_componentwise(int n, std::span<const U64> edge, std::span<const U64> colors) {
    if (n == 0) return {};

    const auto components = connected_components_edge(n, edge);
    if (components.size() <= 1) return canonicalize_connected_component_treewise(n, edge, colors);

    std::vector<CanonicalComponent> canonical_components;
    canonical_components.reserve(components.size());

    for (Count component_id = 0; component_id < components.size(); ++component_id) {
        const auto& vertices = components[component_id];
        const int m = static_cast<int>(vertices.size());
        auto component_edge = induced_edge(n, edge, vertices);
        auto component_colors = induced_values(colors, vertices);

        CanonicalComponent component;
        component.vertices = vertices;
        component.form = canonicalize_connected_component_treewise(m, component_edge, component_colors);
        component.stable_id = static_cast<int>(component_id);
        canonical_components.push_back(std::move(component));
    }

    std::stable_sort(canonical_components.begin(), canonical_components.end(), [](const CanonicalComponent& a, const CanonicalComponent& b) {
        if (a.vertices.size() != b.vertices.size()) return a.vertices.size() < b.vertices.size();
        const int cmp = compare_canonical_form_lex(a.form, b.form);
        if (cmp) return cmp < 0;
        return a.stable_id < b.stable_id;
    });

    CanonicalForm out;
    out.permutation.resize(static_cast<Count>(n), 0);
    out.edge.assign(expected_edge_words(n), 0ULL);
    if (!colors.empty()) out.colors.assign(static_cast<Count>(n), 0ULL);

    int base = 0;
    for (const CanonicalComponent& component : canonical_components) {
        const int m = static_cast<int>(component.vertices.size());
        for (int old_local = 0; old_local < m; ++old_local) {
            const int old_global = component.vertices[static_cast<Count>(old_local)];
            out.permutation[static_cast<Count>(old_global)] = base + component.form.permutation[static_cast<Count>(old_local)];
        }
        write_component_block(out.edge, n, base, m, component.form.edge);
        if (!out.colors.empty()) {
            for (int new_local = 0; new_local < m; ++new_local) {
                out.colors[static_cast<Count>(base + new_local)] = component.form.colors[static_cast<Count>(new_local)];
            }
        }
        base += m;
    }
    return out;
}

inline void run_canonicalization(
    int n,
    std::span<const U64> edge,
    std::span<const U64> vertex_color,
    std::vector<int>* permutation_out,
    U64* hash_out) {
    if (n == 0) {
        if (permutation_out) permutation_out->clear();
        if (hash_out) *hash_out = hash_canonical_form(0, {}, {});
        return;
    }

    const CanonicalForm form = canonicalize_graph_componentwise(n, edge, vertex_color);
    if (permutation_out) *permutation_out = form.permutation;
    if (hash_out) *hash_out = hash_canonical_form(n, form.edge, form.colors);
}

inline U64 hash_trivial_graph(int n, std::span<const U64> vertex_color) {
    return hash_canonical_form(n, {}, vertex_color);
}

inline void validate_input(int n, std::span<const std::uint64_t> edge, std::span<const std::uint64_t> vertex_color, const char* api_name) {
    if (n < 0) {
        throw std::invalid_argument(std::string(api_name) + ": n must be non-negative");
    }
    if (edge.size() != expected_edge_words(n)) {
        throw std::invalid_argument(std::string(api_name) + ": edge has invalid size");
    }
    if (!vertex_color.empty() && vertex_color.size() != static_cast<Count>(n)) {
        throw std::invalid_argument(std::string(api_name) + ": vertex_color has invalid size");
    }
}

} // namespace detail

inline std::vector<int> canon(int n, std::span<const std::uint64_t> edge) {
    detail::validate_input(n, edge, {}, "gi::canon");
    if (n == 0) return {};
    if (n == 1) return {0};

    std::vector<int> permutation;
    detail::run_canonicalization(n, edge, {}, &permutation, nullptr);
    return permutation;
}

inline std::uint64_t hash(int n, std::span<const std::uint64_t> edge) {
    detail::validate_input(n, edge, {}, "gi::hash");
    if (n == 0 || n == 1) return detail::hash_trivial_graph(n, {});
    return detail::hash_graph_componentwise_treewise(n, edge, {});
}

inline std::vector<int> canon(int n, std::span<const std::uint64_t> edge, std::span<const std::uint64_t> vertex_color) {
    detail::validate_input(n, edge, vertex_color, "gi::canon");
    if (n == 0) return {};
    if (n == 1) return {0};

    std::vector<int> permutation;
    detail::run_canonicalization(n, edge, vertex_color, &permutation, nullptr);
    return permutation;
}

inline std::uint64_t hash(int n, std::span<const std::uint64_t> edge, std::span<const std::uint64_t> vertex_color) {
    detail::validate_input(n, edge, vertex_color, "gi::hash");
    if (n == 0 || n == 1) return detail::hash_trivial_graph(n, vertex_color);
    return detail::hash_graph_componentwise_treewise(n, edge, vertex_color);
}

} // namespace gi
