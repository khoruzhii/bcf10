// gi.cpp -- graph-isomorphism experiments for the BCF10 catalogue.
//
// This is a compact example of using third_party/gi.h as a certification tool
// around the BCF10 invariant.  For each pair below we compare the
// orthogonality graphs G_f and the colored incidence graphs B_f.  When two GI
// hashes match, the code also constructs and checks an explicit graph
// isomorphism through canonical labels.
//
// Compile from the repository root:
//   g++ -std=c++20 -O3 -pthread -I src -I third_party exp/gi.cpp -o bin/gi.exe

#include "fmt.h"
#include "gi.h"
#include "invariant.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdio>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

using U16 = std::uint16_t;
using U64 = std::uint64_t;

namespace {

constexpr int N = 10;
constexpr int NV = (1 << N) - 1;

struct Triple {
    int i;
    int j;
    int k;
};

struct PackedGraph {
    int n = 0;
    std::vector<U64> edge;
    std::vector<U64> color;
};

constexpr std::array<Triple, 13> F381 = {{
    {0, 2, 5}, {0, 2, 9}, {0, 3, 4}, {0, 3, 8}, {0, 6, 7},
    {0, 6, 9}, {0, 8, 9}, {1, 2, 4}, {1, 6, 8}, {2, 3, 6},
    {2, 8, 9}, {4, 5, 6}, {4, 7, 8},
}};

constexpr std::array<Triple, 13> F382 = {{
    {0, 4, 5}, {0, 6, 9}, {0, 8, 9}, {1, 4, 8}, {1, 5, 9},
    {2, 4, 6}, {2, 5, 8}, {2, 8, 9}, {3, 4, 9}, {3, 5, 6},
    {4, 7, 9}, {6, 7, 8}, {7, 8, 9},
}};

constexpr std::array<Triple, 10> F341 = {{
    {0, 1, 8}, {0, 2, 4}, {0, 6, 7}, {1, 3, 6}, {1, 4, 7},
    {2, 3, 5}, {2, 5, 7}, {2, 7, 8}, {3, 4, 6}, {4, 5, 8},
}};

constexpr std::array<Triple, 10> F342 = {{
    {0, 1, 9}, {0, 3, 5}, {1, 2, 3}, {1, 4, 6}, {2, 4, 5},
    {2, 6, 8}, {2, 8, 9}, {3, 4, 9}, {4, 8, 9}, {5, 8, 9},
}};

constexpr std::array<Triple, 5> F441 = {{
    {0, 1, 4}, {1, 6, 9}, {2, 5, 7}, {3, 4, 8}, {3, 5, 8},
}};

constexpr std::array<Triple, 8> F442 = {{
    {0, 1, 7}, {0, 5, 6}, {0, 8, 9}, {1, 5, 7}, {1, 5, 9},
    {2, 3, 4}, {3, 7, 9}, {5, 7, 8},
}};

constexpr std::array<Triple, 11> F1097 = {{
    {0, 1, 2}, {0, 3, 4}, {0, 5, 9}, {1, 3, 9}, {1, 6, 7},
    {2, 4, 6}, {3, 5, 7}, {4, 5, 8}, {4, 6, 7}, {4, 7, 9},
    {5, 7, 9},
}};

constexpr std::array<Triple, 11> F1144 = {{
    {0, 1, 8}, {0, 2, 9}, {0, 3, 6}, {1, 4, 7}, {1, 6, 9},
    {2, 3, 5}, {2, 6, 7}, {2, 7, 9}, {3, 4, 8}, {3, 7, 9},
    {3, 8, 9},
}};

constexpr std::array<Triple, 13> F1386 = {{
    {0, 1, 6}, {0, 3, 7}, {1, 2, 7}, {1, 4, 5}, {1, 7, 9},
    {1, 8, 9}, {2, 3, 4}, {2, 6, 7}, {2, 6, 9}, {3, 6, 8},
    {4, 8, 9}, {5, 6, 9}, {5, 7, 9},
}};

constexpr std::array<Triple, 13> F1387 = {{
    {0, 3, 6}, {0, 4, 8}, {0, 7, 8}, {1, 2, 7}, {1, 3, 8},
    {1, 6, 8}, {2, 4, 9}, {2, 5, 6}, {3, 4, 5}, {3, 4, 6},
    {3, 7, 9}, {4, 5, 7}, {5, 7, 8},
}};

constexpr std::array<Triple, 14> F496 = {{
    {0, 1, 4}, {0, 2, 5}, {0, 3, 5}, {0, 4, 8}, {0, 5, 9},
    {0, 6, 8}, {1, 2, 4}, {1, 3, 6}, {1, 5, 9}, {2, 3, 7},
    {2, 4, 9}, {2, 6, 8}, {3, 7, 9}, {7, 8, 9},
}};

constexpr std::array<Triple, 15> F497 = {{
    {0, 1, 6}, {0, 2, 4}, {0, 2, 5}, {0, 4, 8}, {0, 5, 7},
    {0, 7, 9}, {1, 2, 6}, {1, 2, 7}, {2, 3, 8}, {3, 6, 9},
    {4, 7, 9}, {4, 8, 9}, {5, 6, 8}, {5, 6, 9}, {5, 8, 9},
}};

std::size_t edge_words(int n) {
    return (std::size_t(n) * std::size_t(n - 1) / 2 + 63) / 64;
}

std::size_t edge_index(int n, int u, int v) {
    if (u == v) throw std::logic_error("self-edge is not represented");
    if (u > v) std::swap(u, v);
    return std::size_t(u) * std::size_t(2 * n - u - 1) / 2 + std::size_t(v - u - 1);
}

bool edge_get(const PackedGraph& graph, int u, int v) {
    std::size_t idx = edge_index(graph.n, u, v);
    return ((graph.edge[idx >> 6] >> (idx & 63)) & U64(1)) != 0;
}

void edge_set(PackedGraph& graph, int u, int v) {
    std::size_t idx = edge_index(graph.n, u, v);
    graph.edge[idx >> 6] |= U64(1) << (idx & 63);
}

std::size_t edge_count(const PackedGraph& graph) {
    std::size_t total = 0;
    for (U64 word : graph.edge) total += std::popcount(word);
    return total;
}

int triple_bit(int i, int j, int k) {
    int bit = 0;
    for (int a = 0; a < N; a++) {
        for (int b = a + 1; b < N; b++) {
            for (int c = b + 1; c < N; c++, bit++) {
                if (a == i && b == j && c == k) return bit;
            }
        }
    }
    throw std::logic_error("bad cubic monomial index");
}

template <std::size_t K>
bcf10::inv::Form make_form(const std::array<Triple, K>& triples) {
    bcf10::inv::Form f;
    for (Triple t : triples) f.set_bit(triple_bit(t.i, t.j, t.k));
    return f;
}

bcf10::inv::Graph build_polar_graph_data(const bcf10::inv::Form& f) {
    bcf10::inv::Form natural = f;
    int n = bcf10::inv::reduce_to_natural(natural);
    bcf10::inv::Graph graph;
    bcf10::inv::build_graph(graph, natural, n);
    return graph;
}

PackedGraph build_orthogonality_graph(const bcf10::inv::Form& f) {
    bcf10::inv::Graph source = build_polar_graph_data(f);
    PackedGraph out;
    out.n = source.nv;
    out.edge.assign(edge_words(out.n), 0);

    for (int u = 0; u < source.nv; u++) {
        for (int pos = source.off[u]; pos < source.off[u + 1]; pos++) {
            int v = source.adj[std::size_t(pos)];
            if (u < v) edge_set(out, u, v);
        }
    }
    return out;
}

PackedGraph build_incidence_graph(const bcf10::inv::Form& f) {
    bcf10::inv::Graph source = build_polar_graph_data(f);
    PackedGraph out;
    out.n = 2 * source.nv;
    out.edge.assign(edge_words(out.n), 0);
    out.color.assign(std::size_t(out.n), 0);
    std::fill(out.color.begin(), out.color.begin() + source.nv, U64(1));
    std::fill(out.color.begin() + source.nv, out.color.end(), U64(2));

    std::array<U16, N> basis{};
    std::vector<U16> image;
    for (int u = 1; u <= source.nv; u++) {
        int rank = bcf10::inv::rowspace_rref(source.B[std::size_t(u - 1)], basis);
        bcf10::inv::enumerate_nonzero_span(basis, rank, image);

        int left = u - 1;
        for (U16 alpha : image) {
            int right = source.nv + int(alpha) - 1;
            edge_set(out, left, right);
        }
    }
    return out;
}

std::span<const U64> edge_span(const PackedGraph& graph) {
    return {graph.edge.data(), graph.edge.size()};
}

std::span<const U64> color_span(const PackedGraph& graph) {
    return {graph.color.data(), graph.color.size()};
}

U64 gi_hash(const PackedGraph& graph) {
    if (graph.color.empty()) return gi::hash(graph.n, edge_span(graph));
    return gi::hash(graph.n, edge_span(graph), color_span(graph));
}

std::vector<int> gi_canon(const PackedGraph& graph) {
    if (graph.color.empty()) return gi::canon(graph.n, edge_span(graph));
    return gi::canon(graph.n, edge_span(graph), color_span(graph));
}

PackedGraph relabel_to_canonical(const PackedGraph& graph, const std::vector<int>& old_to_new) {
    PackedGraph out;
    out.n = graph.n;
    out.edge.assign(edge_words(out.n), 0);
    if (!graph.color.empty()) out.color.assign(std::size_t(out.n), 0);

    for (int u = 0; u < graph.n; u++) {
        if (!graph.color.empty()) out.color[std::size_t(old_to_new[std::size_t(u)])] = graph.color[std::size_t(u)];
        for (int v = u + 1; v < graph.n; v++) {
            if (edge_get(graph, u, v)) edge_set(out, old_to_new[std::size_t(u)], old_to_new[std::size_t(v)]);
        }
    }
    return out;
}

std::vector<int> isomorphism_from_canon(const std::vector<int>& canon_a, const std::vector<int>& canon_b) {
    std::vector<int> old_b_of_new(canon_b.size());
    for (std::size_t old_b = 0; old_b < canon_b.size(); old_b++) {
        old_b_of_new[std::size_t(canon_b[old_b])] = int(old_b);
    }

    std::vector<int> iso(canon_a.size());
    for (std::size_t old_a = 0; old_a < canon_a.size(); old_a++) {
        iso[old_a] = old_b_of_new[std::size_t(canon_a[old_a])];
    }
    return iso;
}

bool verify_isomorphism(const PackedGraph& a, const PackedGraph& b, const std::vector<int>& iso) {
    if (a.n != b.n || iso.size() != std::size_t(a.n)) return false;

    std::vector<int> seen(std::size_t(a.n), 0);
    for (int u = 0; u < a.n; u++) {
        int v = iso[std::size_t(u)];
        if (v < 0 || v >= b.n || seen[std::size_t(v)]++) return false;
        if (!a.color.empty() && a.color[std::size_t(u)] != b.color[std::size_t(v)]) return false;
    }

    for (int u = 0; u < a.n; u++) {
        for (int v = u + 1; v < a.n; v++) {
            if (edge_get(a, u, v) != edge_get(b, iso[std::size_t(u)], iso[std::size_t(v)])) return false;
        }
    }
    return true;
}

bool isomorphic_by_gi(const PackedGraph& a, const PackedGraph& b) {
    if (a.n != b.n || a.color.size() != b.color.size() || edge_count(a) != edge_count(b)) return false;

    U64 ha = gi_hash(a);
    U64 hb = gi_hash(b);
    if (ha != hb) return false;

    std::vector<int> ca = gi_canon(a);
    std::vector<int> cb = gi_canon(b);
    PackedGraph canon_a = relabel_to_canonical(a, ca);
    PackedGraph canon_b = relabel_to_canonical(b, cb);
    bool canonical_equal = canon_a.edge == canon_b.edge && canon_a.color == canon_b.color;
    if (!canonical_equal) return false;

    std::vector<int> iso = isomorphism_from_canon(ca, cb);
    return verify_isomorphism(a, b, iso);
}

const char* yes_no(bool value) {
    return value ? "YES" : "NO";
}

void flush_output() {
    std::fflush(stdout);
}

struct PairCase {
    const char* label;
    bcf10::inv::Form a;
    bcf10::inv::Form b;
};

template <std::size_t A, std::size_t B>
PairCase pair_case(const char* label, const std::array<Triple, A>& a, const std::array<Triple, B>& b) {
    return {label, make_form(a), make_form(b)};
}

} // namespace

int main() {
    std::vector<PairCase> cases = {
        pair_case("f_341 vs f_342", F341, F342),
        pair_case("f_381 vs f_382", F381, F382),
        pair_case("f_441 vs f_442", F441, F442),
        pair_case("f_496 vs f_497", F496, F497),
        pair_case("f_1097 vs f_1144", F1097, F1144),
        pair_case("f_1386 vs f_1387", F1386, F1387),
    };

    int pair_width = 4;
    for (const PairCase& c : cases) {
        pair_width = std::max(pair_width, int(std::string(c.label).size()));
    }
    constexpr int iso_width = 15;

    fmt::print("| {:<{}} | {:^{}} | {:^{}} |\n",
               "pair", pair_width, "isomorphic G_f", iso_width, "isomorphic B_f", iso_width);
    fmt::print("| {} | {} | {} |\n",
               std::string(std::size_t(pair_width), '-'),
               std::string(std::size_t(iso_width), '-'),
               std::string(std::size_t(iso_width), '-'));
    flush_output();

    for (const PairCase& c : cases) {
        bool g_iso = isomorphic_by_gi(build_orthogonality_graph(c.a), build_orthogonality_graph(c.b));
        bool b_iso = isomorphic_by_gi(build_incidence_graph(c.a), build_incidence_graph(c.b));
        fmt::print("| {:<{}} | {:^{}} | {:^{}} |\n",
                   c.label, pair_width, yes_no(g_iso), iso_width, yes_no(b_iso), iso_width);
        flush_output();
    }

    return 0;
}
