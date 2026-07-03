// invariant.h
//
// Complete GL-invariant for boolean cubic forms in the 10-variable catalogue.
//
// A form is encoded as (lo, hi): two U64 words containing the 120 coefficients
// f_{ijk} (0 <= i < j < k < 10) packed in lexicographic order of triples.
//
// API:
//     U64 h = bcf10::inv::hash(lo, hi);
//
// hash()
//     returns a 64-bit orbit identifier separating all 3691560 orbits:
//     bcf10::inv::hash(f) == bcf10::inv::hash(g) iff f and g are GL-equivalent.
//
// Single-header, C++20, thread-safe. Lazy init on first use ~50 ms;
// afterwards hash() is typically ~0.2 ms.

#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace bcf10::inv {

using U32 = uint32_t;
using U64 = uint64_t;
using U16 = uint16_t;

static constexpr int N = 10;
static constexpr int NV = (1 << N) - 1;
static constexpr int NW = (NV + 63) / 64;

namespace wh {

static inline U64 mix(U64 a, U64 b) {
#ifdef __SIZEOF_INT128__
    __uint128_t r = __uint128_t(a) * b;
    return U64(r) ^ U64(r >> 64);
#else
    U64 ha = a >> 32, la = U32(a), hb = b >> 32, lb = U32(b);
    U64 rh = ha * hb, rm0 = ha * lb, rm1 = hb * la, rl = la * lb;
    U64 t = rl + (rm0 << 32), c = t < rl;
    U64 lo = t + (rm1 << 32); c += lo < t;
    U64 hi = rh + (rm0 >> 32) + (rm1 >> 32) + c;
    return lo ^ hi;
#endif
}

static inline U64 hash(U64 v) {
    return mix(v ^ 0x9e3779b97f4a7c15, 0xe7037ed1a0b428db);
}

static inline U64 hash(const U64* data, size_t n) {
    U64 h = hash(U64(n));
    for (size_t i = 0; i < n; i++)
        h = mix(h ^ data[i], 0x9e3779b97f4a7c15);
    return h;
}

} // namespace wh

struct Form {
    U64 lo = 0, hi = 0;
    int  get_bit(int b) const {
        return b < 64 ? int((lo >> b) & 1) : int((hi >> (b - 64)) & 1);
    }
    void set_bit(int b) {
        if (b < 64) lo |= U64(1) << b;
        else hi |= U64(1) << (b - 64);
    }
};

// Linear algebra

static int gf2_rank_k(const U16* rows, int nrows, int ncols) {
    U16 tmp[N]{};
    U16 mask = U16((1u << ncols) - 1u);
    for (int i = 0; i < nrows; i++) tmp[i] = rows[i] & mask;

    int rank = 0;
    for (int col = 0; col < ncols; col++) {
        int pivot = -1;
        for (int r = rank; r < nrows; r++) {
            if ((tmp[r] >> col) & 1) {
                pivot = r;
                break;
            }
        }
        if (pivot < 0) continue;
        std::swap(tmp[rank], tmp[pivot]);
        for (int r = 0; r < nrows; r++) {
            if (r != rank && ((tmp[r] >> col) & 1)) tmp[r] ^= tmp[rank];
        }
        rank++;
    }
    return rank;
}

// Orthogonality graph

static const std::array<std::array<U64, NW>, NV + 1>& orth_table() {
    static const auto orth = [] {
        std::array<std::array<U64, NW>, NV + 1> t{};
        for (int r = 0; r <= NV; r++) {
            for (int u = 0; u < NV; u++) {
                if ((std::popcount(U32(r & (u + 1))) & 1) == 0)
                    t[r][u / 64] |= U64(1) << (u % 64);
            }
        }
        return t;
    }();
    return orth;
}

struct Graph {
    int n = N, nv = NV, nw = NW;
    std::vector<U16> adj;
    std::vector<int> off;
    std::vector<std::array<U16, N>> B;
};

static void build_basis(const Form& f, int n, std::array<std::array<U16, N>, N>& B0) {
    B0 = {};
    int bit = 0;
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            for (int k = j + 1; k < n; k++, bit++) {
                if (!f.get_bit(bit)) continue;
                B0[i][j] ^= U16(1) << k; B0[i][k] ^= U16(1) << j;
                B0[j][i] ^= U16(1) << k; B0[j][k] ^= U16(1) << i;
                B0[k][i] ^= U16(1) << j; B0[k][j] ^= U16(1) << i;
            }
}

static void build_from_basis(Graph& G, const std::array<std::array<U16, N>, N>& B0, int n = N) {
    G.n = n;
    G.nv = (1 << n) - 1;
    G.nw = (G.nv + 63) / 64;
    G.off.resize(G.nv + 1);
    G.B.resize(G.nv);
    G.adj.clear();
    if (G.adj.capacity() < size_t(G.nv * 8)) G.adj.reserve(size_t(G.nv * 8));

    for (int mask = 1; mask <= G.nv; mask++) {
        int lsb = std::countr_zero(U32(mask));
        int rest = mask ^ (1 << lsb);
        if (rest == 0) {
            G.B[mask - 1] = B0[lsb];
        } else {
            for (int a = 0; a < n; a++)
                G.B[mask - 1][a] = G.B[rest - 1][a] ^ B0[lsb][a];
            }
    }

    std::array<U64, NW> tmp_bits{};
    const auto& orth = orth_table();
    for (int v = 0; v < G.nv; v++) {
        G.off[v] = int(G.adj.size());
        auto& ab = tmp_bits;
        for (int w = 0; w < G.nw; w++) ab[w] = ~U64(0);
        if (G.nv % 64) ab[G.nw - 1] &= (U64(1) << (G.nv % 64)) - 1;
        for (int a = 0; a < n; a++) {
            const auto& sr = orth[G.B[v][a]];
            for (int w = 0; w < G.nw; w++) ab[w] &= sr[w];
        }
        ab[v / 64] &= ~(U64(1) << (v % 64));
        for (int w = 0; w < G.nw; w++) {
            U64 word = ab[w];
            while (word) {
                G.adj.push_back(U16(w * 64 + std::countr_zero(word)));
                word &= word - 1;
            }
        }
    }
    G.off[G.nv] = int(G.adj.size());
}

static void build_graph(Graph& G, const Form& f, int n = N) {
    std::array<std::array<U16, N>, N> B0{};
    build_basis(f, n, B0);
    build_from_basis(G, B0, n);
}

// Dispatch filters

static constexpr U64 TWINS_M4 = 0x9fdf3efca64417ab;

static constexpr std::array<U64, 27> NEED_M5 = {{
    0x03ed03be03a4002f, 0x0c3c0900084f070e, 0x123010aa1093104d, 0x171e15e513b012b7, 
    0x1f381da51b511a66, 0x27b92765263b2460, 0x305b2dcc2d1a2b17, 0x3a41382b36dc3346, 
    0x4220421f416a40b0, 0x4e134b574ad6478e, 0x5e635dee5b2758bb, 0x6a13658661c05f61, 
    0x6d146b966b916a2b, 0x71c9707a6db96d34, 0x7c2279af749072f2, 0x7e8b7dec7de57c8d, 
    0x89028800850f803e, 0xa512a3c39fae9cd2, 0xaad6a92fa84aa6d3, 0xb6c1b15fadcfacb4, 
    0xbbeabba3b969b722, 0xc986c83ebd7fbc09, 0xdc4ada45da05d43b, 0xe784e4abe18ee0f5, 
    0xeda9ead6e94fe82b, 0xf737f635f24cf0d9, 0x000000000000f76b,
}};

static constexpr std::array<U64, 5> NEED_QK = {{
    0x40b7400116210423, 0x54af4750454644a1, 0x814d7fde789359b9, 0xa0229199854b8495, 
    0xefbcb562b252a1d7,
}};

static constexpr std::array<U64, 2> DEGEN_NEED_M5 = {{
    0x6a5c360a2f140eba, 0xfa55c64d7e0f769d,
}};

template <size_t K>
static inline bool packed_contains(const std::array<U64, K>& words, int lanes, U16 r) {
    U64 x = r;
    x |= x << 16;
    x |= x << 32;
    int full_words = lanes / 4;
    for (int i = 0; i < full_words && i < int(K); i++) {
        U64 w = words[size_t(i)];
        U64 z = w ^ x;
        if ((z - 0x0001000100010001) & ~z & 0x8000800080008000) return true;
    }
    if (full_words >= int(K)) return false;
    for (int i = 0; i < (lanes & 3); i++)
        if (U16(words[size_t(full_words)] >> (16 * i)) == r) return true;
    return false;
}

static inline bool need_m5(U64 m4) {
    return packed_contains(NEED_M5, 105, U16(m4));
}

static inline bool need_qk(U64 m5) {
    return packed_contains(NEED_QK, 20, U16((m5 * 5) >> 48));
}

static inline bool degen_need_m5(U64 m4) {
    return packed_contains(DEGEN_NEED_M5, 8, U16(m4));
}

// M4/M5 diagonal walk hashes

struct DiagWork {
    std::vector<U16> a2;
    std::vector<int> touched;
    std::vector<U64> colors;
};

static U64 hash_sorted_colors(std::vector<U64>& colors) {
    std::sort(colors.begin(), colors.end());
    return wh::hash(colors.data(), colors.size());
}

template <int K>
static U64 diag_hash(const Graph& G, DiagWork& ws) {
    if ((int)ws.a2.size() < G.nv) ws.a2.assign(G.nv, 0);
    ws.colors.resize(G.nv);
    ws.touched.reserve(G.nv);

    for (int v = 0; v < G.nv; v++) {
        ws.touched.clear();
        for (int e = G.off[v]; e < G.off[v + 1]; e++) {
            int u = G.adj[e];
            for (int p = G.off[u]; p < G.off[u + 1]; p++) {
                int x = G.adj[p];
                if (ws.a2[x]++ == 0) ws.touched.push_back(x);
            }
        }
        U64 diag = 0;
        for (int x : ws.touched) {
            U64 cx = ws.a2[x];
            if constexpr (K == 4) {
                diag += cx * cx;
            } else {
                U64 neigh_sum = 0;
                for (int p = G.off[x]; p < G.off[x + 1]; p++)
                    neigh_sum += ws.a2[G.adj[p]];
                diag += cx * neigh_sum;
            }
        }
        ws.colors[v] = diag;
        for (int x : ws.touched) ws.a2[x] = 0;
    }
    return hash_sorted_colors(ws.colors);
}

// Natural quotient

static bool add_to_basis(U16 r, U16* basis) {
    while (r) {
        int p = std::countr_zero(U32(r));
        if (!basis[p]) {
            basis[p] = r;
            return true;
        }
        r ^= basis[p];
    }
    return false;
}

static int gf2_nullspace(const U16* eqs, int m, U16* out) {
    U16 rows[64]{};
    for (int i = 0; i < m; i++) rows[i] = eqs[i] & 0x3ff;

    int pivot_col[N]{};
    int rank = 0;
    for (int col = 0; col < N && rank < m; col++) {
        int pivot = -1;
        for (int r = rank; r < m; r++) {
            if ((rows[r] >> col) & 1) {
                pivot = r;
                break;
            }
        }
        if (pivot < 0) continue;
        std::swap(rows[rank], rows[pivot]);
        for (int r = 0; r < m; r++)
            if (r != rank && ((rows[r] >> col) & 1)) rows[r] ^= rows[rank];
        pivot_col[rank++] = col;
    }

    bool is_pivot[N]{};
    for (int r = 0; r < rank; r++) is_pivot[pivot_col[r]] = true;

    int dim = 0;
    for (int col = 0; col < N; col++) {
        if (is_pivot[col]) continue;
        U16 v = U16(1) << col;
        for (int r = 0; r < rank; r++)
            if ((rows[r] >> col) & 1) v |= U16(1) << pivot_col[r];
        out[dim++] = v;
    }
    return dim;
}

static int reduce_to_natural(Form& f) {
    std::array<std::array<U16, N>, N> B0{};
    build_basis(f, N, B0);

    U16 eqs[45]{};
    int neqs = 0;
    for (int a = 0; a < N; a++) {
        for (int b = a + 1; b < N; b++) {
            U16 eq = 0;
            for (int i = 0; i < N; i++)
                if ((B0[i][a] >> b) & 1) eq |= U16(1) << i;
            if (eq) eqs[neqs++] = eq;
        }
    }

    U16 rad_vecs[N]{};
    int rad_dim = gf2_nullspace(eqs, neqs, rad_vecs);
    int n = N - rad_dim;
    if (rad_dim == 0) return N;

    U16 full_basis[N]{};
    for (int i = 0; i < rad_dim; i++) add_to_basis(rad_vecs[i], full_basis);

    U16 comp[N]{};
    int comp_size = 0;
    for (int i = 0; i < N; i++) {
        U16 e = U16(1) << i;
        if (add_to_basis(e, full_basis)) comp[comp_size++] = e;
    }
    if (comp_size != n) return N;

    std::array<std::array<U16, N>, N> M_comp{};
    for (int i = 0; i < n; i++)
        for (int b = 0; b < N; b++)
            if ((comp[i] >> b) & 1)
                for (int r = 0; r < N; r++) M_comp[i][r] ^= B0[b][r];

    Form fn{};
    int bit = 0;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            U16 val = 0;
            for (int a = 0; a < N; a++)
                if ((comp[j] >> a) & 1) val ^= M_comp[i][a];
            for (int k = j + 1; k < n; k++, bit++)
                if (std::popcount(U32(val & U16(comp[k]))) & 1) fn.set_bit(bit);
        }
    }
    f = fn;
    return n;
}

// qk resolver

struct QKWork {
    std::array<U64, 1024 * NW> E{};
    std::array<U16, 1024> q{};
    std::array<std::vector<U16>, 1024> classes;
    std::vector<U16> elems;

    QKWork() {
        elems.reserve(1023);
        for (auto& c : classes) c.reserve(32);
    }
};

static int rowspace_rref(const std::array<U16, N>& M, std::array<U16, N>& basis) {
    U16 rows[N];
    for (int i = 0; i < N; i++) rows[i] = M[i];
    int rank = 0;
    for (int col = 0; col < N; col++) {
        int pivot = -1;
        for (int r = rank; r < N; r++) {
            if ((rows[r] >> col) & 1) {
                pivot = r;
                break;
            }
        }
        if (pivot < 0) continue;
        std::swap(rows[rank], rows[pivot]);
        for (int r = 0; r < N; r++)
            if (r != rank && ((rows[r] >> col) & 1)) rows[r] ^= rows[rank];
        rank++;
    }
    for (int i = 0; i < rank; i++) basis[i] = rows[i];
    return rank;
}

static void enumerate_nonzero_span(const std::array<U16, N>& basis, int rank, std::vector<U16>& elems) {
    elems.clear();
    U16 acc = 0;
    int prev_gray = 0;
    for (int i = 1; i < (1 << rank); i++) {
        int gray = i ^ (i >> 1);
        acc ^= basis[std::countr_zero(U32(gray ^ prev_gray))];
        elems.push_back(acc);
        prev_gray = gray;
    }
}

static void build_qk(const Graph& G, QKWork& ws) {
    std::fill(ws.E.begin(), ws.E.end(), 0);
    std::fill(ws.q.begin(), ws.q.end(), 0);
    for (auto& c : ws.classes) c.clear();

    std::array<U16, N> basis{};
    for (int x = 1; x <= NV; x++) {
        int rank = rowspace_rref(G.B[x - 1], basis);
        enumerate_nonzero_span(basis, rank, ws.elems);
        U64 bit = U64(1) << (x & 63);
        int word = x >> 6;
        for (U16 alpha : ws.elems) {
            ws.E[size_t(alpha) * NW + word] |= bit;
            ws.q[alpha]++;
        }
    }
    for (int alpha = 1; alpha <= NV; alpha++)
        ws.classes[ws.q[alpha]].push_back(U16(alpha));
}

static U32 qk_count(const QKWork& ws, int s, int k) {
    const auto& A = ws.classes[s];
    U32 ans = 0;
    for (size_t i = 0; i < A.size(); i++) {
        const U64* Ai = &ws.E[size_t(A[i]) * NW];
        for (size_t j = i + 1; j < A.size(); j++) {
            const U64* Aj = &ws.E[size_t(A[j]) * NW];
            int n = 0;
            for (int w = 0; w < NW; w++) n += std::popcount(Ai[w] & Aj[w]);
            if (n == k) ans++;
        }
    }
    return ans;
}

static U64 qk_hash(const Graph& G, QKWork& ws) {
    build_qk(G, ws);
    static constexpr int S[5] = {231, 228, 222, 216, 237};
    static constexpr int K[5] = {40, 64, 56, 56, 68};
    U64 h = wh::hash(U64(5));
    for (int i = 0; i < 5; i++)
        h = wh::mix(h ^ qk_count(ws, S[i], K[i]), 0x9e3779b97f4a7c15);
    return h;
}

// Twins resolver

static bool build_twins_basis(const Graph& G, std::array<U16, 5>& U_basis) {
    std::vector<int> low_rank;
    for (int v = 0; v < NV; v++)
        if (gf2_rank_k(G.B[v].data(), N, N) == 4) low_rank.push_back(v + 1);
    if (low_rank.size() != 31) return false;

    U16 U_rref[5]{};
    int dim = 0;
    for (int v : low_rank) {
        U16 r = U16(v);
        for (int p = 0; p < dim; p++) {
            int lead = std::countr_zero(U32(U_rref[p]));
            if ((r >> lead) & 1) r ^= U_rref[p];
        }
        if (r) {
            U_rref[dim++] = r;
            if (dim == 5) break;
        }
    }
    if (dim != 5) return false;

    int rank = 0;
    for (int col = 0; col < N && rank < 5; col++) {
        int pivot = -1;
        for (int r = rank; r < 5; r++) {
            if ((U_rref[r] >> col) & 1) {
                pivot = r;
                break;
            }
        }
        if (pivot < 0) continue;
        std::swap(U_rref[rank], U_rref[pivot]);
        for (int r = 0; r < 5; r++)
            if (r != rank && ((U_rref[r] >> col) & 1)) U_rref[r] ^= U_rref[rank];
        rank++;
    }
    if (rank != 5) return false;
    for (int i = 0; i < 5; i++) U_basis[i] = U_rref[i];
    return true;
}

static std::array<U64, NW> kernel_bits(const Graph& G, int u) {
    std::array<U64, NW> bits{};
    const auto& M = G.B[u - 1];
    for (int x = 1; x <= NV; x++) {
        bool ok = true;
        for (int r = 0; r < N; r++) {
            if (std::popcount(U32(M[r] & U16(x))) & 1) {
                ok = false;
                break;
            }
        }
        if (ok) bits[x >> 6] |= U64(1) << (x & 63);
    }
    return bits;
}

static int bitset_span_dim(const std::array<U64, NW>& bits) {
    U16 basis[N]{};
    int rank = 0;
    for (int word = 0; word < NW; word++) {
        U64 w = bits[word];
        while (w) {
            int bit = std::countr_zero(w);
            w &= w - 1;
            U16 r = U16(word * 64 + bit);
            if (!r) continue;
            while (r) {
                int p = std::countr_zero(U32(r));
                if (!basis[p]) {
                    basis[p] = r;
                    rank++;
                    break;
                }
                r ^= basis[p];
            }
        }
    }
    return rank;
}

static int twins_hash(const Graph& G) {
    std::array<U16, 5> U_basis{};
    if (!build_twins_basis(G, U_basis)) return -1;

    std::array<std::array<U64, NW>, 32> K{};
    for (int u = 1; u < 32; u++) {
        U16 actual = 0;
        for (int i = 0; i < 5; i++)
            if ((u >> i) & 1) actual ^= U_basis[i];
        K[u] = kernel_bits(G, actual);
    }

    static constexpr int point = 1;
    std::vector<U32> central, outer;
    central.reserve(15);
    outer.reserve(20);

    for (int a = 1; a < 32; a++)
        for (int b = a + 1; b < 32; b++)
            for (int c = b + 1; c < 32; c++) {
                if ((a ^ b ^ c) == 0) continue;
                U32 plane = 0;
                for (int x : {a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c})
                    plane |= 1u << (x - 1);
                if (((plane >> (point - 1)) & 1u) == 0) continue;

                U32 triple = (1u << (a - 1)) | (1u << (b - 1)) | (1u << (c - 1));
                std::array<U64, NW> span{};
                U32 t = triple;
                while (t) {
                    int u = std::countr_zero(t) + 1;
                    t &= t - 1;
                    for (int w = 0; w < NW; w++) span[w] |= K[u][w];
                }
                if (bitset_span_dim(span) != 7) continue;

                if ((triple >> (point - 1)) & 1u) central.push_back(triple);
                else outer.push_back(triple);
            }

    if (central.size() != 15 || outer.size() != 20) return -1;

    int best = -1;
    for (U32 t : central) {
        int r = 0;
        for (U32 s : outer) if (t & s) r++;
        best = std::max(best, r);
    }
    return best;
}

inline U64 hash(U64 lo, U64 hi) {
    thread_local Graph G;
    thread_local DiagWork dws;
    thread_local QKWork qws;

    Form f{lo, hi};
    int n = reduce_to_natural(f);
    build_graph(G, f, n);

    U64 m4 = diag_hash<4>(G, dws);
    if (n == N && m4 == TWINS_M4) return U64(twins_hash(G));

    bool go_m5 = n == N ? need_m5(m4) : degen_need_m5(m4);
    if (!go_m5) return m4;

    U64 m5 = diag_hash<5>(G, dws);
    if (n < N || !need_qk(m5)) return m5;

    U64 qk = qk_hash(G, qws);
    U64 key[2] = {m5, qk};
    return wh::hash(key, 2);
}

} // namespace bcf10::inv
