// bfs10.cpp -- rank-stratified BFS for Boolean cubic forms in 10 variables.
//
// This file is primarily a reference/inspection driver showing the same BFS
// organization as exp/bfs9.cpp at the full BCF(10) scale.  A direct full run is
// expected to be very long; practical production runs should split the work
// across ranks, frontiers, machines, or checkpointed shards instead of relying
// on one monolithic process.
//
// The program uses the 10-variable catalogue invariant from src/invariant.h.
// It writes completed BFS layers to the fixed working directory data/bfs10/.
//
// Layer file format:
//   data/bfs10/layer_RR.npy is uint64 with shape (count, 2 + R)
//   columns are lo, hi, rank1_idx_0, ..., rank1_idx_{R-1}
//
// Usage:
//   bfs10                 start a fresh run, stopping after all BCF(10) orbits
//   bfs10 -r 3            stop after writing layer 3
//   bfs10 --continue      resume from the last completed layer
//   bfs10 --continue -r 5 resume and stop after layer 5
//
// Compile from the repository root:
//   g++ -std=c++20 -O3 -pthread -I src -I third_party exp/bfs10.cpp -o bin/bfs10.exe

#include "CLI11.hpp"
#include "cnpy.h"
#include "fmt.h"
#include "invariant.h"

#include <algorithm>
#include <atomic>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <mutex>
#include <regex>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using U64 = std::uint64_t;

namespace fs = std::filesystem;

namespace {

constexpr int N = 10;
constexpr int CATALOGUE_N = 10;
constexpr int NTRIPLES = N * (N - 1) * (N - 2) / 6;
constexpr int CATALOGUE_ORBITS = 3691560;
constexpr const char* WORK_DIR = "data/bfs10";

using Clock = std::chrono::steady_clock;

struct Form {
    U64 lo = 0;
    U64 hi = 0;

    void set_bit(int bit) {
        if (bit < 64) {
            lo |= U64(1) << bit;
        } else {
            hi |= U64(1) << (bit - 64);
        }
    }
};

struct TripleIndex {
    int dim = 0;
    int bit_to_i[NTRIPLES]{};
    int bit_to_j[NTRIPLES]{};
    int bit_to_k[NTRIPLES]{};
    int bit_to_catalogue_bit[NTRIPLES]{};

    TripleIndex() {
        int bit = 0;
        for (int i = 0; i < N; i++) {
            for (int j = i + 1; j < N; j++) {
                for (int k = j + 1; k < N; k++) {
                    bit_to_i[bit] = i;
                    bit_to_j[bit] = j;
                    bit_to_k[bit] = k;
                    bit_to_catalogue_bit[bit] = catalogue_bit(i, j, k);
                    bit++;
                }
            }
        }
        dim = bit;
    }

    static int catalogue_bit(int i, int j, int k) {
        int bit = 0;
        for (int a = 0; a < CATALOGUE_N; a++) {
            for (int b = a + 1; b < CATALOGUE_N; b++) {
                for (int c = b + 1; c < CATALOGUE_N; c++, bit++) {
                    if (a == i && b == j && c == k) return bit;
                }
            }
        }
        throw std::logic_error("triple is outside the BCF10 catalogue basis");
    }
};

struct Rank1Term {
    U64 lo = 0;
    U64 hi = 0;
};

struct LayerRow {
    U64 lo = 0;
    U64 hi = 0;
    std::vector<U64> rank1_indices;
};

int det3_rows(std::uint16_t r0, std::uint16_t r1, std::uint16_t r2, int i, int j, int k) {
    int a0 = (r0 >> i) & 1;
    int a1 = (r0 >> j) & 1;
    int a2 = (r0 >> k) & 1;
    int b0 = (r1 >> i) & 1;
    int b1 = (r1 >> j) & 1;
    int b2 = (r1 >> k) & 1;
    int c0 = (r2 >> i) & 1;
    int c1 = (r2 >> j) & 1;
    int c2 = (r2 >> k) & 1;

    return (a0 & ((b1 & c2) ^ (b2 & c1))) ^
           (a1 & ((b0 & c2) ^ (b2 & c0))) ^
           (a2 & ((b0 & c1) ^ (b1 & c0)));
}

Rank1Term wedge3(const TripleIndex& triples, std::uint16_t r0, std::uint16_t r1, std::uint16_t r2) {
    Form out;
    for (int bit = 0; bit < triples.dim; bit++) {
        int i = triples.bit_to_i[bit];
        int j = triples.bit_to_j[bit];
        int k = triples.bit_to_k[bit];
        if (det3_rows(r0, r1, r2, i, j, k)) out.set_bit(triples.bit_to_catalogue_bit[bit]);
    }
    return {out.lo, out.hi};
}

std::vector<Rank1Term> build_rank1_terms() {
    TripleIndex triples;
    std::vector<Rank1Term> terms;
    terms.reserve(6347715);

    for (int p0 = 0; p0 < N - 2; p0++) {
        for (int p1 = p0 + 1; p1 < N - 1; p1++) {
            for (int p2 = p1 + 1; p2 < N; p2++) {
                int free0[10], free1[10], free2[10];
                int nf0 = 0, nf1 = 0, nf2 = 0;

                for (int c = p0 + 1; c < N; c++) {
                    if (c != p1 && c != p2) free0[nf0++] = c;
                }
                for (int c = p1 + 1; c < N; c++) {
                    if (c != p2) free1[nf1++] = c;
                }
                for (int c = p2 + 1; c < N; c++) {
                    free2[nf2++] = c;
                }

                int total_free = nf0 + nf1 + nf2;
                int choices = 1 << total_free;
                for (int mask = 0; mask < choices; mask++) {
                    std::uint16_t r0 = std::uint16_t(1) << p0;
                    std::uint16_t r1 = std::uint16_t(1) << p1;
                    std::uint16_t r2 = std::uint16_t(1) << p2;

                    int bit = 0;
                    for (int f = 0; f < nf0; f++, bit++) {
                        if ((mask >> bit) & 1) r0 |= std::uint16_t(1) << free0[f];
                    }
                    for (int f = 0; f < nf1; f++, bit++) {
                        if ((mask >> bit) & 1) r1 |= std::uint16_t(1) << free1[f];
                    }
                    for (int f = 0; f < nf2; f++, bit++) {
                        if ((mask >> bit) & 1) r2 |= std::uint16_t(1) << free2[f];
                    }

                    terms.push_back(wedge3(triples, r0, r1, r2));
                }
            }
        }
    }

    return terms;
}

fs::path layer_path(int rank) {
    return fs::path(WORK_DIR) / fmt::format("layer_{:02d}.npy", rank);
}

std::string comma_uint(std::uint64_t value) {
    std::string s = std::to_string(value);
    for (int pos = int(s.size()) - 3; pos > 0; pos -= 3) {
        s.insert(std::size_t(pos), 1, ',');
    }
    return s;
}

std::string elapsed_or_dash(double seconds, bool present) {
    if (!present) return "-";
    if (seconds < 1.0) return fmt::format("{:.3f}s", seconds);
    if (seconds < 60.0) return fmt::format("{:.2f}s", seconds);
    return fmt::format("{:.1f}m", seconds / 60.0);
}

void print_run_header(std::size_t rank1_terms, int threads, bool continue_mode, int max_rank) {
    fmt::print("BCF(10) rank-stratified BFS\n");
    fmt::print("  layers       {}/layer_RR.npy\n", WORK_DIR);
    fmt::print("  rank-1 terms {}\n", comma_uint(rank1_terms));
    fmt::print("  target       {} nonzero orbits\n", CATALOGUE_ORBITS);
    fmt::print("  threads      {}\n", threads);
    fmt::print("  mode         {}\n", continue_mode ? "continue" : "fresh");
    if (max_rank != std::numeric_limits<int>::max()) {
        fmt::print("  max rank     {}\n", max_rank);
    }
    fmt::print("\n");
    fmt::print("{:>4}  {:>6}  {:>9}  {:>8}\n",
               "rank", "rows", "known", "time");
    fmt::print("{:->4}  {:->6}  {:->9}  {:->8}\n",
               "", "", "", "");
}

void print_layer_row(int rank,
                     std::size_t rows,
                     std::size_t known,
                     double seconds,
                     bool has_elapsed) {
    fmt::print("{:>4}  {:>6}  {:>4}/{:<4}  {:>8}\n",
               rank,
               comma_uint(rows),
               known,
               CATALOGUE_ORBITS,
               elapsed_or_dash(seconds, has_elapsed));
}

void atomic_save_npy(const fs::path& path, const std::vector<U64>& flat, std::size_t rows, std::size_t cols) {
    fs::create_directories(path.parent_path());
    fs::path tmp = path;
    tmp += ".tmp";
    cnpy::npy_save(tmp.string(), flat.data(), {rows, cols}, "w");

    std::error_code ec;
    fs::remove(path, ec);
    ec.clear();
    fs::rename(tmp, path, ec);
    if (ec) {
        fs::remove(tmp);
        throw std::runtime_error("failed to rename temporary npy file to " + path.string() + ": " + ec.message());
    }
}

void save_layer(int rank, std::vector<LayerRow> rows) {
    std::sort(rows.begin(), rows.end(), [](const LayerRow& a, const LayerRow& b) {
        if (a.lo != b.lo) return a.lo < b.lo;
        if (a.hi != b.hi) return a.hi < b.hi;
        return a.rank1_indices < b.rank1_indices;
    });

    std::size_t cols = std::size_t(2 + rank);
    std::vector<U64> flat(rows.size() * cols, 0);
    for (std::size_t i = 0; i < rows.size(); i++) {
        flat[i * cols + 0] = rows[i].lo;
        flat[i * cols + 1] = rows[i].hi;
        for (int j = 0; j < rank; j++) {
            flat[i * cols + std::size_t(2 + j)] = rows[i].rank1_indices[std::size_t(j)];
        }
    }

    fs::path path = layer_path(rank);
    atomic_save_npy(path, flat, rows.size(), cols);
}

std::vector<LayerRow> load_layer(int rank) {
    fs::path path = layer_path(rank);
    auto arr = cnpy::npy_load(path.string());
    std::size_t cols = std::size_t(2 + rank);
    if (arr.word_size != sizeof(U64) || arr.shape.size() != 2 || arr.shape[1] != cols) {
        throw std::runtime_error(fmt::format("{} must be uint64 with shape (count,{})", path.string(), cols));
    }

    const U64* data = arr.data<U64>();
    std::vector<LayerRow> rows(arr.shape[0]);
    for (std::size_t i = 0; i < rows.size(); i++) {
        rows[i].lo = data[i * cols + 0];
        rows[i].hi = data[i * cols + 1];
        rows[i].rank1_indices.resize(std::size_t(rank));
        for (int j = 0; j < rank; j++) {
            rows[i].rank1_indices[std::size_t(j)] = data[i * cols + std::size_t(2 + j)];
        }
    }
    return rows;
}

std::vector<int> existing_layer_ranks() {
    std::vector<int> ranks;
    fs::path dir(WORK_DIR);
    if (!fs::exists(dir)) return ranks;

    const std::regex re(R"(layer_([0-9]+)\.npy)");
    for (const auto& entry : fs::directory_iterator(dir)) {
        if (!entry.is_regular_file()) continue;
        std::smatch match;
        std::string name = entry.path().filename().string();
        if (std::regex_match(name, match, re)) {
            ranks.push_back(std::stoi(match[1].str()));
        }
    }
    std::sort(ranks.begin(), ranks.end());
    return ranks;
}

struct BfsState {
    std::vector<std::vector<LayerRow>> layers;
    std::unordered_set<U64> known_hashes;

    int last_rank() const {
        return layers.empty() ? 0 : int(layers.size());
    }

    std::size_t known_count() const {
        return known_hashes.size();
    }
};

void add_layer_to_known(const std::vector<LayerRow>& layer, std::unordered_set<U64>& known) {
    for (const LayerRow& row : layer) {
        known.insert(bcf10::inv::hash(row.lo, row.hi));
    }
}

BfsState load_existing_state() {
    BfsState state;
    std::vector<int> ranks = existing_layer_ranks();
    if (ranks.empty()) return state;

    for (std::size_t i = 0; i < ranks.size(); i++) {
        int expected = int(i) + 1;
        if (ranks[i] != expected) {
            throw std::runtime_error(fmt::format("non-contiguous BFS layers: expected layer_{:02d}.npy", expected));
        }
        std::vector<LayerRow> layer = load_layer(expected);
        add_layer_to_known(layer, state.known_hashes);
        print_layer_row(expected, layer.size(), state.known_count(), 0.0, false);
        state.layers.push_back(std::move(layer));
    }

    return state;
}

LayerRow seed_rank1_layer(const std::vector<Rank1Term>& rank1_terms) {
    for (std::size_t i = 0; i < rank1_terms.size(); i++) {
        if (rank1_terms[i].lo == U64(1) && rank1_terms[i].hi == U64(0)) {
            LayerRow row;
            row.lo = rank1_terms[i].lo;
            row.hi = rank1_terms[i].hi;
            row.rank1_indices.push_back(U64(i));
            return row;
        }
    }
    throw std::runtime_error("canonical rank-1 term x0*x1*x2 was not generated");
}

std::vector<LayerRow> expand_layer(const std::vector<LayerRow>& current,
                                   int next_rank,
                                   const std::vector<Rank1Term>& rank1_terms,
                                   std::unordered_set<U64>& known_hashes,
                                   int threads) {
    if (current.empty()) return {};

    const std::unordered_set<U64> known_before = known_hashes;
    std::vector<LayerRow> next_rows;
    next_rows.reserve(128);
    std::mutex next_mutex;
    std::atomic<std::uint64_t> next_task{0};
    std::atomic<bool> complete{known_hashes.size() >= CATALOGUE_ORBITS};

    std::uint64_t total_tasks = std::uint64_t(current.size()) * std::uint64_t(rank1_terms.size());
    threads = std::max(1, threads);

    auto worker = [&](int) {
        std::unordered_set<U64> local_seen;
        local_seen.reserve(1024);

        while (!complete.load(std::memory_order_relaxed)) {
            std::uint64_t begin = next_task.fetch_add(1024, std::memory_order_relaxed);
            if (begin >= total_tasks) break;
            std::uint64_t end = std::min<std::uint64_t>(begin + 1024, total_tasks);

            for (std::uint64_t task = begin; task < end; task++) {
                if (complete.load(std::memory_order_relaxed)) break;

                std::size_t base_idx = std::size_t(task / rank1_terms.size());
                std::size_t r1_idx = std::size_t(task % rank1_terms.size());
                const LayerRow& base = current[base_idx];
                const Rank1Term& r1 = rank1_terms[r1_idx];

                U64 lo = base.lo ^ r1.lo;
                U64 hi = base.hi ^ r1.hi;
                if (lo == 0 && hi == 0) continue;

                U64 h = bcf10::inv::hash(lo, hi);
                if (known_before.find(h) != known_before.end()) continue;
                if (!local_seen.insert(h).second) continue;

                LayerRow row;
                row.lo = lo;
                row.hi = hi;
                row.rank1_indices = base.rank1_indices;
                row.rank1_indices.push_back(U64(r1_idx));

                std::lock_guard<std::mutex> lock(next_mutex);
                auto [_, inserted] = known_hashes.insert(h);
                if (!inserted) continue;
                next_rows.push_back(std::move(row));
                if (known_hashes.size() >= CATALOGUE_ORBITS) {
                    complete.store(true, std::memory_order_relaxed);
                    break;
                }
            }
        }
    };

    std::vector<std::thread> pool;
    pool.reserve(std::size_t(threads));
    for (int t = 0; t < threads; t++) pool.emplace_back(worker, t);
    for (auto& t : pool) t.join();

    return next_rows;
}

} // namespace

int main(int argc, char** argv) {
    bool continue_mode = false;
    int max_rank = std::numeric_limits<int>::max();
    int threads = int(std::thread::hardware_concurrency());
    if (threads <= 0) threads = 1;

    CLI::App app{"Rank-stratified BFS for BCF(10) using the BCF10 invariant"};
    app.add_flag("--continue", continue_mode, "Resume from existing data/bfs10/layer_*.npy files");
    app.add_option("-r,--max-rank", max_rank, "Stop after this rank layer has been collected");
    app.add_option("-t,--threads", threads, "Worker threads");
    CLI11_PARSE(app, argc, argv);

    if (max_rank < 0) {
        fmt::print(stderr, "ERROR: --max-rank must be nonnegative\n");
        return 2;
    }

    try {
        fs::create_directories(WORK_DIR);
        std::vector<int> existing = existing_layer_ranks();
        if (!continue_mode && !existing.empty()) {
            fmt::print(stderr, "ERROR: {} already has layer files; use --continue or remove them\n", WORK_DIR);
            return 2;
        }

        std::vector<Rank1Term> rank1_terms = build_rank1_terms();
        print_run_header(rank1_terms.size(), threads, continue_mode, max_rank);

        BfsState state = continue_mode ? load_existing_state() : BfsState{};
        if (state.layers.empty() && max_rank >= 1) {
            auto t0 = Clock::now();
            LayerRow seed = seed_rank1_layer(rank1_terms);
            std::vector<LayerRow> layer1{std::move(seed)};
            add_layer_to_known(layer1, state.known_hashes);
            save_layer(1, layer1);
            auto t1 = Clock::now();
            print_layer_row(1, layer1.size(), state.known_count(),
                            std::chrono::duration<double>(t1 - t0).count(), true);
            state.layers.push_back(std::move(layer1));
        }

        while (state.known_count() < CATALOGUE_ORBITS && state.last_rank() < max_rank) {
            int next_rank = state.last_rank() + 1;
            auto t0 = Clock::now();
            std::vector<LayerRow> next = expand_layer(state.layers.back(), next_rank, rank1_terms,
                                                      state.known_hashes, threads);
            if (next.empty()) {
                throw std::runtime_error(fmt::format("layer {} expansion found no new orbits", next_rank));
            }
            save_layer(next_rank, next);
            auto t1 = Clock::now();
            print_layer_row(next_rank, next.size(), state.known_count(),
                            std::chrono::duration<double>(t1 - t0).count(), true);
            state.layers.push_back(std::move(next));
        }

        fmt::print("\n");
        if (state.known_count() >= CATALOGUE_ORBITS) {
            fmt::print("complete: found all {} nonzero BCF(10) orbits at rank {}\n",
                       CATALOGUE_ORBITS, state.last_rank());
        } else {
            fmt::print("stopped at rank {}; known orbits: {}/{}\n",
                       state.last_rank(), state.known_count(), CATALOGUE_ORBITS);
        }
    } catch (const std::exception& e) {
        fmt::print(stderr, "ERROR: {}\n", e.what());
        return 1;
    }

    return 0;
}
