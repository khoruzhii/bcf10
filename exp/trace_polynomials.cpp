// trace_polynomials.cpp -- trace-polynomial scan of distance-408 BCF10 orbits.
//
// Scans every Tr(lambda*x^d + mu*x^e), where d<e run over the twelve
// cubic cyclotomic classes and lambda,mu are nonzero in GF(2^10). The 179
// distance-408 representatives are read from data/representatives_408.txt.
//
// Compile and run from the repository root:
//   g++ -std=c++20 -O3 -DNDEBUG -pthread -I src -I third_party
//       exp/trace_polynomials.cpp -o bin/trace_polynomials
//   bin/trace_polynomials --threads 48

#include "CLI11.hpp"
#include "fmt.h"
#include "invariant.h"
#include "stabilizer.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

using U16 = std::uint16_t;
using U64 = std::uint64_t;
using Clock = std::chrono::steady_clock;
using Form = bcf10::inv::Form;

constexpr int N = 10;
constexpr int FIELD_SIZE = 1 << N;
constexpr int FIELD_MASK = FIELD_SIZE - 1;
constexpr int FIELD_POLY = 0x409;  // alpha^10 + alpha^3 + 1, including alpha^10.
constexpr int CUBIC_DIM = 120;
constexpr int PAIR_COUNT = 66;

constexpr U64 TARGET_HASH = 0x6aa820dde330ed55ULL;
constexpr U64 EXPECTED_CANDIDATES = U64(PAIR_COUNT) * FIELD_MASK * FIELD_MASK;
constexpr U64 EXPECTED_HITS = 4092;
constexpr U64 EXPECTED_GUARD = 0x1f63bbf7ff415f6bULL;

constexpr std::array<int, 12> EXPONENTS{{
    7, 11, 13, 19, 21, 25, 35, 37, 41, 49, 69, 73,
}};

constexpr std::size_t EXTREMAL_COUNT = 179;
constexpr const char* EXTREMAL_PATH = "data/representatives_408.txt";

struct GF1024 {
    U16 mul(U16 a, U16 b) const {
        U16 result = 0;
        while (b != 0) {
            if (b & 1U) result ^= a;
            b >>= 1U;
            a <<= 1U;
            if (a & FIELD_SIZE) a ^= FIELD_POLY;
        }
        return U16(result & FIELD_MASK);
    }

    U16 pow(U16 a, int exponent) const {
        U16 result = 1;
        while (exponent > 0) {
            if (exponent & 1) result = mul(result, a);
            exponent >>= 1;
            if (exponent != 0) a = mul(a, a);
        }
        return result;
    }

    int trace(U16 a) const {
        U16 result = 0;
        for (int i = 0; i < N; i++) {
            result ^= a;
            a = mul(a, a);
        }
        if (result != 0 && result != 1) throw std::runtime_error("trace is not in GF(2)");
        return int(result);
    }
};

struct Pair {
    int first = 0;
    int second = 0;
};

struct ScanStats {
    U64 candidates = 0;
    U64 hits = 0;
    U64 guard = 0;
    std::array<U64, PAIR_COUNT> pair_hits{};
    std::array<U64, EXTREMAL_COUNT> orbit_hits{};
};

constexpr std::array<std::array<int, 3>, CUBIC_DIM> build_triples() {
    std::array<std::array<int, 3>, CUBIC_DIM> triples{};
    int bit = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            for (int k = j + 1; k < N; k++, bit++) triples[bit] = {i, j, k};
        }
    }
    return triples;
}

constexpr std::array<Pair, PAIR_COUNT> build_pairs() {
    std::array<Pair, PAIR_COUNT> pairs{};
    int index = 0;
    for (int i = 0; i < int(EXPONENTS.size()); i++) {
        for (int j = i + 1; j < int(EXPONENTS.size()); j++) pairs[index++] = {i, j};
    }
    return pairs;
}

constexpr auto TRIPLES = build_triples();
constexpr auto PAIRS = build_pairs();

Form parse_form(const std::string& representative) {
    Form form;
    for (std::size_t pos = 0; pos < representative.size();) {
        if (pos + 3 > representative.size()) throw std::runtime_error("bad representative");
        const int a = representative[pos] - '0';
        const int b = representative[pos + 1] - '0';
        const int c = representative[pos + 2] - '0';
        if (!(0 <= a && a < b && b < c && c < N)) throw std::runtime_error("bad monomial");

        int bit = 0;
        while (bit < CUBIC_DIM && TRIPLES[std::size_t(bit)] != std::array<int, 3>{a, b, c}) bit++;
        if (bit == CUBIC_DIM) throw std::runtime_error("bad monomial");
        form.set_bit(bit);

        pos += 3;
        if (pos == representative.size()) break;
        if (representative[pos] != '+') throw std::runtime_error("bad representative");
        pos++;
    }
    return form;
}

std::unordered_map<U64, std::size_t> load_extremal_hashes() {
    std::ifstream input(EXTREMAL_PATH);
    if (!input) throw std::runtime_error(std::string("cannot open ") + EXTREMAL_PATH);

    std::unordered_map<U64, std::size_t> hashes;
    hashes.reserve(EXTREMAL_COUNT);
    std::string line;
    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '#' || line[0] == '-' || line.starts_with("catalog_id")) {
            continue;
        }

        int id = 0;
        std::string representative;
        std::string extra;
        std::istringstream row(line);
        if (!(row >> id >> representative) || (row >> extra)) {
            throw std::runtime_error(std::string("bad row in ") + EXTREMAL_PATH);
        }

        const Form form = parse_form(representative);
        const U64 hash = bcf10::inv::hash(form.lo, form.hi);
        if (!hashes.emplace(hash, hashes.size()).second) {
            throw std::runtime_error("duplicate extremal orbit");
        }
    }
    if (hashes.size() != EXTREMAL_COUNT) {
        throw std::runtime_error("expected 179 extremal representatives");
    }
    return hashes;
}

using PowerTable = std::array<std::array<U16, FIELD_SIZE>, EXPONENTS.size()>;
using Components = std::array<std::array<Form, FIELD_SIZE>, EXPONENTS.size()>;

PowerTable build_power_table(const GF1024& field) {
    PowerTable powers{};
    for (int d = 0; d < int(EXPONENTS.size()); d++) {
        for (int x = 0; x < FIELD_SIZE; x++) {
            powers[std::size_t(d)][std::size_t(x)] =
                field.pow(U16(x), EXPONENTS[std::size_t(d)]);
        }
    }
    return powers;
}

Form trace_monomial(const GF1024& field,
                    const PowerTable& powers,
                    int exponent,
                    U16 coefficient) {
    Form form;
    for (int bit = 0; bit < CUBIC_DIM; bit++) {
        const auto triple = TRIPLES[std::size_t(bit)];
        int cubic_coefficient = 0;
        for (int mask = 0; mask < 8; mask++) {
            int x = 0;
            if (mask & 1) x ^= 1 << triple[0];
            if (mask & 2) x ^= 1 << triple[1];
            if (mask & 4) x ^= 1 << triple[2];
            cubic_coefficient ^=
                field.trace(field.mul(coefficient, powers[std::size_t(exponent)][std::size_t(x)]));
        }
        if (cubic_coefficient != 0) form.set_bit(bit);
    }
    return form;
}

Components build_components(const GF1024& field, const PowerTable& powers) {
    Components components{};
    for (int d = 0; d < int(EXPONENTS.size()); d++) {
        std::array<Form, N> basis{};
        for (int bit = 0; bit < N; bit++) {
            basis[std::size_t(bit)] = trace_monomial(field, powers, d, U16(1U << bit));
        }
        for (int coefficient = 1; coefficient < FIELD_SIZE; coefficient++) {
            Form form;
            for (int bit = 0; bit < N; bit++) {
                if ((coefficient >> bit) & 1) {
                    form.lo ^= basis[std::size_t(bit)].lo;
                    form.hi ^= basis[std::size_t(bit)].hi;
                }
            }
            components[std::size_t(d)][std::size_t(coefficient)] = form;
        }
    }
    return components;
}

ScanStats scan_binomials(const Components& components,
                         const std::unordered_map<U64, std::size_t>& targets,
                         int threads) {
    const U64 per_pair = U64(FIELD_MASK) * FIELD_MASK;
    std::vector<ScanStats> partials(static_cast<std::size_t>(threads));
    std::vector<std::thread> workers;
    workers.reserve(std::size_t(threads));

    for (int thread = 0; thread < threads; thread++) {
        const U64 begin = EXPECTED_CANDIDATES * U64(thread) / U64(threads);
        const U64 end = EXPECTED_CANDIDATES * U64(thread + 1) / U64(threads);
        workers.emplace_back([&, thread, begin, end]() {
            ScanStats local;
            for (U64 candidate = begin; candidate < end; candidate++) {
                const int pair_index = int(candidate / per_pair);
                const U64 offset = candidate % per_pair;
                const int lambda = int(offset / FIELD_MASK) + 1;
                const int mu = int(offset % FIELD_MASK) + 1;
                const Pair pair = PAIRS[std::size_t(pair_index)];
                const Form& a = components[std::size_t(pair.first)][std::size_t(lambda)];
                const Form& b = components[std::size_t(pair.second)][std::size_t(mu)];
                const U64 hash = bcf10::inv::hash(a.lo ^ b.lo, a.hi ^ b.hi);

                local.candidates++;
                local.guard ^= hash;
                const auto target = targets.find(hash);
                if (target == targets.end()) continue;
                local.hits++;
                local.pair_hits[std::size_t(pair_index)]++;
                local.orbit_hits[target->second]++;
            }
            partials[std::size_t(thread)] = local;
        });
    }
    for (auto& worker : workers) worker.join();

    ScanStats total;
    for (const ScanStats& part : partials) {
        total.candidates += part.candidates;
        total.hits += part.hits;
        total.guard ^= part.guard;
        for (std::size_t i = 0; i < total.pair_hits.size(); i++) {
            total.pair_hits[i] += part.pair_hits[i];
        }
        for (std::size_t i = 0; i < total.orbit_hits.size(); i++) {
            total.orbit_hits[i] += part.orbit_hits[i];
        }
    }
    return total;
}

int main(int argc, char** argv) {
    int threads = int(std::thread::hardware_concurrency());
    if (threads <= 0) threads = 1;

    CLI::App app{"Trace-binomial scan for the RM(2,10) tail"};
    app.add_option("-t,--threads", threads, "Worker threads")->check(CLI::PositiveNumber);
    CLI11_PARSE(app, argc, argv);

    try {
        const auto targets = load_extremal_hashes();
        const auto target = targets.find(TARGET_HASH);
        if (target == targets.end()) throw std::runtime_error("target hash is not extremal");

        const GF1024 field;
        const PowerTable powers = build_power_table(field);
        const Components components = build_components(field, powers);

        const U16 omega = U16((1U << 2) ^ (1U << 3) ^ (1U << 5) ^ (1U << 6) ^ (1U << 7));
        if ((field.mul(omega, omega) ^ omega ^ 1U) != 0) {
            throw std::runtime_error("omega^2+omega+1 is nonzero");
        }

        const Form& first = components[4][std::size_t(omega)];  // omega*x^21
        const Form& second = components[9][1];                  // x^49
        const U64 witness_hash = bcf10::inv::hash(first.lo ^ second.lo, first.hi ^ second.hi);
        if (witness_hash != TARGET_HASH) throw std::runtime_error("explicit witness has the wrong hash");
        if (bcf10::st::order(first.lo ^ second.lo, first.hi ^ second.hi) != 5) {
            throw std::runtime_error("explicit witness has the wrong stabilizer order");
        }

        fmt::print("Trace-polynomial scan for RM(2,10)\n\n");
        fmt::print("field                     GF(2)[alpha]/(alpha^10+alpha^3+1)\n");
        fmt::print("cubic exponent classes    {}\n", EXPONENTS.size());
        fmt::print("extremal representatives  {}\n", targets.size());
        fmt::print("threads                   {}\n\n", threads);

        const auto monomial_start = Clock::now();
        U64 monomial_candidates = 0;
        U64 monomial_hits = 0;
        std::array<bool, EXTREMAL_COUNT> monomial_orbits{};
        for (int d = 0; d < int(EXPONENTS.size()); d++) {
            for (int coefficient = 1; coefficient < FIELD_SIZE; coefficient++) {
                const Form& form = components[std::size_t(d)][std::size_t(coefficient)];
                const auto hit = targets.find(bcf10::inv::hash(form.lo, form.hi));
                monomial_candidates++;
                if (hit != targets.end()) {
                    monomial_hits++;
                    monomial_orbits[hit->second] = true;
                }
            }
        }
        const double monomial_seconds =
            std::chrono::duration<double>(Clock::now() - monomial_start).count();
        const std::size_t monomial_orbit_count =
            std::count(monomial_orbits.begin(), monomial_orbits.end(), true);
        if (monomial_hits != 0) throw std::runtime_error("an extremal trace monomial was found");

        fmt::print("{:<18}  {:>10}  {:>16}  {:>15}  {:>10}\n",
                   "family", "candidates", "extremal orbits", "representations", "time");
        fmt::print("{:-<18}  {:-<10}  {:-<16}  {:-<15}  {:-<10}\n", "", "", "", "", "");
        fmt::print("{:<18}  {:>10}  {:>16}  {:>15}  {:>9.3f}s\n",
                   "trace monomials", monomial_candidates, monomial_orbit_count,
                   monomial_hits, monomial_seconds);
        std::fflush(stdout);

        const auto binomial_start = Clock::now();
        const ScanStats scan = scan_binomials(components, targets, threads);
        const double binomial_seconds =
            std::chrono::duration<double>(Clock::now() - binomial_start).count();
        const std::size_t orbit_count =
            std::count_if(scan.orbit_hits.begin(), scan.orbit_hits.end(), [](U64 count) {
                return count != 0;
            });

        if (scan.candidates != EXPECTED_CANDIDATES) throw std::runtime_error("incomplete scan");
        if (scan.guard != EXPECTED_GUARD) throw std::runtime_error("scan guard mismatch");
        if (scan.hits != EXPECTED_HITS || orbit_count != 1 ||
            scan.orbit_hits[target->second] != EXPECTED_HITS) {
            throw std::runtime_error("unexpected extremal trace-binomial hits");
        }

        for (std::size_t i = 0; i < PAIRS.size(); i++) {
            const int d = EXPONENTS[std::size_t(PAIRS[i].first)];
            const int e = EXPONENTS[std::size_t(PAIRS[i].second)];
            const bool expected_pair = (d == 21 && e == 49) || (d == 41 && e == 69);
            if (scan.pair_hits[i] != (expected_pair ? EXPECTED_HITS / 2 : 0)) {
                throw std::runtime_error("unexpected exponent-pair multiplicity");
            }
        }

        fmt::print("{:<18}  {:>10}  {:>16}  {:>15}  {:>9.3f}s\n",
                   "trace binomials", scan.candidates, orbit_count, scan.hits, binomial_seconds);

        fmt::print("\nextremal orbit\n");
        fmt::print("hash                      {:016x}\n", TARGET_HASH);
        fmt::print("|St|                      5\n");
        fmt::print("trace representation      Tr(omega*x^21+x^49)\n");
        fmt::print("omega                     alpha^2+alpha^3+alpha^5+alpha^6+alpha^7\n");

        fmt::print("\nhit pairs\n");
        fmt::print("d    e    representations\n");
        fmt::print("---  ---  ---------------\n");
        for (std::size_t i = 0; i < PAIRS.size(); i++) {
            if (scan.pair_hits[i] == 0) continue;
            fmt::print("{:>3}  {:>3}  {:>15}\n",
                       EXPONENTS[std::size_t(PAIRS[i].first)],
                       EXPONENTS[std::size_t(PAIRS[i].second)],
                       scan.pair_hits[i]);
        }

        fmt::print("\nstatus                    OK\n");
    } catch (const std::exception& error) {
        fmt::print(stderr, "ERROR: {}\n", error.what());
        return 1;
    }
    return 0;
}
