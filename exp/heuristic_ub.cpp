// heuristic_ub.cpp -- RMWD upper-bound searches on two catalog forms.
//
// Uses the RM(2,10) and RM(6,10) searches from
// "The Weight Distribution of the Third-Order Reed-Muller Code of Length 2048".
//
// Compile from the repository root:
//   g++ -std=c++20 -O3 -DNDEBUG -pthread -I src -I third_party \
//       exp/heuristic_ub.cpp -o bin/heuristic_ub

#include "fmt.h"
#include "heuristic_ub_r2m10.h"
#include "heuristic_ub_r6m10.h"

#include <array>
#include <cstdio>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>

using U64 = std::uint64_t;
using Form = bcf10::ub2::Form;

struct Case {
    std::string_view name;
    std::string_view terms;
};

int triple_index(int a, int b, int c) {
    if (!(0 <= a && a < b && b < c && c < 10)) throw std::runtime_error("bad monomial");

    int bit = 0;
    for (int i = 0; i < 10; i++) {
        for (int j = i + 1; j < 10; j++) {
            for (int k = j + 1; k < 10; k++, bit++) {
                if (i == a && j == b && k == c) return bit;
            }
        }
    }
    throw std::runtime_error("bad monomial");
}

void flip(Form& f, int bit) {
    f[static_cast<std::size_t>(bit >> 6)] ^= U64(1) << (bit & 63);
}

Form parse_form(std::string_view text) {
    Form f{};
    for (std::size_t pos = 0; pos < text.size();) {
        if (pos + 3 > text.size()) throw std::runtime_error("bad form string");
        int a = text[pos + 0] - '0';
        int b = text[pos + 1] - '0';
        int c = text[pos + 2] - '0';
        flip(f, triple_index(a, b, c));
        pos += 3;
        if (pos == text.size()) break;
        if (text[pos] != '+') throw std::runtime_error("bad form separator");
        pos++;
    }
    return f;
}

constexpr const char* OUTPUT_DIR = "data/heuristic_ub";

template <std::size_t N>
void write_words(const std::string& path, const std::array<U64, N>& words) {
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("cannot open output file: " + path);
    auto bytes = static_cast<std::streamsize>(words.size() * sizeof(U64));
    out.write(reinterpret_cast<const char*>(words.data()), bytes);
    if (!out) throw std::runtime_error("cannot write output file: " + path);
}

std::string output_path(std::string_view form, std::string_view suffix) {
    return fmt::format("{}/{}_{}.bin", OUTPUT_DIR, form, suffix);
}

int main() {
    constexpr std::array<Case, 2> cases{{
        {"f_1007", "016+048+057+059+147+234+235+247+359+369+468"},
        {"f_3108", "012+036+139+147+158+235+247+279+468+568"},
    }};

    std::filesystem::create_directories(OUTPUT_DIR);

    fmt::print("corrections written to {}/\n\n", OUTPUT_DIR);
    fmt::print("form    RM2 ub  RM6 ub\n");
    fmt::print("------  ------  ------\n");

    for (const Case& c : cases) {
        Form f = parse_form(c.terms);
        auto q = bcf10::ub2::find(f);
        int d2 = bcf10::ub2::weight(f, q);

        Form g = bcf10::ub6::dual_from_cubic(f);
        auto p = bcf10::ub6::find(g);
        int d6 = bcf10::ub6::weight(g, p);

        if (d2 > 408 || d6 > 32) throw std::runtime_error("upper-bound check failed");

        write_words(output_path(c.name, "rm2"), q);
        write_words(output_path(c.name, "rm6"), p);

        fmt::print("{:<6}  {:>6}  {:>6}\n", c.name, d2, d6);
        std::fflush(stdout);
    }

    return 0;
}

