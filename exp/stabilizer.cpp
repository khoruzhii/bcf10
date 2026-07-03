// stabilizer.cpp -- small example for src/stabilizer.h.
//
// Computes the natural dimension and stabilizer order of hardcoded BCF10
// catalogue forms.  The stabilizer computation itself is entirely delegated to
// src/stabilizer.h; the code here only parses monomial notation into the
// packed (lo, hi) representation used by the public headers.
//
// Compile from the repository root:
//   g++ -std=c++20 -O3 -pthread -I src -I third_party exp/stabilizer.cpp -o bin/stabilizer.exe

#include "invariant.h"
#include "stabilizer.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>

using U64 = std::uint64_t;

namespace {

constexpr int N = 10;
constexpr int FORM_WIDTH = 6;
constexpr int REP_WIDTH = 55;

struct Form {
    U64 lo = 0;
    U64 hi = 0;

    void flip(int bit) {
        if (bit < 64) {
            lo ^= U64(1) << bit;
        } else {
            hi ^= U64(1) << (bit - 64);
        }
    }
};

struct Case {
    std::string_view name;
    std::string_view terms;
};

int triple_index(int a, int b, int c) {
    if (a > b) std::swap(a, b);
    if (b > c) std::swap(b, c);
    if (a > b) std::swap(a, b);

    int bit = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            for (int k = j + 1; k < N; k++, bit++) {
                if (i == a && j == b && k == c) return bit;
            }
        }
    }
    throw std::runtime_error("invalid triple");
}

Form parse_form(std::string_view text) {
    Form f;
    std::stringstream ss{std::string(text)};
    std::string tok;

    while (std::getline(ss, tok, '+')) {
        if (tok.size() != 3) throw std::runtime_error("bad monomial: " + tok);

        int a = tok[0] - '0';
        int b = tok[1] - '0';
        int c = tok[2] - '0';
        if (a < 0 || a >= N || b < 0 || b >= N || c < 0 || c >= N) {
            throw std::runtime_error("bad variable in monomial: " + tok);
        }
        if (a == b || a == c || b == c) {
            throw std::runtime_error("repeated variable in monomial: " + tok);
        }

        f.flip(triple_index(a, b, c));
    }

    return f;
}

std::string hex64(U64 x) {
    std::ostringstream out;
    out << std::hex << std::setw(16) << std::setfill('0') << x;
    return out.str();
}

void print_header() {
    std::cout << "| " << std::left << std::setw(FORM_WIDTH) << "form"
              << " | " << std::setw(REP_WIDTH) << "representative"
              << " | " << std::setw(3) << "dim"
              << " | " << std::setw(14) << "|St|"
              << " | " << std::setw(16) << "invariant hash"
              << " |\n";
    std::cout << "| " << std::left << std::setw(FORM_WIDTH) << "------"
              << " | " << std::setw(REP_WIDTH) << "-------------------------------------------------------"
              << " | " << std::setw(3) << "---"
              << " | " << std::setw(14) << "--------------"
              << " | " << std::setw(16) << "----------------"
              << " |\n";
}

void print_row(std::string_view name, std::string_view terms, int dim, U64 order, U64 hash) {
    std::cout << "| " << std::left << std::setw(FORM_WIDTH) << name
              << " | " << std::setw(REP_WIDTH) << terms
              << " | " << std::right << std::setw(3) << dim
              << " | " << std::setw(14) << order
              << " | " << hex64(hash)
              << " |\n" << std::flush;
}

} // namespace

int main() {
    constexpr std::array<Case, 8> cases{{
        {"f_12",  "012+034+067+135"},
        {"f_31",  "012+034+057+147+156+236"},
        {"f_32",  "012+034+056+078"},
        {"f_204", "012+034+057+058+134+167+238+246+256+268"},
        {"f_349", "029+035+078+125+248+568"},
        {"f_381", "025+029+034+038+067+069+089+124+168+236+289+456+478"},
        {"f_442", "017+056+089+157+159+234+379+578"},
        {"f_852", "027+048+128+135+179+239+246+459+479"},
    }};

    print_header();

    for (const Case& c : cases) {
        Form f = parse_form(c.terms);
        int dim = bcf10::st::dim(f.lo, f.hi);
        U64 order = bcf10::st::order(f.lo, f.hi);
        U64 hash = bcf10::inv::hash(f.lo, f.hi);
        print_row(c.name, c.terms, dim, order, hash);
    }

    return 0;
}
