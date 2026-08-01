// enumerator.cpp -- RM(2,10) coset enumerator for one BCF10 form.
//
// The catalog representative
//
//   f_32941 = 015+025+026+034+078+128+147+236
//           + 245+279+357+369+456+468+579+589
//
// Its second-order nonlinearity is d2=408.
//
// Compile from the repository root:
//   g++ -std=c++20 -O3 -DNDEBUG -I src -I third_party exp/enumerator.cpp -o bin/enumerator

#include "enumerator.h"
#include "fmt.h"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <stdexcept>

using U64 = std::uint64_t;
using Clock = std::chrono::steady_clock;

constexpr U64 FORM_LO = 0x0008020200008c08ULL;
constexpr U64 FORM_HI = 0x000c021108080044ULL;
constexpr int EXPECTED_D2 = 408;
constexpr int WEIGHT_STEP = 8;
constexpr int HALF_BINS = 65;
constexpr U64 RM2_SIZE = U64(1) << 56;

int main() {
    fmt::print("Started enumerating f_32941(x)+RM(2,10).\n");
    const auto start = Clock::now();
    const auto enumerator =
        bcf10::enu::compute_coset_weight_enumerator(FORM_LO, FORM_HI);
    const auto seconds =
        std::chrono::duration_cast<std::chrono::seconds>(Clock::now() - start).count();
    fmt::print("Computed in {} seconds.\n\n", seconds);

    int first_bin = 0;
    while (first_bin < HALF_BINS &&
           enumerator[std::size_t(first_bin + 1)] == 0) {
        first_bin++;
    }
    const int d2 = WEIGHT_STEP * first_bin;

    U64 size = enumerator[HALF_BINS];
    for (int i = 0; i < HALF_BINS - 1; i++) {
        size += 2 * enumerator[std::size_t(i + 1)];
    }
    if (d2 != EXPECTED_D2) throw std::runtime_error("unexpected d2");
    if (size != RM2_SIZE) throw std::runtime_error("unexpected coset size");

    fmt::print("w     A_w\n");
    fmt::print("----  -----------------\n");
    for (int i = 0; i < HALF_BINS; i++) {
        const U64 count = enumerator[std::size_t(i + 1)];
        if (count != 0) fmt::print("{:>4}  {}\n", WEIGHT_STEP * i, count);
    }
}
