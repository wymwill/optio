#pragma once
// Black Scholes prices for many contracts at once, laid out as a structure of arrays.
//
// One array per field instead of one array of Contract structs, so each field is contiguous
// in memory and the loop body is the same straight line code for every element: no branch on
// call or put, no branch on the degenerate T == 0 or sigma == 0 case. That is the shape a
// compiler can turn into SIMD instructions.
//
// Results equal bs_price element by element within 1e-14 times spot, because it uses the
// vectorizable exp, log and N from fast_math.hpp (tests/batch_test.cpp measures it).
//
// The loop is bound by arithmetic, not memory: it runs at the same ns per contract from a
// batch that fits in L1 to one of 10 million contracts. Columns that start on a 128 byte
// boundary were 1 to 2 percent faster than columns 8 bytes off it once the batch outgrew L1,
// so callers that allocate their own columns may as well align them (docs/BENCHMARKS.md).

#include <cstddef>
#include <span>

#include "optio/types.hpp"

namespace optio {

/// Views over the inputs. Every span must have the same length as the output.
struct ContractBatch {
  std::span<const OptionType> type;
  std::span<const double> spot;
  std::span<const double> strike;
  std::span<const double> expiry;
  std::span<const double> rate;
  std::span<const double> dividend;
  std::span<const double> sigma;
};

/// out[i] = bs_price(contract i, sigma[i]).
/// Precondition: every span has out.size() elements, every contract is_valid and sigma >= 0.
/// The output must not overlap the inputs.
void bs_price_batch(const ContractBatch& in, std::span<double> out) noexcept;

}  // namespace optio
