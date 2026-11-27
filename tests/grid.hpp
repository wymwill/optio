#pragma once
// A grid of contracts covering in/at/out of the money, short and long expiries, with and
// without dividends and negative rates. Shared by the property tests.

#include <vector>

#include "optio/types.hpp"

namespace optio::test {

struct Case {
  Contract contract;
  double sigma;
};

inline std::vector<Case> grid() {
  std::vector<Case> out;
  for (const OptionType type : {OptionType::Call, OptionType::Put}) {
    for (const double strike : {60.0, 90.0, 100.0, 110.0, 150.0}) {
      for (const double expiry : {0.02, 0.25, 1.0, 3.0}) {
        for (const double rate : {-0.01, 0.0, 0.05}) {
          for (const double dividend : {0.0, 0.03}) {
            for (const double sigma : {0.05, 0.2, 0.6, 1.5}) {
              out.push_back({{type, 100.0, strike, expiry, rate, dividend}, sigma});
            }
          }
        }
      }
    }
  }
  return out;
}

}  // namespace optio::test
