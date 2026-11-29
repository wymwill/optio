#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>

#include "optio/fast_math.hpp"
#include "optio/normal.hpp"

namespace {

double rel_error(double got, double want) { return std::fabs(got - want) / std::fabs(want); }

}  // namespace

TEST_SUITE("fast math") {
  TEST_CASE("exp matches std::exp to a few ulps over its whole range") {
    double worst = 0.0;
    for (double x = -708.0; x <= 709.0; x += 0.0137) {
      worst = std::max(worst, rel_error(optio::fast::exp(x), std::exp(x)));
    }
    MESSAGE("exp worst relative error " << worst);
    CHECK(worst < 1e-15);
    CHECK(optio::fast::exp(0.0) == 1.0);
    CHECK(optio::fast::exp(-1e6) > 0.0);
    CHECK(std::isfinite(optio::fast::exp(1e6)));
  }

  TEST_CASE("log matches std::log to a few ulps from 1e-300 to 1e300") {
    double worst_rel = 0.0;
    double worst_abs = 0.0;
    for (double x = 1e-300; x < 1e300; x *= 1.0371) {
      const double want = std::log(x);
      const double got = optio::fast::log(x);
      worst_abs = std::max(worst_abs, std::fabs(got - want));
      if (std::fabs(want) > 1e-3) worst_rel = std::max(worst_rel, rel_error(got, want));
    }
    // Near x = 1 the log itself is tiny, so measure absolute error there.
    for (double x = 0.5; x < 2.0; x += 1e-4) {
      worst_abs = std::max(worst_abs, std::fabs(optio::fast::log(x) - std::log(x)));
    }
    MESSAGE("log worst relative error " << worst_rel << ", worst absolute error " << worst_abs);
    CHECK(worst_rel < 1e-15);
    CHECK(worst_abs < 1e-15 * 700);
    CHECK(optio::fast::log(1.0) == 0.0);
  }

  TEST_CASE("norm_cdf matches the erfc version") {
    double worst_abs = 0.0;
    double worst_rel_tail = 0.0;
    double worst_rel_body = 0.0;
    for (double x = -40.0; x <= 40.0; x += 0.001) {
      const double want = optio::norm_cdf(x);
      const double got = optio::fast::norm_cdf(x);
      worst_abs = std::max(worst_abs, std::fabs(got - want));
      if (x < 0.0 && want > 1e-290) worst_rel_tail = std::max(worst_rel_tail, rel_error(got, want));
      if (x < 0.0 && x > -4.0) worst_rel_body = std::max(worst_rel_body, rel_error(got, want));
    }
    MESSAGE("norm_cdf worst absolute error " << worst_abs << ", relative error " << worst_rel_body
                                             << " for x in (-4, 0), " << worst_rel_tail
                                             << " in the far tail");
    // Hart's approximation is built for absolute accuracy. Far in the left tail, where N(x) is
    // below 1e-4, its relative error grows to about 1e-8. That is far below any price tick,
    // which is why the batch pricer may use it and the scalar pricer does not.
    CHECK(worst_abs < 1e-15);
    CHECK(worst_rel_body < 1e-12);
    CHECK(worst_rel_tail < 2e-8);
    CHECK(optio::fast::norm_cdf(0.0) == doctest::Approx(0.5).epsilon(1e-15));
  }
}
