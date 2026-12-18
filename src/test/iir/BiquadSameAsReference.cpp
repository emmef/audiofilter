//
// Created by michel on 12/18/26.
//
#include <atomic>
#include <array>
#include <audiofilter/iir/Coefficients.h>
#include <biquad/biquad.h>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstdio>
#include <random>

typedef audiofilter::iir::Coefficients<bq_t, 2> coefficients;
typedef audiofilter::iir::History<bq_t, 2> history;
typedef biquad filter;
static constexpr bq_t ONE = 1.0;

typedef bq_t (*filter_single_t)(const coefficients &c, history &h,
                                const bq_t &in);

static bq_t coefficients_filter_single(const coefficients &c, history &h,
                                        const bq_t &in) {
  return c.filter_single(h, in);
}

static bq_t coefficients_biquad_single_set(const coefficients &c, history &h,
                                       const bq_t &in) {
  bq_t y = 0;
  c.biquad_single_set(h, in, y);
  return y;
}

static bq_t coefficients_biquad_single(const coefficients &c, history &h,
                                           const bq_t &in) {
  return c.biquad_single(h, in);
}

static constexpr double EPSILON = 1e-6;
static constexpr size_t INPUT_SIZE = 192000;

static const std::array<bq_t, INPUT_SIZE> &getRandomInput() {
  static std::atomic_flag flag = ATOMIC_FLAG_INIT;
  static std::array<bq_t, INPUT_SIZE> input;
  static std::minstd_rand0 generator;
  constexpr bq_t factor = 2.0f / static_cast<bq_t>(RAND_MAX);

  if (!flag.test_and_set()) {
    for (auto &x : input) {
      x = factor * static_cast<bq_t>(generator()) - ONE;
    }
  }

  return input;
}

static const std::array<bq_t, INPUT_SIZE> &getPulseInput() {
  static std::atomic_flag flag = ATOMIC_FLAG_INIT;
  static std::array<bq_t, INPUT_SIZE> input;

  if (!flag.test_and_set()) {
    input.fill(0);
    input[0] = 1;
  }

  return input;
}


static void copyCoefficients(const filter &source, coefficients &coefficients) {
  coefficients.setX(0, source.b0);
  coefficients.setX(1, source.b1);
  coefficients.setX(2, source.b2);
  coefficients.setY(1, source.a1);
  coefficients.setY(2, source.a2);
}

static filter generateRandomFilter() {
  constexpr bq_t factor = 2.0 / RAND_MAX;
  static filter source;
  static std::atomic_flag flag = ATOMIC_FLAG_INIT;

  if (!flag.test_and_set()) {
    static std::minstd_rand0 generator;
    std::array<bq_t, 5> generated = {0};
    generated.fill(0);
    size_t i = 0;
    do {
      auto t = factor * static_cast<bq_t>(generator()) - ONE;
      if (std::fabs(t) >= 0.1 &&
          std::ranges::find(generated, t) == generated.end()) {
        generated[i] = t;
        i++;
          };
    } while (i < generated.size());

    bq_t absSum = 0.0;
    for (auto x : generated) {
      absSum += std::fabs(x);
    }
    absSum = ONE / absSum;

    source.a1 = absSum * generated[0];
    source.a2 = absSum * generated[1];
    source.b0 = absSum * generated[2];
    source.b1 = absSum * generated[3];
    source.b2 = absSum * generated[4];
    source.x1 = 0;
    source.x2 = 0;
    source.y1 = 0;
    source.y2 = 0;
  }

  return source;
}

static bool matchNumber(bq_t expected, bq_t actual, bq_t epsilon) {
  if (expected == actual) {
    return true;
  }
  const bq_t delta = std::fabs(expected - actual);
  return delta <= epsilon;
}

static ptrdiff_t
getFirstDifferentSamplePosition(filter &reference,
                                const std::array<bq_t, INPUT_SIZE> &input,
                                filter_single_t implementation) {
  coefficients c;
  copyCoefficients(reference, c);
  history h;
  std::array<bq_t, INPUT_SIZE> expected_output = {0};
  std::array<bq_t, INPUT_SIZE> actual_output = {0};
  for (size_t i = 0; i < INPUT_SIZE; i++) {
    const auto &x = input[i];
    const bq_t expected = biquad_run(&reference, x);
    const bq_t actual = implementation(c, h, x);
    expected_output[i] = expected;
    actual_output[i] = actual;
    if (!matchNumber(expected, actual, EPSILON)) {
      printf("Reference and actual calculations not the same: %zu  % 1.8e  % "
             "1.8e  (%1.8e)\n",
             i, expected_output[i], actual_output[i],
             expected_output[i] - actual_output[i]);
      return &x - input.begin();
    }
  }
  return -1;
}

static ptrdiff_t
getFirstDifferentSamplePositionForNoise(filter &reference,
                                        filter_single_t implementation) {
  return getFirstDifferentSamplePosition(reference, getRandomInput(),
                                         implementation);
}

static ptrdiff_t
getFirstDifferentSamplePositionImpulse(filter &reference,
                                       filter_single_t implementation) {
  return getFirstDifferentSamplePosition(reference, getPulseInput(), implementation);
}

TEST_CASE("Biquad ↔ Coefficients (filter_single): noise", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionForNoise(filter, coefficients_filter_single) == -1);
}

TEST_CASE("Biquad ↔ Coefficients (filter_single): impulse", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse(filter, coefficients_filter_single) == -1);
}

TEST_CASE("Biquad ↔ Coefficients (biquad_single_set): noise", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionForNoise(filter, coefficients_biquad_single_set) == -1);
}

TEST_CASE("Biquad ↔ Coefficients (biquad_single_set): impulse", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse(filter, coefficients_biquad_single_set) == -1);
}

TEST_CASE("Biquad ↔ Coefficients (biquad_single): noise", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionForNoise(filter, coefficients_biquad_single) == -1);
}

TEST_CASE("Biquad ↔ Coefficients (biquad_single): impulse", "[iir]") {
  auto filter = generateRandomFilter();

  REQUIRE(getFirstDifferentSamplePositionImpulse(filter, coefficients_biquad_single) == -1);
}
