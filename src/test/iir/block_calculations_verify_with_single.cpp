//
// Created by michel on 12/19/26.
//

/**
 * As we want to compare the calculations of the different implementations,
 * we disable the default behavior that base_coefficient falls back to the
 * BiQuad implementation when the order is two.
 * That way, the generic order-two implementation is also tested
 */
#define IIR_BIQUAD_FALLBACK_DISABLE

#include "IirTestUtils.h"
#include <array>
#include <audiofilter/iir/coefficients.h>
#include <catch2/benchmark/catch_benchmark.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <iostream>

static constexpr double EPSILON = 1e-12;
static constexpr size_t TEST_SAMPLES = 4;

template <typename C, typename S, size_t SAMPLES, size_t ORDER, class impl>
  requires(std::is_base_of_v<
           audiofilter::test::invoke_coefficients<C, S, ORDER>, impl>)
static ptrdiff_t forward_is_same_as_single(const std::array<S, SAMPLES> &samples, const char * samplesDescription) {
  static constexpr S TYPED_EPSILON = static_cast<S>(EPSILON);

  std::array<S, SAMPLES + ORDER> input = {0};
  std::array<S, SAMPLES + ORDER> block_output = {0};
  std::array<S, SAMPLES + ORDER> single_output = {0};
  input.fill(0);
  block_output.fill(0);
  single_output.fill(0);
  audiofilter::iir::history<S,ORDER> history;
  impl implementation;
  implementation.coefficients() = audiofilter::test::get_random_coefficients<C, ORDER>();

  std::copy(samples.begin(), samples.end(), input.begin() + ORDER);
  implementation.forward(SAMPLES, input.begin(), block_output.begin());

  size_t o = ORDER;
  for (const auto &x : samples) {
    single_output[o++] = implementation.single(history, x);
  }
  S max_delta = 0;
  for (int i = ORDER; i < SAMPLES + ORDER; ++i) {
    if (!audiofilter::test::are_within_epsilon(block_output.at(i), single_output.at(i), TYPED_EPSILON, max_delta)) {
      return i - ORDER;
    }
  }
  std::cout << "Max delta (forward same as single; order=" << ORDER << "; samples=" << SAMPLES << " of " << samplesDescription << ") for " << implementation.name() << " " << max_delta  << std::endl;

  return -1;
}

template <typename C, typename S, size_t SAMPLES, size_t ORDER, class impl>
  requires(std::is_base_of_v<
           audiofilter::test::invoke_coefficients<C, S, ORDER>, impl>)
static ptrdiff_t forward_is_same_as_single_noise() {
  return forward_is_same_as_single<C, S, SAMPLES, ORDER, impl>(audiofilter::test::get_random_input<S, SAMPLES>(), "noise");
}

template <typename C, typename S, size_t SAMPLES, size_t ORDER, class impl>
  requires(std::is_base_of_v<
           audiofilter::test::invoke_coefficients<C, S, ORDER>, impl>)
static ptrdiff_t forward_is_same_as_single_impulse() {
  return forward_is_same_as_single<C, S, SAMPLES, ORDER, impl>(audiofilter::test::get_impulse_input<S, SAMPLES>(), "impulse");
}


TEST_CASE("coefficients.forward() yields same as pers-sample coefficients.filter(): noise", "[iir]") {
  REQUIRE(forward_is_same_as_single_noise<double, double, TEST_SAMPLES, 1, audiofilter::test::invoke_coefficients<double, double, 1>>() == -1);
  REQUIRE(forward_is_same_as_single_noise<double, double, TEST_SAMPLES, 2, audiofilter::test::invoke_coefficients<double, double, 2>>() == -1);
  REQUIRE(forward_is_same_as_single_noise<double, double, TEST_SAMPLES, 3, audiofilter::test::invoke_coefficients<double, double, 3>>() == -1);
  REQUIRE(forward_is_same_as_single_noise<double, double, TEST_SAMPLES, 4, audiofilter::test::invoke_coefficients<double, double, 4>>() == -1);
  REQUIRE(forward_is_same_as_single_noise<double, double, TEST_SAMPLES, 5, audiofilter::test::invoke_coefficients<double, double, 5>>() == -1);
  REQUIRE(forward_is_same_as_single_noise<double, double, TEST_SAMPLES, 6, audiofilter::test::invoke_coefficients<double, double, 6>>() == -1);
  REQUIRE(forward_is_same_as_single_noise<double, double, TEST_SAMPLES, 7, audiofilter::test::invoke_coefficients<double, double, 7>>() == -1);
  REQUIRE(forward_is_same_as_single_noise<double, double, TEST_SAMPLES, 8, audiofilter::test::invoke_coefficients<double, double, 8>>() == -1);
}

TEST_CASE("coefficients.forward() yields same as pers-sample coefficients.filter(): impulse", "[iir]") {
  REQUIRE(forward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 1, audiofilter::test::invoke_coefficients<double, double, 1>>() == -1);
  REQUIRE(forward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 2, audiofilter::test::invoke_coefficients<double, double, 2>>() == -1);
  REQUIRE(forward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 3, audiofilter::test::invoke_coefficients<double, double, 3>>() == -1);
  REQUIRE(forward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 4, audiofilter::test::invoke_coefficients<double, double, 4>>() == -1);
  REQUIRE(forward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 5, audiofilter::test::invoke_coefficients<double, double, 5>>() == -1);
  REQUIRE(forward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 6, audiofilter::test::invoke_coefficients<double, double, 6>>() == -1);
  REQUIRE(forward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 7, audiofilter::test::invoke_coefficients<double, double, 7>>() == -1);
  REQUIRE(forward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 8, audiofilter::test::invoke_coefficients<double, double, 8>>() == -1);
}

TEST_CASE("coefficients.forward_biquad() yields same as pers-sample coefficients.biquad(): noise", "[iir]") {
  REQUIRE(forward_is_same_as_single_noise<double, double, TEST_SAMPLES, 2, audiofilter::test::invoke_coefficients_biquad<double, double>>() == -1);
}

TEST_CASE("coefficients.forward_biquad() yields same as pers-sample coefficients.biquad(): impulse", "[iir]") {
  REQUIRE(forward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 2, audiofilter::test::invoke_coefficients_biquad<double, double>>() == -1);
}


template <typename C, typename S, size_t SAMPLES, size_t ORDER, class impl>
  requires(std::is_base_of_v<
           audiofilter::test::invoke_coefficients<C, S, ORDER>, impl>)
static ptrdiff_t backward_is_same_as_single(const std::array<S, SAMPLES> &samples, const char * samplesDescription) {
  static constexpr S TYPED_EPSILON = static_cast<S>(EPSILON);

  std::array<S, SAMPLES + ORDER> input = {0};
  std::array<S, SAMPLES + ORDER> block_output = {0};
  std::array<S, SAMPLES + ORDER> single_output = {0};
  input.fill(0);
  block_output.fill(0);
  single_output.fill(0);
  audiofilter::iir::history<S,ORDER> history;
  impl implementation;
  implementation.coefficients() = audiofilter::test::get_random_coefficients<C, ORDER>();
  std::copy(samples.begin(), samples.end(), input.begin() + ORDER);
  std::reverse(input.begin(), input.end());

  implementation.backward(SAMPLES, input.begin(), block_output.begin());

  for (size_t i = 0, j = SAMPLES - 1; i < SAMPLES; ++i, --j) {
    single_output[j] = implementation.single(history, input[j]);
  }
  S max_delta = 0;
  for (int i = ORDER; i < SAMPLES + ORDER; ++i) {
    if (!audiofilter::test::are_within_epsilon(block_output.at(i), single_output.at(i), TYPED_EPSILON, max_delta)) {
      return i - ORDER;
    }
  }
  std::cout << "Max delta (backward same as single; order=" << ORDER << "; samples=" << SAMPLES << " of " << samplesDescription << ") for " << implementation.name() << " " << max_delta  << std::endl;

  return -1;
}

template <typename C, typename S, size_t SAMPLES, size_t ORDER, class impl>
  requires(std::is_base_of_v<
           audiofilter::test::invoke_coefficients<C, S, ORDER>, impl>)
static ptrdiff_t backward_is_same_as_single_noise() {
  return backward_is_same_as_single<C, S, SAMPLES, ORDER, impl>(audiofilter::test::get_random_input<S, SAMPLES>(), "noise");
}

template <typename C, typename S, size_t SAMPLES, size_t ORDER, class impl>
  requires(std::is_base_of_v<
           audiofilter::test::invoke_coefficients<C, S, ORDER>, impl>)
static ptrdiff_t backward_is_same_as_single_impulse() {
  return backward_is_same_as_single<C, S, SAMPLES, ORDER, impl>(audiofilter::test::get_impulse_input<S, SAMPLES>(), "impulse");
}


TEST_CASE("coefficients.backward() yields same as pers-sample coefficients.filter(): noise", "[iir]") {
  REQUIRE(backward_is_same_as_single_noise<double, double, TEST_SAMPLES, 1, audiofilter::test::invoke_coefficients<double, double, 1>>() == -1);
  REQUIRE(backward_is_same_as_single_noise<double, double, TEST_SAMPLES, 2, audiofilter::test::invoke_coefficients<double, double, 2>>() == -1);
  REQUIRE(backward_is_same_as_single_noise<double, double, TEST_SAMPLES, 3, audiofilter::test::invoke_coefficients<double, double, 3>>() == -1);
  REQUIRE(backward_is_same_as_single_noise<double, double, TEST_SAMPLES, 4, audiofilter::test::invoke_coefficients<double, double, 4>>() == -1);
  REQUIRE(backward_is_same_as_single_noise<double, double, TEST_SAMPLES, 5, audiofilter::test::invoke_coefficients<double, double, 5>>() == -1);
  REQUIRE(backward_is_same_as_single_noise<double, double, TEST_SAMPLES, 6, audiofilter::test::invoke_coefficients<double, double, 6>>() == -1);
  REQUIRE(backward_is_same_as_single_noise<double, double, TEST_SAMPLES, 7, audiofilter::test::invoke_coefficients<double, double, 7>>() == -1);
  REQUIRE(backward_is_same_as_single_noise<double, double, TEST_SAMPLES, 8, audiofilter::test::invoke_coefficients<double, double, 8>>() == -1);
}

TEST_CASE("coefficients.backward() yields same as pers-sample coefficients.filter(): impulse", "[iir]") {
  REQUIRE(backward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 1, audiofilter::test::invoke_coefficients<double, double, 1>>() == -1);
  REQUIRE(backward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 2, audiofilter::test::invoke_coefficients<double, double, 2>>() == -1);
  REQUIRE(backward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 3, audiofilter::test::invoke_coefficients<double, double, 3>>() == -1);
  REQUIRE(backward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 4, audiofilter::test::invoke_coefficients<double, double, 4>>() == -1);
  REQUIRE(backward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 5, audiofilter::test::invoke_coefficients<double, double, 5>>() == -1);
  REQUIRE(backward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 6, audiofilter::test::invoke_coefficients<double, double, 6>>() == -1);
  REQUIRE(backward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 7, audiofilter::test::invoke_coefficients<double, double, 7>>() == -1);
  REQUIRE(backward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 8, audiofilter::test::invoke_coefficients<double, double, 8>>() == -1);
}

TEST_CASE("coefficients.backward_biquad() yields same as pers-sample coefficients.biquad(): noise", "[iir]") {
  REQUIRE(backward_is_same_as_single_noise<double, double, TEST_SAMPLES, 2, audiofilter::test::invoke_coefficients_biquad<double, double>>() == -1);
}

TEST_CASE("coefficients.backward_biquad() yields same as pers-sample coefficients.biquad(): impulse", "[iir]") {
  REQUIRE(backward_is_same_as_single_impulse<double, double, TEST_SAMPLES, 2, audiofilter::test::invoke_coefficients_biquad<double, double>>() == -1);
}
