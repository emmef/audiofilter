//
// Created by michel on 12/29/26.
//
#include <audiofilter/average.h>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cstddef>

TEST_CASE("Valid average sum types test", "[average]") {
  REQUIRE(!audiofilter::average_sum_type<bool>);
  REQUIRE(!audiofilter::average_sum_type<float>);
  REQUIRE(!audiofilter::average_sum_type<double>);
  REQUIRE(!audiofilter::average_sum_type<long double>);
  REQUIRE(audiofilter::average_sum_type<int8_t>);
  REQUIRE(audiofilter::average_sum_type<u_int8_t>);
  REQUIRE(audiofilter::average_sum_type<int16_t>);
  REQUIRE(audiofilter::average_sum_type<u_int16_t>);
  REQUIRE(audiofilter::average_sum_type<int32_t>);
  REQUIRE(audiofilter::average_sum_type<u_int32_t>);
  REQUIRE(audiofilter::average_sum_type<int64_t>);
  REQUIRE(audiofilter::average_sum_type<u_int64_t>);
}

namespace {
template <typename Sum>
  requires(audiofilter::average_sum_type<Sum>)
struct value_scenario {
  Sum count;

  Sum expected() const noexcept {
    return std::numeric_limits<Sum>::max() / (count + 1);
  }
};

} // namespace

TEST_CASE("Average sum values test for u_int64_t", "[average]") {
  auto s = GENERATE(                     //
      value_scenario<u_int64_t>{1},      //
      value_scenario<u_int64_t>{2},      //
      value_scenario<u_int64_t>{4},      //
      value_scenario<u_int64_t>{8},      //
      value_scenario<u_int64_t>{8423742} //
  );

  REQUIRE(audiofilter::average_max_sample_value<u_int64_t>(s.count) ==
          s.expected());
}

TEST_CASE("Average sum values test for int64_t", "[average]") {
  auto s = GENERATE(                   //
      value_scenario<int64_t>{1},      //
      value_scenario<int64_t>{2},      //
      value_scenario<int64_t>{4},      //
      value_scenario<int64_t>{8},      //
      value_scenario<int64_t>{8423742} //
  );

  REQUIRE(audiofilter::average_max_sample_value<int64_t>(s.count) ==
          s.expected());
}

TEST_CASE("Average sum values test for u_int32_t", "[average]") {
  auto s = GENERATE(                     //
      value_scenario<u_int32_t>{1},      //
      value_scenario<u_int32_t>{2},      //
      value_scenario<u_int32_t>{4},      //
      value_scenario<u_int32_t>{8},      //
      value_scenario<u_int32_t>{8423742} //
  );

  REQUIRE(audiofilter::average_max_sample_value<u_int32_t>(s.count) ==
          s.expected());
}

TEST_CASE("Average sum values test for int32_t", "[average]") {
  auto s = GENERATE(                   //
      value_scenario<int32_t>{1},      //
      value_scenario<int32_t>{2},      //
      value_scenario<int32_t>{4},      //
      value_scenario<int32_t>{8},      //
      value_scenario<int32_t>{8423742} //
  );

  REQUIRE(audiofilter::average_max_sample_value<int32_t>(s.count) ==
          s.expected());
}

TEST_CASE("Average sum values test for u_int16_t", "[average]") {
  auto s = GENERATE(                   //
      value_scenario<u_int16_t>{1},    //
      value_scenario<u_int16_t>{2},    //
      value_scenario<u_int16_t>{4},    //
      value_scenario<u_int16_t>{8},    //
      value_scenario<u_int16_t>{23742} //
  );

  REQUIRE(audiofilter::average_max_sample_value<u_int16_t>(s.count) ==
          s.expected());
}

TEST_CASE("Average sum values test for int16_t", "[average]") {
  auto s = GENERATE(                 //
      value_scenario<int16_t>{1},    //
      value_scenario<int16_t>{2},    //
      value_scenario<int16_t>{4},    //
      value_scenario<int16_t>{8},    //
      value_scenario<int16_t>{23742} //
  );

  REQUIRE(audiofilter::average_max_sample_value<int16_t>(s.count) ==
          s.expected());
}

namespace {

template <typename Sum>
  requires(audiofilter::average_sum_type<Sum>)
struct factor_scenario {
  Sum count;
  double headroom;

  double expected() const noexcept {
    const auto max_value_sum =
        audiofilter::average_max_sample_value<Sum>(count);
    if (max_value_sum == 0) {
      return 0;
    }
    const auto validated_headroom =
        audiofilter::average_validated_headroom<Sum, double>(headroom);

    auto factor = static_cast<double>(max_value_sum) / validated_headroom;

    return factor >= 1.0 ? factor : 0;
  }
};
} // namespace

TEST_CASE("Average scale factors for u_int64_t", "[average]") {
  auto s = GENERATE(                            //
      factor_scenario<u_int64_t>{8, 1.0},       //
      factor_scenario<u_int64_t>{8, 16.0},      //
      factor_scenario<u_int64_t>{8423742, 2.0}, //
      factor_scenario<u_int64_t>{423742, 7.0},  //
      factor_scenario<u_int64_t>{423742, 1e64}  //
  );
  const auto average_max_sample_value =
      audiofilter::average_max_sample_value<u_int64_t>(s.count);
  const auto actual =
      audiofilter::average_get_scale<u_int64_t>(s.count, s.headroom);
  REQUIRE(actual == s.expected());
}

TEST_CASE("Average scale factors for int64_t", "[average]") {
  auto s = GENERATE(                          //
      factor_scenario<int64_t>{8, 1.0},       //
      factor_scenario<int64_t>{8, 16.0},      //
      factor_scenario<int64_t>{8423742, 2.0}, //
      factor_scenario<int64_t>{423742, 7.0},  //
      factor_scenario<int64_t>{423742, 1e63});
  const auto average_max_sample_value =
      audiofilter::average_max_sample_value<int64_t>(s.count);
  const auto actual =
      audiofilter::average_get_scale<int64_t>(s.count, s.headroom);
  REQUIRE(actual == s.expected());
}

TEST_CASE("Moving average FP init test", "[average]") {
  using Sum = int16_t;
  using average = audiofilter::moving_average_fp<float, Sum>;
  const average ma1;

  REQUIRE(ma1.elements() == average::default_max_elements);
  REQUIRE(ma1.headroom() == 1.0);

  const average ma2(std::numeric_limits<Sum>::max(), 2.0);

  REQUIRE(ma2.elements() == std::numeric_limits<Sum>::max());
  REQUIRE(ma2.headroom() == 1.0);

  const average ma3(19, 0);

  REQUIRE(ma3.elements() == 19);
  REQUIRE(ma3.headroom() == 1.0);
}

TEST_CASE("Moving average step 0-1 test", "[average]") {
  constexpr size_t ELEMENTS = 16;
  using Sum = int32_t;
  using average = audiofilter::moving_average_fp<float, Sum>;

  average ma(ELEMENTS, 1.0);
  REQUIRE(ma.peek_average() == 0);

  for (size_t i = 0; i <= ELEMENTS; i++) {
    const auto avg = ma.get_and_set(1.0);
    const auto expected =
        static_cast<float>(std::min(i + 1, ELEMENTS)) / ELEMENTS;
    CHECK_THAT(avg, Catch::Matchers::WithinRel(expected, 1e-4f));
  }
}

TEST_CASE("Moving average step 1-0 test", "[average]") {
  constexpr size_t ELEMENTS = 16;
  using Sum = int32_t;
  using average = audiofilter::moving_average_fp<float, Sum>;

  average ma(ELEMENTS, 1.0);

  REQUIRE(ma.peek_average() == 0);

  for (size_t i = 0; i <= ELEMENTS; i++) {
    ma.get_and_set(1.0);
  }

  REQUIRE(ma.peek_average() == 1.0);

  for (size_t i = 0; i <= ELEMENTS; i++) {
    const auto avg = ma.get_and_set(0.0);
    const auto cnt = i < ELEMENTS ? ELEMENTS - i - 1 : 0;
    const auto expected = static_cast<float>(cnt) / ELEMENTS;
    CHECK_THAT(avg, Catch::Matchers::WithinRel(expected, 1e-4f));
  }
}

TEST_CASE("Moving average set average to X and then step X to 0 test",
          "[average]") {
  constexpr size_t ELEMENTS = 16;
  constexpr float set_average = 0.75;
  using Sum = int32_t;
  using average = audiofilter::moving_average_fp<float, Sum>;

  average ma(ELEMENTS, 1.0);
  ma.set_average(set_average);

  for (size_t i = 0; i <= ELEMENTS; i++) {
    const auto avg = ma.get_and_set(0.0);
    const auto cnt = i < ELEMENTS ? ELEMENTS - i - 1 : 0;
    const auto expected = set_average * static_cast<float>(cnt) / ELEMENTS;
    CHECK_THAT(avg, Catch::Matchers::WithinRel(expected, 1e-4f));
  }

}
