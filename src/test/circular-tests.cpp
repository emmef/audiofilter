//
// Created by michel on 12/28/26.
//
#include <audiofilter/circular.h>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

namespace {

constexpr size_t ELEMENTS = 4;

struct scenario_props {
  size_t elements;
  size_t mask;
  size_t max_elements;

  static constexpr size_t max_valid_elements =
      1zu + std::numeric_limits<size_t>::max() / 2;
  static constexpr size_t too_many_elements =
      std::numeric_limits<size_t>::max();
};

struct scenario_diff {
  size_t write;
  size_t difference_get_and_set;
  size_t difference_set_and_get;
};

struct scenario_get_set {
  size_t write;
  std::array<int, ELEMENTS + 2> expected;
};

} // namespace

TEST_CASE("Test circular mask and element functions", "[circular]") {
  auto s = GENERATE(             //
      scenario_props{0, 0, 1},   //
      scenario_props{1, 0, 1},   //
      scenario_props{2, 1, 2},   //
      scenario_props{3, 3, 4},   //
      scenario_props{4, 3, 4},   //
      scenario_props{5, 7, 8},   //
      scenario_props{6, 7, 8},   //
      scenario_props{7, 7, 8},   //
      scenario_props{8, 7, 8},   //
      scenario_props{9, 15, 16}, //
      scenario_props{scenario_props::max_valid_elements,
                     scenario_props::max_valid_elements - 1,
                     scenario_props::max_valid_elements}, //
      scenario_props{scenario_props::too_many_elements, 0, 1});

  REQUIRE(audiofilter::circular_get_mask(s.elements) == s.mask);
  REQUIRE(audiofilter::circular_get_capacity(s.elements) == s.max_elements);
}

TEST_CASE("Test circular_mask properties mask() and elements()", "[circular]") {
  auto s = GENERATE(             //
      scenario_props{0, 0, 1},   //
      scenario_props{1, 0, 1},   //
      scenario_props{2, 1, 2},   //
      scenario_props{3, 3, 4},   //
      scenario_props{4, 3, 4},   //
      scenario_props{5, 7, 8},   //
      scenario_props{6, 7, 8},   //
      scenario_props{7, 7, 8},   //
      scenario_props{8, 7, 8},   //
      scenario_props{9, 15, 16}, //
      scenario_props{scenario_props::max_valid_elements,
                     scenario_props::max_valid_elements - 1,
                     scenario_props::max_valid_elements}, //
      scenario_props{scenario_props::too_many_elements, 0, 1});
  const audiofilter::circular_mask<> mask(s.elements);
  REQUIRE(mask.mask() == s.mask);
  REQUIRE(mask.elements() == s.max_elements);
}

TEST_CASE("Test circular_mask differences and index values while moving next",
          "[circular]") {
  audiofilter::circular_mask<> mask(ELEMENTS);
  auto s = GENERATE(                 //
      scenario_diff{0, ELEMENTS, 0}, //
      scenario_diff{1, 1, 1},        //
      scenario_diff{2, 2, 2},        //
      scenario_diff{3, 3, 3}         //
  );
  size_t read = 0;
  size_t write = s.write;
  for (size_t i = 0; i <= ELEMENTS; i++) {
    REQUIRE(mask.difference_for_set_then_get(read, write) ==
            s.difference_set_and_get);
    REQUIRE(mask.difference_for_get_then_set(read, write) ==
            s.difference_get_and_set);
    REQUIRE(read == (i & mask.mask()));
    auto const next_read = mask.get_next(read);
    mask.set_next(read);
    REQUIRE(read == next_read);
    REQUIRE(read < ELEMENTS);
    mask.set_next(write);
    REQUIRE(write < ELEMENTS);
  }
}

TEST_CASE("Test circular_mask differences and index values from array while "
          "moving next",
          "[circular]") {
  audiofilter::circular_mask<size_t> mask(ELEMENTS);
  std::array<size_t, ELEMENTS> indices{};
  std::array<size_t, ELEMENTS> difference{};
  for (size_t i = 0; i < ELEMENTS; i++) {
    indices[i] = i;
  }
  for (size_t diff_no = 0; diff_no < ELEMENTS; diff_no++) {
    difference[diff_no] =
        mask.difference_for_set_then_get(indices[diff_no], indices[0]);
  }
  for (size_t i = 0; i < ELEMENTS; i++) {
    mask.set_next(indices.begin(), indices.end());
    for (size_t diff_no = 0; diff_no < ELEMENTS; diff_no++) {
      const auto actual =
          mask.difference_for_set_then_get(indices[diff_no], indices[0]);
      const auto expected = difference[diff_no];
      REQUIRE(actual == expected);
    }
  }
}

TEST_CASE("Test circular_mask get and set behavior", "[circular]") {
  auto s = GENERATE(                           //
      scenario_get_set{0, {0, 0, 0, 0, 1, 2}}, //
      scenario_get_set{1, {0, 1, 2, 3, 4, 5}}, //
      scenario_get_set{2, {0, 0, 1, 2, 3, 4}}, //
      scenario_get_set{3, {0, 0, 0, 1, 2, 3}}  //
  );
  audiofilter::circular_mask<> mask(ELEMENTS);
  std::array<int, ELEMENTS + 2> buffer{};
  size_t read = 0;
  size_t write = s.write;
  for (size_t i = 0; i < s.expected.size(); i++) {
    const auto actual = buffer[read];
    const auto expected = s.expected[i];
    buffer[write] = i + 1;
    REQUIRE(actual == expected);
    mask.set_next(read);
    mask.set_next(write);
  }
}

TEST_CASE("Test circular_mask set and get behavior", "[circular]") {
  auto s = GENERATE(                           //
      scenario_get_set{0, {1, 2, 3, 4, 5, 6}}, //
      scenario_get_set{1, {0, 1, 2, 3, 4, 5}}, //
      scenario_get_set{2, {0, 0, 1, 2, 3, 4}}, //
      scenario_get_set{3, {0, 0, 0, 1, 2, 3}}  //
  );
  audiofilter::circular_mask<> mask(ELEMENTS);
  std::array<int, ELEMENTS + 2> buffer{};
  size_t read = 0;
  size_t write = s.write;
  for (size_t i = 0; i < s.expected.size(); i++) {
    buffer[write] = i + 1;
    const auto actual = buffer[read];
    const auto expected = s.expected[i];
    REQUIRE(actual == expected);
    mask.set_next(read);
    mask.set_next(write);
  }
}

TEST_CASE(
    "Test circular_mask set and get read (for write + difference) behavior",
    "[circular]") {
  audiofilter::circular_mask<> mask(ELEMENTS);
  size_t read = 0;

  for (size_t write = 0; write < ELEMENTS; write++) {
    for (size_t difference = 0; difference < ELEMENTS; difference++) {
      const auto read = mask.get_read_for_difference(write, difference);
      const auto actual = mask.difference_for_set_then_get(read, write);

      REQUIRE(actual == difference);
    }
    for (size_t difference = 1; difference <= ELEMENTS; difference++) {
      const auto read = mask.get_read_for_difference(write, difference);
      const auto actual = mask.difference_for_get_then_set(read, write);

      REQUIRE(actual == difference);
    }
    for (size_t difference = 0; difference <= ELEMENTS; difference++) {
      size_t read_write = std::numeric_limits<size_t>::max();
      const auto read_get = mask.get_read_for_difference(write, difference);
      mask.set_read_for_difference(read_write, write, difference);

      REQUIRE(read_get == read_write);
    }
  }
}
