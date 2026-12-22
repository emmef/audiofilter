#ifndef AUDIOFILTER_UTIL_M_ARRAYS_H
#define AUDIOFILTER_UTIL_M_ARRAYS_H
/*
 * audiofilter/util/arrays.h
 *
 * This file is part of AudioFilter (https://github.com/emmef/audiofilter).
 * Copyright (C) 2026 Michel Fleur <audiofilter@emmef.org>
 *
 * AudioFilter is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as
 * published by the Free Software Foundation, either version 3 of
 * the License, or (at your option) any later version.
 *
 * AudioFilter is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with AudioFilter. If not, see <https://www.gnu.org/licenses/>.
 */

#include <array>
#include <iostream>
#include <ostream>

#undef AUDIOFILTER_ARRAYS_FORCE_CHECK_ABORT_SET
#if defined(AUDIOFILTER_ARRAYS_FORCE_CHECK_ABORT) &&                           \
    (AUDIOFILTER_ARRAYS_FORCE_CHECK_ABORT == 1)
#define AUDIOFILTER_ARRAYS_FORCE_CHECK_ABORT_SET 1
#endif

#ifdef AUDIOFILTER_ARRAYS_FORCE_CHECK_ABORT_SET
#include <cstdlib>
#include <iostream>
#endif

#include <stdexcept>
#include <type_traits>

namespace audiofilter::util {

#ifdef AUDIOFILTER_ARRAYS_FORCE_CHECK_ABORT_SET
static constexpr bool force_check_abort = true;
#else
static constexpr bool force_check_abort = false;
#endif

enum class range_check { UNCHECKED, IGNORED, THROW };
typedef const char *(*range_check_name)();

template <typename size>
static constexpr bool is_index =
    std::is_integral_v<size> && std::is_arithmetic_v<size>;

template <typename size, size count, bool one_based>
  requires(is_index<size>)
static constexpr bool is_valid_index(const size index) noexcept {
  if constexpr (one_based) {
    return index > 0 && index <= count;
  } else {
    return index < count;
  }
}

template <typename size, bool one_based>
  requires(is_index<size>)
static constexpr size actual_index(const size index) noexcept {
  if constexpr (one_based) {
    return index - 1;
  }
  return index;
}

template <typename size, size count, bool one_based, range_check_name category,
          const char *action>
  requires(is_index<size>)
static std::string create_range_check_failure_message(const size index) {
  std::string message;
  message.append(action).append(" ");
  if constexpr (category != nullptr) {
    message.append(category());
  } else {
    message.append("array");
  }
  message.append("[").append(std::to_string(count));
  if constexpr (one_based) {
    message.append(";1-based");
  }
  message.append("]: invalid index ").append(std::to_string(index)).append(".");
  return message;
}

template <typename value, typename size, size count, bool one_based,
          range_check acc, range_check_name category = nullptr>
  requires(is_index<size>)
static const value &get_at(const value *array,
                           const size index) noexcept(acc !=
                                                      range_check::THROW) {
  static const value ZERO = {0};
  static constexpr auto READ = "read from";

  if constexpr (force_check_abort) {
    if (is_valid_index<size, count, one_based>(index)) {
      return array[actual_index<size, one_based>(index)];
    }
    std::cerr << create_range_check_failure_message<size, count, one_based,
                                                    category, READ>(index)
              << std::endl;
    abort();
  } else {
    if constexpr (acc == range_check::UNCHECKED) {
      return array[actual_index<size, one_based>(index)];
    } else {
      if (is_valid_index<size, count, one_based>(index)) {
        return array[actual_index<size, one_based>(index)];
      }
      if constexpr (acc != range_check::THROW) {
        return ZERO;
      } else {
        throw std::range_error(
            create_range_check_failure_message<size, count, one_based, category,
                                               READ>(index));
      }
    }
  }
}

template <typename value, typename size, size count, bool one_based,
          range_check acc, range_check_name category = nullptr>
  requires(is_index<size>)
static void set_at(value *array, const size index,
                   const value &new_value) noexcept(acc != range_check::THROW) {
  static constexpr auto WRITE = "writing to";

  if constexpr (force_check_abort) {
    if (is_valid_index<size, count, one_based>(index)) {
      array[actual_index<size, one_based>(index)] = new_value;
    } else {
      std::cerr << create_range_check_failure_message<size, count, one_based,
                                                      category, WRITE>(index)
                << std::endl;
      abort();
    }
  } else {
    if constexpr (acc == range_check::UNCHECKED) {
      array[actual_index<size, one_based>(index)] = new_value;
    } else {
      if (is_valid_index<size, count, one_based>(index)) {
        array[actual_index<size, one_based>(index)] = new_value;
      } else if constexpr (acc == range_check::THROW) {
        throw std::range_error(
            create_range_check_failure_message<size, count, one_based, category,
                                               WRITE>(index));
      }
    }
  }
}

template <typename value, typename size, size count, bool one_based,
          range_check acc, range_check_name category = nullptr>
  requires(is_index<size>)
static const value &get_at(const std::array<value, count> &array,
                           const size index) noexcept(acc !=
                                                      range_check::THROW) {
  return get_at<value, size, count, one_based, acc, category>(array.begin(),
                                                              index);
}

template <typename value, typename size, size count, bool one_based,
          range_check acc, range_check_name category = nullptr>
  requires(is_index<size>)
static void set_at(std::array<value, count> &array, const size index,
                   const value &new_value) noexcept(acc != range_check::THROW) {
  return set_at<value, size, count, one_based, acc, category>(array.begin(),
                                                              index, new_value);
}

template <typename value, size_t count, bool one_based, range_check check,
          range_check_name category = nullptr>
struct checked_array {
  std::array<value, count> array;

  checked_array() = default;

  explicit checked_array(const value &filled_with) noexcept {
    array.fill(filled_with);
  }

  template <range_check acc, range_check_name cat>
  explicit checked_array(
      const checked_array<value, count, one_based, acc, cat> &source) noexcept
      : array(source.array) {}

  template <range_check acc, range_check_name cat>
  checked_array &operator=(
      const checked_array<value, count, one_based, acc, cat> &source) noexcept {
    array = source.array;
    return *this;
  }

  template <typename T, range_check acc, range_check_name cat>
  explicit checked_array(
      const checked_array<T, count, one_based, acc, cat> &source) noexcept {
    operator=(source);
  }

  template <typename T, range_check acc, range_check_name cat>
  checked_array &operator=(
      const checked_array<T, count, one_based, acc, cat> &source) noexcept {
    auto output = array.begin();
    for (const auto &in : source.array) {
      *output++ = in;
    }
    return *this;
  }

  const value &get(const size_t index) const
      noexcept(check != range_check::THROW) {
    return get_at<value, size_t, count, one_based, check, category>(array,
                                                                    index);
  }

  void set(const size_t index,
           const value &new_value) noexcept(check != range_check::THROW) {
    set_at<value, size_t, count, one_based, check, category>(array, index,
                                                             new_value);
  }

  const value &operator[](const size_t index) const noexcept {
    return array[actual_index<size_t, one_based>(index)];
  }

  value &operator[](const size_t index) noexcept {
    return array[actual_index<size_t, one_based>(index)];
  }
};

} // namespace audiofilter::util

#endif // AUDIOFILTER_UTIL_M_ARRAYS_H
