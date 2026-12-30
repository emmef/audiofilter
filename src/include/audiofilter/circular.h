#ifndef AUDIOFILTER_CIRCULAR_H
#define AUDIOFILTER_CIRCULAR_H
/**
 *
 * audiofilter/circular.h

 * This file is part of AudioFilter (https://github.com/emmef/audiofilter).
 *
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

#include <bit>
#include <iterator>
#include <limits>
#include <type_traits>

namespace audiofilter {

template <typename Size>
concept circular_size_type =
    std::is_integral_v<Size> && std::is_arithmetic_v<Size> &&
    std::is_unsigned_v<Size> && !std::is_same_v<Size, bool>;

template <typename Size = size_t>
  requires(circular_size_type<Size>)
static constexpr Size circular_maximum_elements() noexcept {
  static constexpr auto one = static_cast<Size>(1);
  static constexpr auto two = static_cast<Size>(2);
  return one + std::numeric_limits<Size>::max() / two;
}

/**
 * Returns the capacity needed to construct a mask-wrapped circular buffer
 * containing at least \c count elements.
 *
 * @tparam Size Type that indicates sizes or counts.
 * @param elements The (minimum) number of elements the buffer must be able to
 * contain.
 * @return The capacity that is a power of two, or zero if the capacity would
 * exceed the possible size.
 */
template <typename Size = size_t>
  requires(circular_size_type<Size>)
static constexpr Size circular_get_capacity(const Size elements) noexcept {
  return elements > circular_maximum_elements<Size>() ? 1 : std::bit_ceil(elements);
}

/**
 * Returns the wraparound mask for a circular buffer containing at least \c
 * count elements.
 *
 * @tparam Size Type that indicates sizes or counts.
 * @param elements The (minimum) number of elements the buffer must be able to
 * contain.
 * @return The mask, which is always zero or a power of two minus one.
 */
template <typename Size = size_t>
  requires(circular_size_type<Size>)
static constexpr size_t circular_get_mask(const Size elements) noexcept {
  return elements <= circular_maximum_elements<Size>() ? std::bit_ceil(elements) -  static_cast<Size>(1) : 0;
}

/**
 * Defines a circular space that is wrapped by a mask.
 *
 * The space exposes various useful properties and can perform operations on
 * indices, confined in it.
 *
 * @tparam Size Type that indicates sizes or counts.
 */
template <typename Size = size_t>
  requires(circular_size_type<Size>)
struct circular_mask {
  /**
   * Creates a space that can contain exactly 1 element.
   */
  circular_mask() noexcept : mask_(0) {}

  /**
   * Creates a space that can contain the specified number of elements.
   * @param elements The number of elements that should (at least) be contained.
   */
  explicit circular_mask(const Size elements) noexcept
      : mask_(circular_get_mask(elements)) {}

  /**
   * Sets the space to contain at least the specified number of elements.
   *
   * @param elements The number of elements that should (at least) be contained.
   * @return
   */
  Size set_elements(const Size elements) noexcept {
    mask_ = circular_get_mask(elements);
    return mask_;
  }

  [[nodiscard]] Size mask() const noexcept { return mask_; }
  [[nodiscard]] Size elements() const noexcept { return mask_ + 1; }

  /**
   * Calculates the next value for the provided \c index inside the space.
   *
   * @param index The current index.
   * @return the next value for the provided \c index inside the space.
   */
  [[nodiscard]] Size get_next(const Size index) const noexcept {
    return index + 1 & mask_;
  }

  /**
   * Sets the next value for the provided \c index inside the space.
   *
   * @param index The index.
   */
  void set_next(Size &index) const noexcept { ++index &= mask_; }

  /**
   * Sets the next values for the provided \c indices inside the space.
   *
   * @param first The starting iterator.
   * @param last The last iterator, exclusive.
   */
  template <std::forward_iterator Iterator>
    requires(std::same_as<std::iter_value_t<Iterator>, Size>)
  void set_next(Iterator first, Iterator last) const noexcept {
    for (auto it = first; it < last; ++it) {
      set_next(*it);
    }
  }

  /**
   * Calculates the number of samples between writing and reading, when values
   * are fist got from the read_index and then written to the write index.
   *
   * @param read_index The index to read from.
   * @param write_index The index to write to.
   * @return The number of samples, which is always between 1 and \c elements().
   */
  [[nodiscard]] Size
  difference_for_get_then_set(const Size read_index,
                              const Size write_index) const noexcept {
    return write_index > read_index ? write_index - read_index
                                    : write_index + mask_ - read_index + 1;
  }

  /**
   * Calculates the number of samples between writing and reading, when values
   * are first written and then read.
   *
   * @param read_index The index to read from.
   * @param write_index The index to write to.
   * @return The number of samples, which is between 0 and \c elements() minus
   * one.
   */
  [[nodiscard]] Size
  difference_for_set_then_get(const Size read_index,
                              const Size write_index) const noexcept {
    return write_index >= read_index ? write_index - read_index
                                     : write_index + mask_ - read_index + 1;
  }

  /**
   * Returns the read index to represent the number of samples between the write
   * index.
   *
   * Note that zero and mask + 1 are treated equally.
   * @param write The write index.
   * @param difference The number of samples between writing and reading.
   * @return The appropriate read index.
   */
  [[nodiscard]] Size
  get_read_for_difference(const Size &write,
                          const Size difference) const noexcept {
    const auto used_difference = difference & mask_;
    return write >= used_difference ? write - used_difference
                                    : write + (mask_ - difference + 1);
  }

  /**
   * Sets the read index to represent the number of samples between the write
   * index.
   *
   * Note that zero and mask + 1 are treated equally.
   * @param read The read index to be updated.
   * @param write The write index.
   * @param difference The number of samples between writing and reading.
   */
  void set_read_for_difference(Size &read, const Size &write,
                               const Size difference) const noexcept {
    read = get_read_for_difference(write, difference);
  }

private:
  Size mask_;
};

} // namespace audiofilter
#endif // AUDIOFILTER_CIRCULAR_H
