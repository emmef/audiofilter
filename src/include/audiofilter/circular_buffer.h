#ifndef AUDIOFILTER_CIRCULAR_BUFFER_H
#define AUDIOFILTER_CIRCULAR_BUFFER_H
/**
 *
 * audiofilter/circular_buffer.h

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

#include <algorithm>
#include <limits>
#include <vector>
#include <audiofilter/circular.h>

namespace audiofilter {

template <typename Sample> struct circular_delay {
  static constexpr size_t max_size = std::numeric_limits<size_t>::max() / 2;
  circular_mask<> mask_;

  circular_delay() noexcept : read_(0), write_(0) {}

  explicit circular_delay(const size_t elements)
      : mask_(elements), samples_(mask_.elements()),
        read_(0), write_(std::min(elements, mask_.mask())) {}

  circular_delay(circular_delay &&source) = default;

  [[nodiscard]] size_t delay() const noexcept {
    return mask_.difference_for_set_then_get(read_, write_);
  }

  [[nodiscard]] size_t get_max_delay_without_resize() const noexcept {
    const auto max_size = std::bit_floor(samples_.size());
    return max_size > 0 ? max_size - 1 : 0;
  }

  bool set_delay_no_resize(const size_t new_delay) noexcept {
    if (new_delay > get_max_delay_without_resize()) {
      return false;
    }
    // Use a smaller mask if possible, to reduce accessed address space.
    mask_.set_elements(new_delay + 1);
    read_ = 0;
    write_ = new_delay;
    return true;
  }

  void set_delay(const size_t new_delay) {
    if (new_delay == 0) {
      return;
    }
    const auto new_mask = circular_get_mask(new_delay + 1);
    if (new_mask < new_delay) {
      return;
    }
    const auto new_elements = new_mask + 1;

    if (samples_.capacity() <= new_elements) {
      samples_.resize(new_elements);
    }
    mask_.set_elements(new_elements);
    read_ = 0;
    write_ = new_delay;
  }

  [[nodiscard]] const Sample &peek() const noexcept { return samples_[read_]; }

  Sample &poke() { return samples_[write_]; }

  void next() noexcept {
    mask_.set_next(read_);
    mask_.set_next(write_);
  }

private:
  std::vector<Sample> samples_;
  size_t read_;
  size_t write_;
};

} // namespace audiofilter
#endif // AUDIOFILTER_CIRCULAR_BUFFER_H
