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

namespace audiofilter {
template <typename Sample>
struct circular_delay {
  static constexpr size_t max_size = std::numeric_limits<size_t>::max() / 2;

  circular_delay(const size_t delay) :
    mask_(calculate_mask(delay)),
    samples_(mask_ + 1zu), delay_(clamped_delay(delay, mask_)), read_(0),
    write_(delay_) {
  }

  circular_delay(circular_delay &&source) = default;

  [[nodiscard]] size_t delay() const noexcept {
    const auto wr = write_ > read_ ? write_ : write_ + mask_ + 1zu;
    return wr - read_;
  }

  [[nodiscard]] size_t get_max_delay_without_resize() const noexcept {
    const auto max_size = std::bit_floor(samples_.size());
    return max_size > 0 ? max_size - 1 : 0;
  }

  bool set_delay_no_resize(const size_t new_delay) noexcept {
    if (new_delay == 0) {
      return false;
    }
    if (const auto current_delay = delay(); new_delay == current_delay) {
      return true;
    }
    if (new_delay > get_max_delay_without_resize()) {
      return false;
    }
    write_ = (read_ + new_delay) & mask_;
    return true;
  }

  void set_delay(const size_t new_delay) {
    if (new_delay == 0) {
      return;
    }
    if (const auto current_delay = delay(); new_delay == current_delay) {
      return;
    }
    if (new_delay > get_max_delay_without_resize()) {
      const auto new_mask = calculate_mask(new_delay);
      samples_.resize(new_mask + 1zu, static_cast<Sample>(0));
      mask_ = new_mask;
    }
    write_ = (read_ + new_delay) & mask_;
  }

  const Sample &peek() const noexcept {
    return samples_[read_];
  }

  Sample &poke() {
    return samples_[write_];
  }

  void next() noexcept {
    read_ = (read_ + 1) & mask_;
    write_ = (write_ + 1) & mask_;
  }

private:
  size_t mask_;
  std::vector<Sample> samples_;
  size_t delay_;
  size_t read_;
  size_t write_;

  static size_t calculate_mask_from(const size_t size,
                                    const size_t delay) noexcept {
    const auto proposed_delay = std::clamp(size, 2zu, max_size - 1zu);
    const auto proposed_size = std::clamp(delay, 2zu, max_size);

    return std::max(proposed_delay, proposed_size) - 1;
  }

  static size_t calculate_mask(const size_t count) noexcept {
    return std::bit_ceil(std::clamp(count, 2zu, max_size)) - 1zu;
  }

  static size_t clamped_delay(const size_t delay, const size_t mask) noexcept {
    return std::clamp(delay, 1zu, mask);
  }
};

} // namespace audiofilter
#endif //AUDIOFILTER_CIRCULAR_BUFFER_H
