#ifndef AUDIOFILTER_WEIGHING_H
#define AUDIOFILTER_WEIGHING_H
/**
 *
 * audiofilter/weighing.h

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
#include <cmath>
#include <vector>
#ifdef AUDIOFILTER_WEIGH_SPREAD_DEBUG_PRINT
#include <iostream>
#endif

namespace audiofilter {

/**
 * Helper class to pair measurement windows and their relative weights.
 */
struct window_and_weight {
  /**
   * Window size in samples.
   *
   * This is not an integer as some algorithms like integrators can also work
   * with subsample precision.
   */
  double samples;
  double weight;

  static size_t sample_count(const double s) {
    return static_cast<size_t>(std::round(s));
  }

  [[nodiscard]] size_t sample_count() const noexcept {
    return sample_count(samples);
  }

  explicit operator size_t() const noexcept { return sample_count(samples); }
};

/**
 * Describes how loud RMS (root-mean-square) windows are perceived relatively.
 *
 * Also utilizes functions to distribute RMS window sizes and their
 * corresponding weights equally.
 */
struct perceptive_rms {
  /**
   * The smallest RMS (root-mean-square) window in seconds, where full loudness
   * is perceived. Larger windows are perceived as loud.
   */
  static constexpr double full_loudness_window = 0.4; // seconds

  /**
   * Peaks below a millisecond are barely registered in terms of loudness.
   */
  static constexpr double peak = 1e-3; // seconds

  /**
   * Minimum relative size taken into account.
   */
  static constexpr double min_relative = peak / full_loudness_window;

  /**
   * Windows with relative size smaller to the \c full_loudness_window are
   * perceived relatively less loud, approximately according to:
   *
   * weight = pow(relative-size,1/4).
   *
   * \see weight_for_seconds(double)
   * \see weight_for_relative_size(double)
   */
  static constexpr double weight_power = 0.25; // seconds

  /**
   * Returns the relative weight for any windows size relative to
   * full_loudness_window, without any safeguards.
   *
   * @param relative_size The raw, relative window size.
   * @return The relative weight.
   */
  static double unsafe_weight(const double relative_size) {
    return pow(relative_size, weight_power);
  }

  /**
   * Returns the relative weight for the given window size relative to
   * full_loudness_window, clamped between that window and the relative
   * peak.
   *
   * @param relative_size The relative window size.
   * @return The relative weight.
   */
  static double weight_for_relative_size(const double relative_size) {
    const auto rs = std::clamp(relative_size, min_relative, 1.0);
    return unsafe_weight(rs);
  }

  /**
   * Returns the relative weight for the given window seconds, clamped between
   * full_loudness_window and peak.
   * peak.
   *
   * @param seconds The window size in seconds
   * @return The relative weight.
   */
  static double weight_for_seconds(const double seconds) {
    const auto s = std::clamp(std::abs(seconds), peak, full_loudness_window);
    return unsafe_weight(s / full_loudness_window);
  }

  /**
   * Calculates equally spread (logarithmically) window sizes between
   * full_loudness_window and peak and their corresponding weight.
   *
   * The output will be written to an array of at least size 2, or will be
   * returned as such.
   */
  struct spread {
    struct generator {
      generator(const size_t steps, const double rate,
                const double peak = perceptive_rms::peak)
          : rate_(rate), steps_(std::max(1zu, steps)),
            log_perceptive_(std::log(full_loudness_window)),
            log_diff_((log_peak(peak) - log_perceptive_) /
                      step_divider(steps_)) {}

      [[nodiscard]] size_t steps() const noexcept { return steps_; }

      [[nodiscard]] window_and_weight get(const size_t at) const noexcept {
        const auto i = static_cast<double>(at < steps_ ? at : steps_ - 1zu);
        const auto seconds =
            std::exp(log_perceptive_ + log_diff_ * static_cast<double>(i));

        return {.samples = std::max(1.0, std::round(rate_ * seconds)),
                .weight = weight_for_seconds(seconds)};
      }

    private:
      const double rate_;
      const size_t steps_;
      double log_perceptive_;
      double log_diff_;

      static double log_peak(const double peak) noexcept {
        return std::log(std::clamp(peak, 0.1 * perceptive_rms::peak,
                                   perceptive_rms::full_loudness_window));
      }

      static double step_divider(const size_t steps) noexcept {
        return static_cast<double>(std::max(1zu, steps - 1zu));
      }
    };

    /**
     * Writes the calculation results to storage of at least size 1.
     * @param first Start of the storage.
     * @param last End of the storage, exclusive.
     * @param sample_rate The sample rate.
     * @param peak The smallest detection, defaults to peak.
     * @return \c true if the results were written (count >= 1)
     */
    template <std::forward_iterator Iterator>
      requires(std::same_as<std::iter_value_t<Iterator>, window_and_weight>)
    static bool write_to(Iterator first, Iterator last,
                         const double sample_rate, const double peak = perceptive_rms::peak) {
      const auto count = std::distance(first, last);
      if (count < 1) {
        return false;
      }
      const generator gen(count, sample_rate, peak);
      size_t i = 0;
      for (auto it = first; it < last; ++it) {
        *it = gen.get(i++);
      }
      return true;
    }

    template <std::forward_iterator Iterator>
      requires(std::same_as<std::iter_value_t<Iterator>, window_and_weight>)
    static void print_results(const Iterator first, const Iterator last, const double sample_rate) noexcept {
#ifdef AUDIOFILTER_WEIGH_SPREAD_DEBUG_PRINT
      size_t n = 0;

      for (auto it = first; it < last; ++it) {
        const auto result = *it;
        std::cout << "perceptive_rms::spread(rate=" << sample_rate << "):" << std::endl;
        std::cout << "\t[" << (++n) << "]: seconds=" << (result.samples / sample_rate)
                  << ", samples=" << result.sample_count()
                  << ", weight=" << result.weight << std::endl;
      }
#endif
    }

    /**
     * Returns a vector with the calculation results. The count is at least 2.
     * @param count Number of windows to calculate that must be at least 2.
     * @param sample_rate The sample rate.
     * @return a vector with the results.
     */
    static std::vector<window_and_weight> get(const size_t count,
                                              const double sample_rate) {
      if (count < 1) {
        return {};
      }
      std::vector<window_and_weight> result(count);
      write_to(result.begin(), result.end(), sample_rate);
      return result;
    }

    /**
     * Writes the calculation results to an array of at least size 2.
     *
     * @tparam count Number of windows to calculate that must be at least 2.
     * @param result The array that results will be written to.
     * @param sample_rate The sample rate.
     * @return \c true if the results were written (count >= 2)
     */
    template <size_t count>
      requires(count >= 2)
    static void write_to(std::array<window_and_weight, count> &result,
                         const double sample_rate) {
      write_to(result.begin(), result.end(), sample_rate);
    }

    /**
     * Returns an array with the calculation results. The count is at least 2.
     * @tparam count Number of windows to calculate that must be at least 2.
     * @param sample_rate The sample rate.
     * @return a vector with the results.
     */
    template <size_t count>
      requires(count >= 2)
    static std::array<window_and_weight, count> get(const double sample_rate) {
      std::array<window_and_weight, count> result;
      write_to(result, sample_rate);
      return result;
    }

  };
};
} // namespace audiofilter
#endif // AUDIOFILTER_WEIGHING_H
