#ifndef AUDIOFILTER_DETECTION_H
#define AUDIOFILTER_DETECTION_H
/**
 *
 * audiofilter/detection.h

 * This file is part of AudioFilter demo (https://github.com/emmef/audiofilter).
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

#include <audiofilter/envelopes.h>
#include <audiofilter/weighing.h>

#include <audiofilter/frequency.h>

struct detector_config {
  [[nodiscard]] double hold_seconds() const noexcept { return hold_seconds_; }

  [[nodiscard]] double smooth_seconds() const noexcept {
    return smooth_seconds_;
  }

  [[nodiscard]] double min_detection_level() const noexcept {
    return min_detection_level_;
  }

  [[nodiscard]] double slow_detection_seconds() const noexcept {
    return slow_detection_seconds_;
  }

  [[nodiscard]] double target_level() const noexcept { return target_level_; }

  [[nodiscard]] detector_config with_hold_second(
      const double hold_seconds) const noexcept {
    return {validated_seconds(hold_seconds), smooth_seconds(),
            min_detection_level_,
            slow_detection_seconds_, target_level_};
  }

  [[nodiscard]] detector_config
  with_smooth_second(const double smooth_seconds) const noexcept {
    return {hold_seconds_, validated_seconds(smooth_seconds),
            min_detection_level_,
            slow_detection_seconds_, target_level_};
  }

  [[nodiscard]] detector_config with_min_detection(
      const double min_detection) const noexcept {
    return {hold_seconds_, smooth_seconds_,
            validated_min_detection_level(min_detection),
            slow_detection_seconds_, target_level_};
  }

  [[nodiscard]] detector_config with_slow_detection_seconds(
      const double seconds) const noexcept {
    return {hold_seconds_, smooth_seconds_, min_detection_level_,
            validated_slow_detection(seconds), target_level_};
  }

  [[nodiscard]] detector_config with_target_level(
      const double target_level) const noexcept {
    return {hold_seconds_, smooth_seconds_, min_detection_level_,
            slow_detection_seconds_, validated_target_level(target_level)};
  }

  static constexpr double DEFAULT_HOLD_SECONDS = 0.003;
  static constexpr double DEFAULT_SMOOTH_SECONDS = 0.002;
  static constexpr double MIN_SECONDS = 5e-5;
  static constexpr double MAX_SECONDS = 1.0;

  static constexpr double DEFAULT_MIN_DETECTION = 1e-2;
  static constexpr double MIN_MIN_DETECTION = 1e-5;
  static constexpr double MAX_MIN_DETECTION = 1.0;

  static constexpr double DEFAULT_SLOW_DETECTION = 1;
  static constexpr double MIN_SLOW_DETECTION = 0.5;
  static constexpr double MAX_SLOW_DETECTION = 20.0;

  static constexpr double DEFAULT_TARGET_LEVEL = 0.2;
  static constexpr double MIN_TARGET_LEVEL = 0.01;
  static constexpr double MAX_TARGET_LEVEL = 1.0;

  static double validated_seconds(const double seconds) noexcept {
    return std::clamp(seconds, MIN_SECONDS, MAX_SECONDS);
  }

  static double validated_min_detection_level(const double level) {
    return std::clamp(level, MIN_MIN_DETECTION, MAX_SLOW_DETECTION);
  }

  static double validated_slow_detection(const double seconds) {
    return std::clamp(seconds, MIN_SLOW_DETECTION, MAX_MIN_DETECTION);
  }

  static double validated_target_level(const double level) {
    return std::clamp(level, MIN_TARGET_LEVEL, MAX_TARGET_LEVEL);
  }

  detector_config() noexcept : hold_seconds_(DEFAULT_HOLD_SECONDS),
                               smooth_seconds_(DEFAULT_SMOOTH_SECONDS),
                               min_detection_level_(DEFAULT_MIN_DETECTION),
                               slow_detection_seconds_(DEFAULT_SLOW_DETECTION),
                               target_level_(DEFAULT_TARGET_LEVEL) {
  }

  detector_config(const double hold_seconds,
                  const double smooth_seconds,
                  const double min_detection,
                  const double slow_detection_seconds,
                  const double target_level) noexcept :
    hold_seconds_(validated_seconds(hold_seconds)),
    smooth_seconds_(validated_seconds(smooth_seconds)),
    min_detection_level_(validated_min_detection_level(min_detection)),
    slow_detection_seconds_(validated_slow_detection(slow_detection_seconds)),
    target_level_(validated_target_level(target_level)) {
  }

private:
  double hold_seconds_;
  double smooth_seconds_;
  double min_detection_level_;
  double slow_detection_seconds_;
  double target_level_;
};

template <unsigned N, typename Coefficient, typename Sample = Coefficient>
struct detector {
  detector() { set(); }

  explicit detector(const detector_config &conf) : config_(conf) {
    set();
  }

  detector(const detector_config &conf, const double sample_rate) : detector(
      conf) {
    set_sample_rate(sample_rate);
  }

  double sample_rate() const noexcept {
    return sample_rate_;
  }

  double target_level() const noexcept { return config_.target_level(); }

  void apply_config() {
    min_detection_squared_ = config_.min_detection_level() * config_.
                             min_detection_level();
    target_level_squared = config_.target_level() * config_.target_level();
    smoothing_.integrator.set_samples(
        config_.smooth_seconds() * sample_rate_ /
        audiofilter::integrator_h2_samples_correction_factor);
    smoothing_.hold_samples = config_.hold_seconds() * sample_rate_;
    slow_.integrator.set_samples(
        sample_rate_ * config_.slow_detection_seconds() /
        audiofilter::root_integrated_square_release_factor);
    const auto ww = audiofilter::perceptive_rms::spread::get<N>(sample_rate_);
    for (size_t i = 0; i < N; i++) {
      const auto &w = ww[i];
      auto integration_h1_samples =
          w.samples / audiofilter::root_integrated_square_release_factor;
      weighed_envelope_.integrator[i].set_samples_and_scale(
          integration_h1_samples,
          w.weight);
    }
  }

  void set_sample_rate(const double sample_rate) noexcept {
    if (sample_rate == sample_rate_) {
      return;
    }
    sample_rate_ = audiofilter::sample_rate::clamp(sample_rate);

    apply_config();
  }

  void set_sample_rate_and_config(const double sample_rate,
                                  const detector_config &conf) noexcept {
    config_ = conf;
    set_sample_rate(sample_rate);
  }

  void set_config(const detector_config &config) {
    config_ = config;
    apply_config();
  }

  [[nodiscard]] const detector_config &config() const noexcept {
    return config_;
  }

  const audiofilter::root_integrated_multiple_square<N, Coefficient, Sample> &
  weighed_envelope() const noexcept { return weighed_envelope_; }

  const audiofilter::smooth_with_hold<Coefficient, Sample> &
  smoothing() const noexcept { return smoothing_; }

  void set(const Sample value = static_cast<Sample>(0)) noexcept {
    smoothing_.integrator.set(value);
    const auto square = value * value;
    slow_.integrator.set(square);
    for (auto &ww : weighed_envelope_.integrator) {
      ww.history_ = square;
    }
  }

  Sample detect_from_squared(const Sample squared) noexcept {
    const auto weighed_squared = weighed_envelope_.
        squared_envelope_squared(squared);
    const auto slow_squared = slow_.squared_envelope_squared(squared);
    const auto limited_root = sqrt(
        std::max(weighed_squared,
                 std::max(slow_squared, min_detection_squared_)));
    const auto smoothed = smoothing_.envelope(limited_root);

    return smoothed;
  }

  Sample amplification_for_level(const Sample squared) noexcept {
    const auto weighed_squared = weighed_envelope_.
        squared_envelope_squared(squared);
    const auto slow_squared = slow_.squared_envelope_squared(squared);

    const auto limited_root = std::max(weighed_squared,
                                       std::max(
                                           slow_squared,
                                           min_detection_squared_));
    const auto factor = limited_root / target_level_squared;
    const auto amp = static_cast<Coefficient>(pow(factor, -0.5));
    const auto smoothed = smoothing_.envelope(amp);

    return smoothed;
  }

  Sample detect(const Sample sample) noexcept {
    return detect_from_squared(sample * sample);
  }

private:
  audiofilter::root_integrated_multiple_square<N, Coefficient, Sample>
  weighed_envelope_;
  audiofilter::smooth_with_hold<Coefficient, Sample> smoothing_;
  audiofilter::root_integrated_square<Sample> slow_;
  detector_config config_;
  double sample_rate_ = 0;
  Sample min_detection_squared_ =
      detector_config::DEFAULT_MIN_DETECTION *
      detector_config::DEFAULT_MIN_DETECTION;
  Sample target_level_squared =
      detector_config::DEFAULT_TARGET_LEVEL *
      detector_config::DEFAULT_TARGET_LEVEL;
};


#endif //AUDIOFILTER_DETECTION_H
