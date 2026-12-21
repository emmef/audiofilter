#ifndef AUDIOFILTER_IIR_M_COEFFICIENTS_H
#define AUDIOFILTER_IIR_M_COEFFICIENTS_H
/*
 * audiofilter/iir/coefficients.h
 *
 * Added by michel on 2026-12-17.
 * Copyright (C) 2026 Michel Fleur.
 *
 * Part of the AudioFilter library.
 * Source https://github.com/emmef/audiofilter
 * Email audiofilter@emmef.org
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *   http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include <audiofilter/filter.h>
#include <audiofilter/util/arrays.h>
#include <cmath>
#include <tuple>
#include <type_traits>

namespace audiofilter::iir {

/**
 * The maximum order for coefficient sets and filters.
 */
static constexpr size_t MAX_ORDER = 32;

struct frequencies {
  static constexpr double FREQUENCY_MIN = 1e-12;
  static constexpr double FREQUENCY_MAX = 1e12;
  static constexpr double FREQUENCY_MAX_RATIO = 1e5;

  struct unsafe {
    static double angular_frequency(const double relative_frequency) {
      return M_PI * 2.0 * relative_frequency;
    }

    static double clamped_frequency(const double frequency,
                                    const double sample_frequency) noexcept {
      return std::clamp(std::fabs(frequency),
                        sample_frequency / FREQUENCY_MAX_RATIO,
                        sample_frequency / 2.0);
    }
  };

  static double
  clamped_sample_frequency(const double sample_frequency) noexcept {
    return std::clamp(std::fabs(sample_frequency), FREQUENCY_MIN,
                      FREQUENCY_MAX);
  }

  static double clamped_frequency(const double frequency,
                                  const double sample_frequency) noexcept {
    return unsafe::clamped_frequency(
        frequency, clamped_sample_frequency(sample_frequency));
  }

  static double clamped_relative_frequency(const double relative_frequency) {
    return std::clamp(std::fabs(relative_frequency), 1.0 / FREQUENCY_MAX_RATIO,
                      1.0);
  }

  static double relative_frequency(const double frequency,
                                   const double sample_frequency) {
    const double fs = clamped_sample_frequency(sample_frequency);
    return unsafe::clamped_frequency(frequency, fs) / fs;
  }

  static double angular_frequency(const double frequency,
                                  const double sample_frequency) noexcept {
    return unsafe::angular_frequency(
        relative_frequency(frequency, sample_frequency));
  }

  static double angular_from_relative(const double relative_frequency) noexcept {
    return unsafe::angular_frequency(
        clamped_relative_frequency(relative_frequency));
  }
};

struct range_check_names {
  static const char *history_x() { return "history.x_"; }
  static const char *history_y() { return "history.y_"; }
  static const char *coefficients_x() { return "coefficients.x_"; }
  static const char *coefficients_y() { return "coefficients.y_"; }
};

/**
 * Describes history samples for an infinite response or "recursive" filter of
 * order <code>O</code>.
 *
 * See @class filter_base
 *
 * @tparam Sample the type of sample, which must be floating point.
 * @tparam O the filter order.
 * @tparam setter describes how setting values behaves.
 * @tparam getter describes how getting values behaves.
 */
template <typename Sample, size_t O, util::range_check check>
  requires(O < MAX_ORDER && std::is_floating_point_v<Sample>)
class history_base {

public:
  util::checked_array<Sample, O, false, check, range_check_names::history_x> x_;
  util::checked_array<Sample, O, false, check, range_check_names::history_y> y_;

  history_base() noexcept = default;

  explicit history_base(const Sample &fill_value) noexcept
      : x_(fill_value), y_(fill_value) {}

  template <typename T, util::range_check other_check>
    requires(std::is_assignable_v<Sample, T>)
  explicit history_base(const history_base<T, O, other_check> &source) noexcept
      : x_(source.x_), y_(source.y_) {}

  template <typename T, util::range_check other_check>
    requires(std::is_trivially_assignable_v<Sample, T>)
  history_base &
  operator=(const history_base<T, O, other_check> &source) noexcept {
    x_ = source.x_;
    y_ = source.y_;
    return *this;
  }

  void zero() noexcept {
    x_.array.fill(0);
    y_.array.fill(0);
  }

  void push(const Sample &x, const Sample &y) noexcept
    requires(O == 2)
  {
    x_[1] = x_[0];
    x_[0] = x;
    y_[1] = y_[0];
    y_[0] = y;
  }

  void pushYInX2(const Sample &x) noexcept
    requires(O == 2)
  {
    y_[1] = y_[0];
    y_[0] = x_[1];
    x_[1] = x_[0];
    x_[0] = x;
  }

  void set_X(const size_t index,
             const Sample &value) noexcept(check != util::range_check::THROW) {
    x_.set(index, value);
  }

  void set_Y(const size_t index,
             const Sample &value) noexcept(check != util::range_check::THROW) {
    y_.set(index, value);
  }

  Sample get_X(const size_t index) noexcept(check != util::range_check::THROW) {
    return x_.get(index);
  }

  Sample get_Y(const size_t index) noexcept(check != util::range_check::THROW) {
    return y_.get(index);
  }
};

/**
 * Describes an infinite response or "recursive" filter with the given
 * <code>ORDER</code>.
 *
 * Given <code>x</code> as input, <code>y</code> as output,
 * <code>X</code> as input coefficients, <code>Y</code> as output coefficients,
 * and <code>n</code> as the current sample:
 * <code>
 * y[n] = X[0]*x[n]
 *        + (X[1]*x[n-1] + ... + X[O]*x[n-ORDER])
 *        + (Y[1]*y[n-1] + ... + Y[O]*y[n-ORDER]);
 * </code>
 * @tparam Coefficient the type of coefficient, which must be floating point.
 * @tparam O the filter order.
 * @tparam setter describes how setting values behaves.
 * @tparam getter describes how getting values behaves.
 */
template <typename Coefficient, size_t O, util::range_check check>
  requires(O < MAX_ORDER && std::is_floating_point_v<Coefficient>)
class filter_base {

protected:
  util::checked_array<Coefficient, O + 1, false, check,
                      range_check_names::coefficients_x>
      x_;
  util::checked_array<Coefficient, O, true, check,
                      range_check_names::coefficients_y>
      y_;

public:
  static constexpr bool is_biquad_order = O == 2;
  static constexpr size_t order() { return O; }

  /**
   * The BiQuad implementation is somewhat faster and more accurate, so
   * coefficients_base falls back to that implementation when ORDER is 2.
   * To allow for equivalence testing, this fallback behavior can be
   * disabled.
   */
#ifndef IIR_BIQUAD_FALLBACK_DISABLE
  static constexpr bool use_biquad_fallback = is_biquad_order;
#else
  static constexpr bool use_biquad_fallback = false;
#endif

  filter_base() noexcept = default;

  explicit filter_base(const Coefficient &filled_with)
      : x_(filled_with), y_(filled_with) {}

  template <typename T, util::range_check other_check>
  explicit filter_base(const filter_base<T, O, other_check> &source) noexcept
      : x_(source.get_x_data()), y_(source.get_y_data()) {}

  template <typename T, util::range_check other_check>
  filter_base &
  operator=(const filter_base<T, O, other_check> &source) noexcept {
    x_ = source.get_x_data();
    y_ = source.get_y_data();
    return *this;
  }

  void zero() noexcept {
    x_.array.fill(0);
    y_.array.fill(0);
  }

  template <typename T>
  void set_x(const size_t index,
             const T &value) noexcept(check != util::range_check::THROW) {
    x_.set(index, static_cast<Coefficient>(value));
  }

  template <typename T>
  void set_y(const size_t index,
             const T &value) noexcept(check != util::range_check::THROW) {
    y_.set(index, static_cast<Coefficient>(value));
  }

  Coefficient get_x(const size_t index) const
      noexcept(check != util::range_check::THROW) {
    return x_.get(index);
  }

  Coefficient get_y(const size_t index) const
      noexcept(check != util::range_check::THROW) {
    return y_.get(index);
  }

  auto const &get_x_data() const { return x_; }

  auto const &get_y_data() const { return y_; }

  /**
   * Filters a single input, using the history of inputs and outputs for the
   * recursive filter. The histories will be updated with the most recent
   * values where element zero is the most recent element.
   *
   * @tparam S The type of sample for inputs and outputs.
   * @param history The filter history.
   * @param input The input to filter.
   * @return The filtered value.
   */
  template <typename S, util::range_check other_check>
    requires(!use_biquad_fallback)
  S apply(history_base<S, O, other_check> &history,
           const S &input) const noexcept {
    S Y = 0;
    S xN0 = input;
    S yN0 = 0.0;
    size_t i, j;
    for (i = 0, j = 1; i < O; i++, j++) {
      const S xN1 = history.x_[i];
      const S yN1 = history.y_[i];
      history.x_[i] = xN0;
      xN0 = xN1;
      history.y_[i] = Y;
      Y = yN1;
      yN0 += xN1 * x_[j] + yN1 * y_[j];
    }
    yN0 += x_[0] * input;

    history.y_[0] = yN0;

    return yN0;
  }

  template <typename S, util::range_check other_check>
    requires(use_biquad_fallback)
  S apply(history_base<S, O, other_check> &history,
           const S &input) const noexcept {
    return biquad(history, input);
  }

  template <typename S, util::range_check other_check>
    requires(is_biquad_order)
  S biquad(history_base<S, 2, other_check> &h, const S &x) const noexcept {
    h.x_[1] = x_[0] * x + //
              x_[1] * h.x_[0] + x_[2] * h.x_[1] + y_[1] * h.y_[0] +
              y_[2] * h.y_[1];
    h.pushYInX2(x);
    return h.y_[0];
  }

  template <typename S, util::range_check other_check>
    requires(is_biquad_order)
  void biquad_in_place(history_base<S, 2, other_check> &h, const S &x,
                       S &y) const noexcept {
    y = x_[0] * x + //
        x_[1] * h.x_[0] + x_[2] * h.x_[1] + y_[1] * h.y_[0] + y_[2] * h.y_[1];

    h.push(x, y);
  }

  /**
   * Filters \c count samples of an array of input samples to an array of output
   * samples, both of (at least) length (\c count + \c order).
   *
   * The first processed input and corresponding output sample
   * are at offset \c order, working upwards to (\c count + \c order - 1).
   * Samples in the offset range zero to (\c order - 1) are "history"
   * and are involved in filtering.
   *
   * @tparam S The input and output sample type.
   * @param count The number of samples to filter.
   * @param in An array of input samples that is at least count + the filter
   * order long.
   * @param out An array of output samples that is at least count + the filter
   * order long.
   */
  template <typename S>
    requires(!use_biquad_fallback)
  void forward(const size_t count, const S *__restrict in,
               S *__restrict out) const noexcept {
    const size_t end = count + O;
    for (size_t n = O; n < end; ++n) {
      S yN = x_[0] * in[n];
      for (size_t j = 1; j <= O; j++) {
        yN += in[n - j] * x_[j] + out[n - j] * y_[j];
      }
      out[n] = yN;
    }
  }

  // Fallback when using biquad.
  template <typename S>
    requires(use_biquad_fallback)
  void forward(const size_t count, const S *__restrict in,
               S *__restrict out) const noexcept {
    forward_biquad(count, in, out);
  }

  /**
   * Filters \c count samples of an array of input samples to an array of output
   * samples, both of (at least) length (\c count + 2).
   * This implementation uses fixed biquad calculation.
   *
   * The first processed input and corresponding output sample
   * are at offset 2, working upwards to (\c count + 1).
   * Samples in the offset range zero to 1 are "history"
   * and are involved in filtering.
   *
   * @tparam S The input and output sample type.
   * @param count The number of samples to filter.
   * @param in An array of input samples that is at least count + 2 long.
   * @param out An array of output samples that is at least count + 2 long.
   */
  template <typename S>
  void forward_biquad(const size_t count, const S *__restrict in,
                      S *__restrict out) const noexcept
    requires(is_biquad_order)
  {
    const size_t end = count + 2;
    for (size_t n = 2; n < end; ++n) {
      out[n] = x_[0] * in[n]                           //
               + x_[1] * in[n - 1] + x_[2] * in[n - 2] //
               + y_[1] * out[n - 1] + y_[2] * out[n - 2];
    }
  }

  /**
   * Prepares the inputs and outputs buffers, filtered by \c filter_forward(),
   * for the next iteration.
   *
   * The next iteration must place \c count new input samples
   * at offset \c order, before invoking \c filter_forward() again.
   *
   * Preparation moves the “most recent” samples in the range \c count to (\c
   * count + \c order - 1) to offset \c zero.
   *
   * @tparam S The input and output sample type.
   * @param count The number of samples to filter.
   * @param in An array of input samples that is at least count + the filter
   * order long.
   * @param out An array of output samples that is at least count + the filter
   * order long.
   */
  template <typename S>
  static void forward_next(size_t count, S *__restrict in,
                           S *__restrict out) noexcept {
    const size_t end = count + O;
    std::copy(in + count, in + end, in);
    std::copy(out + count, out + end, out);
  }

  /**
   * Filters, backwards in time, \c count samples of an array of input samples
   * to an array of output samples, both of (at least) length (\c count + \c
   * order).
   *
   * The first processed input and corresponding output samples are at offset
   * (\c count - 1), working backwards to offset zero.
   * Samples in the range (\c count) to (\c count + \c order) are "history"
   * and are involved in filtering.
   *
   * @tparam S The input and output sample type.
   * @param count The number of samples to filter.
   * @param in An array of input samples that is at least count + the filter
   * order long.
   * @param out An array of output samples that is at least count + the filter
   * order long.
   */
  template <typename S>
  void backward(const size_t count, const S *__restrict in,
                S *__restrict out) const noexcept
    requires(!use_biquad_fallback)
  {
    for (size_t n = count - 1, i = 0; i < count; --n, ++i) {
      S yN = x_[0] * in[n];
      for (size_t j = 1; j <= O; j++) {
        yN += in[n + j] * x_[j] + out[n + j] * y_[j];
      }
      out[n] = yN;
    }
  }

  // Fallback when using biquad.
  template <typename S>
  void backward(const size_t count, const S *__restrict in,
                S *__restrict out) const noexcept
    requires(use_biquad_fallback)
  {
    backward_biquad(count, in, out);
  }

  /**
   * Filters, backwards in time, \c count samples of an array of input samples
   * to an array of output samples, both of (at least) length (\c count + 2).
   * This implementation uses fixed biquad calculation.
   *
   * The first processed input and corresponding output samples are at offset
   * (\c count - 1), working backwards to offset zero.
   * Samples in the range (\c count) to (\c count + 2) are "history"
   * and are involved in filtering.
   *
   * @tparam S The input and output sample type.
   * @param count The number of samples to filter.
   * @param in An array of input samples that is at least count + the filter
   * order long.
   * @param out An array of output samples that is at least count + the filter
   * order long.
   */
  template <typename S>
  void backward_biquad(const size_t count, const S *__restrict in,
                       S *__restrict out) const noexcept
    requires(O == 2)
  {
    for (size_t n = count - 1, i = 0; i < count; --n, ++i) {
      out[n] = x_[0] * in[n]                           //
               + x_[1] * in[n + 1] + x_[2] * in[n + 2] //
               + y_[1] * out[n + 1] + y_[2] * out[n + 2];
    }
  }

  /**
   * Prepares the inputs and outputs buffers, filtered by \c filter_backward(),
   * for the next iteration.
   *
   * The next iteration must place \c count new input samples
   * at offset zero, before invoking \c filter_forward() again.
   *
   * Preparation moves the “most recent” samples in the range zero to (\c order
   * - 1) to offset \c count.
   *
   * @tparam S The input and output sample type.
   * @param count The number of samples to filter.
   * @param in An array of input samples that is at least count + the filter
   * order long.
   * @param out An array of output samples that is at least count + the filter
   * order long.
   */
  template <typename S>
  static void backward_next(size_t count, S *__restrict in,
                            S *__restrict out) noexcept {
    std::copy(in, in + O, in + count);
    std::copy(out, out + O, out + count);
  }
};

template <typename Coefficient, size_t O>
using iir_filter = filter_base<Coefficient, O, util::range_check::UNCHECKED>;

template <typename Sample, size_t O>
using history = history_base<Sample, O, util::range_check::UNCHECKED>;

template <typename Coefficient, typename Sample, size_t O>
struct iir_filter_with_history : public filter_single<Sample> {
  iir_filter<Coefficient, O> filter_{};
  history<Sample, O> history_{};

  Sample apply(const Sample &value) noexcept final {
    return filter_.apply(history_, value);
  }
};

} // namespace audiofilter::iir

#endif // AUDIOFILTER_IIR_M_COEFFICIENTS_H
