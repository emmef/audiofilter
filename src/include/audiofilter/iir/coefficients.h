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

#include <array>
#include <stdexcept>
#include <type_traits>

namespace audiofilter::iir {

/**
 * The maximum order for coefficient sets and filters.
 */
static constexpr unsigned MAX_ORDER = 32;

/**
 * Describes how range checks are handled for coefficients and history.
 */
enum class access { UNCHECKED, CHECKED, THROW };

/**
 *
 * @tparam O
 */
template <unsigned O> class order_metrics {
public:
  static_assert(O > 0 && O <= MAX_ORDER);
  static constexpr unsigned ORDER = O;
  static constexpr unsigned HISTORY = ORDER;
  static constexpr unsigned COEFFICIENTS = ORDER + 1;
};

namespace helpers {

template <typename Data, unsigned X_COUNT, unsigned Y_COUNT,
          bool Y_STARTS_AT_ONE, access setter = access::CHECKED,
          access getter = access::CHECKED>
class order_based_container {
  static constexpr size_t ALLOC = X_COUNT + Y_COUNT;
  static_assert(ALLOC > X_COUNT && ALLOC > Y_COUNT);
  static constexpr size_t Y_MIN_INDEX = Y_STARTS_AT_ONE ? 1 : 0;

  template <bool is_x>
  Data get(const unsigned index) const noexcept
    requires(getter != access::THROW)
  {
    if constexpr (getter == access::UNCHECKED) {
      if constexpr (is_x) {
        return data_[index];
      } else {
        return data_[index + X_COUNT - Y_MIN_INDEX];
      }
    } else if constexpr (is_x) {
      if (index < X_COUNT) {
        return data_[index];
      }
    } else if constexpr (Y_STARTS_AT_ONE) {
      if (index != 0 && index <= Y_COUNT) {
        return data_[index + X_COUNT - Y_MIN_INDEX];
      }
    } else if (index < Y_COUNT) {
      return data_[index + X_COUNT];
    }
    return 0;
  }

  template <bool is_x>
  void set(const unsigned index, const Data value) noexcept
    requires(setter != access::THROW)
  {
    if constexpr (setter == access::UNCHECKED) {
      if constexpr (is_x) {
        data_[index] = value;
      } else {
        data_[index + X_COUNT - Y_MIN_INDEX] = value;
      }
    } else if constexpr (is_x) {
      if (index < X_COUNT) {
        data_[index] = value;
      }
    } else if constexpr (Y_STARTS_AT_ONE) {
      if (index != 0 && index <= Y_COUNT) {
        data_[index + X_COUNT - Y_MIN_INDEX] = value;
      }
    } else if (index < Y_COUNT) {
      data_[index + X_COUNT] = value;
    }
  }

  template <bool is_x>
  Data get(const unsigned index) const
    requires(getter == access::THROW)
  {
    if constexpr (is_x) {
      if (index < X_COUNT) {
        return data_[index];
      }
    } else if constexpr (Y_STARTS_AT_ONE) {
      if (index != 0 && index <= Y_COUNT) {
        return data_[index + X_COUNT - Y_MIN_INDEX];
      }
    } else if (index < Y_COUNT) {
      return data_[index + X_COUNT];
    }
    throw std::out_of_range("OrderContainer<" + std::to_string(X_COUNT) + "," +
                            std::to_string(Y_COUNT) +
                            (is_x ? ">.get_x(" : ">.get_y(") +
                            std::to_string(index) + ")");
  }

  template <bool is_x>
  void set(const int index, const Data value)
    requires(setter == access::THROW)
  {
    if constexpr (is_x) {
      if (index < X_COUNT) {
        data_[index] = value;
        return;
      }
    } else if constexpr (!Y_STARTS_AT_ONE) {
      if (index != 0 && index <= Y_COUNT) {
        data_[index + X_COUNT - Y_MIN_INDEX] = value;
        return;
      }
    } else if (index < Y_COUNT) {
      data_[index + X_COUNT] = value;
      return;
    }
    throw std::out_of_range("OrderContainer<" + std::to_string(X_COUNT) + "," +
                            std::to_string(Y_COUNT) +
                            (is_x ? ">.set_x(" : ">.set_y(") +
                            std::to_string(index) + ")");
  }

protected:
  std::array<Data, ALLOC> data_;

public:
  order_based_container() noexcept { data_.fill(0); }

  Data get_x(const unsigned index) const noexcept
    requires(getter != access::THROW)
  {
    return get<true>(index);
  }

  Data get_x(const unsigned index) const
    requires(getter == access::THROW)
  {
    return get<true>(index);
  }

  Data get_y(const unsigned index) const noexcept
    requires(getter != access::THROW)
  {
    return get<false>(index);
  }

  Data get_y(const unsigned index) const
    requires(getter == access::THROW)
  {
    return get<false>(index);
  }

  void set_x(const int index, const Data value)
    requires(setter == access::THROW)
  {
    set<true>(index, value);
  }

  void set_x(const unsigned index, const Data value) noexcept
    requires(setter != access::THROW)
  {
    set<true>(index, value);
  }

  void set_y(const unsigned index, const Data value)
    requires(setter == access::THROW)
  {
    set<false>(index, value);
  }

  void set_y(const unsigned index, const Data value) noexcept
    requires(setter != access::THROW)
  {
    set<false>(index, value);
  }

  template <typename T, access set1, access get1>
    requires(std::is_trivially_assignable_v<Data, T>)
  explicit order_based_container(
      const order_based_container<T, X_COUNT, Y_COUNT, Y_STARTS_AT_ONE, set1,
                                  get1> &source) noexcept
      : data_(source.data_) {}

  template <typename T, access set1, access get1>
    requires(std::is_trivially_assignable_v<Data, T>)
  order_based_container &
  operator=(const order_based_container<T, X_COUNT, Y_COUNT, Y_STARTS_AT_ONE,
                                        set1, get1> &source) noexcept {
    data_ = source.data_;
    return *this;
  }
};

} // namespace helpers

/**
 * Describes history samples for an infinite response or "recursive" filter of
 * order <code>O</code>.
 *
 * See @class coefficients_base
 *
 * @tparam Sample the type of sample, which must be floating point.
 * @tparam O the filter order.
 * @tparam setter describes how setting values behaves.
 * @tparam getter describes how getting values behaves.
 */
template <typename Sample, unsigned O, access setter, access getter>
class history_base
    : public helpers::order_based_container<Sample, order_metrics<O>::HISTORY,
                                            order_metrics<O>::HISTORY, false,
                                            setter, getter> {
  static_assert(std::is_floating_point_v<Sample>);
  using Super =
      helpers::order_based_container<Sample, O, order_metrics<O>::HISTORY,
                                     false, setter, getter>;

public:
  history_base() noexcept = default;
  template <typename T, access set1, access get1>
    requires(std::is_trivially_assignable_v<Sample, T>)
  explicit history_base(const history_base<T, O, set1, get1> &source) noexcept
      : Super(source) {}

  template <typename T, access set1, access get1>
    requires(std::is_trivially_assignable_v<Sample, T>)
  history_base &
  operator=(const history_base<T, O, set1, get1> &source) noexcept {
    Super::operator=(source);
    return *this;
  }

  void zero() { Super::data_.fill(0); }

  void push(const Sample &x, const Sample &y)
    requires(O == 2)
  {
    Super::data_[1] = Super::data_[0];
    Super::data_[0] = x;
    Super::data_[1 + O] = Super::data_[O];
    Super::data_[O] = y;
  }

  void pushYInX2(const Sample &x)
    requires(O == 2)
  {
    Super::data_[O + 1] = Super::data_[O];
    Super::data_[O] = Super::data_[1];
    Super::data_[1] = Super::data_[0];
    Super::data_[0] = x;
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
template <typename Coefficient, unsigned O, access setter, access getter>
class coefficients_base
    : public helpers::order_based_container<Coefficient,
                                            order_metrics<O>::COEFFICIENTS, O,
                                            true, setter, getter> {
  static_assert(std::is_floating_point_v<Coefficient>);
  using Super = helpers::order_based_container<
      Coefficient, order_metrics<O>::COEFFICIENTS, O, true, setter, getter>;

public:
  static constexpr bool is_biquad_order = O == 2;
  static constexpr unsigned order() { return O; }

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

  coefficients_base() noexcept = default;

  template <typename T, access set1, access get1>
    requires(std::is_trivially_assignable_v<Coefficient, T>)
  explicit coefficients_base(
      const coefficients_base<T, O, set1, get1> &source) noexcept
      : Super(source) {}

  template <typename T, access set1, access get1>
    requires(std::is_trivially_assignable_v<Coefficient, T>)
  coefficients_base &
  operator=(const coefficients_base<T, O, set1, get1> &source) noexcept {
    Super::operator=(source);
    return *this;
  }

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
  template <typename S, access set1, access get1>
    requires(!use_biquad_fallback)
  S filter(history_base<S, O, set1, get1> &history, const S &input) const {
    S Y = 0;
    S xN0 = input;
    S yN0 = 0.0;
    size_t i, j;
    for (i = 0, j = 1; i < O; i++, j++) {
      const S xN1 = history.get_x(i);
      const S yN1 = history.get_y(i);
      history.set_x(i, xN0);
      xN0 = xN1;
      history.set_y(i, Y);
      Y = yN1;
      yN0 += xN1 * Super::get_x(j) + yN1 * Super::get_y(j);
    }
    yN0 += Super::get_x(0) * input;

    history.set_y(0, yN0);

    return yN0;
  }

  template <typename S, access set1, access get1>
    requires(use_biquad_fallback)
  S filter(history_base<S, O, set1, get1> &history, const S &input) const {
    return biquad(history, input);
  }

  template <typename S, access set1, access get1>
    requires(is_biquad_order)
  S biquad(history_base<S, 2, set1, get1> &h, const S &x) const {
    h.set_x(1,
            Super::get_x(0) * x + //
                Super::get_x(1) * h.get_x(0) + Super::get_x(2) * h.get_x(1) +
                Super::get_y(1) * h.get_y(0) + Super::get_y(2) * h.get_y(1));
    h.pushYInX2(x);
    return h.get_y(0);
  }

  template <typename S, access set1, access get1>
    requires(is_biquad_order)
  void biquad_in_place(history_base<S, 2, set1, get1> &h, const S &x,
                       S &y) const {
    y = Super::get_x(0) * x + //
        Super::get_x(1) * h.get_x(0) + Super::get_x(2) * h.get_x(1) +
        Super::get_y(1) * h.get_y(0) + Super::get_y(2) * h.get_y(1);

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
               S *__restrict out) const {
    constexpr auto ORDER = order();
    const size_t end = count + ORDER;
    for (size_t n = ORDER; n < end; ++n) {
      S yN = Super::get_x(0) * in[n];
      for (size_t j = 1; j <= ORDER; j++) {
        yN += in[n - j] * Super::get_x(j) + out[n - j] * Super::get_y(j);
      }
      out[n] = yN;
    }
  }

  // Fallback when using biquad.
  template <typename S>
    requires(use_biquad_fallback)
  void forward(const size_t count, const S *__restrict in,
               S *__restrict out) const {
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
                      S *__restrict out) const
    requires(is_biquad_order)
  {
    const size_t end = count + 2;
    for (size_t n = 2; n < end; ++n) {
      out[n] = Super::get_x(0) * in[n]                                     //
               + Super::get_x(1) * in[n - 1] + Super::get_x(2) * in[n - 2] //
               + Super::get_y(1) * out[n - 1] + Super::get_y(2) * out[n - 2];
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
  static void forward_next(size_t count, S *__restrict in, S *__restrict out) {
    constexpr auto ORDER = Super::order();
    const size_t end = count + ORDER;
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
                S *__restrict out) const
    requires(!use_biquad_fallback)
  {
    constexpr auto ORDER = order();

    for (size_t n = count - 1, i = 0; i < count; --n, ++i) {
      S yN = Super::get_x(0) * in[n];
      for (size_t j = 1; j <= ORDER; j++) {
        yN += in[n + j] * Super::get_x(j) + out[n + j] * Super::get_y(j);
      }
      out[n] = yN;
    }
  }

  // Fallback when using biquad.
  template <typename S>
  void backward(const size_t count, const S *__restrict in,
                S *__restrict out) const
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
                       S *__restrict out) const
    requires(O == 2)
  {
    for (size_t n = count - 1, i = 0; i < count; --n, ++i) {
      out[n] = Super::get_x(0) * in[n]                                     //
               + Super::get_x(1) * in[n + 1] + Super::get_x(2) * in[n + 2] //
               + Super::get_y(1) * out[n + 1] + Super::get_y(2) * out[n + 2];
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
  static void backward_next(size_t count, S *__restrict in, S *__restrict out) {
    constexpr auto ORDER = Super::order();
    std::copy(in, in + ORDER, in + count);
    std::copy(out, out + ORDER, out + count);
  }
};

template <typename Coefficient, unsigned O>
using coefficients =
    coefficients_base<Coefficient, O, access::UNCHECKED, access::UNCHECKED>;

template <typename Sample, unsigned O>
using history = history_base<Sample, O, access::UNCHECKED, access::UNCHECKED>;

} // namespace audiofilter::iir

#endif // AUDIOFILTER_IIR_M_COEFFICIENTS_H
