#ifndef AUDIOFILTER_IIR_M_COEFFICIENTS_H
#define AUDIOFILTER_IIR_M_COEFFICIENTS_H
/*
 * audiofilter/iir/Coefficients.h
 *
 * Added by michel on 2026-12-17
 * Copyright (C) 2026 Michel Fleur.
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

template <unsigned O> class OrderMetrics {
public:
  static_assert(O > 0 && O <= MAX_ORDER);
  static constexpr unsigned ORDER = O;
  static constexpr unsigned HISTORY = ORDER;
  static constexpr unsigned COEFFICIENTS = ORDER + 1;
};

enum class AccessMode { UNCHECKED, CHECKED, THROW };

template <typename Data, unsigned ORDER, unsigned COUNT,
          AccessMode setMode = AccessMode::CHECKED,
          AccessMode getMode = AccessMode::CHECKED>
class OrderBasedContainer {
  static_assert(COUNT >= ORDER);
  static constexpr size_t ALLOC = 2ZU * COUNT;

  template <unsigned OFFSET>
  Data get(const unsigned index) const noexcept
    requires(getMode != AccessMode::THROW)
  {
    if constexpr (getMode == AccessMode::UNCHECKED) {
      return data_[index + OFFSET];
    } else if (index < COUNT) {
      return data_[index + OFFSET];
    }
    return 0;
  }

  template <unsigned OFFSET>
  void set(const unsigned index, const Data value) noexcept
    requires(setMode != AccessMode::THROW)
  {
    if constexpr (setMode == AccessMode::UNCHECKED) {
      data_[index + OFFSET] = value;
    } else if (index < COUNT) {
      data_[index + OFFSET] = value;
    }
  }

  template <unsigned OFFSET>
  Data get(const unsigned index) const
    requires(getMode == AccessMode::THROW)
  {
    if (index < COUNT) {
      return data_[index + OFFSET];
    }
    throw std::out_of_range("OrderContainer<" + std::to_string(order()) +
                            (OFFSET == 0 ? ">.getX(" : ">.getY(") +
                            std::to_string(index) + ")");
  }

  template <unsigned OFFSET>
  void set(const int index, const Data value)
    requires(setMode == AccessMode::THROW)
  {
    if (index < COUNT) {
      data_[index + OFFSET] = value;
    }
    throw std::out_of_range("OrderContainer<" + std::to_string(order()) +
                            (OFFSET == 0 ? ">.setX(" : ">.setY(") +
                            std::to_string(index) + ")");
  }

protected:
  std::array<Data, ALLOC> data_;

public:
  OrderBasedContainer() noexcept { data_.fill(0); }
  static constexpr unsigned order() noexcept { return ORDER; }

  Data getX(const unsigned index) const noexcept
    requires(getMode != AccessMode::THROW)
  {
    return get<0>(index);
  }

  Data getX(const unsigned index) const
    requires(getMode == AccessMode::THROW)
  {
    return get<0>(index);
  }

  Data getY(const unsigned index) const noexcept
    requires(getMode != AccessMode::THROW)
  {
    return get<COUNT>(index);
  }

  Data getY(const unsigned index) const
    requires(getMode == AccessMode::THROW)
  {
    return get<COUNT>(index);
  }

  void setX(const int index, const Data value)
    requires(setMode == AccessMode::THROW)
  {
    set<0>(index, value);
  }

  void setX(const unsigned index, const Data value) noexcept
    requires(setMode != AccessMode::THROW)
  {
    set<0>(index, value);
  }

  void setY(const unsigned index, const Data value)
    requires(setMode == AccessMode::THROW)
  {
    set<COUNT>(index, value);
  }

  void setY(const unsigned index, const Data value) noexcept
    requires(setMode != AccessMode::THROW)
  {
    set<COUNT>(index, value);
  }

  template <typename T, AccessMode set1, AccessMode get1>
    requires(std::is_trivially_assignable_v<Data, T>)
  explicit OrderBasedContainer(
      const OrderBasedContainer<T, ORDER, COUNT, set1, get1> &source) noexcept
      : data_(source.data_) {}

  template <typename T, AccessMode set1, AccessMode get1>
    requires(std::is_trivially_assignable_v<Data, T>)
  OrderBasedContainer &operator=(
      const OrderBasedContainer<T, ORDER, COUNT, set1, get1> &source) noexcept {
    data_ = source.data_;
    return *this;
  }
};

/**
 * Describes history samples for an infinite response or "recursive" filter of
 * order <code>O</code>.
 *
 * See @class BaseCoefficients
 *
 * @tparam Sample the type of sample, which must be floating point.
 * @tparam O the filter order.
 * @tparam setMode describes how setting values behaves.
 * @tparam getMode describes how getting values behaves.
 */
template <typename Sample, unsigned O, AccessMode setMode, AccessMode getMode>
class BaseHistory
    : public OrderBasedContainer<Sample, O, OrderMetrics<O>::HISTORY, setMode,
                                 getMode> {
  static_assert(std::is_floating_point_v<Sample>);
  using Super = OrderBasedContainer<Sample, O, OrderMetrics<O>::HISTORY,
                                    setMode, getMode>;

public:
  BaseHistory() noexcept = default;
  template <typename T, AccessMode set1, AccessMode get1>
    requires(std::is_trivially_assignable_v<Sample, T>)
  explicit BaseHistory(const BaseHistory<T, O, set1, get1> &source) noexcept
      : Super(source) {}

  template <typename T, AccessMode set1, AccessMode get1>
    requires(std::is_trivially_assignable_v<Sample, T>)
  BaseHistory &operator=(const BaseHistory<T, O, set1, get1> &source) noexcept {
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
 * @tparam setMode describes how setting values behaves.
 * @tparam getMode describes how getting values behaves.
 */
template <typename Coefficient, unsigned O, AccessMode setMode,
          AccessMode getMode>
class BaseCoefficients
    : public OrderBasedContainer<Coefficient, O, OrderMetrics<O>::COEFFICIENTS,
                                 setMode, getMode> {
  static_assert(std::is_floating_point_v<Coefficient>);
  using Super =
      OrderBasedContainer<Coefficient, O, OrderMetrics<O>::COEFFICIENTS,
                          setMode, getMode>;

public:
  BaseCoefficients() noexcept = default;

  template <typename T, AccessMode set1, AccessMode get1>
    requires(std::is_trivially_assignable_v<Coefficient, T>)
  explicit BaseCoefficients(
      const BaseCoefficients<T, O, set1, get1> &source) noexcept
      : Super(source) {}

  template <typename T, AccessMode set1, AccessMode get1>
    requires(std::is_trivially_assignable_v<Coefficient, T>)
  BaseCoefficients &
  operator=(const BaseCoefficients<T, O, set1, get1> &source) noexcept {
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
  template <typename S, AccessMode set1, AccessMode get1>
  S filter_single(BaseHistory<S, O, set1, get1> &history,
                  const S &input) const {
    S Y = 0;
    S xN0 = input;
    S yN0 = 0.0;
    size_t i, j;
    for (i = 0, j = 1; i < O; i++, j++) {
      const S xN1 = history.getX(i);
      const S yN1 = history.getY(i);
      history.setX(i, xN0);
      xN0 = xN1;
      history.setY(i, Y);
      Y = yN1;
      yN0 += xN1 * Super::getX(j) + yN1 * Super::getY(j);
    }
    yN0 += Super::getX(0) * input;

    history.setY(0, yN0);

    return yN0;
  }

  template <typename S, AccessMode set1, AccessMode get1>
    requires(O == 2)
  void biquad_single_set(BaseHistory<S, 2, set1, get1> &h, const S &x,
                         S &y) const {
    y = Super::getX(0) * x + //
        Super::getX(1) * h.getX(0) + Super::getX(2) * h.getX(1) +
        Super::getY(1) * h.getY(0) + Super::getY(2) * h.getY(1);

    h.push(x, y);
  }

  template <typename S, AccessMode set1, AccessMode get1>
    requires(O == 2)
  S biquad_single(BaseHistory<S, 2, set1, get1> &h, const S &x) const {
    h.setX(1,
           Super::getX(0) * x + //
               Super::getX(1) * h.getX(0) + Super::getX(2) * h.getX(1) +
               Super::getY(1) * h.getY(0) + Super::getY(2) * h.getY(1));
    h.pushYInX2(x);
    return h.getY(0);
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
  void filter_forward(const size_t count, S *__restrict in,
                      S *__restrict out) const {
    constexpr auto ORDER = Super::order();
    const size_t end = count + ORDER;
    for (size_t n = ORDER; n < end; ++n) {
      S yN = Super::getX(0) * in[n];
      for (size_t j = 1; j <= ORDER; j++) {
        yN += in[n - j] * Super::getX(j) + out[n - j] * Super::getY(j);
      }
      out[n] = yN;
    }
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
  void filter_forward_biquad(const size_t count, S *__restrict in,
                             S *__restrict out) const
    requires(O == 2)
  {
    const size_t end = count + 2;
    for (size_t n = 2; n < end; ++n) {
      out[n] = Super::getX(0) * in[n]                                    //
               + Super::getX(1) * in[n - 1] + Super::getX(2) * in[n - 2] //
               + Super::getY(1) * out[n - 1] + Super::getY(2) * out[n - 2];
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
  static void filter_forward_next(size_t count, S *__restrict in,
                                  S *__restrict out) {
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
  void filter_backward(const size_t count, S *__restrict in,
                       S *__restrict out) const {
    constexpr auto ORDER = Super::order();

    for (size_t n = count - 1, i = 0; i < count; --n, --i) {
      S yN = Super::getX(0) * in[n];
      for (size_t j = 1; j <= ORDER; j++) {
        yN += in[n + j] * Super::getX(j) + out[n + j] * Super::getY(j);
      }
      out[n] = yN;
    }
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
  void filter_backward_biquad(const size_t count, S *__restrict in,
                              S *__restrict out) const
    requires(O == 2)
  {
    for (size_t n = count - 1, i = 0; i < count; --n, --i) {
      out[n] = Super::getX(0) * in[n]                                    //
               + Super::getX(1) * in[n + 1] + Super::getX(2) * in[n + 2] //
               + Super::getY(1) * out[n + 1] + Super::getY(2) * out[n + 2];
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
  static void filter_backward_next(size_t count, S *__restrict in,
                                   S *__restrict out) {
    constexpr auto ORDER = Super::order();
    std::copy(in, in + ORDER, in + count);
    std::copy(out, out + ORDER, out + count);
  }
};

template <typename Coefficient, unsigned O>
using Coefficients = BaseCoefficients<Coefficient, O, AccessMode::UNCHECKED,
                                      AccessMode::UNCHECKED>;

template <typename Sample, unsigned O>
using History =
    BaseHistory<Sample, O, AccessMode::UNCHECKED, AccessMode::UNCHECKED>;

} // namespace audiofilter::iir

#endif // AUDIOFILTER_IIR_M_COEFFICIENTS_H
