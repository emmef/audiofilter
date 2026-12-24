#ifndef AUDIOFILTER_IIRTESTUTILS_H
#define AUDIOFILTER_IIRTESTUTILS_H
/*
 * iir/IirTestUtils.h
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

#include "utils.h"

#include <atomic>
#include <audiofilter/iir/iir_filter.h>
#include <iomanip>
#include <iostream>
#include <random>

template <typename C, size_t order, audiofilter::util::range_check check>
std::ostream &
operator<<(std::ostream &out,
           const audiofilter::iir::iir_filter_base<C, order, check> &in) {

  std::cout << std::setprecision(15);
  std::cout << "filter<" << typeid(C).name() << "," << order << ">"
            << std::endl;
  for (size_t i = 0; i <= in.order(); i++) {
    std::cout << "\tX[" << i << "]\t" << in.get_x(i) << std::endl;
  }
  for (size_t i = 1; i <= in.order(); i++) {
    std::cout << "\tY[" << i << "]\t" << in.get_y(i) << std::endl;
  }
  return out;
}

namespace audiofilter::test {

template <typename C, typename S, unsigned O> class invoke_coefficients {
  iir::iir_filter<C, O> filter_;

protected:

  S filter_single(iir::history<S, O> &h, const S &in) const {
    return filter_.apply(h, in);
  }

  S single_biquad(iir::history<S, O> &h, const S &in) const {
    return filter_.biquad(h, in);
  }

  S single_biquad_set(iir::history<S, O> &h, const S &in) const
    requires(O == 2)
  {
    S y;
    filter_.biquad_in_place(h, in, y);
    return y;
  }

  void forward_default(const size_t count, const S *__restrict in,
                       S *__restrict out) const {
    filter_.forward(count, in, out);
  }

  void forward_biquad(const size_t count, const S *__restrict in,
                      S *__restrict out) const
    requires(O == 2)
  {
    filter_.forward_biquad(count, in, out);
  }

  void backward_default(const size_t count, const S *__restrict in,
                        S *__restrict out) const {
    filter_.backward(count, in, out);
  }

  void backward_biquad(const size_t count, const S *__restrict in,
                       S *__restrict out) const
    requires(O == 2)
  {
    filter_.backward_biquad(count, in, out);
  }

public:
  invoke_coefficients() : filter_(0) {}

  iir::iir_filter<C, O> &filter() { return filter_; }

  virtual S single(iir::history<S, O> &h, const S &in) const {
    return filter_single(h, in);
  }

  virtual void forward(const size_t count, const S *__restrict in,
                       S *__restrict out) const {
    forward_default(count, in, out);
  }

  void forward_next(size_t count, const S *__restrict in,
                    S *__restrict out) const {
    iir::iir_filter<C, O>::forward_next(count, in, out);
  }

  virtual void backward(const size_t count, const S *__restrict in,
                        S *__restrict out) const {
    backward_default(count, in, out);
  }

  void backward_next(size_t count, const S *__restrict in,
                     S *__restrict out) const {
    iir::iir_filter<C, O>::backward_next(count, in, out);
  }

  [[nodiscard]] virtual const char *name() const {
    return "invoke_coefficients_default";
  }

  virtual ~invoke_coefficients() = default;
};

template <typename C, typename S>
class invoke_coefficients_biquad : public invoke_coefficients<C, S, 2> {
public:
  S single(iir::history<S, 2> &h, const S &in) const override {
    return invoke_coefficients<C, S, 2>::single_biquad(h, in);
  }

  void forward(size_t count, const S *__restrict in,
               S *__restrict out) const override {
    invoke_coefficients<C, S, 2>::forward_biquad(count, in, out);
  }

  void backward(size_t count, const S *__restrict in,
                S *__restrict out) const override {
    invoke_coefficients<C, S, 2>::backward_biquad(count, in, out);
  }

  [[nodiscard]] const char *name() const override {
    return "invoke_coefficients_biquad";
  }
};

template <typename C, typename S>
class invoke_coefficients_biquad_in_place
    : public invoke_coefficients_biquad<C, S> {
public:
  S single(iir::history<S, 2> &h, const S &in) const override {
    return invoke_coefficients<C, S, 2>::single_biquad_set(h, in);
  }

  [[nodiscard]] const char *name() const override {
    return "invoke_coefficients_biquad_in_place";
  }
};

template <typename Coeff, unsigned O>
const iir::iir_filter<Coeff, O> &get_random_coefficients() {
  static std::atomic_flag flag = ATOMIC_FLAG_INIT;
  static iir::iir_filter<Coeff, O> filter_;

  if (!flag.test_and_set()) {
    std::array<Coeff, O * 2 + 1> generated = {0};
    generated.fill(0);
    size_t i = 0;
    do {
      auto t = next_random();
      if (std::fabs(t) >= 0.1 &&
          std::ranges::find(generated, t) == generated.end()) {
        generated[i] = t;
        i++;
      }
    } while (i < generated.size());

    Coeff absSum = 0.0;
    for (auto x : generated) {
      absSum += std::fabs(x);
    }

    for (auto &x : generated) {
      x /= absSum;
    }
    for (i = 0; i <= O; i++) {
      filter_.set_x(i, generated[i]);
    }
    for (size_t j = 1; j <= O; ++j, ++i) {
      filter_.set_y(j, generated[i]);
    }
  }

  return filter_;
}
} // namespace audiofilter::test

#endif // AUDIOFILTER_IIRTESTUTILS_H
