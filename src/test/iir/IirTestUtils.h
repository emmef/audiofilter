//
// Created by michel on 12/18/26.
//

#ifndef AUDIOFILTER_IIRTESTUTILS_H
#define AUDIOFILTER_IIRTESTUTILS_H

#include <atomic>
#include <audiofilter/iir/Coefficients.h>
#include <random>

namespace audiofilter::test {

template <typename C, typename S, unsigned O> class invoke_coefficients {
  iir::coefficients<C, O> coefficients_;

protected:
  S filter_single(iir::history<S, O> &h, const S &in) const {
    return coefficients_.filter(h, in);
  }

  S single_biquad(iir::history<S, O> &h, const S &in) const {
    return coefficients_.biquad(h, in);
  }

  S single_biquad_set(iir::history<S, O> &h, const S &in) const {
    S y;
    coefficients_.biquad_in_place(h, in, y);
    return y;
  }

  void forward_default(const size_t count, S *__restrict in,
                       S *__restrict out) const {
    coefficients_.forward(count, in, out);
  }

  void forward_biquad(const size_t count, S *__restrict in,
                      S *__restrict out) const {
    coefficients_.forward_biquad(count, in, out);
  }

  void backward_default(const size_t count, S *__restrict in,
                        S *__restrict out) const {
    coefficients_.backward(count, in, out);
  }

  void backward_biquad(const size_t count, S *__restrict in,
                       S *__restrict out) const {
    coefficients_.backward_biquad(count, in, out);
  }

public:
  iir::coefficients<C, O> &coefficients() { return coefficients_; }

  virtual S single(iir::history<S, O> &h, const S &in) const {
    return filter_single(h, in);
  }

  virtual void forward(size_t count, S *__restrict in,
                       S *__restrict out) const {
    forward(count, in, out);
  }

  void forward_next(size_t count, S *__restrict in, S *__restrict out) const {
    iir::coefficients<C, O>::forward_next(count, in, out);
  }

  virtual void backward(size_t count, S *__restrict in,
                        S *__restrict out) const {
    backward(count, in, out);
  };

  void backward_next(size_t count, S *__restrict in, S *__restrict out) const {
    iir::coefficients<C, O>::backward_next(count, in, out);
  }

  virtual ~invoke_coefficients() = default;
};

template <typename C, typename S, unsigned O>
class invoke_coefficients_biquad : public invoke_coefficients<C, S, O> {
public:
  S single(iir::history<S, O> &h, const S &in) const override {
    return invoke_coefficients<C, S, O>::single_biquad(h, in);
  }

  void forward(size_t count, S *__restrict in,
               S *__restrict out) const override {
    invoke_coefficients<C, S, O>::forward_biquad(count, in, out);
  }

  void backward(size_t count, S *__restrict in,
                S *__restrict out) const override {
    invoke_coefficients<C, S, O>::backward_biquad(count, in, out);
  };
};

template <typename C, typename S, unsigned O>
class invoke_coefficients_biquad_in_place : public invoke_coefficients_biquad<C, S, O> {
public:
  S single(iir::history<S, O> &h, const S &in) const override {
    return invoke_coefficients<C, S, O>::single_biquad_set(h, in);
  }
};

template <typename Sample, size_t INPUT_SIZE>
static const std::array<Sample, INPUT_SIZE> &get_random_input() {
  static std::atomic_flag flag = ATOMIC_FLAG_INIT;
  static std::array<Sample, INPUT_SIZE> input;
  static std::minstd_rand0 generator;
  constexpr Sample factor = 2.0f / static_cast<Sample>(RAND_MAX);

  if (!flag.test_and_set()) {
    for (auto &x : input) {
      x = factor * static_cast<Sample>(generator()) - static_cast<Sample>(1.0);
    }
  }

  return input;
}

template <typename Sample, size_t INPUT_SIZE>
static const std::array<Sample, INPUT_SIZE> &get_impulse_input() {
  static std::atomic_flag flag = ATOMIC_FLAG_INIT;
  static std::array<Sample, INPUT_SIZE> input;

  if (!flag.test_and_set()) {
    input.fill(0);
    input[0] = 1;
  }

  return input;
}

template <typename Coeff, unsigned O>
const std::array<Coeff, iir::order_metrics<O>::COEFFICIENTS * 2> &
get_random_coefficients() {
  constexpr Coeff factor = 2.0 / RAND_MAX;
  static std::atomic_flag flag = ATOMIC_FLAG_INIT;
  static std::array<Coeff, iir::order_metrics<O>::COEFFICIENTS * 2> generated = {
      0};

  if (!flag.test_and_set()) {
    static std::minstd_rand0 generator;
    generated.fill(0);
    size_t i = 0;
    do {
      auto t =
          factor * static_cast<Coeff>(generator()) - static_cast<Coeff>(1.0);
      if (std::fabs(t) >= 0.1 &&
          std::ranges::find(generated, t) == generated.end()) {
        generated[i] = t;
        i++;
      };
    } while (i < generated.size());

    Coeff absSum = 0.0;
    for (auto x : generated) {
      absSum += std::fabs(x);
    }

    for (auto &x : generated) {
      x /= absSum;
    }
  }

  return generated;
}

template <typename F>
static bool are_within_epsilon(const F expected, const F actual, const F epsilon, F &max_delta) {
  if (expected == actual) {
    return true;
  }
  const F delta = std::fabs(expected - actual);
  max_delta = std::max(max_delta, delta);
  return delta <= epsilon;
}
} // namespace audiofilter::test

#endif // AUDIOFILTER_IIRTESTUTILS_H
