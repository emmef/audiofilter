#include <atomic>
#include <cstdio>
#include <iostream>
#include <ostream>
#include <thread>
#include <pipewire/filter.h>
#include <pipewire/pipewire.h>
#include <spa/param/audio/format-utils.h>

#include "detection.h"
#include "audiofilter/circular_buffer.h"

namespace {
struct Port {
  // per-port state if needed
};

struct Frame {
  float ch1 = 0;
  float ch2 = 0;
};

struct App {
  pw_main_loop *loop = nullptr;
  pw_filter *filter = nullptr;
  Port *in_a = nullptr, *in_b = nullptr;
  Port *out_a = nullptr, *out_b = nullptr;
  detector<20, float> detector_;
  std::atomic<float> amplification_;
  audiofilter::circular_delay<Frame> delay_;

  App(const size_t max_delay) : delay_(max_delay) {
  }
};
}

static std::atomic_int barrier;
static double last_rate = 0;
static std::atomic_flag stopping;

static void print_rate(const App *app) {

  while (!stopping.test()) {
    std::atomic_load_explicit(&barrier, std::memory_order_acquire);
    std::atomic_thread_fence(std::memory_order_acquire);
    std::this_thread::sleep_for(std::chrono::milliseconds(1000));
    std::cout << "Amplification: " << app->amplification_.load() << std::endl;
  }
  std::cout << "Bye!" << std::endl;
}

static void set_sample_rate(App &data, const double sample_rate) {
  if (last_rate == sample_rate) {
    return;
  }
  data.detector_.set(data.detector_.config().target_level());
  data.detector_.set_sample_rate(sample_rate);
  data.delay_.set_delay(sample_rate * data.detector_.config().hold_seconds());

  last_rate = sample_rate;
  std::cout << "Delay or \"prediction\"=" << data.delay_.delay() << ", rate=" <<
      sample_rate << std::endl;
}

static void on_params_changed(void *_data, void *port_data,
                              uint32_t id, const struct spa_pod *param) {
  App &data = *static_cast<App *>(_data);

  // NULL means to clear the format
  if (param == nullptr || id != SPA_PARAM_Format) {
    return;
  }

  struct spa_audio_info format;

  if (spa_format_parse(param, &format.media_type, &format.media_subtype) < 0) {
    return;
  }

  /* only accept raw audio */
  if (format.media_type != SPA_MEDIA_TYPE_audio ||
      format.media_subtype != SPA_MEDIA_SUBTYPE_raw) {
    return;
  }

  int localValue = std::atomic_load_explicit(&barrier,
                                             std::memory_order_acquire);
  std::atomic_thread_fence(std::memory_order_acquire);

  spa_format_audio_raw_parse(param, &format.info.raw);

  uint32_t sample_rate = format.info.raw.rate;

  set_sample_rate(data, sample_rate);

  std::atomic_thread_fence(std::memory_order_release);
  std::atomic_store_explicit(&barrier, ++localValue, std::memory_order_release);

}

static void on_process(void *userdata, spa_io_position *position) {
  auto &app = *static_cast<App *>(userdata);
  uint32_t n = position->clock.duration;

  const float *in_a = static_cast<float *>(
    pw_filter_get_dsp_buffer(app.in_a, n));
  const float *in_b = static_cast<float *>(
    pw_filter_get_dsp_buffer(app.in_b, n));
  auto *out_a = static_cast<float *>(pw_filter_get_dsp_buffer(app.out_a, n));
  auto *out_b = static_cast<float *>(pw_filter_get_dsp_buffer(app.out_b, n));

  if (!out_a || !out_b) {
    return;
  }
  if (!in_a || !in_b) {
    memset(out_a, 0, sizeof(float) * n);
    memset(out_b, 0, sizeof(float) * n);
    return;
  }

  int localValue = std::atomic_load_explicit(&barrier,
                                             std::memory_order_acquire);
  std::atomic_thread_fence(std::memory_order_acquire);

  const auto current_rate = static_cast<double>(position->clock.rate.denom) /
                            static_cast<double>(position->clock.rate.num);
  set_sample_rate(app, current_rate);

  float min_amplification = 100.0;
  for (uint32_t t = 0; t < n; t++) {
    const auto &[rd1, rd2] = app.delay_.peek();
    auto &[wr1, wr2] = app.delay_.poke();
    wr1 = in_a[t];
    wr2 = in_b[t];
    const auto sq = wr1 * wr1 + wr2 * wr2;
    const auto amp = app.detector_.amplification_for_level(sq);
    min_amplification = std::min(amp, min_amplification);
    out_a[t] = amp * rd1;
    out_b[t] = amp * rd2;
    app.delay_.next();
  }

  std::atomic_thread_fence(std::memory_order_release);
  std::atomic_store_explicit(&barrier, ++localValue, std::memory_order_release);
  app.amplification_.store(min_amplification);
}

static constexpr pw_filter_events filter_events = {
    .version = 3,
    .param_changed = on_params_changed,
    .process = on_process
};


int main() {
  App app(192000);
  detector_config config;
  app.detector_.set_sample_rate_and_config(
      44100,
      config.with_hold_second(0.020).with_smooth_second(0.003).
             with_slow_detection_seconds(2.0));

  pw_init(nullptr, nullptr);
  app.loop = pw_main_loop_new(nullptr);

  app.filter = pw_filter_new_simple(
      pw_main_loop_get_loop(app.loop), "Background music",
      pw_properties_new(PW_KEY_MEDIA_TYPE, "Audio", PW_KEY_MEDIA_CATEGORY,
                        "Filter", PW_KEY_MEDIA_ROLE, "DSP", PW_KEY_NODE_PASSIVE,
                        "follow", nullptr),
      &filter_events, &app);

  auto add_port = [&](pw_direction dir, const char *name) -> Port * {
    return static_cast<Port *>(pw_filter_add_port(
        app.filter, dir, PW_FILTER_PORT_FLAG_MAP_BUFFERS, sizeof(Port),
        pw_properties_new(PW_KEY_FORMAT_DSP, "32 bit float mono audio",
                          PW_KEY_PORT_NAME, name, nullptr),
        nullptr, 0));
  };

  app.in_a = add_port(PW_DIRECTION_INPUT, "input_a");
  app.in_b = add_port(PW_DIRECTION_INPUT, "input_b");
  app.out_a = add_port(PW_DIRECTION_OUTPUT, "output_a");
  app.out_b = add_port(PW_DIRECTION_OUTPUT, "output_b");

  if (pw_filter_connect(app.filter, PW_FILTER_FLAG_RT_PROCESS, nullptr, 0) <
      0) {
    std::fprintf(stderr, "pw_filter_connect failed\n");
    return 1;
  }

  stopping.clear();
  std::thread t(print_rate, &app);
  t.detach();

  pw_main_loop_run(app.loop);
  stopping.test_and_set();

  pw_filter_destroy(app.filter);
  pw_main_loop_destroy(app.loop);
  pw_deinit();
  return 0;
}
