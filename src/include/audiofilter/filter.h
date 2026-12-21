#ifndef AUDIOFILTER_M_FILTER_H
#define AUDIOFILTER_M_FILTER_H
#include <tuple>
/*
 * audiofilter/filter.h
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

namespace audiofilter {

template<typename T>
struct filter_single {
  virtual T apply(const T &value) noexcept = 0;
  virtual ~filter_single() = default;
};

template<typename T>
filter_single<T> &identity() {
  struct identity : public filter_single<T> {
    T apply(const T &value) noexcept final { return value; }
  } static instance;
  return instance;
}

} // namespace audiofilter

#endif // AUDIOFILTER_M_FILTER_H
