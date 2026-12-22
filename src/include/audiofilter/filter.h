#ifndef AUDIOFILTER_M_FILTER_H
#define AUDIOFILTER_M_FILTER_H
/*
 * audiofilter/filter.h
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

namespace audiofilter {

template<typename T>
struct filter_single {
  virtual T apply(const T &value) noexcept = 0;
  virtual ~filter_single() = default;
};

} // namespace audiofilter

#endif // AUDIOFILTER_M_FILTER_H
