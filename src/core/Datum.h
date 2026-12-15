/*
 * The EDI Tools application.
 *
 * Copyright (C) 2024 Alexander Grayver
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#pragma once

#include <string>

// Numeric codes are shared with GoFEM files and saved project archives.
enum RealDataType {
    RhoZxx = 101, PhsZxx = 102,
    RhoZxy = 103, PhsZxy = 104,
    RhoZyx = 105, PhsZyx = 106,
    RhoZyy = 107, PhsZyy = 108,
    RealZxx = 111, ImagZxx = 112,
    RealZxy = 113, ImagZxy = 114,
    RealZyx = 115, ImagZyx = 116,
    RealZyy = 117, ImagZyy = 118,
    log10RhoZxx = 122, log10RhoZxy = 123,
    log10RhoZyx = 124, log10RhoZyy = 125,
    PTxx = 126, PTxy = 127,
    PTyx = 128, PTyy = 129,
    RealTzx = 133, ImagTzx = 134,
    RealTzy = 135, ImagTzy = 136,
    InvalidType = 999
};

namespace Datum {
RealDataType convert_string_to_type(const std::string &code);
std::string convert_type_to_string(RealDataType type);
RealDataType get_complex_complement(RealDataType type);
}
