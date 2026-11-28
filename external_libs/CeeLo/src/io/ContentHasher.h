#ifndef CEELO_IO_CONTENT_HASHER_H
#define CEELO_IO_CONTENT_HASHER_H
/* CeeLo: a Monte Carlo photon-transport library for computing gamma-ray
 and X-ray detector efficiency - developed as part of InterSpec.

 Copyright 2026 National Technology & Engineering Solutions of Sandia, LLC
 (NTESS). Under the terms of Contract DE-NA0003525 with NTESS, the U.S.
 Government retains certain rights in this software.
 For questions contact William Johnson via email at wcjohns@sandia.gov, or
 alternative emails of interspec@sandia.gov.

 This library is free software; you can redistribute it and/or
 modify it under the terms of the GNU Lesser General Public
 License as published by the Free Software Foundation; either
 version 2.1 of the License, or (at your option) any later version.

 This library is distributed in the hope that it will be useful,
 but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 Lesser General Public License for more details.

 You should have received a copy of the GNU Lesser General Public
 License along with this library; if not, write to the Free Software
 Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */

/// @file ContentHasher.h
/// @brief A 64-bit FNV-1a hash whose value is the same on every platform.

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

namespace ceelo {

/// 64-bit FNV-1a over a sequence of values, whose result depends only on the values - not on the
/// platform's byte order or word size, the compiler, or the standard library - so it can identify
/// persisted content across machines (DetectorResponse::content_hash, and InterSpec's detector hash).
///
/// Each value is fed as a fixed-width little-endian byte sequence: integers as 64 bits, numbers as
/// their IEEE-754 double bit pattern with -0 taken as +0 and every NaN as one NaN, a flag as one byte.
/// A variable-length field is preceded by its length, and an optional part should contribute nothing
/// when absent and a #tag naming it ahead of its content when present - so a field added later,
/// absent from all existing content, leaves its hashes unchanged.
class ContentHasher {
public:
    /// Names the optional part whose content follows; unique within the content.
    void tag(const char* name) { text(name); }
    void flag(const bool b) { byte(b ? 1 : 0); }
    void integer(const int64_t v) { little_endian(static_cast<uint64_t>(v)); }
    void number(double v) {
        if (v == 0.0) v = 0.0;  // -0 as +0: the same quantity
        if (std::isnan(v)) v = std::numeric_limits<double>::quiet_NaN();  // a payload is not content
        uint64_t bits;
        std::memcpy(&bits, &v, sizeof(bits));
        little_endian(bits);
    }
    void numbers(const std::vector<double>& v) {
        integer(static_cast<int64_t>(v.size()));
        for (const double d : v) number(d);
    }
    void text(const std::string& s) {
        integer(static_cast<int64_t>(s.size()));
        for (const char c : s) byte(static_cast<unsigned char>(c));
    }
    uint64_t value() const { return h_; }

private:
    void byte(const unsigned char c) {
        h_ ^= c;
        h_ *= 1099511628211ULL;
    }
    void little_endian(const uint64_t v) {
        for (int i = 0; i < 8; ++i) byte(static_cast<unsigned char>((v >> (8 * i)) & 0xFF));
    }
    uint64_t h_ = 14695981039346656037ULL;
};

} // namespace ceelo

#endif // CEELO_IO_CONTENT_HASHER_H
