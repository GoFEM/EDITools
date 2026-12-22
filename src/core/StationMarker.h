#pragma once

#include <cstdint>
#include <string>
#include <tuple>

// Project display metadata. Shape ids are stable in the optional workspace
// field. Default leaves the normal symbol of each view unchanged.
struct StationMarker {
  enum class Shape { Default = 0, Circle = 1, Square = 2, Triangle = 3,
                     Diamond = 4, InvertedTriangle = 5, Star = 6 };
  static constexpr int minSize = 4, maxSize = 16, maxLabelLength = 40;
  Shape shape = Shape::Default;
  std::uint32_t rgb = 0;
  int size = 5;
  std::string label;

  bool custom() const { return shape != Shape::Default; }
  auto fields() const { return std::tie(label, shape, rgb, size); }
  bool operator==(const StationMarker &other) const { return fields() == other.fields(); }
  bool operator<(const StationMarker &other) const { return fields() < other.fields(); }
};
