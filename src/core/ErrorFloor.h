#pragma once

#include <limits>

namespace ErrorFloor {
// Thresholds are applied to the reported scalar standard errors, before
// flooring or propagating them to apparent resistivity, phase and Phi.
struct Options {
  double fraction = 0.;
  double impedanceAbove = std::numeric_limits<double>::infinity(); // ohms
  double tipperAbove = std::numeric_limits<double>::infinity();    // dimensionless
  bool keepReplacements = false;
  double replacementPeriod = 0.; // zero selects every period, in seconds
  void validate() const;
};

struct Sample {
  double period, reported, current;
  double reference; // |Zxy| or |Zyx| in the same row, 1 for tipper
  bool tipper;

  bool replaced() const;
  bool selected(const Options &options) const;
  double adjusted(const Options &options) const;
};
}
