#pragma once
#include "core/AutoMask.h"
#include <algorithm>
#include <sstream>

namespace AutoMask {
namespace detail {
struct Sample {
  double period, frequency;
  std::array<double, 2> value{{NAN, NAN}}, errors{{NAN, NAN}};
  unsigned index = 0;
  bool masked = false;
  SourceSample source;
};
using Curve = std::vector<Sample>;
inline bool error(double e) { return std::isfinite(e) && e > 0.; }
inline bool channelValid(const Sample &s, unsigned channel) { return std::isfinite(s.value[channel]) && error(s.errors[channel]); }
inline double median(std::vector<double> values) {
  std::sort(values.begin(), values.end()); const auto n = values.size();
  return n % 2 ? values[n/2] : .5*values[n/2-1] + .5*values[n/2];
}
inline double spread(const std::vector<double> &values) {
  const double centre = median(values); std::vector<double> residuals;
  for(double value : values) residuals.push_back(std::abs(value - centre));
  return 1.4826 * median(residuals);
}
inline std::string number(double value) { std::ostringstream out; out.precision(4); out << value; return out.str(); }
inline bool adjacent(const Sample &a, const Sample &b, double maximumGapRatio) {
  const double ratio = b.period / a.period;
  return ratio > 1. + 1e-12 && ratio <= maximumGapRatio;
}

// Theil-Sen line evaluated at the target (x = 0). Callers supply distinct log periods.
struct Trend { double prediction, scatter; };
inline Trend robustTrend(const std::vector<double> &x, const std::vector<double> &y) {
  std::vector<double> slopes, intercepts;
  for(unsigned a = 0; a < x.size(); ++a) for(unsigned b = a+1; b < x.size(); ++b)
    slopes.push_back((y[b]-y[a])/(x[b]-x[a]));
  const double slope = median(slopes);
  for(unsigned j = 0; j < x.size(); ++j) intercepts.push_back(y[j]-slope*x[j]);
  return {median(intercepts), spread(intercepts)};
}
}
}
