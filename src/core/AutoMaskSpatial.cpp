#include "core/AutoMaskSpatial.h"
#include "core/PhaseStatistics.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>

namespace AutoMask {
namespace detail {
namespace {
bool usable(const Sample &sample, bool tipper) {
  return channelValid(sample, 1) && (!tipper || channelValid(sample, 0));
}

const Sample *match(const Curve &curve, double period, double tolerance) {
  const double low = period / (1. + tolerance), high = period * (1. + tolerance);
  const auto first = std::lower_bound(curve.begin(), curve.end(), low,
                                      [](const Sample &s, double p) { return s.period < p; });
  if(first == curve.end() || first->period > high) return nullptr;
  const auto next = std::next(first);
  return next != curve.end() && next->period <= high ? nullptr : &*first;
}

// Require the match in both directions. Two close target periods must not
// silently share the same reference measurement.
const Sample *pairedSample(const Curve &target, unsigned i, const Curve &reference, double tolerance) {
  const auto *other = match(reference, target[i].period, tolerance);
  return other && match(target, other->period, tolerance) == &target[i] ? other : nullptr;
}

struct Difference {
  std::array<double, 2> value{}, error{};
};

double difference(double a, double b, bool tipper) {
  return tipper ? a - b : std::remainder(a - b, 360.);
}

// Use only the four flanking differences to predict the usual offset between
// these stations. Neither the fit nor the phase unwrapping sees the test datum.
bool removeTrend(Difference &residual, const Curve &curve, unsigned i, const Curve &reference,
                 const std::vector<double> &x, const Options &options, bool tipper) {
  const std::array<unsigned, 4> indices{{i - 2, i - 1, i + 1, i + 2}};
  std::array<const Sample *, 4> anchors;
  for(unsigned j = 0; j < indices.size(); ++j) {
    anchors[j] = pairedSample(curve, indices[j], reference, options.periodTolerance);
    if(!anchors[j] || !usable(*anchors[j], tipper)) return false;
  }
  // A more densely sampled reference may have extra periods. Do not bridge
  // a mask, an unusable sample or a large gap anywhere inside its window.
  for(auto p = anchors.front(); p < anchors.back(); ++p)
    if(!usable(*p, tipper) || !adjacent(*p, p[1], options.maximumGapRatio)) return false;

  std::vector<double> y(4), errors(4);
  for(unsigned k = tipper ? 0 : 1; k < 2; ++k) {
    for(unsigned j = 0; j < indices.size(); ++j) {
      const auto &s = curve[indices[j]];
      y[j] = difference(s.value[k], anchors[j]->value[k], tipper);
      if(!std::isfinite(y[j])) return false;
      if(!tipper && j) {
        const double step = std::remainder(y[j] - y[j-1], 360.);
        if(std::abs(step) == 180.) return false; // ambiguous unwrapping
        y[j] = y[j-1] + step;
      }
      errors[j] = std::hypot(s.errors[k], anchors[j]->errors[k]);
    }
    const auto fit = robustTrend(x, y);
    residual.value[k] = difference(residual.value[k], fit.prediction, tipper);
    const double predictionError = std::hypot(median(errors), options.empiricalScatter ? fit.scatter : 0.);
    residual.error[k] = std::hypot(residual.error[k], predictionError);
    if(!std::isfinite(residual.value[k]) || !std::isfinite(residual.error[k])) return false;
  }
  return true;
}

struct Comparison {
  unsigned agreeing = 0;
  double departure = NAN, score = NAN;
  bool high = false;
};

Comparison compare(const std::vector<Difference> &differences, const Sample &sample,
                   const Options &options, bool tipper) {
  if(differences.size() < 3) return {};
  Comparison result;
  std::array<std::vector<double>, 2> values, errors;
  for(const auto &d : differences)
    for(unsigned k = tipper ? 0 : 1; k < 2; ++k) {
      values[k].push_back(d.value[k]);
      errors[k].push_back(d.error[k]);
    }
  std::array<double, 2> centre{};
  if(tipper) {
    centre = {{median(values[0]), median(values[1])}};
    for(const auto &d : differences)
      if(std::hypot(d.value[0] - centre[0], d.value[1] - centre[1]) <= options.tipperAgreement)
        ++result.agreeing;
    if(result.agreeing < 3 || result.agreeing < .75 * differences.size()) return {};
    result.departure = std::hypot(centre[0], centre[1]);
  } else {
    if(!PhaseStatistics::consensus(values[1], options.phaseAgreement, centre[1], result.agreeing))
      return {};
    result.departure = std::abs(centre[1]);
    for(auto &value : values[1]) value = std::remainder(value - centre[1], 360.);
  }
  // The target error is shared by all pairs. More neighbours cannot average
  // it away. Retain spatial dispersion even when the trend scatter is disabled.
  result.score = 0.;
  for(unsigned k = tipper ? 0 : 1; k < 2; ++k) {
    const double sigma = std::hypot(sample.errors[k], std::hypot(median(errors[k]), spread(values[k])));
    result.score = std::max(result.score, std::abs(centre[k]) / sigma);
  }
  if(!std::isfinite(result.score)) return {};
  result.high = result.score > options.threshold[2] &&
                result.departure >= (tipper ? options.minimumTipperDifference : options.minimumPhaseDifference);
  return result;
}
}

void spatialTest(Point &point, const Curve &curve, unsigned i, const std::vector<const Curve *> &references,
                 const Options &options, bool tipper) {
  const auto &target = curve[i];
  point.scores[2] = NAN;
  point.flagged[2] = point.spatialContext = point.spatialUnsupported = false;
  point.details[2] = "Needs three neighbours and 75% agreement on trends with two usable matched periods on each side.";
  if(references.size() < 3 || !usable(target, tipper) ||
     match(curve, target.period, options.periodTolerance) != &target) return;

  std::vector<double> x;
  if(i >= 2 && i + 2 < curve.size()) {
    for(unsigned j = i - 2; j <= i + 2; ++j) {
      if(!usable(curve[j], tipper) || (j > i - 2 && !adjacent(curve[j-1], curve[j], options.maximumGapRatio)) ||
         match(curve, curve[j].period, options.periodTolerance) != &curve[j]) break;
      if(j != i) x.push_back(std::log(curve[j].period / target.period));
    }
  }

  std::vector<Difference> raw, corrected;
  raw.reserve(references.size());
  corrected.reserve(references.size());
  for(const auto *reference : references) {
    const auto *other = pairedSample(curve, i, *reference, options.periodTolerance);
    if(!other || !usable(*other, tipper)) continue;
    Difference offset;
    for(unsigned k = tipper ? 0 : 1; k < 2; ++k) {
      offset.value[k] = difference(target.value[k], other->value[k], tipper);
      offset.error[k] = other->errors[k];
    }
    if(!std::isfinite(offset.value[0]) || !std::isfinite(offset.value[1])) continue;
    raw.push_back(offset);
    if(x.size() == 4 && removeTrend(offset, curve, i, *reference, x, options, tipper))
      corrected.push_back(offset);
  }

  const auto baseline = compare(raw, target, options, tipper);
  const auto local = compare(corrected, target, options, tipper);
  const std::string quantity = tipper ? "Complex tipper" : "Phase";
  const std::string unit = tipper ? "" : " degrees";
  if(std::isfinite(local.score)) {
    point.scores[2] = local.score;
    point.flagged[2] = local.high;
    point.spatialContext = baseline.high && !local.high;
    point.details[2] = quantity + " differs from the local offset trend by " +
      number(local.departure) + unit + ". " + std::to_string(local.agreeing) + "/" +
      std::to_string(corrected.size()) + " neighbours agree.";
    if(point.spatialContext)
      point.details[2] += " Raw offset " + number(baseline.departure) + unit +
                          " is consistent with the local trend and its uncertainty. No vote.";
  } else if(baseline.high) {
    point.scores[2] = baseline.score;
    point.spatialUnsupported = true;
    point.details[2] = quantity + " raw offset " + number(baseline.departure) + unit +
      ". Review only. Too few agreeing trends with two usable matched periods on each side.";
  }
}
}
}
