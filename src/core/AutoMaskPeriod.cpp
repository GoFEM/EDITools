#include "core/AutoMaskPeriod.h"

namespace AutoMask {
namespace detail {
namespace {
// Keep amplitude and phase separate throughout. In particular, a wide-window
// phase residual cannot corroborate a narrow-window log-resistivity outlier.
struct Channel {
  unsigned k;
  bool tipper;
  const char *name() const {
    return tipper ? (k ? "Imaginary" : "Real") : (k ? "Phase" : "Log resistivity");
  }
  double sigma(const Sample &s) const {
    if(!channelValid(s, k)) return NAN;
    return tipper || k ? s.errors[k] : s.errors[k] / s.value[k];
  }
  double value(const Sample &s) const {
    return tipper || k ? s.value[k] : std::log(s.value[k]);
  }
  double difference(double a, double b) const {
    return !tipper && k ? std::remainder(a-b, 360.) : a-b;
  }
};

double residual(const Curve &curve, unsigned i, unsigned radius, Channel channel, const Options &options) {
  if(i < radius || i + radius >= curve.size()) return NAN;
  const auto &target = curve[i];
  std::vector<double> x, y, errors;
  for(unsigned j = i-radius; j <= i+radius; ++j) {
    const auto &s = curve[j];
    if(!error(channel.sigma(s)) ||
       (j > i-radius && !adjacent(curve[j-1], s, options.maximumGapRatio))) return NAN;
    if(j == i) continue;
    x.push_back(std::log(s.period / target.period));
    const double v = channel.value(s);
    if(!channel.tipper && channel.k && !y.empty()) {
      const auto step = channel.difference(v, y.back());
      if(std::abs(step) == 180.) return NAN;
      y.push_back(y.back() + step);
    } else y.push_back(v);
    errors.push_back(channel.sigma(s));
  }
  const auto trend = robustTrend(x, y);
  const double scale = std::hypot(channel.sigma(target),
    std::hypot(median(errors), options.empiricalScatter ? trend.scatter : 0.));
  return std::abs(channel.difference(channel.value(target), trend.prediction)) / scale;
}
}

void periodTest(Point &point, const Curve &curve, unsigned i, const Options &options, bool tipper) {
  std::string details;
  for(unsigned k = 0; k < 2; ++k) {
    Channel channel{k, tipper};
    unsigned support = 0, windows = 0;
    double local = NAN;
    for(unsigned radius : {2u, 3u, 5u}) {
      const double score = residual(curve, i, radius, channel, options);
      if(!std::isfinite(score)) break;
      if(!windows) {
        local = score;
        details += std::string(channel.name()) + " ";
      }
      ++windows;
      support += score > options.threshold[1];
      details += std::to_string(2*radius+1) + " pt " + number(score) + " sigma. ";
      if(!options.multiscale) break;
    }
    // Require a departure on the shortest scale. A curved but smooth
    // response can depart appreciably from a straight line over 11 periods.
    if(windows && (!std::isfinite(point.scores[1]) || local > point.scores[1])) {
      point.scores[1] = local;
      point.periodWindows = windows;
      point.periodSupport = support;
    }
  }
  point.details[1] = details.empty() ? "Needs two usable periods on each side without gaps." :
    details + "The five-point fit determines the flag. All fits exclude the tested point.";
}

// A spike on a steep slope can produce two reversals. Require at least
// three in one channel and leave the flanking samples alone.
std::vector<Band> noisyBands(const Curve &curve, const Options &options, bool tipper) {
  std::vector<Band> result(curve.size());
  for(unsigned k = 0; k < 2; ++k) {
    Channel channel{k, tipper};
    std::vector<double> turns(curve.size(), NAN);
    double previous = NAN;
    for(unsigned j = 1; j < curve.size(); ++j) {
      const auto &a = curve[j-1], &b = curve[j];
      if(!adjacent(a, b, options.maximumGapRatio) || !error(channel.sigma(a)) || !error(channel.sigma(b))) {
        previous = NAN;
        continue;
      }
      const double step = channel.difference(channel.value(b), channel.value(a)) /
                          std::hypot(channel.sigma(a), channel.sigma(b));
      if(std::isfinite(previous) && std::isfinite(step))
        turns[j-1] = previous * step < 0. ? std::min(std::abs(previous), std::abs(step)) : 0.;
      previous = step;
    }
    for(unsigned j = 0; j < turns.size();) {
      const auto first = j;
      while(j < turns.size() && turns[j] > options.threshold[4]) ++j;
      if(j == first) {
        if(std::isfinite(turns[j]) && !std::isfinite(result[j].score)) result[j].score = 0.;
        ++j;
        continue;
      }
      if(j-first < 3) {
        for(auto n = first; n < j; ++n) if(!std::isfinite(result[n].score)) result[n].score = 0.;
        continue;
      }
      // A sustained increase over both flanks strengthens an oscillating
      // band's evidence. An error increase alone belongs to uncertainty.
      std::vector<double> errors;
      for(auto n = first; n < j; ++n) errors.push_back(channel.sigma(curve[n]));
      const double flank = std::max(channel.sigma(curve[first-1]), channel.sigma(curve[j]));
      const bool elevated = median(errors) >= 2.*flank;
      for(auto n = first; n < j; ++n) {
        if(!std::isfinite(result[n].score) || turns[n] > result[n].score)
          result[n] = {turns[n], j-first, k, elevated};
      }
    }
  }
  return result;
}

void bandTest(Point &point, const Band &band, bool tipper) {
  point.bandLength = band.length;
  point.scores[4] = band.score;
  if(!band.length) {
    point.details[4] = "Needs at least three consecutive reversals with steps larger than the threshold in the same channel.";
    return;
  }
  point.details[4] = std::string(Channel{band.channel, tipper}.name()) + " reverses at " +
    std::to_string(band.length) + " consecutive periods. Smaller adjacent step is " + number(band.score) +
    " times the combined error." + (band.elevatedErrors ? " Errors also rise inside the band." : "");
}
}
}
