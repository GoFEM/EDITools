#include "core/AutoMaskBands.h"

namespace AutoMask {
namespace detail {
namespace {
using Segment = std::vector<const Sample *>;
std::vector<Segment> split(const Curve &curve, const Options &options) {
  std::vector<Segment> segments;
  bool barrier = true;
  for(const auto &s : curve) {
    if(s.masked) { barrier = true; continue; }
    if(!std::isfinite(s.value[0]) || s.value[0] <= 0. || !std::isfinite(s.value[1])) continue;
    if(barrier || !adjacent(*segments.back().back(), s, options.bandGapRatio)) segments.emplace_back();
    segments.back().push_back(&s);
    barrier = false;
  }
  return segments;
}

void sourceSupport(Finding &f, const Segment &segment, const Options &options) {
  unsigned extreme = 0, matched = 0, weak = 0;
  for(const auto *s : segment) {
    f.sourceHz.push_back(s->frequency);
    extreme += s->source.extreme;
    if(error(s->source.referenceError)) {
      ++matched;
      weak += s->source.referenceError >= s->source.signal;
    }
  }
  if(options.sourceErrors) {
    f.detail += " Extreme original errors " + std::to_string(extreme) + "/" + std::to_string(segment.size()) + ".";
    if(2 * extreme >= segment.size()) f.action = Action::Priority;
  }
  if(matched) {
    f.detail += " Main EDI error at least as large as |Z| at " + std::to_string(weak) + "/" +
      std::to_string(matched) + " matched periods.";
    if(2 * weak >= segment.size()) f.action = Action::Priority;
  } else if(options.references) f.detail += " Main EDI comparison unavailable.";
}

struct Line { double slope, rmse; };
Line fit(const std::vector<double> &x, const std::vector<double> &y, unsigned first, unsigned end) {
  double mx = 0., my = 0.;
  for(unsigned j = first; j < end; ++j) { mx += x[j]; my += y[j]; }
  mx /= end-first;
  my /= end-first;
  double xx = 0., xy = 0., ss = 0.;
  for(unsigned j = first; j < end; ++j) {
    xx += (x[j]-mx)*(x[j]-mx);
    xy += (x[j]-mx)*(y[j]-my);
  }
  const double slope = xy / xx;
  for(unsigned j = first; j < end; ++j) {
    const double residual = y[j]-my - slope*(x[j]-mx);
    ss += residual*residual;
  }
  return {slope, std::sqrt(ss / (end-first))};
}

enum class Shape { Ramp, Falling, NearField };
struct Window {
  Shape shape;
  unsigned first, end, count;
  Line rho, phase;
  double last;
};

void addShape(const Window &w, const Segment &segment, const Options &options, std::vector<Finding> &findings) {
  Finding f;
  f.scope = Scope::Band;
  f.support = w.count;
  f.tested = w.end-w.first;
  f.metric = w.phase.slope;
  f.threshold = 30.;
  if(w.shape == Shape::Falling) {
    f.code = "RAMP_FALLING_RHO";
    f.title = "Phase ramp and falling resistivity";
    f.detail = "Possible source coupling. ";
  } else if(w.shape == Shape::NearField) {
    f.code = "NEAR_FIELD";
    f.title = "Possible electric near-field response";
    f.detail = "Phase close to 0 modulo 180 degrees at 80% or more of each window. ";
    f.metric = w.rho.slope;
    f.threshold = .85;
  } else {
    f.code = "PHASE_RAMP";
    f.title = "Smooth phase ramp";
    f.detail = "Check nearby curves and acquisition conditions. ";
  }
  f.detail += std::to_string(w.count) + " window(s), " + std::to_string(w.end-w.first) +
    " distinct measurements. First window phase slope " + number(w.phase.slope) +
    " deg/decade, RMS " + number(w.phase.rmse) + " deg, end phase " + number(w.last) +
    " deg modulo 180. Log resistivity slope " + number(w.rho.slope) + ", RMS " + number(w.rho.rmse) + " decades.";
  sourceSupport(f, Segment(segment.begin()+w.first, segment.begin()+w.end), options);
  findings.push_back(std::move(f));
}
}

std::vector<Finding> shapeFindings(const Curve &curve, const Options &options, const Cancel &cancel) {
  std::vector<Finding> findings;
  for(const auto &segment : split(curve, options)) {
    if(segment.size() < options.bandSamples) continue;
    std::vector<double> x, rho, phase;
    for(const auto *s : segment) {
      x.push_back(std::log10(s->period));
      rho.push_back(std::log10(s->value[0]));
      phase.push_back(phase.empty() ? s->value[1] : phase.back() + std::remainder(s->value[1]-phase.back(), 360.));
    }
    std::vector<Window> windows;
    unsigned end = 0;
    for(unsigned i = 0; i + options.bandSamples <= x.size(); ++i) {
      if(i % 64 == 0 && cancel()) return {};
      end = std::max(end, i + options.bandSamples);
      while(end <= x.size() && x[end-1]-x[i] + 1.e-12 < options.bandDecades) ++end;
      if(end > x.size()) break;
      const auto a = fit(x, rho, i, end), b = fit(x, phase, i, end);
      const double last = std::fmod(std::fmod(phase[end-1], 180.)+180., 180.);
      Shape shape;
      if(std::abs(b.slope) >= 30. && std::abs(b.slope) <= 60. && b.rmse <= 3. && a.rmse <= .04)
        shape = b.slope > 0. && a.slope >= -1.2 && a.slope <= -.8 && last >= 80. && last <= 100. ?
          Shape::Falling : Shape::Ramp;
      else if(a.slope >= .85 && a.slope <= 1.15 && a.rmse <= .05 &&
              std::count_if(phase.begin()+i, phase.begin()+end,
                [](double p) { return std::abs(std::remainder(p, 180.)) <= 12.; }) >= .8*(end-i))
        shape = Shape::NearField;
      else continue;
      windows.push_back({shape, i, end, 1, a, b, last});
    }
    // A broad ramp overlapping the more specific source signature should
    // neither extend its endpoints nor supply a second independent finding.
    for(auto shape : {Shape::Falling, Shape::NearField, Shape::Ramp}) {
      std::vector<Window> merged;
      for(const auto &w : windows) {
        if(w.shape != shape) continue;
        if(shape == Shape::Ramp && std::any_of(windows.begin(), windows.end(), [&](const Window &other) {
          return other.shape == Shape::Falling && w.first < other.end && other.first < w.end;
        })) continue;
        if(!merged.empty() && w.first < merged.back().end) {
          merged.back().end = w.end;
          ++merged.back().count;
        } else merged.push_back(w);
      }
      for(const auto &w : merged) addShape(w, segment, options, findings);
    }
  }
  return findings;
}

void addShapeContext(std::vector<Finding> &findings, const std::vector<const std::vector<Finding> *> &nearby) {
  if(nearby.empty()) return;
  for(auto &f : findings) {
    unsigned shared = 0;
    for(const auto *other : nearby)
      shared += std::any_of(other->begin(), other->end(), [&](const Finding &g) {
        return g.code == f.code && g.sourceHz.front() >= f.sourceHz.back() && g.sourceHz.back() <= f.sourceHz.front();
      });
    f.detail += " Same pattern in overlapping periods at " + std::to_string(shared) + "/" +
      std::to_string(nearby.size()) + " nearby stations. Shared trends can be regional.";
  }
}

RhoScores fitBands(const MTStationData &station, unsigned c, const Curve &curve, const Options &options,
                   std::vector<Finding> &findings, const Cancel &cancel) {
  using namespace ImpedanceAnalysis;
  const auto q = c == 0 ? Quantity::XY : Quantity::YX;
  const bool separate = options.policy == Policy::Native && options.bandFits;
  const auto segments = separate ? split(curve, options) : std::vector<Segment>(1);
  RhoScores result;
  result.status = "Insufficient usable complex data for a stable Rho+ fit.";
  for(const auto &segment : segments) {
    if(cancel()) return {};
    std::vector<ImpedanceAnalysis::Sample> data;
    if(separate) {
      if(segment.size() < 3) continue;
      for(const auto *s : segment) data.push_back(sample(station, q, s->index));
    } else data = ImpedanceAnalysis::curve(station, q);
    RhoPlusResult fit;
    try { fit = rhoPlus(data, options.rhoPlus); }
    catch(const std::exception &e) { result.status = e.what(); continue; }
    if(!fit.converged || !fit.gridStable) {
      result.status = "Provisional Rho+ fit. Excluded from automatic masking.";
      continue;
    }
    unsigned high = 0;
    for(std::size_t j = 0; j < fit.observed.size(); ++j) {
      const auto score = std::max(std::abs(fit.rhoResidual[j]), std::abs(fit.phaseResidual[j]));
      result.scores.emplace(fit.observed[j].period, score);
      high += score > options.bandSigma;
    }
    const auto n = fit.observed.size();
    if(!separate || n < options.bandSamples || high < options.bandFraction*n ||
       std::log10(fit.observed.back().period/fit.observed.front().period) + 1.e-12 < options.bandDecades) continue;
    Finding f;
    f.scope = Scope::Band;
    f.code = "RHO_PLUS_BAND";
    f.title = "Sustained Rho+ misfit";
    f.support = high;
    f.tested = n;
    f.metric = double(high)/n;
    f.threshold = options.bandFraction;
    f.detail = "Stable band fit. " + std::to_string(high) + "/" + std::to_string(n) +
      " residuals exceed " + number(options.bandSigma) + " sigma. Normalized RMS " +
      number(fit.normalizedRms) + ". A 1-D misfit can reflect geological structure.";
    Segment observed;
    for(const auto *s : segment) if(result.scores.count(s->period)) observed.push_back(s);
    sourceSupport(f, observed, options);
    findings.push_back(std::move(f));
  }
  return result;
}

void groupFlags(const Curve &curve, const std::vector<Point> &points, const Options &options,
                std::vector<Finding> &findings) {
  for(unsigned k : {4u, 3u}) {
    for(unsigned i = 0; i < points.size();) {
      const auto flagged = [&](unsigned j) {
        const auto &p = points[j];
        return p.flagged[k] && (k != 3 || (p.uncertaintyReviewOnly && (p.component == RealTzx || p.component == RealTzy)));
      };
      if(!flagged(i)) { ++i; continue; }
      Finding f;
      f.code = k == 4 ? "REVERSALS" : "LOW_PRECISION";
      f.title = k == 4 ? "Repeated reversals" : "Tipper error above limit";
      f.action = k == 4 ? Action::Review : Action::LowPrecision;
      f.detail = points[i].details[k];
      f.threshold = options.threshold[k];
      f.metric = points[i].scores[k];
      do {
        f.sourceHz.push_back(curve[i++].frequency);
      } while(i < points.size() && flagged(i) && adjacent(curve[i-1], curve[i], options.maximumGapRatio));
      f.support = f.tested = f.sourceHz.size();
      f.scope = f.support > 1 ? Scope::Band : Scope::Point;
      findings.push_back(std::move(f));
    }
  }
}
}
}
