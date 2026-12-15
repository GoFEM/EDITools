#include "core/AutoMask.h"
#include "core/MTSurveyData.h"
#include "core/AutoMaskSeries.h"
#include "core/AutoMaskSpatial.h"
#include "core/AutoMaskPeriod.h"
#include "core/SurveyGeometry.h"
#include <algorithm>

namespace AutoMask {
Options preset(Preset value) {
  Options options;
  if(value == Preset::Conservative) {
    options.threshold = {{4., 4., 4., 1.25, 4.}};
    options.highConfidence = 82;
  } else if(value == Preset::Aggressive) {
    options.threshold = {{2.5, 2.5, 2.5, .75, 2.5}};
    options.highConfidence = 55;
  }
  return options;
}

Preset matchingPreset(const Options &options) {
  for(auto value : {Preset::Conservative, Preset::Balanced, Preset::Aggressive}) {
    const auto p = preset(value);
    if(p.threshold == options.threshold && p.highConfidence == options.highConfidence &&
       p.minimumFlags == options.minimumFlags && p.multiscale == options.multiscale &&
       p.empiricalScatter == options.empiricalScatter) return value;
  }
  return Preset::Custom;
}

const char *presetName(Preset value) {
  switch(value) {
    case Preset::Conservative: return "Conservative";
    case Preset::Balanced: return "Balanced";
    case Preset::Aggressive: return "Aggressive";
    default: return "Custom";
  }
}

const char *confidenceName(Confidence value) {
  switch(value) {
    case Confidence::High: return "High";
    case Confidence::Suspicious: return "Suspicious";
    case Confidence::LikelyGeological: return "Likely geological";
    default: return "Clear";
  }
}

namespace {
using namespace detail;
Curve samples(const MTStationData &station, unsigned c) {
  const RealDataType first[]{RhoZxy, RhoZyx, RealTzx, RealTzy}, second[]{PhsZxy, PhsZyx, ImagTzx, ImagTzy}; Curve result;
  for(unsigned i = 0; i < station.frequencies().size(); ++i) {
    const double f = station.frequencies()[i], p = 1. / f;
    if(!std::isfinite(f) || f <= 0. || !std::isfinite(p) || p <= 0.) continue;
    Sample s; s.frequency = f; s.period = p;
    double value, e;
    if(station.scalar_value(first[c], i, value, e) && (c >= 2 || value > 0.)) { s.value[0] = value; s.errors[0] = e; }
    if(station.scalar_value(second[c], i, value, e)) { s.value[1] = value; s.errors[1] = e; }
    result.push_back(s);
  }
  std::sort(result.begin(), result.end(), [](const Sample &a, const Sample &b) { return a.period < b.period; });
  return result;
}
struct RhoResidual {
  double score = NAN;
  unsigned runLength = 0;
};

std::vector<RhoResidual> rhoResiduals(const Curve &curve, const ImpedanceAnalysis::RhoPlusResult &fit,
                                      const Options &options) {
  // The fit omits masked and unusable samples. Match back to the full sorted
  // period grid so neither of those gaps can join separate runs.
  std::vector<RhoResidual> result(curve.size());
  std::size_t j = 0;
  for(std::size_t i = 0; i < curve.size(); ++i) {
    while(j < fit.observed.size() && fit.observed[j].period < curve[i].period) ++j;
    if(j < fit.observed.size() && fit.observed[j].period == curve[i].period)
      result[i].score = std::max(std::abs(fit.rhoResidual[j]), std::abs(fit.phaseResidual[j]));
  }
  const auto flagged = [&](std::size_t i) {
    return std::isfinite(result[i].score) && result[i].score > options.threshold[0];
  };
  for(std::size_t i = 0; i < curve.size();) {
    if(!flagged(i)) { ++i; continue; }
    const auto first = i++;
    while(i < curve.size() && flagged(i) && adjacent(curve[i-1], curve[i], options.maximumGapRatio)) ++i;
    for(auto k = first; k < i; ++k) result[k].runLength = i - first;
  }
  return result;
}

// Poor precision is distinct from a large normalized residual: a noisy datum
// can agree with almost any model when its propagated uncertainty is large.
double errorRatio(const Sample &sample, unsigned k, const Options &options, bool tipper) {
  if(!channelValid(sample, k)) return NAN;
  if(tipper) return sample.errors[k] / options.maximumTipperError;
  if(k == 1) return sample.errors[1] / options.maximumPhaseError;
  return (sample.errors[0] / sample.value[0]) / options.maximumRelativeRhoError;
}

bool uncertaintyTest(Point &point, const Curve &curve, unsigned i, const Options &options, bool tipper) {
  const auto &s = curve[i];
  unsigned strongest = 0;
  for(unsigned k = 0; k < 2; ++k) {
    const double ratio = errorRatio(s, k, options, tipper);
    if(std::isfinite(ratio) && (!std::isfinite(point.scores[3]) || ratio > point.scores[3])) {
      point.scores[3] = ratio;
      strongest = k;
    }
  }
  if(tipper) {
    point.details[3] = "Real error " + number(s.errors[0]) + ", imaginary error " + number(s.errors[1]) +
      ". Absolute limit " + number(options.maximumTipperError*options.threshold[3]) + ". Zero tippers are valid.";
  } else {
    const double relative = errorRatio(s, 0, options, false) * options.maximumRelativeRhoError;
    point.details[3] = "Resistivity error " + (std::isfinite(relative) ? number(100.*relative) + "%" : "unavailable") +
      ", phase error " + (channelValid(s, 1) ? number(s.errors[1]) + " degrees" : "unavailable") +
      ". Limits are " + number(100.*options.maximumRelativeRhoError*options.threshold[3]) + "% and " +
      number(options.maximumPhaseError*options.threshold[3]) + " degrees.";
  }
  if(!(point.scores[3] > options.threshold[3])) return false;
  // Look for three consecutive exceedances in the same channel, including
  // the tested period. Do not propagate evidence to a below-limit sample.
  const auto high = [&](unsigned j) {
    const double ratio = errorRatio(curve[j], strongest, options, tipper);
    return std::isfinite(ratio) && ratio > options.threshold[3];
  };
  unsigned first = i, last = i;
  while(first && i-first < 2 && adjacent(curve[first-1], curve[first], options.maximumGapRatio) && high(first-1)) --first;
  while(last+1 < curve.size() && last-first < 2 && adjacent(curve[last], curve[last+1], options.maximumGapRatio) && high(last+1)) ++last;
  if(last-first < 2) return false;
  point.details[3] += " The same error exceeds its limit for at least three consecutive periods.";
  return true;
}

// This is an ordinal decision rule, not a probability. The period, spatial,
// Rho+ and band tests all depend on the same response. Use the strongest
// deviation and a bounded bonus for corroboration, never their sum.
void classify(Point &p, const Options &options, bool sustainedError, bool elevatedBandErrors) {
  if(!p.votes()) {
    if(p.spatialUnsupported || (p.flagged[0] && !p.spatialContext)) {
      p.confidence = Confidence::Suspicious;
      p.reason = p.spatialUnsupported ? "Insufficient matched periods for a local spatial trend."
                                      : "Rho+ misfit without an eligible supporting check.";
    } else if(p.spatialContext) {
      p.confidence = Confidence::LikelyGeological;
      p.reason = "Neighbour offset follows the local trend.";
    }
    return;
  }
  const auto strength = [&](unsigned k) {
    return static_cast<unsigned>(std::lround(35. * std::min(1., p.scores[k]/options.threshold[k] - 1.)));
  };
  unsigned response = 0;
  if(p.flagged[1]) {
    response = 50 + strength(1) + 5 * (p.periodSupport-1);
    if(p.periodWindows > 1 && p.periodSupport == 1) response -= 20;
    p.reason = "Period outlier in " + std::to_string(p.periodSupport) + "/" +
      std::to_string(p.periodWindows) + " windows.";
  }
  if(p.flagged[2]) {
    response = std::max(response, 50 + strength(2));
    p.reason += " Local neighbour disagreement.";
  }
  if(p.flagged[4]) {
    response = std::max(response, 55 + strength(4) + (elevatedBandErrors ? 5 : 0));
    p.reason += " Repeated reversals.";
  }
  const unsigned related = p.votes() - unsigned(p.flagged[3]);
  if(p.flagged[0] && !p.rhoReviewOnly()) p.reason += " Isolated Rho+ misfit.";
  if(related > 1) response += std::min(10u, 5*(related-1));
  if(p.flagged[3]) {
    response = std::max(response, 60 + strength(3) + (sustainedError ? 5 : 0)) + (related ? 15 : 0);
    p.reason += sustainedError ? " Sustained high uncertainty." : " Elevated uncertainty.";
  }
  p.evidence = std::min(100u, response);
  p.candidate = p.evidence >= options.highConfidence && p.votes() >= options.minimumFlags;
  p.confidence = p.candidate ? Confidence::High : Confidence::Suspicious;
  if(!p.reason.empty() && p.reason.front() == ' ') p.reason.erase(0, 1);
  p.reason += " Score " + std::to_string(p.evidence) + " (minimum " + std::to_string(options.highConfidence) +
    "). Flags " + std::to_string(p.votes()) + " (minimum " + std::to_string(options.minimumFlags) + ").";
}
}
bool Point::rhoReviewOnly() const {
  return flagged[0] && (rhoRunLength > 1 || std::none_of(flagged.begin()+1, flagged.end(), [](bool f) { return f; }));
}
unsigned Point::votes() const {
  return std::count(flagged.begin(), flagged.end(), true) - unsigned(rhoReviewOnly());
}

Result analyse(const MTSurveyData &survey, const std::set<std::string> &targets,
               const Options &options, const std::function<bool(unsigned, unsigned)> &progress) {
  for(double threshold : options.threshold) if(!error(threshold)) throw std::invalid_argument("Thresholds must be finite and positive.");
  if(!std::isfinite(options.maximumGapRatio) || options.maximumGapRatio <= 1. || !error(options.radiusKm) ||
     !std::isfinite(options.periodTolerance) || options.periodTolerance < 0. || options.periodTolerance > .1 ||
     !error(options.minimumPhaseDifference) || options.minimumPhaseDifference > 180. ||
     !error(options.phaseAgreement) || options.phaseAgreement > 60. || options.neighbours < 3 ||
     !error(options.maximumTipperError) || !error(options.minimumTipperDifference) || !error(options.tipperAgreement) ||
     !error(options.maximumRelativeRhoError) || !error(options.maximumPhaseError) ||
     options.minimumFlags < 1 || options.minimumFlags > criterionCount ||
     options.highConfidence < 1 || options.highConfidence > 100)
    throw std::invalid_argument("Invalid auto-masking settings.");
  for(const auto &name : targets) if(!survey.is_station_present(name)) throw std::invalid_argument("Selected station is no longer present.");
  Result result; unsigned done = 0;
  const auto cancelled = [&] { return progress && !progress(done, targets.size()); };
  // Previews need only the current site and its nearest enabled neighbours.
  // Cache their sorted curves for other targets in the same batch.
  const auto names = options.criteria[2] ? survey.get_stations_names() : std::vector<std::string>{};
  std::map<std::string, std::array<Curve, 4>> curves;
  const auto prepare = [&](const std::string &name) {
    if(curves.count(name)) return;
    auto &site = curves[name];
    const auto &station = survey.get_station_data(name);
    for(unsigned c = 0; c < options.components.size(); ++c)
      if(options.components[c]) site[c] = samples(station, c);
  };
  for(const auto &name : targets) {
    if(cancelled()) return {{}, 0, true};
    const auto &station = survey.get_station_data(name);
    if(!station.active()) { ++result.disabled; ++done; continue; }
    std::vector<std::pair<double, std::string>> neighbours;
    for(const auto &other : names) {
      const auto &reference = survey.get_station_data(other);
      if(other == name || !reference.active()) continue;
      const double km = SurveyGeometry::distance(station.position(), reference.position());
      if(km <= options.radiusKm) neighbours.emplace_back(km, other);
    }
    const auto count = std::min<std::size_t>(neighbours.size(), options.neighbours);
    std::partial_sort(neighbours.begin(), neighbours.begin() + count, neighbours.end());
    neighbours.resize(count);
    prepare(name);
    for(const auto &other : neighbours) {
      if(cancelled()) return {{}, 0, true};
      prepare(other.second);
    }
    for(unsigned c = 0; c < options.components.size(); ++c) if(options.components[c]) {
      if(cancelled()) return {{}, 0, true};
      const auto &curve = curves.at(name)[c]; const bool tipper = c >= 2;
      std::vector<const Curve *> references;
      for(const auto &other : neighbours) references.push_back(&curves.at(other.second)[c]);
      const auto bands = options.criteria[4] ? noisyBands(curve, options, tipper) : std::vector<Band>{};
      std::vector<RhoResidual> rho; std::string rhoStatus = "Disabled.";
      if(options.criteria[0] && tipper) rhoStatus = "Rho+ does not apply to tippers.";
      if(options.criteria[0] && !tipper) try {
        const auto fit = ImpedanceAnalysis::rhoPlus(ImpedanceAnalysis::curve(station, c == 0 ? ImpedanceAnalysis::Quantity::XY : ImpedanceAnalysis::Quantity::YX), options.rhoPlus);
        if(!fit.converged || !fit.gridStable) rhoStatus = "Provisional rho+ fit; excluded from automatic masking.";
        else {
          rhoStatus = "Largest absolute log-resistivity or phase residual from a stable Rho+ fit.";
          rho = rhoResiduals(curve, fit, options);
        }
      } catch(const std::exception &e) { rhoStatus = e.what(); }
      for(unsigned i = 0; i < curve.size(); ++i) {
        if(i % 64 == 0 && cancelled()) return {{}, 0, true};
        const auto &s = curve[i]; if(!std::isfinite(s.value[0]) && !std::isfinite(s.value[1])) continue;
        Point point; point.station = name; point.component = std::array<RealDataType, 4>{{RealZxy, RealZyx, RealTzx, RealTzy}}[c]; point.frequency = s.frequency;
        point.details.fill("Disabled."); point.details[0] = rhoStatus;
        if(!rho.empty()) {
          point.scores[0] = rho[i].score;
          point.rhoRunLength = rho[i].runLength;
          if(!std::isfinite(rho[i].score)) point.details[0] = "Sample lacks usable complex impedance or positive propagated errors.";
        }
        if(options.criteria[1]) periodTest(point, curve, i, options, tipper);
        if(options.criteria[2]) spatialTest(point, curve, i, references, options, tipper);
        const bool sustainedError = options.criteria[3] && uncertaintyTest(point, curve, i, options, tipper);
        if(options.criteria[4]) bandTest(point, bands[i], tipper);
        point.flagged[0] = point.rhoRunLength > 0;
        for(unsigned k : {1u, 3u, 4u})
          point.flagged[k] = std::isfinite(point.scores[k]) && point.scores[k] > options.threshold[k];
        if(point.rhoRunLength > 1)
          point.details[0] += " Review only. " + std::to_string(point.rhoRunLength) +
            " consecutive periods exceed the threshold. This may reflect geological structure.";
        else if(point.flagged[0])
          point.details[0] += point.rhoReviewOnly() ? " Isolated. Review only because no other check flagged this point."
                                                   : " Isolated. Another check supports this flag.";
        classify(point, options, sustainedError, options.criteria[4] && bands[i].elevatedErrors);
        result.points.push_back(std::move(point));
      }
    }
    ++done;
  }
  if(cancelled()) return {{}, 0, true};
  return result;
}

const char *componentName(RealDataType component) {
  switch(component) { case RealZxy: return "XY"; case RealZyx: return "YX"; case RealTzx: return "Tzx"; case RealTzy: return "Tzy"; default: return "?"; }
}
Edits maskPlan(const MTSurveyData &survey, const std::vector<Point> &points,
               const std::vector<bool> &checked, bool pairDiagonals, bool linkTensorMasks) {
  if(checked.size() != points.size()) throw std::invalid_argument("Mask selection size mismatch.");
  std::map<std::string, std::set<std::pair<RealDataType, double>>> unique;
  for(unsigned i = 0; i < points.size(); ++i) if(checked[i]) {
    const auto &p = points[i]; auto &changes = unique[p.station];
    for(auto type: MTStationData::mask_edit_types(p.component, linkTensorMasks, pairDiagonals))
      changes.emplace(type, p.frequency);
  }
  Edits result;
  for(const auto &entry : unique) {
    const auto &station = survey.get_station_data(entry.first);
    const auto z = station.impedance_mask(true), pt = station.phase_tensor_mask(true), t = station.tipper_mask(true);
    for(const auto &change : entry.second) {
      const auto &f = station.frequencies(); const auto found = std::find(f.begin(), f.end(), change.second);
      const auto &mask = change.first == RealTzx || change.first == RealTzy ? t : change.first >= PTxx && change.first <= PTyy ? pt : z;
      if(found != f.end() && mask[type_to_column_table.at(change.first)][found-f.begin()]) result[entry.first].push_back(change);
    }
  }
  return result;
}
void apply(MTSurveyData &survey, const Edits &edits) {
  for(const auto &entry : edits) for(const auto &edit : entry.second)
    survey.get_station_data(entry.first).set_data_mask(edit.first, edit.second, false);
}
}
