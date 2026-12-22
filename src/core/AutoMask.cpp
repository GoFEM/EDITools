#include "core/AutoMask.h"
#include "core/MTSurveyData.h"
#include "core/AutoMaskSeries.h"
#include "core/AutoMaskSpatial.h"
#include "core/AutoMaskPeriod.h"
#include "core/AutoMaskBands.h"
#include "core/AutoMaskSource.h"
#include "core/AutoMaskTipper.h"
#include "core/PolarityAnalysis.h"
#include "core/PhaseStatistics.h"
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
    case Confidence::LowPrecision: return "Low precision";
    default: return "Clear";
  }
}

namespace {
using namespace detail;
Curve samples(const MTStationData &station, unsigned c) {
  const RealDataType first[]{RhoZxy, RhoZyx, RealTzx, RealTzy}, second[]{PhsZxy, PhsZyx, ImagTzx, ImagTzy}; Curve result;
  const auto masks = c < 2 ? station.impedance_mask() : station.tipper_mask();
  for(unsigned i = 0; i < station.frequencies().size(); ++i) {
    const double f = station.frequencies()[i], p = 1. / f;
    if(!std::isfinite(f) || f <= 0. || !std::isfinite(p) || p <= 0.) continue;
    Sample s; s.frequency = f; s.period = p;
    s.index = i;
    s.masked = !masks[type_to_column_table.at(first[c])][i];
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

std::vector<RhoResidual> rhoResiduals(const Curve &curve, const RhoScores &fit,
                                      const Options &options) {
  // The fit omits masked and unusable samples. Match back to the full sorted
  // period grid so neither of those gaps can join separate runs.
  std::vector<RhoResidual> result(curve.size());
  for(std::size_t i = 0; i < curve.size(); ++i) {
    const auto it = fit.scores.find(curve[i].period);
    if(it != fit.scores.end()) result[i].score = it->second;
  }
  const auto flagged = [&](std::size_t i) {
    return std::isfinite(result[i].score) && result[i].score > options.threshold[0];
  };
  for(std::size_t i = 0; i < curve.size();) {
    if(!flagged(i)) { ++i; continue; }
    const auto first = i++;
    const double gap = options.policy == Policy::Native && options.bandFits ?
      std::min(options.bandGapRatio, options.maximumGapRatio) : options.maximumGapRatio;
    while(i < curve.size() && flagged(i) && adjacent(curve[i-1], curve[i], gap)) ++i;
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
    if(p.flagged[3] && p.uncertaintyReviewOnly && !p.flagged[0] && !p.spatialUnsupported && !p.spatialContext) {
      p.confidence = Confidence::LowPrecision;
      p.reason = "Low precision. Uncertainty is for review only.";
    } else if(p.spatialUnsupported || (p.flagged[0] && !p.spatialContext)) {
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
  const unsigned related = p.votes() - unsigned(p.uncertaintyVote());
  if(p.flagged[0] && !p.rhoReviewOnly()) p.reason += " Isolated Rho+ misfit.";
  if(related > 1) response += std::min(10u, 5*(related-1));
  if(p.uncertaintyVote()) {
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

void dispersionFindings(const DispersionScan &scan, const Dispersion::Options &options,
                        std::vector<Finding> &findings) {
  const bool phase = scan.relation == Dispersion::Relation::AmplitudePhase;
  const auto &data = scan.result.samples;
  for(std::size_t i = 0; i < data.size();) {
    if(!data[i].review) { ++i; continue; }
    Finding f;
    f.code = phase ? "DISPERSION_PHASE" : "DISPERSION_RI";
    f.title = phase ? "Minimum-phase mismatch" : "Real–imaginary mismatch";
    const bool edge = data[i].status == Dispersion::Status::EdgeEstimate;
    if(edge) f.title = "Edge estimate · " + f.title;
    f.action = Action::InspectDispersion;
    f.tested = edge ? scan.result.edgeEstimates : scan.result.tested;
    f.threshold = options.sigma;
    auto peak = i;
    do {
      if(data[i].score() > data[peak].score()) peak = i;
      f.sourceHz.push_back(data[i++].frequency);
    } while(i < data.size() && data[i].review && data[i].band == data[peak].band &&
            data[i].status == data[peak].status);
    const auto &s = data[peak];
    f.support = f.sourceHz.size();
    f.scope = f.support > 1 ? Scope::Band : Scope::Point;
    f.metric = s.score();
    f.peakHz = s.frequency;
    const bool tipper = scan.component == RealTzx || scan.component == RealTzy;
    f.detail = std::string(phase ? "Phase" : tipper ? "Imaginary tipper" : "Imaginary normalized impedance") +
      " at " + number(s.period) + " s: measured " + number(s.observed) + ", predicted " + number(s.predicted) +
      (phase ? " degrees. " : tipper ? ". " : " sqrt(ohm m). ") + number(f.metric) +
      " σ after bandwidth and sampling allowances. Inspect adjacent periods. " +
      (phase ? "Valid data may be non-minimum phase." : "Either part can cause a mismatch.");
    if(edge) f.detail += " Provisional estimate with " + number(100.*s.coverage) +
      "% kernel coverage. Continuing the end slopes gives " + number(s.trendPrediction) + " instead of flat tails.";
    findings.push_back(std::move(f));
  }
}

void polarityFinding(const MTStationData &station, unsigned c, const std::vector<const MTStationData *> &nearby,
                     const Options &options, std::vector<Finding> &findings) {
  if(nearby.size() < 3) return;
  const auto compare = [&](unsigned k) { return PolarityAnalysis::compare(station, nearby, k, options.phaseAgreement); };
  const auto primary = compare(c);
  if(!primary.candidate()) return;
  const char *names[] = {"XY", "YX", "XX", "YY", "Tzx", "Tzy"};
  std::array<bool, 6> reversed{}, aligned{};
  Finding f;
  f.scope = Scope::Component;
  f.code = "POLARITY";
  f.action = Action::InspectPolarity;
  f.support = primary.reversed;
  f.tested = primary.points.size();
  for(const auto &point : primary.points) f.sourceHz.push_back(1./point.period);
  for(unsigned k = 0; k < 6; ++k) {
    const auto channel = k == c ? primary : compare(k);
    const auto n = channel.points.size();
    unsigned same = 0;
    for(const auto &p : channel.points)
      same += PhaseStatistics::separation(p.phase, p.referencePhase) <= options.phaseAgreement;
    reversed[k] = n >= 3 && channel.reversed >= .8*n;
    aligned[k] = n >= 3 && same >= .8*n;
    f.detail += std::string(names[k]) + " " + std::to_string(channel.reversed) + "/" +
      std::to_string(n) + " reversed, " + std::to_string(same) + " aligned. ";
  }
  // An electric channel affects a row. A magnetic channel affects the
  // corresponding column and tipper. Require support beyond XY or YX.
  std::string hypothesis;
  if(reversed[3-c] && reversed[5-c] && !reversed[2+c] && !reversed[4+c] && aligned[1-c])
    hypothesis = c ? "Hx" : "Hy";
  else if(reversed[2+c] && !reversed[3-c] && !reversed[4+c] && !reversed[5-c] && aligned[1-c])
    hypothesis = c ? "Ey" : "Ex";
  f.title = hypothesis.empty() ? "Possible phase reversal" : "Check " + hypothesis + " polarity";
  f.detail += "Verify acquisition records before changing any signs.";
  findings.push_back(std::move(f));
}
}
bool Point::rhoReviewOnly() const {
  return flagged[0] && (rhoRunLength > 1 || !(flagged[1] || flagged[2] || uncertaintyVote() || flagged[4]));
}
unsigned Point::votes() const {
  return unsigned(flagged[0] && !rhoReviewOnly()) + flagged[1] + flagged[2] + uncertaintyVote() + flagged[4];
}

Result analyse(const MTSurveyData &survey, const std::set<std::string> &targets,
               const Options &options, const std::function<bool(unsigned, unsigned)> &progress,
               const SourceIndex *sourceIndex) {
  const bool native = options.policy == Policy::Native;
  SourceIndex localIndex(survey);
  if(sourceIndex && &sourceIndex->survey != &survey) throw std::invalid_argument("Source index belongs to a different snapshot.");
  if(!sourceIndex) sourceIndex = &localIndex;
  if(!native) sourceIndex = nullptr;
  if(native && (options.realImaginary || options.amplitudePhase)) options.dispersionOptions().validate();
  if(native && (!(options.bandGapRatio > 1.) || !std::isfinite(options.bandGapRatio) || options.bandSamples < 3 ||
     !error(options.bandDecades) || !error(options.bandFraction) || options.bandFraction > 1. ||
     !error(options.bandSigma) || !error(options.extremeImpedanceError) ||
     !error(options.peakDifference) || !error(options.peakSigma) || !error(options.peakSpacing)))
    throw std::invalid_argument("Invalid native Auto Mask settings.");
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
  // The band and peak scans can see cancellation before the outer loop.
  // A single stop request must discard the entire result.
  bool stopped = false;
  const auto cancelled = [&] {
    if(!stopped && progress) stopped = !progress(done, targets.size());
    return stopped;
  };
  // Previews need only the current site and its nearest enabled neighbours.
  // Cache their sorted curves for other targets in the same batch.
  const bool nearby = options.criteria[2] || (native && (options.polarity || options.shapes));
  const auto names = nearby ? survey.get_stations_names() : std::vector<std::string>{};
  struct Site {
    const MTStationData *source = nullptr;
    bool original = false;
    std::array<Curve, 4> curves;
    std::array<std::vector<Finding>, 2> shapes;
    std::array<int, 3> delivered{{-1, -1, -1}};
  };
  std::map<std::string, Site> sites;
  const auto prepare = [&](const std::string &name) {
    if(sites.count(name)) return;
    auto &site = sites[name];
    site.source = native ? sourceIndex->original(name) : nullptr;
    site.original = site.source != nullptr;
    if(!site.source) site.source = &survey.get_station_data(name);
    const MTStationData *reference = nullptr;
    if(native && options.references) {
      const auto &refs = *options.references;
      const auto base = refs.matchName(survey, name);
      if(refs.edi) {
        const auto key = refs.edi->is_station_present(name) ? name : base;
        if(refs.edi->is_station_present(key)) reference = &refs.edi->get_station_data(key);
      }
      const auto row = refs.delivery.find(refs.delivery.count(name) ? name : base);
      if(row != refs.delivery.end()) site.delivered = row->second;
    }
    for(unsigned c = 0; c < options.components.size(); ++c) if(options.components[c]) {
      auto &curve = site.curves[c];
      curve = samples(*site.source, c);
      addSourceErrors(curve, *site.source, c, options, reference);
      if(native && c < 2 && options.shapes) site.shapes[c] = shapeFindings(curve, options, cancelled);
    }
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
      const auto &site = sites.at(name);
      const auto &curve = site.curves[c];
      const bool tipper = c >= 2;
      std::vector<const Curve *> references;
      std::vector<const MTStationData *> nearSites;
      std::vector<const std::vector<Finding> *> shapes;
      for(const auto &other : neighbours) {
        const auto &ref = sites.at(other.second);
        references.push_back(&ref.curves[c]);
        nearSites.push_back(ref.source);
        if(!tipper) shapes.push_back(&ref.shapes[c]);
      }
      const auto bands = options.criteria[4] ? noisyBands(curve, options, tipper) : std::vector<Band>{};
      std::vector<Point> points(curve.size());
      std::vector<Finding> findings;
      if(native && !tipper && options.shapes) {
        findings = site.shapes[c];
        addShapeContext(findings, shapes);
      }
      if(native) {
        Coverage coverage{name, realTypes[c]};
        coverage.delivered = site.delivered[std::min(2u,c)];
        sourceFindings(curve, options, coverage, findings);
        result.coverage.push_back(coverage);
      }
      if(native && !tipper && options.polarity) polarityFinding(*site.source, c, nearSites, options, findings);
      if(site.original && (options.realImaginary || (options.amplitudePhase && !tipper))) {
        const auto settings = options.dispersionOptions();
        for(const auto relation : {Dispersion::Relation::RealImaginary, Dispersion::Relation::AmplitudePhase}) {
          if(relation == Dispersion::Relation::RealImaginary ? !options.realImaginary :
             (tipper || !options.amplitudePhase)) continue;
          auto scan = Dispersion::analyse(*site.source, realTypes[c], relation, settings, cancelled);
          if(scan.cancelled) return {{}, 0, true};
          result.dispersion.push_back({name, realTypes[c], relation, std::move(scan), site.source != &station});
          dispersionFindings(result.dispersion.back(), settings, findings);
        }
      }
      std::vector<RhoResidual> rho;
      std::string rhoStatus = "Disabled.";
      if(options.criteria[0] && tipper) rhoStatus = "Rho+ does not apply to tippers.";
      if(options.criteria[0] && !tipper) {
        const auto fit = fitBands(*site.source, c, curve, options, findings, cancelled);
        rhoStatus = fit.status;
        rho = rhoResiduals(curve, fit, options);
      }
      for(unsigned i = 0; i < curve.size(); ++i) {
        if(i % 64 == 0 && cancelled()) return {{}, 0, true};
        const auto &s = curve[i]; if(!std::isfinite(s.value[0]) && !std::isfinite(s.value[1])) continue;
        auto &point = points[i];
        point.station = name;
        point.component = realTypes[c];
        point.frequency = s.frequency;
        point.details.fill("Disabled."); point.details[0] = rhoStatus;
        if(!rho.empty()) {
          point.scores[0] = rho[i].score;
          point.rhoRunLength = rho[i].runLength;
          if(std::isfinite(rho[i].score))
            point.details[0] = "Largest absolute log-resistivity or phase residual from a stable Rho+ fit.";
        }
        if(options.criteria[1]) periodTest(point, curve, i, options, tipper);
        if(options.criteria[2]) spatialTest(point, curve, i, references, options, tipper);
        const bool sustainedError = options.criteria[3] && uncertaintyTest(point, curve, i, options, tipper);
        if(options.criteria[4]) bandTest(point, bands[i], tipper);
        point.flagged[0] = point.rhoRunLength > 0;
        for(unsigned k : {1u, 3u, 4u})
          point.flagged[k] = std::isfinite(point.scores[k]) && point.scores[k] > options.threshold[k];
        point.uncertaintyReviewOnly = native && ((tipper && !options.tipperErrorVotes) ||
          (options.sourceErrors && s.source.extreme));
        if(point.rhoRunLength > 1)
          point.details[0] += " Review only. " + std::to_string(point.rhoRunLength) +
            " consecutive periods exceed the threshold. This may reflect geological structure.";
        else if(point.flagged[0])
          point.details[0] += point.rhoReviewOnly() ? " Isolated. Review only because no other check flagged this point."
                                                   : " Isolated. Another check supports this flag.";
        if(point.uncertaintyReviewOnly && point.flagged[3]) point.details[3] += " Review only. No vote or score bonus.";
        classify(point, options, sustainedError, !point.uncertaintyReviewOnly && options.criteria[4] && bands[i].elevatedErrors);
      }
      if(native) {
        if(tipper && options.tipperPeaks && options.criteria[1]) tipperFindings(curve, options, points, findings, cancelled);
        groupFlags(curve, points, options, findings);
      }
      if(site.source == &station)
        project(result, name, c, curve, curve, sourceIndex, points, findings);
      else
        project(result, name, c, curve, samples(station, c), sourceIndex, points, findings);
    }
    ++done;
  }
  if(cancelled()) return {{}, 0, true};
  return result;
}

const char *componentName(RealDataType component) {
  switch(component) {
    case RealZxy: return "XY";
    case RealZyx: return "YX";
    case RealZxx: return "XX";
    case RealZyy: return "YY";
    case RealTzx: return "Tzx";
    case RealTzy: return "Tzy";
    default: return "?";
  }
}
const char *scopeName(Scope scope) {
  switch(scope) {
    case Scope::Band: return "Band";
    case Scope::Component: return "Component";
    default: return "Point";
  }
}
const char *actionName(Action action) {
  switch(action) {
    case Action::Priority: return "Priority review";
    case Action::SuggestMask: return "Suggest mask";
    case Action::InspectPolarity: return "Inspect polarity";
    case Action::InspectDispersion: return "Inspect causality";
    case Action::LowPrecision: return "Low precision";
    default: return "Review";
  }
}
std::vector<bool> defaultSelection(const Result &result) {
  std::vector<bool> checked;
  checked.reserve(result.points.size());
  for(const auto &point : result.points) checked.push_back(point.targetVerified && point.candidate);
  return checked;
}
Edits maskPlan(const MTSurveyData &survey, const std::vector<Point> &points,
               const std::vector<bool> &checked, bool pairDiagonals, bool linkTensorMasks,
               const std::vector<bool> &keepDiagonal) {
  if(checked.size() != points.size() || (!keepDiagonal.empty() && keepDiagonal.size() != points.size()))
    throw std::invalid_argument("Mask selection size mismatch.");
  std::map<std::string, std::vector<std::size_t>> selected;
  for(std::size_t i = 0; i < points.size(); ++i)
    if(checked[i] && points[i].targetVerified) selected[points[i].station].push_back(i);
  Edits result;
  for(const auto &entry : selected) {
    const auto &station = survey.get_station_data(entry.first);
    if(!station.active()) continue;
    const auto z = station.impedance_mask(true), pt = station.phase_tensor_mask(true), t = station.tipper_mask(true);
    const auto &frequencies = station.frequencies();
    std::map<double, unsigned> byFrequency;
    for(unsigned i = 0; i < frequencies.size(); ++i) {
      const auto f = frequencies[i];
      if(std::isfinite(f) && f > 0. && !byFrequency.emplace(f, i).second) byFrequency[f] = frequencies.size();
    }
    const auto enabled = [&](RealDataType type, unsigned i) {
      const auto &mask = type == RealTzx || type == RealTzy ? t : type >= PTxx && type <= PTyy ? pt : z;
      return bool(mask[type_to_column_table.at(type)][i]);
    };
    std::set<std::pair<RealDataType, double>> unique;
    for(const auto i : entry.second) {
      const auto &p = points[i];
      const auto it = byFrequency.find(p.frequency);
      if(it == byFrequency.end() || it->second >= frequencies.size() || !enabled(p.component, it->second)) continue;
      const bool pair = pairDiagonals && (keepDiagonal.empty() || !keepDiagonal[i]);
      for(auto type : MTStationData::mask_edit_types(p.component, linkTensorMasks, pair))
        if(enabled(type, it->second)) unique.emplace(type, p.frequency);
    }
    if(!unique.empty()) result[entry.first].assign(unique.begin(), unique.end());
  }
  return result;
}
void apply(MTSurveyData &survey, const Edits &edits) {
  // Validate the entire plan before the first write. The general-purpose
  // mask setter also accepts near matches, which are unsafe for an audit.
  for(const auto &entry : edits) {
    const auto &site = survey.get_station_data(entry.first);
    std::map<double, unsigned> frequencies;
    for(double f : site.frequencies()) if(std::isfinite(f) && f > 0.) ++frequencies[f];
    for(const auto &edit : entry.second)
      if(!site.active() || !std::isfinite(edit.second) || frequencies[edit.second] != 1 || !type_to_column_table.count(edit.first))
        throw std::invalid_argument("Auto Mask plan no longer matches the survey.");
  }
  for(const auto &entry : edits) for(const auto &edit : entry.second)
    survey.get_station_data(entry.first).set_data_mask(edit.first, edit.second, false);
}
}
