#pragma once
#include "core/Dispersion.h"
#include "core/ImpedanceAnalysis.h"
#include <functional>
#include <memory>

class MTSurveyData;
namespace AutoMask {
constexpr unsigned criterionCount = 5;
enum class Policy { Legacy = 1, Native = 2 };
struct ReferenceData;
class SourceIndex;
struct Options {
  std::array<bool, criterionCount> criteria{{true, true, true, true, true}}; // Rho+, period, spatial, uncertainty, noisy band
  std::array<bool, 4> components{{true, true, true, true}}; // XY, YX, Tzx, Tzy
  std::array<double, criterionCount> threshold{{3., 3., 3., 1., 3.}}; // sigma for residuals; limit multiplier for uncertainty
  unsigned minimumFlags = 1, neighbours = 5, highConfidence = 70;
  bool multiscale = true, empiricalScatter = true;
  double maximumGapRatio = 3., radiusKm = 100., periodTolerance = .001;
  double minimumPhaseDifference = 15., phaseAgreement = 30.;
  double maximumRelativeRhoError = .5, maximumPhaseError = 15.;
  double maximumTipperError = .05, minimumTipperDifference = .05, tipperAgreement = .1;
  ImpedanceAnalysis::RhoPlusOptions rhoPlus;
  Policy policy = Policy::Native;
  bool tipperErrorVotes = false;
  bool sourceErrors = true, shapes = true, bandFits = true, tipperPeaks = true, polarity = true;
  double extremeImpedanceError = 1.e10; // reported standard error in ohms
  double bandGapRatio = 2.09, bandDecades = .5, bandFraction = .70, bandSigma = 3.;
  unsigned bandSamples = 6;
  double peakDifference = .10, peakSigma = 4., peakSpacing = .20; // decades each side
  bool realImaginary = false, amplitudePhase = false; // optional native review, never votes
  bool dispersionEdges = false;
  double dispersionSigma = 4., dispersionEdge = 1.;
  Dispersion::Options dispersionOptions() const {
    return {dispersionSigma, dispersionEdge, maximumGapRatio, extremeImpedanceError, dispersionEdges};
  }
  std::shared_ptr<const ReferenceData> references;
};
enum class Preset { Conservative, Balanced, Aggressive, Custom };
Options preset(Preset value);
Preset matchingPreset(const Options &options);
const char *presetName(Preset value);
enum class Confidence { None, LowPrecision, LikelyGeological, Suspicious, High };
const char *confidenceName(Confidence value);

struct SourceSample {
  double frequency = NAN;
  std::array<double, 2> reported{{NAN, NAN}}, effective{{NAN, NAN}};
  bool replaced = false, extreme = false, emptyMarker = false;
  double referenceError = NAN, signal = NAN;
};

struct Point {
  std::string station;
  RealDataType component;
  double frequency;
  std::array<double, criterionCount> scores{{NAN, NAN, NAN, NAN, NAN}};
  std::array<std::string, criterionCount> details;
  std::array<bool, criterionCount> flagged{};
  // Consecutive raw Rho+ flags on this component. Zero means no Rho+ flag.
  unsigned rhoRunLength = 0;
  bool rhoReviewOnly() const;
  unsigned votes() const;
  unsigned periodSupport = 0, periodWindows = 0, bandLength = 0;
  bool spatialContext = false, spatialUnsupported = false;
  Confidence confidence = Confidence::None;
  unsigned evidence = 0;
  std::string reason;
  bool candidate = false;
  bool uncertaintyReviewOnly = false;
  bool uncertaintyVote() const { return flagged[3] && !uncertaintyReviewOnly; }
  // The strongest parent's tests are displayed. Never pool votes from
  // different endpoints of an interpolation.
  std::vector<SourceSample> sources;
  double scoredFrequency = NAN;
  bool targetVerified = true;
  bool dispersionReview = false;
};
enum class Scope { Point, Band, Component };
enum class Action { Review, Priority, SuggestMask, InspectPolarity, LowPrecision, InspectDispersion };
const char *scopeName(Scope scope);
const char *actionName(Action action);
struct Finding {
  Scope scope = Scope::Point;
  Action action = Action::Review;
  std::string station;
  RealDataType component = RealZxy;
  std::string code, title, detail;
  std::vector<double> sourceHz;
  std::vector<std::size_t> currentPointIndices;
  unsigned support = 0, tested = 0;
  double metric = NAN, threshold = NAN;
  double peakHz = NAN;
  bool selectable() const {
    return action != Action::InspectPolarity && action != Action::InspectDispersion && !currentPointIndices.empty();
  }
};
struct Coverage {
  std::string station;
  RealDataType component;
  unsigned measured = 0, matched = 0, extreme = 0, replaced = 0;
  int delivered = -1;
};
struct DispersionScan {
  std::string station;
  RealDataType component;
  Dispersion::Relation relation;
  Dispersion::Result result;
  bool fromSavedSource = false;
};
struct Result {
  std::vector<Point> points;
  unsigned disabled = 0;
  bool cancelled = false;
  std::vector<Finding> findings;
  std::vector<Coverage> coverage;
  std::vector<DispersionScan> dispersion;
};
// All enabled survey stations can provide spatial references, even when they
// are not targets. Missing criteria never count as votes. One pass, read-only.
Result analyse(const MTSurveyData &survey, const std::set<std::string> &targets,
               const Options &options = {}, const std::function<bool(unsigned, unsigned)> &progress = {},
               const SourceIndex *sourceIndex = nullptr);
const char *componentName(RealDataType component);
std::vector<bool> defaultSelection(const Result &result);
using Edits = std::map<std::string, std::vector<std::pair<RealDataType, double>>>;
// Only expands impedance detections to paired diagonals/PT. Tipper masks are independent.
Edits maskPlan(const MTSurveyData &survey, const std::vector<Point> &points,
               const std::vector<bool> &checked, bool pairDiagonals, bool linkTensorMasks,
               const std::vector<bool> &keepDiagonal = {});
void apply(MTSurveyData &survey, const Edits &edits);
}
