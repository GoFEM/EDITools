#include "core/AutoMaskTipper.h"

namespace AutoMask {
namespace detail {
namespace {
struct Peak {
  unsigned index;
  double difference, score, guarded, smallerStep;
};
double uncertainty(const Sample &s, bool guarded) {
  const double e = std::max(s.errors[0], s.errors[1]);
  if(!guarded) return e;
  return error(s.source.referenceError) ? std::max(e, s.source.referenceError) : NAN;
}
std::complex<double> value(const Sample &s) { return {s.value[0], s.value[1]}; }

void scan(const Curve &curve, const Options &options, const std::vector<unsigned> &segment,
          std::vector<Point> &points, std::vector<Finding> &findings) {
  std::vector<Peak> peaks;
  for(unsigned j = 1; j+1 < segment.size(); ++j) {
    const auto &a = curve[segment[j-1]], &s = curve[segment[j]], &b = curve[segment[j+1]];
    const auto left = std::log10(s.period/a.period), right = std::log10(b.period/s.period);
    if(!(left > 0. && right > 0.) || std::max(left, right) > options.peakSpacing+1.e-12) continue;
    const auto w = left/(left+right);
    const auto diff = std::abs(value(s) - ((1.-w)*value(a) + w*value(b)));
    const auto scaled = [&](bool guarded) {
      return diff / std::hypot(uncertainty(s, guarded),
        std::hypot((1.-w)*uncertainty(a, guarded), w*uncertainty(b, guarded)));
    };
    peaks.push_back({segment[j], diff, scaled(false), scaled(true),
                     std::min(std::abs(value(s)-value(a)), std::abs(value(s)-value(b)))});
  }
  for(unsigned j = 0; j < peaks.size(); ++j) {
    const auto &p = peaks[j];
    const auto &s = curve[p.index];
    const auto peak = [&](double Peak::*score) {
      return (!j || !(peaks[j-1].*score > p.*score)) &&
             (j+1 == peaks.size() || !(peaks[j+1].*score > p.*score));
    };
    if(!(p.difference > options.peakDifference && p.score > options.peakSigma && peak(&Peak::score))) continue;
    // At a segment edge an untestable spike in the outer flank can make
    // the next, healthy point the largest eligible residual.
    if((!j || j+1 == peaks.size()) && p.smallerStep <= options.peakDifference) continue;
    auto &point = points[p.index];
    const bool confirmed = (p.guarded > .75*options.peakSigma && peak(&Peak::guarded)) || point.flagged[2];
    Finding f;
    f.code = "TIPPER_PEAK";
    f.title = "Local complex tipper spike";
    f.sourceHz = {s.frequency};
    f.support = 1;
    f.tested = 3;
    f.metric = p.score;
    f.threshold = options.peakSigma;
    f.detail = "Difference " + number(p.difference) + " from interpolation between the native flanks, " +
      number(p.score) + " combined errors. ";
    f.detail += std::isfinite(p.guarded) ?
      "With the larger of project and main EDI errors the score is " + number(p.guarded) + "." :
      "No complete main EDI comparison.";
    if(point.flagged[2]) f.detail += " Neighbours also disagree.";
    // The local interpolation and multiscale period test are correlated.
    // The new screen never adds another vote for the same departure.
    if(!confirmed && point.candidate && !point.flagged[4] && !point.uncertaintyVote()) {
      point.candidate = false;
      point.confidence = Confidence::Suspicious;
      point.reason += " Unconfirmed tipper peak. Review only.";
    }
    f.action = confirmed ? (point.candidate ? Action::SuggestMask : Action::Priority) : Action::Review;
    findings.push_back(std::move(f));
  }
}
}

void tipperFindings(const Curve &curve, const Options &options, std::vector<Point> &points,
                    std::vector<Finding> &findings, const std::function<bool()> &cancel) {
  std::vector<unsigned> segment;
  for(unsigned i = 0; i < curve.size(); ++i) {
    if(i % 64 == 0 && cancel()) return;
    const auto &s = curve[i];
    if(s.masked || (!segment.empty() && !adjacent(curve[segment.back()], s, options.maximumGapRatio))) {
      scan(curve, options, segment, points, findings);
      segment.clear();
    }
    if(!s.masked && channelValid(s, 0) && channelValid(s, 1)) segment.push_back(i);
  }
  scan(curve, options, segment, points, findings);
}
}
}
