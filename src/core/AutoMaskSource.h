#pragma once
#include "core/AutoMaskSeries.h"
#include "core/PeriodResamplingInfo.h"
#include <istream>
#include <mutex>

namespace AutoMask {
// Optional, session-local comparisons. Missing inventory fields are -1.
// The reference survey must be imported through the normal EDI reader.
struct ReferenceData {
  std::shared_ptr<const MTSurveyData> edi;
  std::map<std::string, std::array<int, 3>> delivery; // XY, YX, tipper
  void readDelivery(std::istream &input);
  std::string matchName(const MTSurveyData &survey, const std::string &name) const;
};

// Bound to a single immutable survey snapshot. Build on first use, in the
// worker. Multiple previews of that snapshot share the same record index.
class SourceIndex {
public:
  explicit SourceIndex(const MTSurveyData &survey) : survey(survey) {}
  const MTSurveyData &survey;
  // Null for a broken chain. Do not treat interpolated points as observations.
  const MTStationData *original(const std::string &name) const;
  const MTStationData &native(const std::string &name) const;
  using Parents = std::vector<std::vector<unsigned>>;
  Parents parents(const std::string &name, unsigned component) const;

private:
  using Records = std::array<std::vector<const PeriodResampling::Record *>, 6>;
  struct Layer {
    const MTStationData *output, *input;
    const Records *records;
  };
  mutable std::once_flag indexed;
  mutable std::map<const MTSurveyData *, std::map<std::string, Records>> index;
  std::vector<Layer> layers(const std::string &name) const;
};

namespace detail {
constexpr RealDataType realTypes[] = {RealZxy, RealZyx, RealTzx, RealTzy};
constexpr RealDataType imagTypes[] = {ImagZxy, ImagZyx, ImagTzx, ImagTzy};
void addSourceErrors(Curve &curve, const MTStationData &station, unsigned c,
                     const Options &options, const MTStationData *reference);
void sourceFindings(const Curve &curve, const Options &options, Coverage &stats,
                    std::vector<Finding> &findings);
void project(Result &result, const std::string &name, unsigned c, const Curve &native,
             const Curve &display, const SourceIndex *index, std::vector<Point> &points,
             std::vector<Finding> &findings);
}
}
