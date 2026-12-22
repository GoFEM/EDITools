#ifndef PERIOD_RESAMPLING_H
#define PERIOD_RESAMPLING_H

#include "core/MTSurveyData.h"

namespace PeriodResampling {
struct Options {
  double maximumRatio = 2.;
  bool maskedBarriers = true;
};
struct Sample {
  double period;
  Status status;
};
const char *component_name(unsigned component);
const char *status_name(Status status);
bool available(Status status);
std::vector<double> validate_periods(std::vector<double> periods);
std::vector<double> logarithmic_grid(double minimum, double maximum, unsigned pointsPerDecade);
std::vector<Sample> layout(const MTStationData &station, unsigned component);
// Compare the current grid with a replay of the saved operation. Counts
// refer to component-period cells, except for activity and layout (sites).
struct GridChanges {
  unsigned masks = 0, values = 0, errors = 0, activity = 0, layout = 0;
};
GridChanges gridChanges(const MTSurveyData &survey);
std::set<std::string> savedSelection(const MTSurveyData &survey);
// Returns an independent survey; source data and an interpolation audit are embedded in it.
// An empty selection resamples all stations. Otherwise only selected stations
// change, retaining the survey name and every unselected station unchanged.
std::shared_ptr<MTSurveyData> resample(const MTSurveyData &source,
                                     const std::vector<double> &periods, const Options &options,
                                     const std::set<std::string> &selection = {});
}
#endif
