#pragma once
#include "core/AutoMaskSeries.h"

namespace AutoMask {
namespace detail {
using Cancel = std::function<bool()>;
std::vector<Finding> shapeFindings(const Curve &curve, const Options &options, const Cancel &cancel);
void addShapeContext(std::vector<Finding> &findings, const std::vector<const std::vector<Finding> *> &nearby);
struct RhoScores {
  std::map<double, double> scores;
  std::string status;
};
RhoScores fitBands(const MTStationData &station, unsigned c, const Curve &curve, const Options &options,
                   std::vector<Finding> &findings, const Cancel &cancel);
void groupFlags(const Curve &curve, const std::vector<Point> &points, const Options &options,
                std::vector<Finding> &findings);
}
}
