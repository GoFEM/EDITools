#pragma once
#include "core/AutoMaskSeries.h"

namespace AutoMask {
namespace detail {
void tipperFindings(const Curve &curve, const Options &options, std::vector<Point> &points,
                    std::vector<Finding> &findings, const std::function<bool()> &cancel);
}
}
