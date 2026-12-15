#pragma once
#include "core/AutoMaskSeries.h"

namespace AutoMask {
namespace detail {
// References are the nearby enabled stations for this same component.
void spatialTest(Point &point, const Curve &curve, unsigned i, const std::vector<const Curve *> &references,
                 const Options &options, bool tipper);
}
}
