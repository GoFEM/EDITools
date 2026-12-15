#pragma once
#include "core/AutoMaskSeries.h"

namespace AutoMask {
namespace detail {
void periodTest(Point &point, const Curve &curve, unsigned i, const Options &options, bool tipper);

struct Band {
  double score = NAN;
  unsigned length = 0, channel = 0;
  bool elevatedErrors = false;
};
std::vector<Band> noisyBands(const Curve &curve, const Options &options, bool tipper);
void bandTest(Point &point, const Band &band, bool tipper);
}
}
