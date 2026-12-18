#include "core/ErrorFloor.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ErrorFloor {
void Options::validate() const
{
  if(!std::isfinite(fraction) || fraction < 0. || !(impedanceAbove > 0.) || !(tipperAbove > 0.) ||
     !std::isfinite(replacementPeriod) || replacementPeriod < 0.)
    throw std::invalid_argument("Invalid error floor or upper threshold.");
  if(fraction == 0. && (keepReplacements || replacementPeriod > 0. ||
                         std::isfinite(impedanceAbove) || std::isfinite(tipperAbove)))
    throw std::invalid_argument("Replacing large errors requires a positive floor.");
}

bool Sample::replaced() const
{
  // A normal minimum can only raise a reported error. The two arrays already
  // saved in a project therefore identify each override, even after a reload.
  return current > 0. && current < reported;
}

bool Sample::selected(const Options &options) const
{
  // A scoped edit leaves other periods' override choices intact.
  if(options.replacementPeriod > 0. && period != options.replacementPeriod) return replaced();
  return (options.keepReplacements && replaced()) ||
         reported > (tipper ? options.tipperAbove : options.impedanceAbove);
}

double Sample::adjusted(const Options &options) const
{
  const double floor = reference * options.fraction;
  if(!std::isfinite(floor) || floor <= 0.) return reported;
  return selected(options) ? floor : std::max(reported, floor);
}
}
