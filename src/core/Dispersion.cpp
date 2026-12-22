#include "core/Dispersion.h"
#include "core/MTStationData.h"
#include <algorithm>
#include <array>
#include <stdexcept>

namespace Dispersion {
namespace {
const double pi = std::acos(-1.), mu0 = 4.e-7*pi, decade = std::log(10.);
bool positive(double x) { return x > 0. && std::isfinite(x); }

// Zorin et al. (2020), doi:10.1186/s40623-020-1133-4, equations 2–3.
// Odd primitive of log(coth(|x|/2))/pi, including the pi/2 factor.
// Integrate the logarithmic singularity analytically. Away from zero
// log(coth(x/2)) = 2 sum_{k odd} exp(-k*x)/k for x > 0.
double primitive(double x) {
  const double a = std::abs(x);
  if(a == 0.) return 0.;
  if(a < .1) {
    const double t = a*a;
    return x/pi * (1. + std::log(2./a) + t*(1./36. + t*(-7./7200. + t*31./635040.)));
  }
  const double q = std::exp(-a);
  double sum = 0., power = q;
  for(int k = 1; ; k += 2) {
    const double term = power/(k*k);
    sum += term;
    if(term < 1.e-17) break;
    power *= q*q;
  }
  return std::copysign(pi/4. - 2./pi*sum, x);
}

// Changes in the driving and observed quantities for independent +1 sigma
// perturbations of the original real and imaginary measurements. Keeping
// both derivatives preserves their covariance after rotation or taking log Z.
struct Node {
  Sample sample;
  double x = 0., drive = 0.;
  std::array<double, 2> dDrive{}, dObserved{};
};

void prepare(Node &n, const MTStationData &site, unsigned i, RealDataType type, bool tipper,
             bool phase, const Options &options) {
  auto &s = n.sample;
  const auto imag = Datum::get_complex_complement(type);
  double r, b, er, eb;
  if(!site.scalar_value(type, i, r, er) || !site.scalar_value(imag, i, b, eb)) return;
  s.realError = er;
  s.imaginaryError = eb;
  for(auto part : {type, imag}) {
    ErrorFloor::Sample e;
    if(site.measurement_error(part, i, e) &&
       (site.matches_edi_empty(e) || (!tipper && e.reported > options.extremeImpedanceError))) {
      s.status = Status::Extreme;
      return;
    }
  }
  if(!positive(er) || !positive(eb)) { s.status = Status::Error; return; }
  if(type == RealZyx) { r = -r; b = -b; }
  const double scale = std::sqrt(2.*pi*mu0*s.frequency);
  if(phase) {
    const double amplitude = std::hypot(r, b);
    if(amplitude <= 3.*std::max(er, eb)) { s.status = Status::LowSignal; return; }
    const double norm = amplitude/scale;
    s.input = norm*norm;
    n.drive = std::log(norm);
    s.observed = std::atan2(b, r)*180./pi;
    const double c = r/amplitude, d = b/amplitude;
    n.dDrive = {{c*(er/amplitude), d*(eb/amplitude)}};
    n.dObserved = {{-d*(er/amplitude), c*(eb/amplitude)}};
  } else if(tipper) {
    s.input = n.drive = r;
    s.observed = b;
    n.dDrive = {{er, 0.}};
    n.dObserved = {{0., eb}};
  } else {
    // Divide by sqrt(i omega mu0), including the -45 degree rotation.
    const double k = 1./(std::sqrt(2.)*scale);
    s.input = n.drive = k*r + k*b;
    s.observed = k*b - k*r;
    n.dDrive = {{k*er, k*eb}};
    n.dObserved = {{-k*er, k*eb}};
  }
  s.observedError = std::hypot(n.dObserved[0], n.dObserved[1]) * (phase ? 180./pi : 1.);
  s.status = std::isfinite(n.drive) && std::isfinite(s.input) && std::isfinite(s.observed) &&
             positive(s.observedError) ? Status::Edge : Status::Numerical;
}

// For x = ln(period), the relation is MINUS the convolution of the kernel
// with the derivative. Each interval has constant slope. No regular grid,
// FFT, extension across missing periods or endpoint singularity is needed.
bool compare(Node *p, std::size_t count, unsigned band, bool phase, const Options &options,
             const std::function<bool()> &cancelled) {
  const auto last = count-1;
  const double guard = options.edgeDecades*decade;
  const auto inside = [&](std::size_t i) {
    return i >= 2 && last-i >= 2 && p[i].x-p[0].x + 1.e-12 >= guard &&
           p[last].x-p[i].x + 1.e-12 >= guard;
  };
  bool supported = false;
  for(std::size_t i = 0; i < count; ++i) {
    p[i].sample.band = band;
    supported |= inside(i);
  }
  // For a band without an interior, require the same minimum sample
  // count as a two-sided test and room for both half-decade trends.
  if(!supported && (!options.includeEdges || count < 5 || p[last].x-p[0].x + 1.e-12 < decade)) {
    for(std::size_t i = 0; i < count; ++i) p[i].sample.status = Status::ShortBand;
    return true;
  }

  const auto slope = [&](std::size_t a, std::size_t b) {
    return (p[b].drive-p[a].drive)/(p[b].x-p[a].x);
  };
  // Compare flat tails with continuing the outer half-decade slopes.
  // A turn near an endpoint can cancel in the longer secant. For
  // provisional comparisons also allow for the quarter-decade slope.
  const auto trends = [&](double span) {
    std::size_t lo = 1, hi = last-1;
    while(lo < last && p[lo].x-p[0].x < span*decade) ++lo;
    while(hi && p[last].x-p[hi].x < span*decade) --hi;
    return std::pair{slope(0, lo), slope(hi, last)};
  };
  const auto [left, right] = trends(.5);
  const auto [shortLeft, shortRight] = trends(.25);
  const double edgeLeft = std::max(std::abs(left), std::abs(shortLeft));
  const double edgeRight = std::max(std::abs(right), std::abs(shortRight));

  // Estimate sensitivity to unresolved curvature. Compare each straight
  // interval with the two lines through a quadratic midpoint, using the
  // adjacent second divided differences. These are allowances, not noise.
  std::vector<double> curvature(count), offsets(last);
  for(std::size_t j = 1; j < last; ++j)
    curvature[j] = 2.*(slope(j,j+1)-slope(j-1,j))/(p[j+1].x-p[j-1].x);
  curvature[0] = curvature[1];
  curvature[last] = curvature[last-1];
  for(std::size_t j = 0; j < last; ++j)
    offsets[j] = -(p[j+1].x-p[j].x)*(curvature[j]+curvature[j+1])/8.;

  const double units = phase ? 180./pi : 1.;
  double polarity = 0.;
  for(std::size_t i = 0; i < count; ++i) {
    if(cancelled && cancelled()) return false;
    auto &s = p[i].sample;
    const double x = p[i].x, a = primitive(p[0].x-x), b = primitive(p[last].x-x);
    s.coverage = (b-a)*2./pi;
    const bool interior = inside(i);
    if(!interior && !options.includeEdges) continue;
    double pred = 0., sigma = 0., sensitivity = 0., prev = 0., u = a;
    for(std::size_t j = 0; j < count; ++j) {
      double next = 0.;
      if(j < last) {
        const double h = p[j+1].x-p[j].x;
        const double v = primitive(p[j+1].x-x);
        next = (v-u)/h;
        pred += next*(p[j].drive-p[j+1].drive);
        const double mid = primitive(p[j].x-x + .5*h);
        sensitivity += std::abs(offsets[j]*(v+u-2.*mid));
        u = v;
      }
      const double weight = next-prev;
      for(unsigned k = 0; k < 2; ++k)
        sigma = std::hypot(sigma, (j == i ? p[i].dObserved[k] : 0.) - weight*p[j].dDrive[k]);
      prev = next;
    }
    s.predicted = phase ? 45. + pred*units : pred;
    s.residualError = sigma*units;
    const double low = pi/4.+a, high = pi/4.-b;
    s.trendPrediction = s.predicted - units*(left*low + right*high);
    s.tail = 2.*units*((interior ? std::abs(left) : edgeLeft)*low +
                       (interior ? std::abs(right) : edgeRight)*high);
    s.interpolation = units*(4./3.)*sensitivity;
    if(!positive(s.residualError) || !std::isfinite(s.predicted) ||
       !std::isfinite(s.tail + s.interpolation + options.sigma*s.residualError)) {
      s.status = Status::Numerical;
      continue;
    }
    s.status = interior ? Status::Tested : Status::EdgeEstimate;
    // Enabling provisional estimates must never change an interior
    // prediction. Only a wholly provisional band uses its edges to vote.
    if(phase && (interior || !supported)) polarity += std::cos((s.observed-s.predicted)/units);
  }
  // The amplitude fixes phase only up to a constant polarity. Pick ONE
  // branch per band. Never fold each observation into the first quadrant.
  for(std::size_t i = 0; i < count; ++i) {
    auto &s = p[i].sample;
    if(!s.compared()) continue;
    if(phase) {
      const double branch = polarity < 0. ? 180. : 0.;
      s.predicted = std::remainder(s.predicted + branch, 360.);
      s.trendPrediction = std::remainder(s.trendPrediction + branch, 360.);
    }
    s.residual = s.observed - s.predicted;
    if(phase) s.residual = std::remainder(s.residual, 360.);
    if(!std::isfinite(s.score())) s.status = Status::Numerical;
    else s.review = s.score() > options.sigma;
  }
  return true;
}
}

const char *name(Status status) {
  switch(status) {
    case Status::Tested: return "Tested";
    case Status::EdgeEstimate: return "Edge estimate";
    case Status::Edge: return "Band edge";
    case Status::ShortBand: return "Short band";
    case Status::Masked: return "Masked";
    case Status::Missing: return "Missing pair";
    case Status::Error: return "Invalid error";
    case Status::Extreme: return "Extreme original error";
    case Status::Duplicate: return "Duplicate period";
    case Status::LowSignal: return "Low amplitude";
    case Status::Numerical: return "Numerical limit";
  }
  return "Unknown";
}

double Sample::score() const {
  if(!compared() || !std::isfinite(residual)) return NAN;
  return std::max(0., std::abs(residual)-tail-interpolation)/residualError;
}

void Options::validate() const {
  if(!positive(sigma) || !positive(edgeDecades) || !positive(extremeImpedanceError) ||
     !std::isfinite(maximumGapRatio) || maximumGapRatio <= 1.)
    throw std::invalid_argument("Invalid dispersion settings.");
}

Result analyse(const MTStationData &site, RealDataType component, Relation relation,
               const Options &options, const std::function<bool()> &cancelled) {
  options.validate();
  const bool phase = relation == Relation::AmplitudePhase;
  const bool tipper = component == RealTzx || component == RealTzy;
  if(component != RealZxy && component != RealZyx &&
     (phase || (!tipper && component != RealZxx && component != RealZyy)))
    throw std::invalid_argument("Unsupported component for dispersion check.");
  if(!site.active()) return {};
  const auto masks = tipper ? site.tipper_mask() : site.impedance_mask();
  const auto c = type_to_column_table.at(component);
  std::vector<Node> data;
  for(unsigned i = 0; i < site.frequencies().size(); ++i) {
    if(i % 64 == 0 && cancelled && cancelled()) return {{},0,0,true};
    const double f = site.frequencies()[i];
    if(!positive(f) || !positive(1./f)) continue;
    data.emplace_back();
    auto &n = data.back();
    n.sample.frequency = f;
    n.sample.period = 1./f;
    n.x = std::log(n.sample.period);
    if(!masks[c][i]) n.sample.status = Status::Masked;
    else prepare(n, site, i, component, tipper, phase, options);
  }
  std::sort(data.begin(), data.end(), [](const Node &a, const Node &b) { return a.x < b.x; });
  for(std::size_t i = 1; i < data.size(); ++i)
    if(data[i].x-data[i-1].x <= 1.e-10)
      data[i-1].sample.status = data[i].sample.status = Status::Duplicate;
  unsigned band = 0;
  for(std::size_t i = 0; i < data.size();) {
    if(data[i].sample.status != Status::Edge) { ++i; continue; }
    const auto first = i++;
    while(i < data.size() && data[i].sample.status == Status::Edge &&
          data[i].sample.period/data[i-1].sample.period <= options.maximumGapRatio) ++i;
    if(!compare(data.data()+first, i-first, ++band, phase, options, cancelled))
      return {{},0,0,true};
  }
  Result result;
  result.errorFloor = site.error_floor_fraction();
  result.samples.reserve(data.size());
  for(const auto &n : data) {
    result.samples.push_back(n.sample);
    if(n.sample.status == Status::Tested) {
      ++result.tested;
      result.flagged += n.sample.review;
    } else if(n.sample.status == Status::EdgeEstimate) {
      ++result.edgeEstimates;
      result.edgeFlagged += n.sample.review;
    }
  }
  return result;
}
}
