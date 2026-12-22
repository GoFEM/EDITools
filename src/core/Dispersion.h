#pragma once

#include "core/Datum.h"
#include <cmath>
#include <functional>
#include <vector>

class MTStationData;

// Finite-band dispersion diagnostics using exp(+i omega t). A discrepancy
// concerns a neighbourhood of periods. It does not identify a faulty datum.
namespace Dispersion {
enum class Relation { RealImaginary, AmplitudePhase };
enum class Status { Tested, EdgeEstimate, Edge, ShortBand, Masked, Missing, Error, Extreme, Duplicate, LowSignal, Numerical };
const char *name(Status status);

struct Options {
  double sigma = 4.;
  double edgeDecades = 1.;          // minimum support on EACH side
  double maximumGapRatio = 3.;
  double extremeImpedanceError = 1.e10; // original standard error in ohms
  bool includeEdges = false;           // report provisional comparisons separately
  void validate() const;
};

struct Sample {
  double frequency = NAN, period = NAN;
  unsigned band = 0;
  Status status = Status::Missing;
  double realError = NAN, imaginaryError = NAN; // effective scalar errors, before transformation
  // DR-I: Re and Im of Z/sqrt(i omega mu0) or raw tipper.
  // DR-II: apparent resistivity (ohm m) and impedance phase (degrees).
  double input = NAN, observed = NAN, observedError = NAN, predicted = NAN;
  double residual = NAN, residualError = NAN;
  double coverage = NAN, tail = NAN, interpolation = NAN;
  double trendPrediction = NAN; // sensitivity to continuing the outer slopes instead of flat tails
  bool review = false;
  bool compared() const { return status == Status::Tested || status == Status::EdgeEstimate; }
  // Absolute discrepancy left after allowing for finite bandwidth and
  // discretisation, expressed in propagated standard errors.
  double score() const;
};
struct Result {
  std::vector<Sample> samples; // increasing period, including gaps
  unsigned tested = 0, flagged = 0; // interior only
  bool cancelled = false;
  double errorFloor = NAN;
  unsigned edgeEstimates = 0, edgeFlagged = 0;
};

// Pass the real component code. DR-I accepts all four impedances and both
// tippers. The optional minimum-phase comparison is restricted to XY and -YX.
Result analyse(const MTStationData &station, RealDataType component, Relation relation,
               const Options &options = {}, const std::function<bool()> &cancelled = {});
}
