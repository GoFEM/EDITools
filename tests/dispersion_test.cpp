#include "core/Dispersion.h"
#include "core/MTStationData.h"
#include <algorithm>
#include <iostream>
#include <stdexcept>

namespace {
using namespace Dispersion;
using Complex = std::complex<double>;
const double pi = std::acos(-1.), mu = 4.e-7*pi;
constexpr auto dr1 = Relation::RealImaginary, dr2 = Relation::AmplitudePhase;
void check(bool ok, const char *why) { if(!ok) throw std::runtime_error(why); }
void near(double a, double b, double tolerance = 1.e-9) {
  if(!(std::abs(a-b) <= tolerance))
    throw std::runtime_error(std::to_string(a) + " differs from " + std::to_string(b));
}
Complex scale(double f) { return std::sqrt(Complex(0.,2.*pi*f*mu)); }
MTStationData make(int density = 4, int decades = 3, bool irregular = false) {
  std::set<double> hz;
  for(int i = -density*decades; i <= density*decades; ++i)
    hz.insert(std::pow(10., (i+(irregular ? .27*std::sin(1.7*i+.8) : 0.))/density));
  MTStationData station;
  station.set_size(hz.size(), true);
  station.set_frequencies(hz);
  for(double f : hz) {
    const auto z = 10.*scale(f);
    const double e = .01*std::abs(z);
    station.set_data(f, {RealZxy, ImagZxy, RealZyx, ImagZyx, RealTzx, ImagTzx},
      {z.real(), z.imag(), -2.*z.real(), -2.*z.imag(), 0., 0.}, {e, e, 2.*e, 2.*e, .002, .003});
  }
  return station;
}

void halfspace() {
  auto station = make();
  for(auto c : {RealZxy,RealZyx}) {
    const auto a = analyse(station,c,dr1), b = analyse(station,c,dr2);
    check(a.tested == 17 && b.tested == 17 && !a.flagged && !b.flagged,"Half-space coverage");
    const double z = c == RealZxy ? 10. : 20.;
    for(unsigned i = 0; i < a.samples.size(); ++i) {
      const auto &s = a.samples[i], &t = b.samples[i];
      if(i) check(a.samples[i-1].period < s.period, "Period ordering");
      near(s.input,z); near(s.observed,0.); near(s.observedError,z*.01);
      near(t.input,z*z); near(t.observed,45.); near(t.observedError,.01*180./pi);
      if(i < 4 || i > 20) {
        check(s.status == Status::Edge && std::isnan(s.predicted) && std::isnan(t.score()),"Scored edge");
      } else {
        near(s.predicted,0.); near(t.predicted,45.);
        check(s.residualError > s.observedError && t.residualError > t.observedError,"Omitted prediction noise");
        check(s.coverage > .95 && s.coverage < 1., "Kernel mass on finite interval");
      }
    }
  }
  const auto tip = analyse(station,RealTzx,dr1);
  check(tip.tested == 17 && !tip.flagged && !tip.samples.at(12).score(), "Zero tipper");
  station.reverse_polarity({{true, false, false, false, false}});
  const auto negative = analyse(station,RealZxy,dr2);
  check(!negative.flagged, "Global polarity is ambiguous in log amplitude");
  near(negative.samples[12].predicted,-135.);
  bool rejected = false;
  try { analyse(station,RealTzx,dr2); } catch(const std::invalid_argument &) { rejected = true; }
  check(rejected,"Tipper minimum-phase check should be unavailable");
  station.set_active(false);
  check(analyse(station,RealZxy,dr1).samples.empty(),"Disabled station assessed");
}

void physicalResponses() {
  auto station = make(6,4,true);
  for(double f : station.frequencies()) {
    const auto top = scale(f)*std::sqrt(10.), bottom = scale(f)*std::sqrt(1000.);
    const auto t = std::tanh(1500.*scale(f)/std::sqrt(10.));
    const auto z = top*(bottom+top*t)/(top+bottom*t);
    const double e = .015*std::abs(z);
    station.set_data(f,{RealZxy,ImagZxy},{z.real(),z.imag()},{e,e});
  }
  for(auto relation : {dr1,dr2}) {
    auto result = analyse(station,RealZxy,relation);
    check(!result.flagged && result.tested > 30, "Two-layer false alarm on irregular grid");
    for(const auto &s : result.samples) if(s.status == Status::Tested) {
      check(std::abs(s.residual) < (relation == dr1 ? .02*std::sqrt(1000.) : 1.), "Incorrect dispersion sign or scale");
      check(s.tail >= 0. && s.interpolation >= 0., "Negative sensitivity");
    }
  }
  // An analytic relaxation and an all-pass response with a zero in the
  // lower half plane. The latter is causal but not minimum phase.
  station = make(12,4);
  for(double f : station.frequencies()) {
    const auto v = 1./Complex(1.,f);
    const auto z = scale(f)*(2.*v-1.);
    const double e = .01*std::abs(z);
    station.set_data(f,{RealTzy,ImagTzy, RealZxy,ImagZxy, RealZxx,ImagZxx},
      {v.real(),v.imag(), z.real(),z.imag(), z.real(),z.imag()}, {.002,.002,e,e,e,e});
  }
  const auto tip = analyse(station,RealTzy,dr1);
  check(!tip.flagged && tip.tested == 73,"Incorrect tipper transform");
  near(tip.samples[48].predicted,-.5,.002);
  const auto real = analyse(station,RealZxy,dr1), phase = analyse(station,RealZxy,dr2);
  near(real.samples[48].predicted,-1.,.004);
  check(!real.flagged && !analyse(station,RealZxx,dr1).flagged && phase.samples[48].review,
        "Causality conflated with minimum phase");
}

void gapsAndFindings() {
  auto station = make();
  for(auto f : {1., 1000.}) {
    const auto z = 10.*scale(f)*std::polar(1.,pi/8.);
    const double e = .01*std::abs(z);
    station.set_data(f,{RealZxy,ImagZxy},{z.real(),z.imag()},{e,e});
  }
  for(auto relation : {dr1,dr2}) {
    const auto result = analyse(station,RealZxy,relation);
    check(result.samples[12].review && !result.samples[0].review,"Phase spike or edge handling");
    check(result.samples[12].score() > 10., "Unexpectedly weak phase discrepancy");
    Options opt;
    opt.sigma = 100.;
    check(!analyse(station,RealZxy,relation,opt).flagged,"Ignored review threshold");
    opt.maximumGapRatio = 1.5;
    check(!analyse(station,RealZxy,relation,opt).tested,"Bridged oversized gap");
    opt.sigma = NAN;
    bool rejected = false;
    try { analyse(station,RealZxy,relation,opt); } catch(const std::invalid_argument &) { rejected = true; }
    check(rejected,"Invalid settings");
  }
  station.set_data_mask(RealZxy,1.,false);
  auto result = analyse(station,RealZxy,dr1);
  check(result.samples[12].status == Status::Masked && result.samples[11].band != result.samples[13].band &&
        result.tested == 8 && !result.flagged, "Mask did not split the band");
  station.set_data_mask(RealZxy,1.,true);
  for(const auto &pair : std::vector<std::pair<double,Status>>{{0.,Status::Error},{NAN,Status::Error},
        {1.e20,Status::Extreme},{1.,Status::LowSignal}}) {
    station.set_data(1.,{RealZxy,ImagZxy},{.01,.01},{pair.first,.001});
    const auto r = analyse(station,RealZxy,dr2);
    check(r.samples[12].status == pair.second && r.tested == 8,"Invalid measurement contributed to phase");
  }
  station.set_data(1.,{RealZxy},{NAN},{.01});
  check(analyse(station,RealZxy,dr1).samples[12].status == Status::Missing,"Used incomplete pair");
  int calls = 0;
  const auto cancelled = analyse(station,RealZyx,dr1,{},[&] { return ++calls > 6; });
  check(cancelled.cancelled && cancelled.samples.empty(),"Cancellation retained partial results");
  auto shortData = make(2,1);
  check(analyse(shortData,RealZxy,dr2).samples[2].status == Status::ShortBand,"Insufficient support");
}

void numericalLimits() {
  // A constant slope over exactly two decades leaves one supported
  // point. Reference integral of ln(coth(|x|/2))/pi on ±ln(10) from
  // independent adaptive quadrature, without using the series expansion.
  auto station = make(5,1);
  for(double f : station.frequencies())
    station.set_data(f,{RealTzx,ImagTzx},{.2-.03*std::log(f),-.03*pi/2.},{.001,.001});
  const auto band = analyse(station,RealTzx,dr1);
  check(band.tested == 1 && !band.flagged,"Exact edge guard or tail allowance");
  const auto &s = band.samples[5];
  near(s.coverage,.9188526639196959,1.e-13);
  near(s.predicted,-.04329991168052291,1.e-13);
  near(s.tail,.007647956246647962,1.e-13);
  near(s.interpolation,0.,1.e-13);
  Options edges;
  edges.includeEdges = true;
  const auto extended = analyse(station,RealTzx,dr1,edges);
  check(extended.tested == 1 && extended.edgeEstimates == 10 && !extended.edgeFlagged,
        "Constant-slope edge sensitivity");
  for(const auto &point : extended.samples) {
    // Extending a constant slope gives exactly -pi/2 times that slope.
    near(point.trendPrediction,-.03*pi/2.,1.e-13);
    near(point.predicted,point.coverage*point.trendPrediction,1.e-13);
    near(point.tail,2.*std::abs(point.residual),1.e-13);
  }

  station = make();
  auto frequencies = station.frequencies();
  frequencies[11] = 1.-1.e-12;
  station.set_frequencies({frequencies.begin(),frequencies.end()});
  const auto duplicate = analyse(station,RealZxy,dr1);
  check(duplicate.samples[12].status == Status::Duplicate && duplicate.samples[13].status == Status::Duplicate &&
        duplicate.samples[11].band != duplicate.samples[14].band,"Near-coincident periods created a singular slope");

  station = make();
  const auto z = 10.*scale(1.);
  station.set_data(1.,{RealZxy,ImagZxy},{z.real(),z.imag()},{1.e29,1.e-4});
  station.set_error_floor(ErrorFloor::Options{.05, 100.});
  const auto replaced = analyse(station,RealZxy,dr1);
  check(replaced.samples[12].status == Status::Extreme && replaced.samples[12].realError < 1. &&
        replaced.tested == 8,"Error replacement hid an extreme original error");
  near(replaced.errorFloor,.05);
}

void edgeEstimates() {
  Options opt;
  opt.includeEdges = true;
  auto station = make();
  for(double f : {1.e-3,1.e3}) {
    const auto z = 10.*scale(f)*std::polar(1.,pi/8.);
    const double e = .01*std::abs(z);
    station.set_data(f,{RealZxy,ImagZxy,RealTzx,ImagTzx},{z.real(),z.imag(),0.,.2},{e,e,.002,.003});
  }
  for(auto relation : {dr1,dr2}) {
    const auto c = relation == dr1 ? RealTzx : RealZxy;
    const auto original = analyse(station,c,relation);
    const auto result = analyse(station,c,relation,opt);
    check(!original.edgeEstimates && !original.edgeFlagged && result.tested == original.tested &&
          result.flagged == original.flagged && result.edgeEstimates == 8 && result.edgeFlagged == 2,
          "Wrong interior / edge counts");
    for(unsigned i = 0; i < result.samples.size(); ++i) {
      const auto &s = result.samples[i], &t = original.samples[i];
      check(s.compared() && std::isfinite(s.score()),"Unscored estimate");
      if(t.status == Status::Tested) {
        check(s.status == t.status && s.review == t.review,"Edge option changed interior");
        near(s.predicted,t.predicted,0.); near(s.score(),t.score(),0.);
      } else {
        check(s.status == Status::EdgeEstimate && !t.compared(),"Missing edge annotation");
        if(i == 0 || i+1 == result.samples.size()) {
          check(s.review && s.coverage <= .5 && s.coverage > .499,"Endpoint mismatch missed");
          near(s.predicted,relation == dr1 ? 0. : 45.);
        }
      }
    }
  }
  // With only one interior datum, a majority of opposite-polarity
  // observations at the edges must not pick a different phase branch.
  auto polarity = make(4,1);
  for(double f : polarity.frequencies()) if(f != 1.) {
    const auto z = -10.*scale(f);
    const double e = .01*std::abs(z);
    polarity.set_data(f,{RealZxy,ImagZxy},{z.real(),z.imag()},{e,e});
  }
  const auto signs = analyse(polarity,RealZxy,dr2,opt);
  check(signs.tested == 1 && !signs.flagged && signs.edgeFlagged == 8,"Edge polarity changed interior branch");
  near(signs.samples[4].predicted,45.);

  // A turn can make the half-decade slope zero while leaving a
  // substantial quarter-decade trend. Only the provisional allowance
  // includes that alternative, even when the comparison is at the end.
  auto bend = make(8,1);
  for(double f : bend.frequencies())
    bend.set_data(f,{RealTzx,ImagTzx},{f > 4. && f < 6. ? .1 : 0., 0.},{.002,.002});
  const auto turn = analyse(bend,RealTzx,dr1,opt);
  const auto &end = turn.samples.front();
  near(end.predicted,end.trendPrediction);
  check(end.tail > .15 && turn.samples[8].tail == 0., "Edge trend reversal hidden by longer secant");

  station.set_data_mask(RealZxy,1.,false);
  const auto split = analyse(station,RealZxy,dr2,opt);
  check(split.samples[12].status == Status::Masked && !split.samples[12].compared() &&
        split.samples[11].band != split.samples[13].band && split.samples[11].coverage < .5 &&
        split.samples[13].coverage < .5 && split.edgeEstimates == 16 && split.edgeFlagged == 2,
        "Provisional comparison crossed a mask");
  opt.edgeDecades = 2.;
  const auto shortBand = analyse(make(4,1),RealZxy,dr2,opt);
  check(shortBand.tested == 0 && shortBand.edgeEstimates == 9 && !shortBand.edgeFlagged,
        "All-provisional band reported as ordinary tests");
  opt.maximumGapRatio = 1.01;
  const auto isolated = analyse(station,RealZxy,dr2,opt);
  check(!isolated.tested && !isolated.edgeEstimates && isolated.samples[0].status == Status::ShortBand,
        "Provisional comparison bridged gaps");
}

void localDisturbances() {
  // On symmetric log periods a gain error has cancelling slope
  // contributions at its own period, with opposite effects on the flanks.
  auto station = make();
  const auto z = 10.*scale(1.);
  const auto e = .01*std::abs(z);
  station.set_data(1.,{RealZxy,ImagZxy},{2.*z.real(),2.*z.imag()},{2.*e,2.*e});
  for(auto relation : {dr1,dr2}) {
    const auto data = analyse(station,RealZxy,relation);
    check(data.samples[11].review && !data.samples[12].review && data.samples[13].review &&
          data.samples[11].residual*data.samples[13].residual < 0., "Gain spike did not affect neighbouring predictions");
  }
  station.set_data(1.,{RealZxy,ImagZxy},{-z.real(),-z.imag()},{e,e});
  const auto phase = analyse(station,RealZxy,dr2);
  check(phase.flagged == 1 && phase.samples[12].review,"Local sign reversal folded into the same phase branch");
  near(std::abs(phase.samples[12].residual),180.);
}

// Differentiate the complete residual numerically. Unequal errors and
// irregular periods make the same-period noise covariance nonzero.
void propagation() {
  auto site = make(4,2,true);
  for(double f : site.frequencies()) {
    const auto z = 10.*scale(f);
    site.set_data(f,{RealZxy,ImagZxy},{z.real(),z.imag()},{.007*std::abs(z),.03*std::abs(z)});
  }
  Options opt;
  opt.includeEdges = true;
  for(auto rel : {dr1,dr2}) for(unsigned index : {0u,8u,16u}) {
    const auto sample = analyse(site,RealZxy,rel,opt).samples.at(index);
    double error = 0.;
    for(unsigned j=0; j<site.frequencies().size(); ++j) for(auto part : {RealZxy,ImagZxy}) {
      double v,e;
      check(site.scalar_value(part,j,v,e),"Fixture");
      const auto perturbed = [&](double h) {
        auto copy = site;
        copy.set_scalar(part,j,v+h*e,e);
        return analyse(copy,RealZxy,rel,opt).samples.at(index).residual;
      };
      error = std::hypot(error,(perturbed(1.e-4)-perturbed(-1.e-4))/2.e-4);
    }
    near(sample.residualError,error,1.e-7);
  }
}
}

int main() {
  try {
    halfspace(); physicalResponses(); gapsAndFindings(); numericalLimits(); edgeEstimates(); localDisturbances(); propagation();
    std::cout << "Dispersion checks passed.\n";
  } catch(const std::exception &error) { std::cerr << error.what() << '\n'; return 1; }
}
