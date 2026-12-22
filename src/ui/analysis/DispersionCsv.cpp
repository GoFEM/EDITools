#include "ui/analysis/DispersionCsv.h"
#include "core/AutoMask.h"
#include <QString>
#include <QTextStream>

namespace DispersionCsv {
void header(QTextStream &out, Format format) {
  if(format == Format::Audit) out << "# dispersion,";
  out << "station,component,relation,frequency_hz,period_s,band,status,input_unit,output_unit,input,"
         "observed,observed_error,predicted,residual,residual_error,tail_allowance,interpolation_allowance,"
         "kernel_coverage,excess_sigma,review,review_sigma,edge_decades,maximum_gap_ratio,extreme_error_ohm,"
         "grid,floor_fraction,scalar_unit,effective_real_error,effective_imaginary_error,check_edges,trend_prediction\n";
}

void rows(QTextStream &out, const QString &station, RealDataType component, Dispersion::Relation relation,
          const Dispersion::Options &options, const Dispersion::Result &result, bool fromSavedSource, Format format) {
  const bool phase = relation == Dispersion::Relation::AmplitudePhase;
  const bool tipper = component == RealTzx || component == RealTzy;
  const auto units = phase ? "ohm_m,deg" : tipper ? "1,1" : "sqrt(ohm_m),sqrt(ohm_m)";
  const auto quoted = '"' + QString(station).replace('"', "\"\"") + '"';
  const auto number = [](double x) { return std::isfinite(x) ? QString::number(x, 'g', 17) : QString(); };
  for(const auto &s : result.samples) {
    if(format == Format::Audit) out << "# dispersion,";
    out << quoted << ',' << AutoMask::componentName(component) << ',' << (phase ? "DR-II" : "DR-I")
        << ',' << number(s.frequency) << ',' << number(s.period) << ',';
    if(s.band) out << s.band;
    out << ',' << Dispersion::name(s.status) << ',' << units;
    for(double value : {s.input, s.observed, s.observedError, s.predicted, s.residual, s.residualError,
                        s.tail, s.interpolation, s.coverage, s.score()})
      out << ',' << number(value);
    out << ',';
    if(s.compared()) out << int(s.review);
    out << ',' << number(options.sigma) << ',' << number(options.edgeDecades) << ','
        << number(options.maximumGapRatio) << ',' << number(options.extremeImpedanceError)
        << ',' << (fromSavedSource ? "before_resampling" : "native") << ',' << number(result.errorFloor)
        << ',' << (tipper ? "1" : "ohm") << ',' << number(s.realError) << ',' << number(s.imaginaryError)
        << ',' << int(options.includeEdges) << ',' << number(s.trendPrediction) << '\n';
  }
}
}
