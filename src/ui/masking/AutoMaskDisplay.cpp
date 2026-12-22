#include "ui/masking/AutoMaskDisplay.h"
#include "core/AutoMaskSource.h"
#include "ui/analysis/DispersionCsv.h"
#include "qcustomplot.h"

namespace AutoMaskDisplay {
using namespace AutoMask;
namespace {
QString number(double value, int digits = 5) {
  return std::isfinite(value) ? QString::number(value, 'g', digits) : QStringLiteral("—");
}
QString pairText(const std::array<double, 2> &a) {
  return a[0] == a[1] ? number(a[0]) : number(a[0]) + " / " + number(a[1]);
}
}

QString interval(const Finding &f) {
  if(f.sourceHz.empty()) return QStringLiteral("—");
  const auto bounds = std::minmax_element(f.sourceHz.begin(), f.sourceHz.end());
  if(*bounds.first == *bounds.second) return number(*bounds.first, 7) + " Hz";
  if(*bounds.first >= 1.) return number(*bounds.first) + "–" + number(*bounds.second) + " Hz";
  return number(1. / *bounds.second) + "–" + number(1. / *bounds.first) + " s";
}

QString title(const Finding &f) {
  const auto component = QString::fromUtf8(componentName(f.component));
  const auto label = QString::fromStdString(f.title);
  if(f.code == "EXTREME_COMPONENT")
    return QObject::tr("%1 · %2/%3 original errors extreme").arg(component).arg(f.support).arg(f.tested);
  return component + " · " + label + (f.scope == Scope::Component ? QString() : " · " + interval(f));
}

QString sourceText(const Point &p) {
  QStringList lines;
  const auto unit = p.component == RealZxy || p.component == RealZyx ? QStringLiteral(" Ω") : QString();
  for(const auto &s : p.sources) {
    auto line = QObject::tr("%1 Hz · reported %2 → effective %3%4").arg(number(s.frequency, 9), pairText(s.reported),
      pairText(s.effective), unit);
    if(s.replaced) line += QObject::tr(" · replaced");
    if(s.extreme) line += QObject::tr(" · extreme");
    if(s.emptyMarker) line += QObject::tr(" · EDI EMPTY²");
    if(std::isfinite(s.referenceError)) line += QObject::tr(" · main EDI %1%2").arg(number(s.referenceError), unit);
    if(p.sources.size() > 1 && s.frequency == p.scoredFrequency) line += QObject::tr(" · scored");
    lines << line;
  }
  return lines.join('\n');
}

QString planText(const Edits &edits) {
  unsigned direct = 0, paired = 0, pt = 0;
  for(const auto &site : edits) for(const auto &e : site.second) {
    if(e.first == RealZxx || e.first == RealZyy) ++paired;
    else if(e.first >= PTxx && e.first <= PTyy) ++pt;
    else ++direct;
  }
  return QObject::tr("%1 direct · %2 paired diagonals · %3 linked PT").arg(direct).arg(paired).arg(pt);
}

QString dispersionText(const Result &result) {
  unsigned tested = 0, review = 0, edges = 0, edgeReview = 0;
  for(const auto &scan : result.dispersion) {
    tested += scan.result.tested;
    review += scan.result.flagged;
    edges += scan.result.edgeEstimates;
    edgeReview += scan.result.edgeFlagged;
  }
  if(!tested && !edges) return QObject::tr("Causality · insufficient continuous coverage");
  auto text = QObject::tr("Causality · %1 interior comparisons · %2 for review").arg(tested).arg(review);
  if(edges) text += QObject::tr(" · %1 edge estimates · %2 for review").arg(edges).arg(edgeReview);
  return text;
}

std::vector<Overlay> overlays(const Result &result) {
  std::vector<Overlay> out;
  for(const auto &f : result.findings) {
    if(f.scope == Scope::Component || f.currentPointIndices.empty()) continue;
    const auto &v = f.currentPointIndices;
    out.push_back({f.component, 1./result.points[v.front()].frequency, 1./result.points[v.back()].frequency,
      title(f) + "\n" + QString::fromStdString(f.detail), f.action == Action::LowPrecision});
  }
  return out;
}

QCPItemRect *shade(QCustomPlot *plot, QCPAxisRect *axis, double first, double last, bool stripe) {
  auto *rect = new QCPItemRect(plot);
  rect->setObjectName("autoMaskReviewBand");
  rect->setSelectable(false);
  rect->setClipAxisRect(axis);
  rect->setLayer("grid");
  rect->setBrush(QColor(241, 161, 17, stripe ? 70 : 33));
  rect->setPen(QPen(QColor(174, 102, 0, 150), 1., Qt::DashLine));
  for(auto *position : {rect->topLeft, rect->bottomRight}) {
    position->setAxes(axis->axis(QCPAxis::atBottom), axis->axis(QCPAxis::atLeft));
    position->setAxisRect(axis);
    position->setTypeX(QCPItemPosition::ptPlotCoords);
    position->setTypeY(QCPItemPosition::ptAxisRectRatio);
  }
  const double margin = first == last ? 1.055 : 1.012;
  rect->topLeft->setCoords(first/margin, 0.);
  rect->bottomRight->setCoords(last*margin, stripe ? .055 : 1.);
  return rect;
}
void writeAudit(QTextStream &out, const Result &result, const Options &used,
                const std::vector<bool> &checked, const std::vector<bool> &keepDiagonal,
                bool paired, bool linked, const Edits &edits) {
  out << "# preset=" << AutoMask::presetName(AutoMask::matchingPreset(used)) << ",high_confidence=" << used.highConfidence
      << ",multiscale=" << used.multiscale << ",empirical_scatter=" << used.empiricalScatter << '\n';
  out << "# XY=" << used.components[0] << ",YX=" << used.components[1]
      << ",Tzx=" << used.components[2] << ",Tzy=" << used.components[3] << '\n';
  out << "# minimum_flags=" << used.minimumFlags << ",max_gap_ratio=" << used.maximumGapRatio << ",neighbours=" << used.neighbours << ",radius_km=" << used.radiusKm
      << ",period_tolerance=" << used.periodTolerance << ",min_phase_degrees=" << used.minimumPhaseDifference << ",agreement_degrees=" << used.phaseAgreement << ",rho_grid=" << used.rhoPlus.intervalsPerDecade
      << ",max_tipper_error=" << used.maximumTipperError << ",min_tipper_difference=" << used.minimumTipperDifference << ",tipper_agreement=" << used.tipperAgreement
      << ",max_relative_rho_error=" << used.maximumRelativeRhoError << ",max_phase_error_degrees=" << used.maximumPhaseError
      << ",pair_diagonals=" << paired << ",link_z_pt=" << linked << '\n';
  for(unsigned k = 0; k < AutoMask::criterionCount; ++k) out << "# criterion_" << k << "_enabled=" << used.criteria[k] << (k == 3 ? ",threshold_multiplier=" : k == 4 ? ",threshold_error_multiple=" : ",threshold_sigma=") << used.threshold[k] << '\n';
  out << "# policy=" << int(used.policy) << ",tipper_error_votes=" << (used.tipperErrorVotes || used.policy == Policy::Legacy)
      << ",tipper_limit=" << used.maximumTipperError*used.threshold[3] << ",source_errors=" << used.sourceErrors
      << ",extreme_ohms=" << used.extremeImpedanceError << ",shapes=" << used.shapes << ",polarity=" << used.polarity
      << ",band_fits=" << used.bandFits << ",band_gap_ratio=" << used.bandGapRatio << ",band_min_n=" << used.bandSamples
      << ",band_decades=" << used.bandDecades << ",band_sigma=" << used.bandSigma << ",band_fraction=" << used.bandFraction
      << ",tipper_peaks=" << used.tipperPeaks << ",peak_min_difference=" << used.peakDifference << ",peak_sigma=" << used.peakSigma
      << ",peak_max_decades=" << used.peakSpacing << '\n';
  auto quote = [](const std::string &s) { return '"' + QString::fromStdString(s).replace("\"", "\"\"") + '"'; };
  const auto joined = [](const QStringList &values) { return values.join('|'); };
  std::vector<QStringList> codes(result.points.size());
  if(used.policy == Policy::Native && (used.realImaginary || used.amplitudePhase)) {
    out << "# real_imaginary=" << used.realImaginary << ",amplitude_phase=" << used.amplitudePhase
        << ",review_sigma=" << used.dispersionSigma << ",edge_decades=" << used.dispersionEdge
        << ",check_edges=" << used.dispersionEdges << '\n';
    DispersionCsv::header(out, DispersionCsv::Format::Audit);
    for(const auto &scan : result.dispersion)
      DispersionCsv::rows(out, QString::fromStdString(scan.station), scan.component, scan.relation,
                          used.dispersionOptions(), scan.result, scan.fromSavedSource, DispersionCsv::Format::Audit);
  }
  out << "# coverage,station,component,measured,extreme,replaced,edi_matches,delivery_count\n";
  for(const auto &c : result.coverage) {
    out << "# coverage," << quote(c.station) << ',' << componentName(c.component) << ','
        << c.measured << ',' << c.extreme << ',' << c.replaced << ',';
    if(used.references && used.references->edi) out << c.matched;
    out << ',';
    if(c.delivered >= 0) out << c.delivered;
    out << '\n';
  }
  out << "# finding,station,component,scope,action,code,support,tested,metric,threshold,native_hz,current_hz,checked_hz,detail\n";
  for(const auto &f : result.findings) {
    QStringList source, current, chosen;
    for(double hz : f.sourceHz) source << number(hz, 17);
    for(auto i : f.currentPointIndices) {
      current << number(result.points[i].frequency, 17);
      if(checked[i]) chosen << current.back();
      codes[i] << QString::fromStdString(f.code);
    }
    out << "# finding," << quote(f.station) << ',' << componentName(f.component) << ',' << scopeName(f.scope)
        << ',' << actionName(f.action) << ',' << QString::fromStdString(f.code) << ',' << f.support << ',' << f.tested
        << ',' << number(f.metric, 17) << ',' << number(f.threshold, 17) << ',' << joined(source) << ','
        << joined(current) << ',' << joined(chosen) << ',' << quote(f.detail) << '\n';
  }
  std::map<std::string, std::map<double, std::set<RealDataType>>> plan;
  for(const auto &site : edits) for(const auto &change : site.second) plan[site.first][change.second].insert(change.first);
  out << "station,component,period_s,rho_score,period_score,spatial_score,uncertainty_ratio,band_score,rho_flag,period_flag,spatial_flag,uncertainty_flag,band_flag,suggested,checked,rho_detail,period_detail,spatial_detail,uncertainty_detail,band_detail,rho_run_length,rho_vote,votes,confidence,evidence,reason,period_support,period_windows,band_length,spatial_context,spatial_unsupported,current_hz,scored_native_hz,verified,source_hz,reported_re,reported_im,effective_re,effective_im,replaced,extreme,edi_empty_squared,reference_error,uncertainty_vote,reason_codes,keep_diagonal,direct_edit,paired_edit,linked_pt\n";
  for(unsigned i = 0; i < result.points.size(); ++i) {
    const auto &p = result.points[i]; out << quote(p.station) << ',' << AutoMask::componentName(p.component) << ',' << 1./p.frequency;
    for(double score : p.scores) out << ',' << (std::isfinite(score) ? QString::number(score, 'g', 17) : QString());
    for(bool flag : p.flagged) out << ',' << flag;
    out << ',' << p.candidate << ',' << checked[i];
    for(const auto &detail : p.details) out << ',' << quote(detail);
    out << ',' << p.rhoRunLength << ',' << (p.flagged[0] && !p.rhoReviewOnly()) << ',' << p.votes()
        << ',' << AutoMask::confidenceName(p.confidence) << ',' << p.evidence << ',' << quote(p.reason)
        << ',' << p.periodSupport << ',' << p.periodWindows << ',' << p.bandLength
        << ',' << p.spatialContext << ',' << p.spatialUnsupported << ',' << p.frequency << ','
        << number(p.scoredFrequency, 17) << ',' << p.targetVerified;
    std::array<QStringList, 9> provenance;
    for(const auto &s : p.sources) {
      provenance[0] << number(s.frequency, 17);
      for(unsigned k = 0; k < 2; ++k) {
        provenance[1+k] << number(s.reported[k], 17);
        provenance[3+k] << number(s.effective[k], 17);
      }
      provenance[5] << QString::number(s.replaced);
      provenance[6] << QString::number(s.extreme);
      provenance[7] << QString::number(s.emptyMarker);
      provenance[8] << number(s.referenceError, 17);
    }
    for(const auto &column : provenance) out << ',' << joined(column);
    const auto &changes = plan[p.station][p.frequency];
    const bool direct = changes.count(p.component);
    const bool keep = !keepDiagonal.empty() && keepDiagonal[i];
    QString diagonal;
    QStringList tensor;
    if(direct && (p.component == RealZxy || p.component == RealZyx)) {
      if(!keep && p.component == RealZxy && changes.count(RealZxx)) diagonal = "XX";
      if(!keep && p.component == RealZyx && changes.count(RealZyy)) diagonal = "YY";
      for(const auto type : {PTxx, PTxy, PTyx, PTyy}) if(changes.count(type))
        tensor << QStringList{"PTxx", "PTxy", "PTyx", "PTyy"}.at(type_to_column_table.at(type));
    }
    out << ',' << p.uncertaintyVote() << ',' << joined(codes[i]) << ',' << keep << ',' << direct
        << ',' << diagonal << ',' << joined(tensor) << '\n';
  }
}
}
