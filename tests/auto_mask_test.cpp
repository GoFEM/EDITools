#include "ui/masking/AutoMaskDialog.h"
#include "app/MainWindow.h"
#include "core/MTSurveyData.h"
#include "ui/workspace/SurveyHistory.h"
#include "qcustomplot.h"
#include <QApplication>
#include <QAction>
#include <QElapsedTimer>
#include <QListWidget>
#include <QTreeWidget>
#include <QProgressDialog>
#include <QSettings>
#include <QTabBar>
#include <QThread>
#include <QCheckBox>
#include <QDialog>
#include <QDoubleSpinBox>
#include <QFileDialog>
#include <QLabel>
#include <QPushButton>
#include <QSpinBox>
#include <QTableWidget>
#include <QTemporaryDir>
#include <QTimer>
#include <boost/archive/binary_oarchive.hpp>
#include <fstream>
#include <iostream>
#include <sstream>

namespace {
void check(bool ok, const char *text) { if(!ok) throw std::runtime_error(text); }
template<class Predicate> void waitFor(Predicate ready, const char *message) {
  QElapsedTimer clock;
  clock.start();
  while (!ready() && clock.elapsed() < 5000) {
    QApplication::processEvents(QEventLoop::AllEvents, 10);
    QThread::msleep(1);
  }
  check(ready(), message);
}
void analyseAndWait(QPushButton *analyse) {
  analyse->click();
  waitFor([&] { return analyse->isEnabled(); }, "Auto-mask review did not finish");
}
std::string bytes(const MTSurveyData &survey) {
  std::ostringstream out; boost::archive::binary_oarchive archive(out); archive << survey; return out.str();
}
MTSurveyData fixture(const QString &directory, bool spike = true) {
  const auto path = directory + "/auto-mask.data";
  {
    std::ofstream out(path.toStdString()); out.precision(17);
    for(unsigned n = 0; n < 6; ++n) for(unsigned p = 0; p < 9; ++p) {
      const double f = std::pow(2., -double(p)); const char name = 'A' + n;
      const bool bad = spike && n == 0 && p == 4;
      const std::vector<RealDataType> types{RhoZxy, PhsZxy, RhoZyx, PhsZyx, RhoZxx, PhsZxx, RhoZyy, PhsZyy, RealTzx, ImagTzx, RealTzy, ImagTzy, PTxx, PTxy, PTyx, PTyy};
      const std::vector<double> values{100.*std::pow(2., .1*p)*(bad ? 10. : 1.), 45.+p+(bad ? 60. : 0.), 150., -135., 1., 45., 1., 45., .1, .2, .3, .4, 1., .1, .1, 1.};
      for(unsigned i = 0; i < types.size(); ++i) out << Datum::convert_type_to_string(types[i]) << ' ' << f << " Plane_wave " << name << ' ' << values[i] << ' ' << (i >= 8 && i < 12 ? .01 : 1.) << '\n';
    }
  }
  MTSurveyData survey; survey.load_from_gofem(path.toStdString());
  for(unsigned n = 0; n < 6; ++n) survey.get_station_data(std::string(1, 'A'+n)).set_position({{40.+.01*n, -115., 0.}});
  return survey;
}
const AutoMask::Point &point(const AutoMask::Result &result, double frequency = 1./16., RealDataType component = RealZxy) {
  for(const auto &p : result.points) if(p.station == "A" && p.frequency == frequency && p.component == component) return p;
  throw std::runtime_error("Expected assessment missing");
}
template<class T> T *control(QWidget &d, const char *name) {
  auto *result = d.findChild<T *>(name); check(result, "Missing auto-mask control"); return result;
}
void engine(const QString &directory) {
  auto survey = fixture(directory); const auto original = bytes(survey);
  AutoMask::Options options; options.criteria[0] = false; options.minimumFlags = 2;
  auto result = AutoMask::analyse(survey, {"A"}, options);
  check(point(result).candidate && point(result).votes() == 2, "Isolated spike not nominated by period and spatial checks");
  for(const auto &p : result.points) if(p.candidate) check(p.component == RealZxy && p.frequency == 1./16., "Healthy point nominated");
  check(!std::isfinite(point(result, 1.).scores[1]), "Endpoint extrapolated");
  for(unsigned k = 0; k < AutoMask::criterionCount; ++k) {
    options.criteria.fill(false); options.criteria[k] = true; options.minimumFlags = 1;
    result = AutoMask::analyse(survey, {"A"}, options);
    check(point(result).candidate == (k == 1 || k == 2), "Single criterion switch ignored or missing impedance used");
    for(unsigned j = 0; j < AutoMask::criterionCount; ++j) if(j != k) check(!std::isfinite(point(result).scores[j]) && !point(result).flagged[j], "Disabled criterion computed or voted");
  }
  options.criteria = {{false, false, false}};
  for(const auto &p : AutoMask::analyse(survey, {"A"}, options).points) check(!p.candidate, "All-disabled checks nominated a mask");
  options.criteria = {{false, true, true}}; options.minimumFlags = 3;
  check(!point(AutoMask::analyse(survey, {"A"}, options)).candidate, "Minimum agreement ignored");
  options.minimumFlags = 2; options.threshold.fill(100.);
  check(!point(AutoMask::analyse(survey, {"A"}, options)).candidate, "Thresholds ignored");
  options = {}; options.criteria[0] = false; options.components = {{false, true, false, false}};
  for(const auto &p : AutoMask::analyse(survey, {"A"}, options).points) check(p.component == RealZyx && !p.candidate, "Component toggle ignored");
  options.components[0] = true; options.maximumGapRatio = 1.5;
  check(!std::isfinite(point(AutoMask::analyse(survey, {"A"}, options)).scores[1]), "Large gap bridged");
  options.maximumGapRatio = 3.; options.radiusKm = .01;
  check(!std::isfinite(point(AutoMask::analyse(survey, {"A"}, options)).scores[2]), "Neighbour radius ignored");
  options.radiusKm = 100.; options.minimumPhaseDifference = 90.;
  check(!point(AutoMask::analyse(survey, {"A"}, options)).flagged[2], "Minimum angular departure ignored");
  options.minimumPhaseDifference = 15.;
  check(bytes(survey) == original, "Analysis changed values, masks or errors");
  auto cancelled = AutoMask::analyse(survey, {"A", "B"}, options, [](unsigned done, unsigned) { return done == 0; });
  check(cancelled.cancelled && cancelled.points.empty() && bytes(survey) == original, "Cancellation retained candidates or mutated data");
  survey.get_station_data("A").set_data_mask(RealZxy, 1./8., false);
  check(!std::isfinite(point(AutoMask::analyse(survey, {"A"}, options)).scores[1]), "Masked reference gap bridged");
  survey.get_station_data("A").set_data_mask(RealZxy, 1./16., false);
  result = AutoMask::analyse(survey, {"A"}, options);
  for(const auto &p : result.points) check(p.component != RealZxy || p.frequency != 1./16., "Masked target reassessed");
  survey = fixture(directory, false);
  for(const auto &p : AutoMask::analyse(survey, {"A"}, options).points) check(!p.candidate && !p.flagged[1] && !p.flagged[2], "Smooth trend flagged");
  for(const auto &name : survey.get_stations_names()) {
    auto &s = survey.get_station_data(name);
    for(double f : s.frequencies()) s.set_data(f, {PhsZxy, RhoZxy}, {name == "A" ? -179. : 179., name == "A" ? 10000. : 100.}, {1., 1.});
  }
  for(const auto &p : AutoMask::analyse(survey, {"A"}, options).points) check(!p.flagged[1] && !p.flagged[2], "Circular phase seam or static amplitude shift flagged");
  for(const auto *name : {"B", "C", "D"}) survey.set_active_flag(name, false);
  check(!std::isfinite(point(AutoMask::analyse(survey, {"A"}, options)).scores[2]), "Disabled neighbours used");
  survey.set_active_flag("A", false); result = AutoMask::analyse(survey, {"A"}, options);
  check(result.disabled == 1 && result.points.empty(), "Disabled target analysed");
}
void impedance(const QString &directory) {
  auto survey = fixture(directory); auto &station = survey.get_station_data("A");
  const double pi = std::acos(-1.), mu = 4e-7*pi;
  station.set_size(24, true); std::set<double> frequencies;
  for(unsigned i = 0; i < 24; ++i) frequencies.insert(1./std::pow(10., -3.+i*7./23.));
  station.set_frequencies(frequencies);
  for(double f : frequencies) {
    const auto top = std::sqrt(std::complex<double>(0., 2*pi*f*mu*10.)), bottom = std::sqrt(std::complex<double>(0., 2*pi*f*mu*1000.));
    const auto k = std::tanh(std::sqrt(std::complex<double>(0., 2*pi*f*mu/10.))*1500.);
    const auto z = top*(bottom+top*k)/(top+bottom*k); const double e = .001*std::abs(z);
    station.set_data(f, {RealZxy, ImagZxy}, {z.real(), z.imag()}, {e, e});
  }
  station.calculate_apparent_resistivity(); station.calculate_phase(); station.set_error_floor(0.);
  const auto original = bytes(survey);
  AutoMask::Options options; options.criteria = {{true, false, false}}; options.components = {{true, false, false, false}}; options.minimumFlags = 1;
  options.rhoPlus.intervalsPerDecade = 4;
  auto result = AutoMask::analyse(survey, {"A"}, options);
  for(const auto &p : result.points) check(!std::isfinite(p.scores[0]) && !p.candidate, "Provisional rho+ fit contributed a vote");
  options.rhoPlus.intervalsPerDecade = 12;
  const auto direct = ImpedanceAnalysis::rhoPlus(ImpedanceAnalysis::curve(station, ImpedanceAnalysis::Quantity::XY), options.rhoPlus);
  check(direct.converged && direct.gridStable, "Stable rho+ fixture failed");
  result = AutoMask::analyse(survey, {"A"}, options);
  check(result.points.size() == direct.observed.size(), "Rho+ sample count differs");
  for(unsigned i = 0; i < direct.observed.size(); ++i) {
    const double expected = std::max(std::abs(direct.rhoResidual[i]), std::abs(direct.phaseResidual[i]));
    check(std::abs(result.points[i].scores[0]-expected) < 1e-10, "Auto mask did not use main-data propagated errors");
  }
  check(bytes(survey) == original, "Rho+ analysis changed errors or masks");
}
// A 100 ohm-m half-space with a four-degree phase offset at selected periods.
MTSurveyData rhoFixture(const QString &directory, std::set<unsigned> offsets) {
  auto survey = fixture(directory, false);
  auto &station = survey.get_station_data("A");
  const double pi = std::acos(-1.);
  std::set<double> frequencies;
  for(unsigned i = 0; i < 17; ++i) frequencies.insert(std::ldexp(1., -int(i)));
  station.set_size(frequencies.size(), true);
  station.set_frequencies(frequencies);
  for(unsigned i = 0; i < 17; ++i) {
    const double f = std::ldexp(1., -int(i));
    const double magnitude = std::sqrt(2*pi*f * 4e-7*pi * 100.);
    const auto z = std::polar(magnitude, (offsets.count(i) ? 49. : 45.) * pi/180.);
    station.set_data(f, {RealZxy, ImagZxy}, {z.real(), z.imag()}, {.01*magnitude, .01*magnitude});
  }
  station.calculate_apparent_resistivity();
  station.calculate_phase();
  station.set_error_floor(0.);
  return survey;
}

void rhoSupport(const QString &directory) {
  const auto single = rhoFixture(directory, {8});
  AutoMask::Options options;
  options.components = {{true, false, false, false}};
  options.criteria = {{true, false, false, false}};
  auto result = AutoMask::analyse(single, {"A"}, options);
  const auto &isolated = point(result, 1./256.);
  check(isolated.flagged[0] && isolated.rhoRunLength == 1 && isolated.rhoReviewOnly() &&
        !isolated.votes() && !isolated.candidate, "Rho+ alone nominated an isolated point");
  options.minimumFlags = 2;
  options.criteria[1] = true;
  result = AutoMask::analyse(single, {"A"}, options);
  check(point(result, 1./256.).votes() == 2 && point(result, 1./256.).candidate,
        "An independently supported isolated Rho+ misfit lost its vote");
  auto uncertain = options;
  uncertain.criteria = {{true, false, false, true}};
  uncertain.maximumRelativeRhoError = .015;
  result = AutoMask::analyse(single, {"A"}, uncertain);
  check(point(result, 1./256.).candidate && point(result, 1./256.).flagged[3],
        "Uncertainty did not support an isolated Rho+ misfit");
  auto spatial = options;
  spatial.criteria = {{true, false, true, false}};
  auto neighbours = single;
  for(const auto *name : {"B", "C", "D", "E", "F"})
    neighbours.get_station_data(name).set_data(1./256., {PhsZxy}, {80.}, {1.});
  result = AutoMask::analyse(neighbours, {"A"}, spatial);
  const auto &unsupported = point(result, 1./256.);
  check(unsupported.spatialUnsupported && unsupported.confidence == AutoMask::Confidence::Suspicious &&
        !unsupported.candidate && !unsupported.votes(), "Unmatched flanks supplied a spatial vote");
  const auto &grid = single.get_station_data("A").frequencies();
  for(const auto *name : {"B", "C", "D", "E", "F"}) {
    auto &site = neighbours.get_station_data(name);
    site.set_size(grid.size(), true);
    site.set_frequencies(std::set<double>(grid.begin(), grid.end()));
    for(double f : grid) site.set_data(f, {RhoZxy, PhsZxy}, {100., f == 1./256. ? 80. : 45.}, {1., 1.});
  }
  result = AutoMask::analyse(neighbours, {"A"}, spatial);
  check(point(result, 1./256.).candidate && point(result, 1./256.).flagged[2],
        "Neighbour disagreement did not support an isolated Rho+ misfit");

  const auto pair = rhoFixture(directory, {7, 8});
  result = AutoMask::analyse(pair, {"A"}, options);
  for(double f : {1./128., 1./256.}) {
    const auto &p = point(result, f);
    check(p.rhoRunLength == 2 && p.flagged[1] && p.votes() == 1 && !p.candidate,
          "A Rho+ run supplied a second vote");
  }
  options.minimumFlags = 1;
  check(point(AutoMask::analyse(pair, {"A"}, options), 1./256.).candidate,
        "A Rho+ run suppressed an independent period outlier");
  options.maximumGapRatio = 1.5;
  options.criteria[1] = false;
  check(point(AutoMask::analyse(pair, {"A"}, options), 1./256.).rhoRunLength == 1,
        "Rho+ run bridged a large period gap");

  auto run = rhoFixture(directory, {7, 8, 9});
  result = AutoMask::analyse(run, {"A"});
  for(double f : {1./128., 1./256., 1./512.}) {
    const auto &p = point(result, f);
    check(p.rhoRunLength == 3 && p.rhoReviewOnly() && !p.candidate, "Consecutive Rho+ flags triggered masking");
  }
  run.get_station_data("A").set_data_mask(RealZxy, 1./256., false);
  result = AutoMask::analyse(run, {"A"});
  const auto curve = ImpedanceAnalysis::curve(run.get_station_data("A"), ImpedanceAnalysis::Quantity::XY);
  for(const auto &band : {std::vector<ImpedanceAnalysis::Sample>(curve.begin(), curve.begin()+8),
                          std::vector<ImpedanceAnalysis::Sample>(curve.begin()+9, curve.end())}) {
    const auto fit = ImpedanceAnalysis::rhoPlus(band);
    for(unsigned j = 0; j < fit.observed.size(); ++j) {
      const auto &p = point(result, 1./fit.observed[j].period);
      const double score = std::max(std::abs(fit.rhoResidual[j]), std::abs(fit.phaseResidual[j]));
      check(fit.converged && fit.gridStable ? std::abs(p.scores[0]-score) < 1.e-10 : !std::isfinite(p.scores[0]),
            "Native Rho+ fit crossed a masked period");
    }
  }
  AutoMask::Options legacy;
  legacy.policy = AutoMask::Policy::Legacy;
  result = AutoMask::analyse(run, {"A"}, legacy);
  for(double f : {1./128., 1./512.})
    check(point(result, f).rhoRunLength == 1, "Rho+ run bridged a masked period");
}

void adaptiveChecks(const QString &directory) {
  auto survey = rhoFixture(directory, {8});
  AutoMask::Options options;
  options.components = {{true, false, false, false}};
  options.criteria = {{false, true, false, false, false}};
  auto result = AutoMask::analyse(survey, {"A"}, options);
  const auto &spike = point(result, 1./256.);
  check(spike.periodWindows == 3 && spike.periodSupport == 3 && spike.votes() == 1 &&
        spike.candidate && !spike.reason.empty(), "Multiscale period support counted as independent checks");
  const auto evidence = spike.evidence;
  options.multiscale = false;
  result = AutoMask::analyse(survey, {"A"}, options);
  check(point(result, 1./256.).periodWindows == 1 && point(result, 1./256.).evidence < evidence,
        "Single-window setting did not remove corroboration");
  options.multiscale = true;
  options.highConfidence = evidence + 1;
  result = AutoMask::analyse(survey, {"A"}, options);
  check(!point(result, 1./256.).candidate && point(result, 1./256.).confidence == AutoMask::Confidence::Suspicious,
        "Eligible votes bypassed the score cutoff");
  options.highConfidence = 70;
  auto &station = survey.get_station_data("A");
  station.set_data_mask(RealZxy, 1./16., false);
  result = AutoMask::analyse(survey, {"A"}, options);
  check(point(result, 1./256.).periodWindows == 2, "Longest period window crossed a masked sample");

  auto other = fixture(directory, false);
  auto &a = other.get_station_data("A");
  for(unsigned i = 0; i < 9; ++i) {
    // Smooth offset from neighbours, crossing the phase seam.
    a.set_data(std::ldexp(1., -int(i)), {PhsZxy, RealTzx, ImagTzx},
               {std::remainder(176.+i, 360.), .4+.01*i, .4}, {1., .01, .01});
  }
  options = {};
  options.criteria[0] = false;
  result = AutoMask::analyse(other, {"A"}, options);
  for(auto component : {RealZxy, RealTzx}) {
    const auto &context = point(result, 1./16., component);
    check(context.spatialContext && context.confidence == AutoMask::Confidence::LikelyGeological &&
          !context.votes() && !context.candidate, "Smooth station difference counted as an outlier");
    const auto &endpoint = point(result, 1., component);
    check(endpoint.spatialUnsupported && !endpoint.candidate, "Endpoint was extrapolated");
  }
  a.set_data(1./16., {PhsZxy, RealTzx}, {-150., .7}, {1., .01});
  result = AutoMask::analyse(other, {"A"}, options);
  for(auto component : {RealZxy, RealTzx}) {
    const auto &p = point(result, 1./16., component);
    check(p.flagged[1] && p.flagged[2] && !p.flagged[4] && p.candidate,
          "Local outlier on a smooth offset missed or double-counted as a band");
  }
  for(const char *name : {"B", "C", "D"})
    other.get_station_data(name).set_data_mask(RealZxy, 1./8., false);
  result = AutoMask::analyse(other, {"A"}, options);
  check(!point(result).flagged[2] && point(result).spatialUnsupported, "Spatial fit crossed masked reference periods");

  for(unsigned i = 0; i < 9; ++i) {
    const double sign = i == 4 ? -1. : (i == 3 || i == 5 ? 1. : 0.);
    a.set_data(std::ldexp(1., -int(i)), {PhsZxy, RealTzx}, {45.+sign*12., .1+sign*.2}, {1., .01});
  }
  const auto original = bytes(other);
  options.criteria = {{false, false, false, false, true}};
  result = AutoMask::analyse(other, {"A"}, options);
  for(const auto &p : result.points) {
    const bool inBand = (p.component == RealZxy || p.component == RealTzx) && p.frequency <= 1./8. && p.frequency >= 1./32.;
    check(p.candidate == inBand && p.bandLength == (inBand ? 3u : 0u), "Band check changed a flank or missed a reversal");
  }
  options.maximumGapRatio = 1.5;
  for(const auto &p : AutoMask::analyse(other, {"A"}, options).points) check(!p.candidate, "Band crossed an excessive gap");
  options.maximumGapRatio = 3.;
  options.criteria = {{false, true, false, false, false}};
  const auto robust = AutoMask::analyse(other, {"A"}, options);
  options.empiricalScatter = false;
  const auto declared = AutoMask::analyse(other, {"A"}, options);
  check(point(robust).scores[1] < point(declared).scores[1] && bytes(other) == original,
        "Empirical scatter failed to moderate residuals or rewrote the data");
  a.set_data_mask(RealZxy, 1./16., false);
  options.criteria = {{false, false, false, false, true}};
  for(const auto &p : AutoMask::analyse(other, {"A"}, options).points)
    if(p.component == RealZxy) check(!p.candidate, "Masked gap did not split a band");
}

void rhoReview(const QString &directory) {
  auto survey = std::make_shared<MTSurveyData>(rhoFixture(directory, {7, 8, 9}));
  const auto original = bytes(*survey);
  AutoMask::Options options;
  options.criteria = {{true, false, false, false}};
  AutoMaskReview review(nullptr, survey, {"A"}, false, options, true, [] {});
  review.selectStation("A");
  analyseAndWait(control<QPushButton>(review, "autoMaskAnalyze"));
  auto *table = control<QTableWidget>(review, "autoMaskCandidates");
  auto *apply = control<QPushButton>(review, "autoMaskApply");
  check(table->rowCount() == 3 && !apply->isEnabled(), "Rho+ review rows hidden or automatically checked");
  check(table->currentRow() == 0, "New results did not focus the main station");
  for(int row = 0; row < 3; ++row)
    check(table->item(row, 0)->checkState() == Qt::Unchecked && table->item(row, 5)->text().contains("3 in a row") &&
          table->item(row, 5)->toolTip().contains("Review only") && table->item(row, 10)->text() == "0" &&
          table->item(row, 4)->text().contains("Suspicious"),
          "Rho+ run details or vote count missing");
  control<QSpinBox>(review, "autoMaskMinimumFlags")->setValue(2);
  analyseAndWait(control<QPushButton>(review, "autoMaskAnalyze"));
  check(table->rowCount() == 3 && !apply->isEnabled(), "Increasing Minimum flags hid diagnostic rows");
  table->item(0, 0)->setCheckState(Qt::Checked);
  review.selectStation("elsewhere");
  check(table->currentRow() == -1 && table->item(0, 0)->checkState() == Qt::Checked, "Station navigation changed the review selection");
  review.selectStation("A");
  check(apply->isEnabled() && bytes(*survey) == original, "Manual Rho+ review changed data before Apply");
  auto expected = *survey;
  expected.get_station_data("A").set_data_mask(RealZxy, 1./128., false);
  expected.get_station_data("A").set_data_mask(RealZxx, 1./128., false);
  apply->click();
  check(bytes(*survey) == bytes(expected), "Manual override must mask only the selected point and its paired diagonal");
}

void rhoPreview(const QString &directory) {
  const auto path = directory + "/rho-preview.mtd";
  auto survey = std::make_shared<MTSurveyData>(rhoFixture(directory, {8}));
  ProjectFile::save(path, survey, {}, {}, {{"schema", 1}});
  MainWindow window;
  window.openProject(path);
  auto action = [&](const char *name) { return control<QAction>(window, name); };
  auto *list = control<QTreeWidget>(window, "stationList");
  list->setCurrentItem(list->topLevelItem(0));
  auto *status = control<QLabel>(window, "autoMaskStatus");
  for(const auto *name : {"actionAuto_mask_check1", "actionAuto_mask_check2", "actionAuto_mask_check3", "actionAuto_mask_check4"})
    action(name)->setChecked(false);
  action("actionAuto_mask_preview")->setChecked(true);
  waitFor([&] { return status->text().contains("Rho+"); }, "Rho+ preview did not report withheld flags");
  check(!action("actionAuto_mask_apply")->isEnabled() && !action("actionAuto_mask_apply_next")->isEnabled(),
        "Unsupported Rho+ flag enabled Apply");
  auto *batch = action("actionAuto_mask_selected");
  check(batch->isEnabled(), "No station selected for Rho+ batch test");
  batch->trigger();
  waitFor([&] { return batch->isEnabled(); }, "Rho+ batch did not finish");
  check(!action("actionUndo")->isEnabled(), "Rho+ alone created a batch edit");
  action("actionAuto_mask_check1")->setChecked(true);
  waitFor([&] { return action("actionAuto_mask_apply")->isEnabled(); }, "Corroboration did not refresh the preview");
  action("actionAuto_mask_apply")->trigger();
  check(action("actionUndo")->isEnabled(), "Supported Rho+ edit was not undoable");
  action("actionUndo")->trigger();
  waitFor([&] { return action("actionAuto_mask_apply")->isEnabled(); }, "Undo failed to restore the supported point");
}

void noisyTail(const QString &directory) {
  auto survey = fixture(directory, false); auto &station = survey.get_station_data("A");
  const std::array<double, 3> frequencies{{1./64., 1./128., 1./256.}}, rho{{.25, 30., 250.}}, phase{{5., 30., 90.}};
  for(unsigned i = 0; i < frequencies.size(); ++i)
    station.set_data(frequencies[i], {RhoZxy, PhsZxy}, {rho[i], phase[i]}, {2.*rho[i], 80.});
  const auto original = bytes(survey);
  AutoMask::Options options;
  auto result = AutoMask::analyse(survey, {"A"}, options);
  for(const auto &p : result.points) {
    const bool noisy = p.component == RealZxy && p.frequency <= frequencies.front();
    check(p.flagged[3] == noisy && (!noisy || p.candidate), "Low-SNR tail or endpoints escaped uncertainty screening");
    if(noisy) check(p.votes() == 1, "Fixture no longer reproduces noise hidden by normalized residuals");
  }
  std::exception_ptr dialogError;
  QTimer::singleShot(0, [&] {
    auto *d = qobject_cast<QDialog *>(QApplication::activeModalWidget());
    try {
      check(d, "Uncertainty review did not open");
      for(unsigned k : {0u, 1u, 2u, 4u})
        control<QCheckBox>(*d, ("autoMaskCriterion" + QString::number(k)).toUtf8().constData())->setChecked(false);
      for(const auto *id : {"autoMaskSourceErrors", "autoMaskShapes", "autoMaskPolarity"})
        control<QCheckBox>(*d, id)->setChecked(false);
      auto *analyse = control<QPushButton>(*d, "autoMaskAnalyze"), *apply = control<QPushButton>(*d, "autoMaskApply");
      auto *table = control<QTableWidget>(*d, "autoMaskCandidates");
      analyse->click();
      check(!analyse->isEnabled() && !apply->isEnabled(), "Analysis blocked the UI or exposed pending masks");
      control<QProgressDialog>(*d, "autoMaskProgress")->cancel();
      waitFor([&] { return analyse->isEnabled(); }, "Detailed review cancellation timed out");
      check(!apply->isEnabled() && table->rowCount() == 0, "Cancelled review published candidates");
      analyseAndWait(analyse); check(table->rowCount() == 3 && apply->isEnabled(), "Uncertainty-only review omitted noisy endpoints");
      check(table->isColumnHidden(5) && !table->isColumnHidden(8) && table->isColumnHidden(9),
            "Review table did not follow the enabled checks");
      for(int i = 0; i < table->rowCount(); ++i)
        check(table->item(i, 0)->checkState() == Qt::Checked && table->item(i, 8)->text().toDouble() > 1., "Uncertainty suggestions or ratio missing");
      auto *criterion = control<QCheckBox>(*d, "autoMaskCriterion3"); criterion->setChecked(false);
      check(!analyse->isEnabled() && !apply->isEnabled() && table->rowCount() == 0 && !control<QDoubleSpinBox>(*d, "autoMaskRhoError")->isEnabled(), "Disabled uncertainty left stale suggestions or active settings");
      criterion->setChecked(true);
      analyse->click();
      control<QDoubleSpinBox>(*d, "autoMaskRhoError")->setValue(300.);
      check(analyse->isEnabled() && !apply->isEnabled(), "Changed settings retained a running analysis");
      control<QDoubleSpinBox>(*d, "autoMaskPhaseError")->setValue(90.);
      analyseAndWait(analyse); check(!apply->isEnabled() && table->rowCount() == 0, "UI ignored custom uncertainty limits");
      control<QDoubleSpinBox>(*d, "autoMaskRhoError")->setValue(50.);
      control<QDoubleSpinBox>(*d, "autoMaskPhaseError")->setValue(15.);
      analyseAndWait(analyse); check(table->rowCount() == 3 && apply->isEnabled(), "Restored uncertainty limits failed");
      const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
      if(!artifacts.isEmpty()) { QApplication::processEvents(); d->grab().save(artifacts + "/auto-mask-uncertainty.png"); }
      check(bytes(survey) == original, "Uncertainty preview changed errors or masks");
    } catch(...) { dialogError = std::current_exception(); }
    if(d) d->reject();
  });
  check(!reviewAutoMasks(nullptr, survey, {"A"}, false), "Uncertainty preview applied on cancel");
  if(dialogError) std::rethrow_exception(dialogError);
  options.criteria[3] = false;
  for(double f : frequencies) check(!point(AutoMask::analyse(survey, {"A"}, options), f).candidate, "Disabled uncertainty check still nominated tail");
  options.criteria = {{false, false, false, true}}; options.minimumFlags = 2;
  for(double f : frequencies) check(!point(AutoMask::analyse(survey, {"A"}, options), f).candidate, "Uncertainty bypassed requested agreement count");
  options.minimumFlags = 1; options.threshold[3] = 10.;
  for(double f : frequencies) check(!point(AutoMask::analyse(survey, {"A"}, options), f).candidate, "Uncertainty multiplier ignored");
  options.threshold[3] = 1.; options.maximumRelativeRhoError = 3.; options.maximumPhaseError = 90.;
  for(double f : frequencies) check(!point(AutoMask::analyse(survey, {"A"}, options), f).candidate, "Custom uncertainty limits ignored");
  options.maximumRelativeRhoError = .5;
  check(point(AutoMask::analyse(survey, {"A"}, options), frequencies.back()).candidate, "Rho uncertainty alone did not flag");
  options.maximumRelativeRhoError = 3.; options.maximumPhaseError = 15.;
  check(point(AutoMask::analyse(survey, {"A"}, options), frequencies.back()).candidate, "Phase uncertainty alone did not flag");
  check(bytes(survey) == original, "Uncertainty screening rewrote input errors");
  // A missing error is unavailable, not zero and not evidence of poor precision.
  station.set_data(frequencies.back(), {RhoZxy, PhsZxy}, {100., 45.}, {NAN, NAN});
  check(!std::isfinite(point(AutoMask::analyse(survey, {"A"}, options), frequencies.back()).scores[3]), "Unknown errors treated as measured precision");
  station.set_data_mask(RealZxy, frequencies.front(), false);
  for(const auto &p : AutoMask::analyse(survey, {"A"}, options).points)
    check(p.component != RealZxy || p.frequency != frequencies.front(), "Already masked noisy point reselected");
}
int pending(QDialog &d, unsigned pane) {
  auto *plot = control<QCustomPlot>(d, ("groupMaskPlot" + QString::number(pane)).toUtf8().constData()); int count = 0;
  for(int i = 0; i < plot->graphCount(); ++i) if(plot->graph(i)->property("maskState").toString() == "pending")
    for(auto it = plot->graph(i)->data()->constBegin(); it != plot->graph(i)->data()->constEnd(); ++it) count += std::isfinite(it->value);
  return count;
}
void tippers(const QString &directory) {
  auto survey = fixture(directory, false); auto &station = survey.get_station_data("A");
  station.set_data(1./16., {RealTzx, ImagTzx}, {-.8, .7}, {.01, .01});
  AutoMask::Options options; options.components = {{false, false, true, true}};
  auto result = AutoMask::analyse(survey, {"A"}, options);
  const auto &spike = point(result, 1./16., RealTzx);
  check(spike.candidate && spike.flagged[1] && spike.flagged[2] && !spike.flagged[0], "Tipper trend or complex neighbour check missed spike");
  for(const auto &p : result.points) check(!std::isfinite(p.scores[0]), "Rho+ evaluated tipper data");
  station.set_data(1./256., {RealTzy, ImagTzy}, {0., 0.}, {.2, .2});
  result = AutoMask::analyse(survey, {"A"}, options);
  check(point(result, 1./256., RealTzy).flagged[3], "Noisy zero tipper at endpoint missed");
  const auto original = survey;
  std::vector<bool> checked; for(const auto &p : result.points) checked.push_back(p.candidate);
  auto edits = AutoMask::maskPlan(survey, result.points, checked, true, true);
  AutoMask::apply(survey, edits);
  check(station.impedance_mask() == original.get_station_data("A").impedance_mask() &&
        station.phase_tensor_mask() == original.get_station_data("A").phase_tensor_mask(), "Tipper masking propagated into Z/PT");
  double v, e;
  const auto &f = station.frequencies(); const auto i = std::find(f.begin(), f.end(), 1./16.)-f.begin();
  check(!station.scalar_value(RealTzx, i, v, e) && !station.scalar_value(ImagTzx, i, v, e) && station.scalar_value(RealTzy, i, v, e), "Tipper real/imaginary masks or component independence wrong");
  survey = original;
  for(const auto &name : survey.get_stations_names()) for(double frequency : survey.get_station_data(name).frequencies())
    survey.get_station_data(name).set_data(frequency, {RealTzx, ImagTzx, RealTzy, ImagTzy}, {0., 0., 0., 0.}, {.01, .01, .01, .01});
  for(const auto &p : AutoMask::analyse(survey, {"A"}, options).points) check(!p.candidate, "Well-resolved zero tipper flagged");
  options.criteria = {{false, false, false, true}};
  survey.get_station_data("A").set_data(1./16., {RealTzx, ImagTzx}, {0., 0.}, {.2, .2});
  options.components[2] = false;
  for(const auto &p : AutoMask::analyse(survey, {"A"}, options).points) check(p.component != RealTzx, "Disabled tipper component analysed");
}
void workflow(const QString &directory) {
  auto survey = std::make_shared<MTSurveyData>(fixture(directory, false));
  for(const auto *name : {"A", "C"}) survey->get_station_data(name).set_data(1./16., {RealTzx, ImagTzx}, {.1, .2}, {.2, .2});
  survey->get_station_data("A").set_data(1./32., {PhsZxy}, {50.}, {40.});
  survey->get_station_data("B").set_data(1./16., {RealTzy, ImagTzy}, {.3, .4}, {.2, .2});
  const auto path = directory + "/workflow.mtd";
  { std::ofstream file(path.toStdString(), std::ios::binary); boost::archive::binary_oarchive archive(file); archive << survey << std::map<std::string, MTSurveyData>{}; }
  MainWindow window;
  auto action = [&](const char *name) { return control<QAction>(window, name); };
  QTimer::singleShot(0, [&] {
    auto *dialog = qobject_cast<QFileDialog *>(QApplication::activeModalWidget());
    if(dialog) { dialog->selectFile(path); QMetaObject::invokeMethod(dialog, "accept", Qt::DirectConnection); }
  });
  action("actionLoad_project")->trigger();
  auto *list = control<QTreeWidget>(window, "stationList"); check(list->topLevelItemCount() == 6, "Workflow project did not load");
  list->setCurrentItem(list->topLevelItem(0)); list->clearSelection(); list->topLevelItem(0)->setSelected(true); list->topLevelItem(2)->setSelected(true);
  auto *rho = control<QCustomPlot>(window, "plot11"), *phase = control<QCustomPlot>(window, "plot12"), *tip = control<QCustomPlot>(window, "plot21"), *pt = control<QCustomPlot>(window, "plot22");
  auto markers = [](QCustomPlot *plot) { int n = 0; for(int i = 0; i < plot->itemCount(); ++i) n += plot->item(i)->objectName() == "autoMaskMarker"; return n; };
  auto *status = control<QLabel>(window, "autoMaskStatus");
  const auto waitPreview = [&] {
    waitFor([&] { return !status->text().endsWith("pending"); }, "Station preview timed out");
  };
  for(const auto *name : {"actionAuto_mask_check0", "actionAuto_mask_check1", "actionAuto_mask_check2"}) action(name)->setChecked(false);
  action("actionAuto_mask_preview")->setChecked(true); waitPreview();
  check(markers(tip) == 0 && markers(rho) == 2, "Review-only tipper errors nominated a mask");
  auto stripes = [&] {
    int count = 0;
    for(int i = 0; i < tip->itemCount(); ++i) count += tip->item(i)->objectName() == "autoMaskReviewBand";
    return count;
  };
  check(stripes() == 1 && status->text().contains("low precision"), "Review-only tipper marker missing or duplicated");
  control<QComboBox>(window, "autoMaskTipperAction")->setCurrentIndex(1);
  waitPreview();
  check(markers(rho) == 2 && markers(phase) == 2 && markers(tip) == 2 && markers(pt) == 1, "Main plots omitted candidates or linked markers");
  check(!stripes(), "Out-of-date tipper review strip left on TF plots");
  check(!action("actionUndo")->isEnabled(), "Preview wrote history");
  rho->xAxis->setRange(2., 100.); rho->yAxis->setRange(1., 1000.);
  action("actionAuto_mask_Tzx")->setChecked(false); waitPreview(); check(markers(tip) == 0 && markers(rho) == 2, "Component switch left tipper preview");
  check(rho->xAxis->range() == QCPRange(2., 100.) && rho->yAxis->range() == QCPRange(1., 1000.), "Auto-mask refresh reset zoom");
  action("actionAuto_mask_Tzx")->setChecked(true); waitPreview();
  check(tip->legend->itemCount() == 2 && markers(tip) == 2, "Default TF tipper arrow candidates missing");
  action("actionAuto_mask_preview")->setChecked(false); check(markers(rho) == 0 && markers(tip) == 0, "Disabling preview left markers");
  action("actionAuto_mask_preview")->setChecked(true); waitPreview();
  action("actionAuto_mask_apply_next")->trigger();
  check(list->currentItem()->text(0) == "B" && list->selectedItems().size() == 1 && list->topLevelItem(1)->isSelected(), "Apply/next did not select the new station");
  check(!action("actionAuto_mask_apply")->isEnabled(), "Navigation retained stale Apply"); waitPreview();
  auto *map = control<QCustomPlot>(window, "mapPlot");
  check(map->graph(1)->dataCount() == 1, "Navigation must highlight exactly the current station on the map");
  const auto position = survey->get_station_data("B").position();
  check(std::abs(map->graph(1)->data()->constBegin()->key - position[1]) < 1e-8 && std::abs(map->graph(1)->data()->constBegin()->value - position[0]) < 1e-8, "Map highlight did not follow next station");
  check(control<QLabel>(window, "autoMaskStatus")->text().contains("B:"), "Current station not identified after navigation");
  check(tip->graph(4)->dataCount() == 0 && tip->graph(6)->dataCount() == 0, "Apply current also masked next station");
  action("actionAuto_mask_previous")->trigger(); waitPreview();
  check(rho->graph(5)->dataCount() == 1 && rho->graph(4)->dataCount() == 1 && tip->graph(4)->dataCount() == 1 && tip->graph(6)->dataCount() == 1, "Apply missed previewed Z or tipper masks");
  action("actionUndo")->trigger(); waitPreview();
  check(!action("actionUndo")->isEnabled() && rho->graph(5)->dataCount() == 0 && tip->graph(4)->dataCount() == 0 && markers(tip) == 2, "Undo did not restore masks and preview");
  list->clearSelection(); list->topLevelItem(0)->setSelected(true); list->topLevelItem(2)->setSelected(true);
  auto *batch = action("actionAuto_mask_selected");
  batch->trigger();
  check(!batch->isEnabled() && !action("actionUndo")->isEnabled(), "Batch ran synchronously or permitted duplicate apply");
  control<QProgressDialog>(window, "autoMaskBatchProgress")->cancel();
  waitFor([&] { return batch->isEnabled(); }, "Batch cancellation timed out");
  check(!action("actionUndo")->isEnabled() && tip->graph(4)->dataCount() == 0, "Cancelled batch applied changes");
  batch->trigger();
  list->topLevelItem(2)->setSelected(false);
  check(batch->isEnabled(), "Selection change retained a pending batch");
  list->topLevelItem(2)->setSelected(true);
  batch->trigger();
  waitFor([&] { return batch->isEnabled(); }, "Batch did not finish");
  check(tip->graph(4)->dataCount() == 1 && rho->graph(5)->dataCount() == 1, "Batch missed current selected station");
  action("actionAuto_mask_next")->trigger(); waitPreview(); check(tip->graph(4)->dataCount() == 0 && tip->graph(6)->dataCount() == 0, "Batch changed unselected station");
  action("actionAuto_mask_next")->trigger(); waitPreview(); check(tip->graph(4)->dataCount() == 1 && rho->graph(5)->dataCount() == 0, "Batch missed second selection or propagated tipper to Z");
  check(list->selectedItems().size() == 1 && list->topLevelItem(2)->isSelected(), "Navigation did not select the new station");
  action("actionUndo")->trigger(); waitPreview(); check(!action("actionUndo")->isEnabled() && tip->graph(4)->dataCount() == 0, "Selected-site batch was not one Undo step");
  action("actionRedo")->trigger(); waitPreview(); check(tip->graph(4)->dataCount() == 1, "Batch redo failed");
  list->clearSelection(); check(!action("actionAuto_mask_selected")->isEnabled(), "Batch enabled for empty selection");
  list->setCurrentItem(list->topLevelItem(5), 0, QItemSelectionModel::NoUpdate); check(!action("actionAuto_mask_next")->isEnabled(), "Next enabled beyond last station");
  const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
  if(!artifacts.isEmpty()) {
    list->setCurrentItem(list->topLevelItem(1), 0, QItemSelectionModel::NoUpdate); waitPreview();
    action("actionClassic_menus")->setChecked(false);
    window.showNormal(); window.resize(1500, 900);
    auto *ribbon = control<QTabBar>(window, "ribbonTabs");
    for(int i = 0; i < ribbon->count(); ++i)
      if(ribbon->tabText(i).remove('&') == "Auto mask") ribbon->setCurrentIndex(i);
    QApplication::processEvents(); window.grab().save(artifacts + "/auto-mask-workflow.png");
    action("actionAuto_mask_settings")->trigger();
    QApplication::processEvents(); window.grab().save(artifacts + "/auto-mask-settings.png");
  }
}
void dialog(const QString &directory) {
  auto survey = std::make_shared<MTSurveyData>(fixture(directory)); const auto original = bytes(*survey);
  SurveyHistory history; history.reset(survey);
  for(unsigned mode = 0; mode < 3; ++mode) {
    std::exception_ptr error;
    QTimer::singleShot(0, [&] {
      auto *d = qobject_cast<QDialog *>(QApplication::activeModalWidget());
      try {
        check(d && d->objectName() == "autoMaskDialog", "Auto mask dialog missing");
        auto *apply = control<QPushButton>(*d, "autoMaskApply"); auto *analyse = control<QPushButton>(*d, "autoMaskAnalyze");
        check(!apply->isEnabled(), "Unanalysed survey can be masked");
        check(control<QSpinBox>(*d, "autoMaskMinimumFlags")->value() == 1, "Default still requires multiple checks for noisy points");
        control<QSpinBox>(*d, "autoMaskMinimumFlags")->setValue(2);
        control<QCheckBox>(*d, "autoMaskCriterion3")->setChecked(false);
        auto *rho = control<QCheckBox>(*d, "autoMaskCriterion0"); rho->setChecked(false);
        check(!control<QDoubleSpinBox>(*d, "autoMaskThreshold0")->isEnabled(), "Disabled check retained editable threshold");
        analyseAndWait(analyse); auto *table = control<QTableWidget>(*d, "autoMaskCandidates");
        check(apply->isEnabled() && table->rowCount() >= 1, "No candidates in dialog");
        check(pending(*d, 0) == 2 && pending(*d, 2) == 0 && pending(*d, 3) == 4, "Plot preview or linkage incorrect");
        check(bytes(*survey) == original, "Preview altered source data");
        table->item(0, 0)->setCheckState(Qt::Unchecked);
        check(!apply->isEnabled() && pending(*d, 0) == 0, "Unchecking suggestion left mask plan");
        table->item(0, 0)->setCheckState(Qt::Checked);
        control<QCheckBox>(*d, "autoMaskPair")->setChecked(false);
        control<QCheckBox>(*d, "autoMaskLink")->setChecked(false);
        check(pending(*d, 0) == 1 && pending(*d, 3) == 0, "Optional associated edits ignored");
        auto *period = control<QCheckBox>(*d, "autoMaskCriterion1"); period->setChecked(false);
        check(!apply->isEnabled() && table->rowCount() == 0, "Changed criteria left stale masks");
        analyseAndWait(analyse); check(!apply->isEnabled(), "Minimum agreement silently lowered");
        control<QSpinBox>(*d, "autoMaskMinimumFlags")->setValue(1); analyseAndWait(analyse);
        check(apply->isEnabled(), "Single enabled check cannot nominate candidates");
        control<QCheckBox>(*d, "autoMaskFlaggedOnly")->setChecked(false);
        check(table->rowCount() == 36, "All assessed points including tippers missing");
        if(mode == 0) {
          const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
          if(!artifacts.isEmpty()) { QApplication::processEvents(); d->grab().save(artifacts + "/auto-mask.png"); }
          const QString csv = directory + "/audit.csv";
          QTimer::singleShot(0, [&] {
            auto *file = qobject_cast<QFileDialog *>(QApplication::activeModalWidget());
            if(file) { file->selectFile(csv); QMetaObject::invokeMethod(file, "accept", Qt::DirectConnection); }
          });
          control<QPushButton>(*d, "autoMaskExport")->click();
          std::ifstream in(csv.toStdString()); const std::string text((std::istreambuf_iterator<char>(in)), {});
          check(text.find("criterion_0_enabled=0") != std::string::npos && text.find("criterion_2_enabled=1") != std::string::npos &&
                text.find("rho_run_length,rho_vote,votes,confidence,evidence,reason") != std::string::npos &&
                text.find("high_confidence=70,multiscale=1,empirical_scatter=1") != std::string::npos &&
                text.find("band_score") != std::string::npos && text.find("band_flag") != std::string::npos && text.find(directory.toStdString()) == std::string::npos,
                "Audit missing criterion choices or leaked local path");
          d->reject();
        } else if(mode == 1) {
          survey->get_station_data("B").set_data_mask(RealZxy, 1., false);
          apply->click(); check(!apply->isEnabled() && d->isVisible(), "Stale survey accepted mask plan"); d->reject();
          survey->get_station_data("B").set_data_mask(RealZxy, 1., true);
        } else apply->click();
      } catch(...) { error = std::current_exception(); if(d) d->reject(); }
    });
    const bool changed = reviewAutoMasks(nullptr, *survey, {"A"}, true);
    if(error) std::rethrow_exception(error);
    check(changed == (mode == 2), "Apply/cancel result wrong");
    if(mode != 2) check(bytes(*survey) == original, "Cancel changed source");
  }
  history.recordMasks("Auto masking");
  auto expected = fixture(directory); expected.get_station_data("A").set_data_mask(RealZxy, 1./16., false);
  check(bytes(*survey) == bytes(expected), "Applied unselected masks or changed measured errors");
  history.stack().undo(); check(bytes(*survey) == original, "Undo failed");
  history.stack().redo(); check(bytes(*survey) == bytes(expected), "Redo failed");
}
}
int main(int argc, char **argv) {
  QApplication app(argc, argv); QTemporaryDir directory;
  QCoreApplication::setOrganizationName("EDIToolsTests"); QCoreApplication::setApplicationName("AutoMask");
  QSettings::setDefaultFormat(QSettings::IniFormat); QSettings::setPath(QSettings::IniFormat, QSettings::UserScope, directory.path());
  try {
    engine(directory.path()); impedance(directory.path()); rhoSupport(directory.path()); adaptiveChecks(directory.path()); rhoReview(directory.path()); rhoPreview(directory.path());
    noisyTail(directory.path()); tippers(directory.path()); dialog(directory.path()); workflow(directory.path());
  }
  catch(const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
}
