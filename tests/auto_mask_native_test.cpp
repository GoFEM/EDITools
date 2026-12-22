#include "core/AutoMaskSource.h"
#include "app/ProjectFile.h"
#include "core/PeriodResampling.h"
#include "ui/masking/AutoMaskDialog.h"
#include "ui/masking/AutoMaskDisplay.h"
#include "ui/masking/AutoMaskSettings.h"
#include "ui/workspace/SurveyHistory.h"
#include <QApplication>
#include <QCheckBox>
#include <QComboBox>
#include <QElapsedTimer>
#include <QLabel>
#include <QPushButton>
#include <QTableWidget>
#include <QTextStream>
#include <QThread>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <fstream>
#include <sstream>

namespace {
using namespace AutoMask;
void check(bool value, const char *message) { if(!value) throw std::runtime_error(message); }
template<class T> T *control(WorkspaceView &view, const char *id) {
  auto *widget = view.control<T>(id);
  check(widget, id);
  return widget;
}
std::string bytes(const MTSurveyData &survey) {
  std::ostringstream stream;
  { boost::archive::binary_oarchive archive(stream); archive << survey; }
  return stream.str();
}
MTSurveyData reload(const MTSurveyData &survey) {
  std::istringstream input(bytes(survey));
  boost::archive::binary_iarchive archive(input);
  MTSurveyData restored;
  archive >> restored;
  return restored;
}
const Finding *find(const Result &r, const std::string &code) {
  for(const auto &f : r.findings) if(f.code == code) return &f;
  return nullptr;
}
const Finding &require(const Result &r, const std::string &code) {
  const auto *f = find(r, code);
  check(f, code.c_str());
  return *f;
}
double period(unsigned i) { return std::pow(10., .1*i); }
double hz(unsigned i) { return 1./period(i); }
Options only(unsigned c) {
  Options o;
  o.components.fill(false);
  o.components.at(c) = true;
  return o;
}
// Smooth half-space, coherent signs on all six channels, and a zero
// crossing in Tzx. Add one anomalous response at station A when requested.
MTSurveyData fixture(const QString &dir, bool ramp = false, double reported = .001, bool spike = false) {
  const auto path = (dir + "/native.data").toStdString();
  {
    std::ofstream out(path);
    for(const char station : std::string("ABCDE"))
      out << Datum::convert_type_to_string(RealZxy) << " 1 PW " << station << " .1 .01\n";
  }
  MTSurveyData survey;
  survey.load_from_gofem(path);
  for(const auto &name : survey.get_stations_names()) {
    auto &site = survey.get_station_data(name);
    site.set_position({{60.+.01*(name[0]-'A'), 23., 0.}});
    site.set_size(8, true);
    std::set<double> frequencies;
    for(unsigned i = 0; i < 8; ++i) frequencies.insert(hz(i));
    site.set_frequencies(frequencies);
    for(unsigned i = 0; i < 8; ++i) {
      const auto a = 1./std::sqrt(period(i));
      const bool fault = ramp && name == "A";
      const auto z = std::polar(fault ? a*a : a, (fault ? 58.+4.5*i : 45.)*std::acos(-1.)/180.);
      const double e = name == "A" ? reported : .001;
      site.set_data(hz(i), {RealZxx, ImagZxx, RealZxy, ImagZxy, RealZyx, ImagZyx, RealZyy, ImagZyy},
        {.1*a, .12*a, z.real(), z.imag(), -.7*a, -.7*a, -.13*a, -.11*a},
        {.001, .001, e, e, .001, .001, .001, .001});
      const double t = (double(i)-4.)*.03;
      site.set_data(hz(i), {RealTzx, ImagTzx, RealTzy, ImagTzy},
        {t + (spike && name == "A" && i == 4 ? .8 : 0.), .2*t, .3, -.25}, {.01,.01,.01,.01});
    }
    site.calculate_apparent_resistivity();
    site.calculate_phase();
    site.calculate_phase_tensor();
    site.set_error_floor(0.);
    site.set_error_floor(ErrorFloor::Options{.05, 100.});
  }
  return survey;
}

void sourceAndBands(const QString &dir) {
  auto survey = reload(fixture(dir, true, 1.e29));
  auto &a = survey.get_station_data("A");
  ErrorFloor::Sample sample;
  check(a.measurement_error(ImagZxy, 0, sample) && sample.replaced() && sample.reported == 1.e29 &&
        sample.current < .06, "Original imaginary uncertainty lost on reload");
  check(!a.measurement_error(RhoZxy, 0, sample), "Derived error reported as original impedance");
  auto options = only(0);
  const auto before = bytes(survey);
  const auto r = analyse(survey, {"A"}, options);
  check(bytes(survey) == before, "Analysis modified measurements");
  const auto &component = require(r, "EXTREME_COMPONENT");
  check(component.action == Action::Priority && component.scope == Scope::Component && component.support == 8 &&
        component.currentPointIndices.size() == 8 && component.detail.find("Delivery count unavailable") != std::string::npos,
        "Missing inventory treated as zero or incorrect component support");
  const auto &band = require(r, "RAMP_FALLING_RHO");
  check(band.sourceHz.size() == 8 && band.support == 3 && band.currentPointIndices.size() == 8 &&
        std::abs(band.metric-45.) < 1.e-9, "Overlapping windows not merged or slope incorrect");
  check(std::count_if(r.findings.begin(), r.findings.end(), [](const Finding &f) {
    return f.code == "RAMP_FALLING_RHO";
  }) == 1, "Overlapping ramp counted repeatedly");
  for(const auto &p : r.points)
    check(!p.candidate && p.sources.size() == 1 && p.sources[0].replaced && p.sources[0].extreme,
          "Shape or source warning automatically nominated an edit");
  a.set_data_mask(RealZxy, hz(3), false);
  const auto split = analyse(survey, {"A"}, options);
  check(!find(split, "RAMP_FALLING_RHO") && split.points.size() == 7, "Shape window crossed a mask");
  a.set_data_mask(RealZxy, hz(3), true);
  options.bandGapRatio = 1.2;
  check(!find(analyse(survey, {"A"}, options), "RAMP_FALLING_RHO"), "Shape window crossed a large gap");
  options = only(0);
  const auto clean = analyse(fixture(dir), {"A"}, options);
  check(!find(clean, "EXTREME_COMPONENT") && !find(clean, "RAMP_FALLING_RHO"), "Ordinary floor or smooth half-space flagged");
  auto shared = fixture(dir, true);
  for(const auto &name : shared.get_stations_names()) {
    auto &ref = shared.get_station_data(name);
    for(unsigned i = 0; i < 8; ++i) {
      const auto z = std::polar((name == "A" ? 1. : 3.)/period(i), (58.+4.5*i)*std::acos(-1.)/180.);
      ref.set_data(hz(i), {RealZxy, ImagZxy}, {z.real(), z.imag()}, {.001, .001});
    }
    ref.calculate_apparent_resistivity();
    ref.calculate_phase();
    ref.set_error_floor(.05);
  }
  const auto common = analyse(shared, {"A"}, options);
  check(require(common, "RAMP_FALLING_RHO").detail.find("4/4 nearby") != std::string::npos &&
        std::none_of(common.points.begin(), common.points.end(), [](const Point &p) { return p.candidate; }),
        "Shared ramp or resistivity shift automatically nominated a mask");
  auto &flat = shared.get_station_data("A");
  for(unsigned i = 0; i < 8; ++i)
    flat.set_data(hz(i), {RealZxy, ImagZxy}, {1., 0.}, {.001, .001});
  flat.calculate_apparent_resistivity();
  flat.calculate_phase();
  flat.set_error_floor(.05);
  const auto nearField = analyse(shared, {"A"}, options);
  check(require(nearField, "NEAR_FIELD").sourceHz.size() == 8, "Near-field shape missed");
  auto isolated = fixture(dir);
  auto &site = isolated.get_station_data("A");
  site.set_data(hz(2), {ImagZxy}, {.5}, {1.e25});
  site.set_error_floor(ErrorFloor::Options{.05, 1.e10});
  const auto one = analyse(isolated, {"A"}, options);
  check(!find(one, "EXTREME_COMPONENT") && require(one, "EXTREME_ERROR").support == 1, "An isolated scalar became a component warning");
  site.set_data(hz(2), {ImagZxy}, {NAN}, {1.e25});
  site.calculate_apparent_resistivity();
  site.calculate_phase();
  check(!find(analyse(isolated, {"A"}, options), "EXTREME_ERROR"), "Missing measurement treated as a numeric pair");
  options.policy = Policy::Legacy;
  check(analyse(survey, {"A"}, options).findings.empty(), "Legacy policy has new diagnostics");
  options = only(0);
  int steps = 0;
  auto cancelled = analyse(survey, {"A", "B"}, options, [&](unsigned, unsigned) { return ++steps < 8; });
  check(cancelled.cancelled && cancelled.points.empty() && cancelled.findings.empty(), "Cancellation retained a partial analysis");
  steps = 0;
  cancelled = analyse(survey, {"A", "B"}, options, [&](unsigned, unsigned) { return ++steps != 2; });
  check(cancelled.cancelled && steps == 2 && cancelled.points.empty() && cancelled.findings.empty() &&
        cancelled.coverage.empty(), "One stop request during a scan must discard all results");
}

void tippersAndProjection(const QString &dir) {
  auto smooth = fixture(dir);
  auto options = preset(Preset::Aggressive);
  options.components = only(2).components;
  auto r = analyse(smooth, {"A"}, options);
  check(!find(r, "TIPPER_PEAK") && find(r, "LOW_PRECISION"), "Smooth high-error tipper was a peak or lost the precision advisory");
  for(const auto &p : r.points)
    check(!p.candidate && p.flagged[3] && !p.uncertaintyVote() && !p.votes() && !p.evidence,
          "Floor alone affected voting or evidence");
  options.tipperErrorVotes = true;
  r = analyse(smooth, {"A"}, options);
  check(r.points.front().candidate && r.points.front().uncertaintyVote(), "Explicit tipper voting unavailable");
  options = only(2);
  auto survey = fixture(dir, false, .001, true);
  const auto src = analyse(survey, {"A"}, options);
  const auto &peak = require(src, "TIPPER_PEAK");
  check(peak.sourceHz == std::vector<double>{hz(4)} && peak.metric > 4., "Native peak missed or moved");
  std::vector<double> periods;
  for(unsigned i = 0; i < 7; ++i) periods.push_back(std::sqrt(period(i)*period(i+1)));
  auto grid = std::make_shared<MTSurveyData>(reload(*PeriodResampling::resample(survey, periods, {}, {"A"})));
  const auto original = bytes(*grid);
  const auto originalSource = bytes(*grid->resampling_source());
  r = analyse(*grid, {"A", "B"}, options);
  const auto &projected = require(r, "TIPPER_PEAK");
  check(projected.currentPointIndices.size() == 2 && projected.sourceHz == peak.sourceHz, "Expected exactly two grid descendants");
  auto selection = defaultSelection(r);
  for(unsigned j = 0; j < 2; ++j) {
    auto i = projected.currentPointIndices[j];
    const auto &p = r.points[i];
    check(p.frequency == 1./periods[3+j] && !p.candidate && p.sources.size() == 2, "Masked a neighbour or automatically selected a single suspect flank");
    selection[i] = true;
  }
  for(const auto &p : r.points) if(p.station == "B")
    check(p.sources.size() == 1 && p.targetVerified, "Unchanged station failed in a partial interpolation");
  const auto edits = maskPlan(*grid, r.points, selection, true, true);
  check(edits.size() == 1 && edits.at("A").size() == 2, "Tipper edits changed other channels");
  auto staleEdits = edits;
  staleEdits.at("A").back().second *= 1.00001;
  bool rejected = false;
  try { AutoMask::apply(*grid, staleEdits); } catch(const std::invalid_argument &) { rejected = true; }
  check(rejected && bytes(*grid) == original, "Stale plan partially applied or snapped to the nearest grid value");
  SurveyHistory history;
  history.reset(grid);
  AutoMask::apply(*grid, edits);
  check(history.recordMasks("Peaks", {"A"}), "Grid masks not recorded");
  const auto accepted = bytes(*grid);
  const auto delta = PeriodResampling::gridChanges(*grid);
  check(delta.masks == 2 && !delta.values && !delta.errors && !delta.layout && !delta.activity,
        "Grid-only changes not separated from saved interpolation");
  check(accepted != original && bytes(*grid->resampling_source()) == originalSource, "Grid edit mutated original source");
  check(require(analyse(*grid, {"A"}, options), "TIPPER_PEAK").currentPointIndices.empty(), "Masked grid targets retained");
  history.stack().undo();
  check(bytes(*grid) == original, "Grid mask undo incomplete");
  history.stack().redo();
  check(bytes(*grid) == accepted, "Grid mask redo incomplete");
  history.stack().undo();
  auto nested = PeriodResampling::resample(*grid, {periods[2], period(4), periods[5]}, {}, {"A"});
  const auto nestedResult = analyse(*nested, {"A"}, options);
  const auto &nestedPeak = require(nestedResult, "TIPPER_PEAK");
  check(nestedPeak.currentPointIndices.size() == 1 && nestedResult.points.at(nestedPeak.currentPointIndices.front()).sources.size() == 3,
        "Nested audit lost or double-counted native endpoints");
  grid->get_station_data("A").reverse_polarity({{false, false, true, false, false}});
  const auto stale = analyse(*grid, {"A"}, options);
  check(require(stale, "TIPPER_PEAK").currentPointIndices.empty() && find(stale, "UNVERIFIED_SOURCE"),
        "Sign change silently reused stale interpolation");
  check(maskPlan(*grid, stale.points, std::vector<bool>(stale.points.size(), true), true, true).empty(),
        "Unverified grid point could be checked");
  grid->rename_station("A", "X");
  const auto renamed = analyse(*grid, {"X"}, options);
  check(find(renamed, "UNVERIFIED_SOURCE") && std::none_of(renamed.points.begin(), renamed.points.end(),
    [](const Point &p) { return p.targetVerified; }), "Orphaned resampling history silently used new station identity");
  auto &a = survey.get_station_data("A");
  a.set_data_mask(RealTzx, hz(3), false);
  check(!find(analyse(survey, {"A"}, options), "TIPPER_PEAK"), "Tipper interpolation crossed a mask");
  a.set_active(false);
  const auto disabled = analyse(survey, {"A"}, options);
  check(disabled.disabled == 1 && disabled.points.empty() && disabled.findings.empty(), "Inactive station included");
}

void referenceAndSign(const QString &dir) {
  auto survey = fixture(dir);
  const auto edi = std::make_shared<MTSurveyData>(survey);
  auto refs = std::make_shared<ReferenceData>();
  refs->edi = edi;
  std::istringstream csv("station,invprep_zxy_cells,invprep_zyx_cells\r\nA,0,\r\n");
  refs->readDelivery(csv);
  check(refs->delivery.at("A")[1] == -1, "An empty cell became a zero inventory");
  std::istringstream dup("station,invprep_zxy_cells\nA,0\nA,9\n");
  bool rejected = false;
  try { refs->readDelivery(dup); } catch(const std::invalid_argument &) { rejected = true; }
  check(rejected, "Ambiguous delivery station accepted");
  survey.rename_station("A", "A_invprep");
  auto options = only(0);
  options.references = refs;
  const auto r = analyse(survey, {"A_invprep"}, options);
  check(r.coverage.size() == 1 && r.coverage[0].matched == 8 && r.coverage[0].delivered == 0,
        "Reference counts not tied to distinct native measurements");
  check(require(r, "EMPTY_DELIVERY").scope == Scope::Component, "Explicit zero inventory ignored");
  for(const auto &p : r.points)
    check(p.sources[0].referenceError == .001, "Matched EDI lost reported uncertainty");
  auto &site = survey.get_station_data("A_invprep");
  site.reverse_polarity({{false, false, false, true, false}});
  const auto before = bytes(survey);
  const auto reversed = analyse(survey, {"A_invprep"}, options);
  const auto &f = require(reversed, "POLARITY");
  check(f.action == Action::InspectPolarity && !f.selectable() && f.currentPointIndices.empty() &&
        f.title.find("Hy") != std::string::npos && f.detail.find("Tzy 8/8") != std::string::npos, "Hy column reversal misdiagnosed");
  for(const auto &p : reversed.points)
    check(!std::isfinite(p.sources[0].referenceError), "Opposite-sign EDI was allowed to supply an error");
  check(bytes(survey) == before, "Polarity inspection changed signs");
}

void ediMarker(const QString &dir) {
  const auto path = (dir + "/custom.edi").toStdString();
  {
    std::ofstream out(path);
    out << ">HEAD\nLAT=55\nLONG=9\nELEV=100\nEMPTY=12345\n>=MTSECT\n>FREQ // 3\n1 2 4\n"
           ">ZXYR // 3\n3 6 12345\n>ZXYI // 3\n4 8 12345\n>ZXY.VAR // 3\n152399025 .01 152399025\n"
           ">TXR.EXP // 3\n0 0 0\n>TXI.EXP // 3\n.1 .2 .3\n>TXVAR.EXP // 3\n.01 152399025 .02\n>END\n";
  }
  MTSurveyData input;
  input.load_from_edi({path});
  const auto project = dir + "/declared.mtd";
  auto grid = PeriodResampling::resample(input, {.25, .5, 1.}, {});
  const QJsonObject state{{"schema", 1}};
  ProjectFile::save(project, grid, {{"original", input}}, {}, state);
  const auto loaded = ProjectFile::load(project);
  check(loaded.workspace == state, "EDI declaration leaked into view state");
  const auto &restored = *loaded.survey;
  const auto z = analyse(restored, {"custom"}, only(0));
  check(z.points.size() == 2 && require(z, "EXTREME_ERROR").support == 1 &&
        z.points.back().sources.front().emptyMarker && !z.points.front().sources.front().emptyMarker,
        "Declared missing marker squared lost on import, confused with missing impedance, or not serialized");
  const auto t = analyse(restored, {"custom"}, only(2));
  check(require(t, "EXTREME_ERROR").sourceHz == std::vector<double>{2.}, "Tipper marker unit conversion incorrect");
  check(find(analyse(loaded.responses.at("original"), {"custom"}, only(0)), "EXTREME_ERROR"),
        "Project lost a response EDI declaration");
}

void review(const QString &dir) {
  auto survey = std::make_shared<MTSurveyData>(fixture(dir, true, 1.e29));
  const auto original = bytes(*survey);
  SurveyHistory history;
  history.reset(survey);
  const auto options = only(0);
  AutoMaskReview view(nullptr, survey, {"A"}, true, options, true,
    [&] { history.recordMasks("Component"); }, &history);
  view.selectStation("A");
  view.analyzeCurrent();
  auto *run = control<QPushButton>(view, "autoMaskAnalyze");
  auto *apply = control<QPushButton>(view, "autoMaskApply");
  auto *groups = control<QTableWidget>(view, "autoMaskFindings");
  auto *points = control<QTableWidget>(view, "autoMaskCandidates");
  const auto wait = [&] {
    QElapsedTimer clock;
    clock.start();
    while(!run->isEnabled() && clock.elapsed() < 5000) { QApplication::processEvents(); QThread::msleep(1); }
    check(run->isEnabled(), "Review timed out");
  };
  wait();
  check(groups->rowCount() >= 2 && points->rowCount() == 8 && !apply->isEnabled(),
        "Component review not focused or prechecked");
  auto *group = groups->item(0, 0);
  check(group->checkState() == Qt::Unchecked && groups->item(0, 2)->text() == "XY", "Wrong default group");
  group->setCheckState(Qt::Checked);
  check(apply->isEnabled() && points->item(2, 0)->checkState() == Qt::Checked, "Group did not stage constituent values");
  points->item(2, 0)->setCheckState(Qt::Unchecked);
  check(group->checkState() == Qt::PartiallyChecked, "Point exception failed to update group");
  control<QPushButton>(view, "autoMaskKeep")->click();
  check(!apply->isEnabled() && group->checkState() == Qt::Unchecked, "Keep did not clear selection");
  control<QPushButton>(view, "autoMaskKeepDiagonal")->click();
  auto *summary = control<QLabel>(view, "autoMaskSummary");
  check(summary->text().contains("8 direct · 0 paired diagonals · 32 linked PT") && view.paired(),
        "Keep diagonal overrode the global preference or changed PT links");
  check(bytes(*survey) == original, "Review mutated data before Apply");
  const auto r = analyse(*survey, {"A"}, options);
  std::vector<bool> all(8, true);
  const auto expected = maskPlan(*survey, r.points, all, true, true, all);
  QString text;
  QTextStream out(&text);
  AutoMaskDisplay::writeAudit(out, r, options, all, all, true, true, expected);
  out.flush();
  check(text.contains("policy=2") && text.contains("EXTREME_COMPONENT") && text.contains("RAMP_FALLING_RHO") &&
        text.contains("PTxx|PTxy|PTyx|PTyy") && text.contains("source_hz,reported_re") && !text.contains(dir),
        "Incomplete audit or private path exposed");
  apply->click();
  const auto accepted = bytes(*survey);
  const auto &site = survey->get_station_data("A");
  check(accepted != original && history.stack().count() == 1, "Component edits split into multiple operations");
  for(unsigned i = 0; i < 8; ++i)
    check(!site.impedance_mask()[1][i] && site.impedance_mask()[0][i] && site.impedance_mask()[2][i] &&
          !site.phase_tensor_mask()[0][i] && site.tipper_mask()[0][i], "Wrong component links applied");
  history.stack().undo();
  check(bytes(*survey) == original, "Single undo did not recover linked masks");
  history.stack().redo();
  check(bytes(*survey) == accepted, "Single redo did not recover plan");
  history.stack().undo();
  view.analyzeCurrent();
  wait();
  view.selectStation("B");
  wait();
  check(groups->rowCount() == 0 && !apply->isEnabled(), "Changing stations left stale findings");
}

void settings() {
  WorkspaceView view;
  AutoMaskSettings editor({}, view);
  editor.setTipperFloor(.05);
  control<QComboBox>(view, "autoMaskPreset")->setCurrentIndex(2);
  const auto warning = control<QLabel>(view, "autoMaskTipperLimit")->text();
  check(warning.contains("0.0375") && warning.contains("Below floor"), "Multiplier or floor warning missing");
  control<QComboBox>(view, "autoMaskPolicy")->setCurrentIndex(1);
  control<QComboBox>(view, "autoMaskTipperAction")->setCurrentIndex(1);
  const auto state = view.saveViewState();
  editor.setOptions({});
  view.restoreViewState(state);
  check(editor.options().policy == Policy::Legacy && editor.options().tipperErrorVotes &&
        editor.options().threshold[3] == .75, "Policy or threshold not preserved");
  editor.setOptions({});
  view.restoreViewState(QJsonObject{{"controls", QJsonObject{{"autoMaskThreshold3", QJsonObject{{"value", .8}}}}}});
  check(editor.options().policy == Policy::Native && !editor.options().tipperErrorVotes &&
        editor.options().threshold[3] == .8, "Legacy workspace lost saved sensitivity or unsafe initial policy");
}
}

void runTest(const QString &directory) {
  sourceAndBands(directory);
  tippersAndProjection(directory);
  referenceAndSign(directory);
  ediMarker(directory);
  review(directory);
  settings();
}
