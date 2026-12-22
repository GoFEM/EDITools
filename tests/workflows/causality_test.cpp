#include "UiFixtures.h"
#include "core/AutoMaskSource.h"
#include "core/PeriodResampling.h"
#include "ui/analysis/CausalityWindow.h"
#include "ui/analysis/DispersionCsv.h"
#include "ui/masking/AutoMaskDialog.h"
#include "ui/masking/AutoMaskDisplay.h"
#include "ui/workspace/WorkspaceTabs.h"
#include <QElapsedTimer>
#include <QFile>
#include <QThread>
#include <QThreadPool>
#include <QToolButton>
#include <boost/archive/binary_oarchive.hpp>

namespace {
using namespace UiFixtures;
const double pi = std::acos(-1.);
void waitFor(std::function<bool()> ready) {
  QElapsedTimer clock;
  clock.start();
  while(!ready() && clock.elapsed() < 10000) { QApplication::processEvents(); QThread::msleep(1); }
  check(ready(), "Causality analysis timed out");
}
std::string bytes(const MTSurveyData &survey) {
  std::ostringstream out;
  { boost::archive::binary_oarchive archive(out); archive << survey; }
  return out.str();
}
QString contents(const QString &path) {
  QFile file(path);
  check(file.open(QIODevice::ReadOnly | QIODevice::Text), "Cannot read exported table");
  return QString::fromUtf8(file.readAll());
}

// Two-layer impedance, with an isolated phase excursion at 1 Hz at A.
void fill(MTStationData &site, int density, bool spike) {
  std::set<double> hz;
  for(int i = -4*density; i <= 4*density; ++i) hz.insert(std::pow(10., double(i)/density));
  site.set_size(hz.size(), true);
  site.set_frequencies(hz);
  for(double f : hz) {
    const auto k = std::sqrt(std::complex<double>(0., 8.e-7*pi*pi*f));
    const auto t = std::tanh(1800.*k/10.);
    const auto z = 10.*k*(.2+t)/(1.+.2*t);
    const auto xy = z*std::polar(1., spike && f == 1. ? pi/8. : 0.);
    const double e = .01*std::abs(z);
    const auto tip = .2/std::complex<double>(1.,f);
    site.set_data(f, {RealZxx, ImagZxx, RealZxy, ImagZxy, RealZyx, ImagZyx, RealZyy, ImagZyy,
                      RealTzx, ImagTzx, RealTzy, ImagTzy},
        {.08*z.real(), .08*z.imag(), xy.real(), xy.imag(), -z.real(), -z.imag(), -.08*z.real(), -.08*z.imag(),
         tip.real(), tip.imag()+(spike && f == 1. ? .15 : 0.), 0., 0.},
        {e,e,e,e,e,e,e,e,.002,.002,.002,.002});
  }
  site.calculate_apparent_resistivity();
  site.calculate_phase();
  site.calculate_phase_tensor();
  site.set_error_floor(0.);
}
std::shared_ptr<MTSurveyData> fixture(const QString &dir) {
  auto survey = std::make_shared<MTSurveyData>();
  const auto path = dir + "/example.data";
  write(path, "RealZxy 1 PW A .1 .01\nRealZxy 1 PW B .1 .01\n");
  survey->load_from_gofem(path.toStdString());
  for(const auto &id : survey->get_stations_names()) {
    auto &site = survey->get_station_data(id);
    site.set_position({{60.+.02*(id == "B"), 23., 0.}});
    fill(site, 6, id == "A");
  }
  return survey;
}

void nativeChecks(const std::shared_ptr<MTSurveyData> &survey) {
  const auto original = bytes(*survey);
  AutoMask::Options options;
  options.criteria.fill(false);
  options.sourceErrors = options.shapes = options.polarity = options.tipperPeaks = false;
  options.components = {{true, false, true, false}};
  const auto before = AutoMask::analyse(*survey, {"A","B"}, options);
  check(before.dispersion.empty() && before.findings.empty(), "Dispersion unexpectedly enabled by default");
  options.realImaginary = options.amplitudePhase = true;
  auto result = AutoMask::analyse(*survey, {"A","B"}, options);
  check(result.dispersion.size() == 6 && result.findings.size() == 3, "Expected two XY and one Tzx mismatch at A");
  check(AutoMask::defaultSelection(before) == AutoMask::defaultSelection(result), "Causality changed nominations");
  for(const auto &f : result.findings) {
    // At 1 s the phase jump also perturbs Re F. Its two nearest neighbours
    // have altered DR-I predictions. The amplitude itself is unchanged.
    const bool three = f.component == RealZxy && f.code == "DISPERSION_RI";
    check(f.station == "A" && f.peakHz == 1. && f.action == AutoMask::Action::InspectDispersion && !f.selectable() &&
          f.currentPointIndices.size() == (three ? 3 : 1) && f.metric > f.threshold, "Incorrect dispersion finding or editable group at " +
          f.station + ", " + f.code + " " + std::to_string(f.currentPointIndices.size()) + " measurements. " + f.detail);
    for(auto i : f.currentPointIndices) {
      const auto &p = result.points.at(i);
      check(p.dispersionReview && !p.candidate && p.votes() == 0 && !p.evidence,
            "A discrepancy contributed to the mask score");
    }
  }
  QString audit, csv;
  QTextStream out(&audit), direct(&csv);
  AutoMaskDisplay::writeAudit(out, result, options, AutoMask::defaultSelection(result), {}, true, true, {});
  const auto &scan = result.dispersion.front();
  DispersionCsv::rows(direct, "A", scan.component, scan.relation, options.dispersionOptions(), scan.result, scan.fromSavedSource);
  out.flush();
  direct.flush();
  for(const auto &row : csv.split('\n', Qt::SkipEmptyParts))
    check(audit.contains("# dispersion," + row + '\n') && row.split(',').size() == 31 &&
          row.contains(",native,0,ohm,"), "Audit and standalone exports disagree");
  check(audit.contains("DISPERSION_PHASE") && audit.contains("DISPERSION_RI") &&
        audit.count("# dispersion,") == 6*49+1, "Missing dispersion audit rows");
  auto voting = options;
  voting.criteria = {{false, true, false, true, true}};
  voting.realImaginary = voting.amplitudePhase = false;
  const auto ordinary = AutoMask::analyse(*survey, {"A"}, voting);
  voting.realImaginary = voting.amplitudePhase = true;
  const auto combined = AutoMask::analyse(*survey, {"A"}, voting);
  check(!combined.dispersion.empty() && ordinary.points.size() == combined.points.size() &&
        AutoMask::defaultSelection(ordinary) == AutoMask::defaultSelection(combined),
        "Dispersion changed the selections from ordinary voting checks");
  for(unsigned i = 0; i < ordinary.points.size(); ++i) {
    const auto &p = ordinary.points[i], &q = combined.points[i];
    check(p.evidence == q.evidence && p.confidence == q.confidence && p.votes() == q.votes() &&
          p.flagged == q.flagged && p.reason == q.reason, "Dispersion affected a voting rule");
  }
  check(original == bytes(*survey), "Analysis changed station data or masks");

  options.policy = AutoMask::Policy::Legacy;
  check(AutoMask::analyse(*survey, {"A"}, options).dispersion.empty(), "Native check leaked into Legacy mode");
  options.policy = AutoMask::Policy::Native;
  int calls = 0;
  result = AutoMask::analyse(*survey, {"A","B"}, options, [&](unsigned, unsigned) { return ++calls < 64; });
  check(result.cancelled && result.dispersion.empty() && result.findings.empty() && result.points.empty(),
        "Cancelled scan left partial results");

  const auto grid = PeriodResampling::resample(*survey, {.85, 1.2}, {}, {"A"});
  result = AutoMask::analyse(*grid, {"A"}, options);
  check(result.findings.size() == 3 && result.dispersion.front().fromSavedSource &&
        result.dispersion.front().result.samples.size() == 49, "Scored interpolated grid");
  for(const auto &f : result.findings) {
    check(f.peakHz == 1. && f.currentPointIndices.size() == 2, "Wrong source or number of interpolated descendants");
    for(auto i : f.currentPointIndices) check(result.points[i].dispersionReview, "Missing descendant warning");
  }
  auto nested = PeriodResampling::resample(*grid, {1.}, {}, {"A"});
  nested->get_station_data("A").set_data_mask(RealZxy, 1., false);
  result = AutoMask::analyse(*nested, {"A"}, options);
  check(result.findings.size() == 3 && result.dispersion.front().result.samples.size() == 49, "Lost original after two grid changes");
  for(const auto &f : result.findings)
    if(f.component == RealZxy) check(f.currentPointIndices.empty(), "Masked descendant linked to findings");
  CausalityWindow view(nullptr);
  view.refreshSurvey(nested, {});
  view.selectStation("A");
  auto *table = widget<QTableView>(view, "causalityValues");
  auto *status = widget<QLabel>(view, "causalityStatus");
  check(table->model()->rowCount() == 98 && status->text().contains("Before resampling"), "Native origin hidden in station view");
  nested->set_error_floor(.05);
  view.markSurveyDirty();
  view.refreshSurvey(nested, {});
  check(widget<QLabel>(view,"causalityHint")->text().contains("floor 0%"), "A grid-only floor changed source errors");
  grid->rename_station("A", "X");
  view.markSurveyDirty();
  view.refreshSurvey(grid, {});
  view.selectStation("X");
  check(AutoMask::analyse(*grid, {"X"}, options).dispersion.empty() && !table->model()->rowCount() &&
        status->text().contains("unavailable"), "Orphaned grid presented as observations");
}

void edgeFindings(const QString &dir) {
  auto survey = fixture(dir);
  auto &b = survey->get_station_data("B");
  for(auto index : {0, 5, 6})
    b.set_scalar(ImagTzx, index, .4, .002);
  AutoMask::Options options;
  options.criteria.fill(false);
  options.sourceErrors = options.shapes = options.polarity = options.tipperPeaks = false;
  options.components = {{false, false, true, false}};
  options.realImaginary = true;
  const auto ordinary = AutoMask::analyse(*survey, {"B"}, options);
  options.dispersionEdges = true;
  const auto result = AutoMask::analyse(*survey, {"B"}, options);
  const auto &scan = result.dispersion.at(0);
  check(ordinary.findings.size() == 1 && result.findings.size() == 3 && scan.result.edgeEstimates == 12 &&
        scan.result.edgeFlagged == 2 && scan.result.flagged == 1, "Edge and interior findings mixed");
  check(AutoMask::defaultSelection(ordinary) == AutoMask::defaultSelection(result), "Edges nominated masks");
  int provisional = 0;
  for(const auto &finding : result.findings) {
    check(!finding.selectable() && finding.support == 1 && finding.action == AutoMask::Action::InspectDispersion,
          "Edge review became editable or merged with an interior finding");
    if(finding.title.find("Edge estimate") != std::string::npos) {
      ++provisional;
      check(finding.tested == 12 && finding.detail.find("kernel coverage") != std::string::npos,
            "Provisional finding lacks coverage");
    }
  }
  check(provisional == 2 && AutoMaskDisplay::dispersionText(result).contains("12 edge estimates"),
        "Missing provisional counts");
  QString audit;
  QTextStream out(&audit);
  AutoMaskDisplay::writeAudit(out, result, options, AutoMask::defaultSelection(result), {}, true, true, {});
  out.flush();
  check(audit.contains("check_edges=1") && audit.contains("trend_prediction") && audit.contains(",Edge estimate,"),
        "Missing provisional audit details");
  CausalityWindow view(nullptr);
  view.refreshSurvey(survey, {});
  view.inspect("B", RealTzx, false, b.frequencies().front(), options.dispersionOptions());
  const auto *table = widget<QTableView>(view, "causalityValues");
  check(widget<QCheckBox>(view,"causalityCheckEdges")->isChecked() &&
        table->currentIndex().siblingAtColumn(2).data().toString() == "Edge review" &&
        widget<QLabel>(view,"causalityHint")->text().contains("continued slopes"),
        "Inspect did not locate the actual flagged endpoint");
}

void denseScan(const QString &dir) {
  auto survey = fixture(dir);
  auto &a = survey->get_station_data("A");
  fill(a, 95, true);
  CausalityWindow view(nullptr);
  auto *table = widget<QTableView>(view, "causalityValues");
  view.refreshSurvey(survey, {});
  view.selectStation("A");
  view.selectStation("B");
  check(QThreadPool::globalInstance()->waitForDone(10000), "Dense scan cancellation failed");
  QApplication::processEvents();
  check(table->model()->rowCount() == 98, "A cancelled job replaced the active station");
  view.selectStation("A");
  widget<QCheckBox>(view,"causalityYX")->setChecked(false);
  waitFor([&] { return table->model()->rowCount() == 761; });
  check(table->currentIndex().row() == 380, "Background scan missed phase spike");
  auto *plot = widget<QCustomPlot>(view, "causalityPlot");
  plot->xAxis->setRange(.1,10.);
  const auto zoom = view.saveViewState();
  widget<QCheckBox>(view,"causalityTzx")->setChecked(true);
  waitFor([&] { return table->model()->rowCount() == 1522; });
  check(table->currentIndex().row() == 760 && plot->xAxis->range() == QCPRange(.1,10.),
        "Adding a dense component lost zoom or period");
  view.restoreViewState(zoom);
  waitFor([&] { return table->model()->rowCount() == 761; });
  check(plot->xAxis->range() == QCPRange(.1,10.), "Deferred analysis lost saved zoom");
  a.set_active(false);
  view.markSurveyDirty();
  view.refreshSurvey(survey, {});
  check(!table->model()->rowCount() && !view.exportButton("csv")->isEnabled(), "Disabled station retained stale data");
}

void picture(MainWindow &window, const QString &name) {
  const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
  if(artifacts.isEmpty()) return;
  QApplication::processEvents();
  check(window.grab().save(artifacts + "/" + name + ".png"), "Failed to save test screenshot");
}

void review(MainWindow &window, WorkspaceTabs &tabs) {
  widget<QAction>(window, "actionAuto_masking")->trigger();
  auto *view = dynamic_cast<AutoMaskReview *>(tabs.currentWidget());
  check(view, "Missing auto-mask review");
  auto *ri = widget<QCheckBox>(*view, "autoMaskRealImaginary");
  auto *ap = widget<QCheckBox>(*view, "autoMaskAmplitudePhase");
  check(!ri->isChecked() && !ap->isChecked(), "Unexpected default mask checks");
  for(auto id : {"autoMaskCriterion0", "autoMaskCriterion1", "autoMaskCriterion2", "autoMaskCriterion3",
                 "autoMaskCriterion4", "autoMaskSourceErrors", "autoMaskShapes", "autoMaskPolarity", "autoMaskPeaks",
                 "autoMaskYX", "autoMaskTzx", "autoMaskTzy"})
    widget<QCheckBox>(*view, id)->setChecked(false);
  widget<QComboBox>(*view, "autoMaskScope")->setCurrentIndex(1);
  auto *run = widget<QPushButton>(*view, "autoMaskAnalyze");
  check(!run->isEnabled(), "Analyze enabled with all checks off");
  ri->setChecked(true);
  ap->setChecked(true);
  widget<QCheckBox>(*view,"autoMaskDispersionEdges")->setChecked(true);
  widget<QDoubleSpinBox>(*view, "autoMaskDispersionSigma")->setValue(3.5);
  widget<QDoubleSpinBox>(*view, "autoMaskDispersionEdge")->setValue(1.2);
  check(run->isEnabled(), "Cannot run dispersion by itself");
  run->click();
  auto *groups = widget<QTableWidget>(*view, "autoMaskFindings");
  waitFor([&] { return run->isEnabled(); });
  check(groups->rowCount() == 2 && !widget<QPushButton>(*view, "autoMaskApply")->isEnabled() &&
        widget<QTableWidget>(*view, "autoMaskCandidates")->rowCount() == 3, "Flags missing or prechecked");
  const int row = groups->item(0,3)->text().contains("phase") ? 0 : 1;
  check(!(groups->item(row,0)->flags() & Qt::ItemIsUserCheckable), "Causality allowed a bulk edit");
  groups->setCurrentCell(row, 3);
  auto *inspect = widget<QPushButton>(*view, "autoMaskInspectDispersion");
  check(!inspect->isHidden(), "No path to inspect the discrepancy");
  picture(window, "causality-review");
  inspect->click();
  check(tabs.type(tabs.currentWidget()) == "causality" &&
        widget<QComboBox>(*tabs.currentWidget(), "causalityRelation")->currentIndex() == 1 &&
        widget<QDoubleSpinBox>(*tabs.currentWidget(), "causalitySigma")->value() == 3.5 &&
        widget<QDoubleSpinBox>(*tabs.currentWidget(), "causalityEdge")->value() == 1.2 &&
        widget<QCheckBox>(*tabs.currentWidget(),"causalityCheckEdges")->isChecked() &&
        widget<QTableView>(*tabs.currentWidget(), "causalityValues")->currentIndex().row() == 24,
        "Finding did not open the correct relation, settings and period");
}
}

void runTest(const QString &dir) {
  const auto survey = fixture(dir);
  nativeChecks(survey);
  edgeFindings(dir);
  denseScan(dir);
  const auto file = dir + "/example.mtd";
  write_project(file, survey);
  MainWindow window;
  auto *open = widget<QAction>(window, "actionCausality");
  check(!open->isEnabled(), "Causality enabled without a survey");
  check(!open->icon().isNull(), "Missing Causality command icon");
  window.openProject(file);
  window.showNormal();
  window.resize(1460, 960);
  select_station(window, "A");
  open->trigger();
  QApplication::processEvents();
  auto *tabs = widget<WorkspaceTabs>(window, "workspaceTabs");
  auto *view = dynamic_cast<CausalityWindow *>(tabs->currentWidget());
  check(view && tabs->type(view) == "causality", "Missing Causality workspace");
  auto *table = widget<QTableView>(*view, "causalityValues");
  auto *plot = widget<QCustomPlot>(*view, "causalityPlot");
  auto *relation = widget<QComboBox>(*view, "causalityRelation");
  auto *xy = widget<QCheckBox>(*view, "causalityXY");
  auto *yx = widget<QCheckBox>(*view, "causalityYX");
  auto *xx = widget<QCheckBox>(*view, "causalityXX");
  auto *tzx = widget<QCheckBox>(*view, "causalityTzx");
  auto *edges = widget<QCheckBox>(*view, "causalityCheckEdges");
  auto *next = widget<QPushButton>(*view, "causalityNext");
  auto *status = widget<QLabel>(*view, "causalityStatus");
  check(table->model()->rowCount() == 98 && table->currentIndex().row() == 48 &&
        plot->axisRectCount() == 2 && status->text().contains("74/98") && next->isEnabled() &&
        xy->isChecked() && yx->isChecked() && !edges->isChecked() && !xx->isChecked() &&
        table->model()->index(49, 0).data(Qt::UserRole).toInt() == int(RealZyx),
        "Initial coverage or spike is wrong");
  picture(window, "causality-real");
  plot->xAxis->setRange(.1,10.);
  yx->click();
  check(table->model()->rowCount() == 49 && table->currentIndex().row() == 24 &&
        plot->xAxis->range() == QCPRange(.1,10.), "Hiding YX changed zoom or selected period");
  checkNear(plot->axisRect(1)->axis(QCPAxis::atBottom)->range().lower,.1);
  const QPointF click(plot->xAxis->coordToPixel(std::pow(10.,.5)),plot->axisRect()->center().y());
  map_gesture(plot,click,click);
  check(table->currentIndex().row() == 27, "Period selection from plot failed");
  plot->xAxis->setRange(3.,10.);
  next->click();
  check(table->currentIndex().row() == 23 && plot->xAxis->range().contains(std::pow(10.,-1./6.)),
        "Next flag failed to wrap and bring the period into view");
  next->click();
  check(table->currentIndex().row() == 24, "Next flag failed to advance within a group");
  relation->setCurrentIndex(1);
  check(plot->yAxis->scaleType() == QCPAxis::stLogarithmic && table->model()->index(24,2).data().toString() == "Review"
        && tzx->isHidden() && xx->isHidden(),
        "Incorrect minimum-phase display");
  const auto csv = dir + "/causality.csv";
  file_action(window,"actionView_csv",{csv});
  const auto rows = contents(csv).split('\n', Qt::SkipEmptyParts);
  check(rows.size() == 50 && rows[0].contains("residual_error") && rows[1].contains("Band edge") &&
        rows[1].split(',').at(19).isEmpty() && rows[25].startsWith("\"A\",XY,DR-II,1,1,") &&
        rows[25].split(',').at(19) == "1", "Wrong or ambiguous exported phase values");
  yx->click();
  edges->click();
  check(status->text().contains("24 edge estimates") && table->model()->rowCount() == 98 &&
        table->model()->index(0,2).data().toString() == "Edge estimate" &&
        table->model()->index(97,2).data().toString() == "Edge estimate" &&
        table->model()->index(0,9).data(Qt::UserRole).toDouble() <= .5 &&
        table->model()->index(0,5).data(Qt::ToolTipRole).toString().contains("continued end slopes") &&
        table->currentIndex().row() == 48, "Endpoint comparison, coverage or selection missing");
  const auto multiCsv = dir + "/both.csv";
  file_action(window,"actionView_csv",{multiCsv});
  const auto both = contents(multiCsv).split('\n', Qt::SkipEmptyParts);
  check(both.size() == 99 && both[0].endsWith("check_edges,trend_prediction") && both[1].contains("Edge estimate") &&
        both[1].split(',').at(29) == "1" && !both[1].split(',').at(30).isEmpty() &&
        both[50].startsWith("\"A\",YX,DR-II") && !both.last().split(',').at(19).isEmpty(),
        "Multi-component export missing checks or carrying hidden components");
  plot->xAxis->setRange(1.e-5,.01);
  table->setCurrentIndex(table->model()->index(0,0));
  auto *hint = widget<QLabel>(*view, "causalityHint");
  check(hint->text().contains("Provisional XY") && hint->text().contains("flat tails") &&
        hint->text().contains("continued slopes"), "Selected edge did not show both assumptions");
  edges->click();
  check(plot->xAxis->range() == QCPRange(1.e-5,.01) && table->currentIndex().row() == 0 &&
        hint->text().contains("Enable Check edges"), "Edge toggle lost zoom, location or check hint");
  edges->click();
  check(plot->xAxis->range() == QCPRange(1.e-5,.01), "Enabling edges changed period range");
  widget<QPushButton>(*view, "causalityFit")->click();
  QApplication::processEvents();
  const auto *bottom = plot->axisRect(1)->axis(QCPAxis::atLeft);
  const QPointF hit(plot->xAxis->coordToPixel(1.),bottom->coordToPixel(table->model()->index(49,4).data(Qt::UserRole).toDouble()));
  map_gesture(plot,hit,hit);
  check(table->currentIndex().row() == 49, "Click did not distinguish components at the same period");
  picture(window, "causality-phase");
  auto *legend = widget<QLabel>(*view, "causalityLegend");
  check(legend->height() >= legend->heightForWidth(legend->width()), "Causality legend clipped");
  if(!qEnvironmentVariableIsEmpty("EDITOOLS_TEST_ARTIFACT_DIR")) {
    window.resize(1060, 730);
    picture(window, "causality-compact");
    window.resize(1460, 960);
    QApplication::processEvents();
  }
  auto *residuals = widget<QCheckBox>(*view, "causalityResiduals");
  residuals->setChecked(true);
  picture(window, "causality-residuals");
  residuals->setChecked(false);
  relation->setCurrentIndex(0);
  auto *all = widget<QToolButton>(*view, "causalityAll");
  auto *none = widget<QToolButton>(*view, "causalityNone");
  all->click();
  check(table->model()->rowCount() == 6*49 && plot->yAxis2->visible() &&
        plot->yAxis2->label().contains("tipper") && plot->yAxis->label().contains("Re F") &&
        plot->axisRect(1)->axis(QCPAxis::atRight)->visible(), "Mixed curves lack independent axes");
  picture(window, "causality-mixed");
  plot->yAxis2->setRange(-.1,.4);
  const auto mixed = view->saveViewState();
  relation->setCurrentIndex(1);
  check(table->model()->rowCount() == 98 && !plot->yAxis2->visible() && tzx->isHidden(),
        "Minimum-phase mode included unsupported components");
  relation->setCurrentIndex(0);
  check(table->model()->rowCount() == 294 && !tzx->isHidden(), "Switching relation lost hidden selections");
  none->click();
  check(!table->model()->rowCount() && !plot->graphCount() && !view->exportButton("csv")->isEnabled() &&
        !next->isEnabled(), "Deselecting all retained stale comparisons");
  tzx->click();
  check(!plot->yAxis2->visible() && plot->yAxis->label().contains("tipper") && next->isEnabled(),
        "Single tipper axis or glitch missing");
  view->restoreViewState(mixed);
  check(table->model()->rowCount() == 294 && plot->yAxis2->range() == QCPRange(-.1,.4),
        "Lost component state or independent tipper zoom");
  const QJsonObject old{{"data",int(RealZxx)},{"hasData",true}};
  view->restoreViewState({{"controls",QJsonObject{{"causalityComponent",old}}}});
  check(xx->isChecked() && !xy->isChecked() && !tzx->isChecked() && !next->isEnabled() &&
        table->model()->rowCount() == 49, "Lost component from a single-component project");
  edges->click();
  xx->click();
  xy->click();
  auto *extreme = widget<QLineEdit>(*view,"causalityExtremeError");
  extreme->setText("1e");
  emit extreme->textEdited(extreme->text());
  check(table->model()->rowCount() == 0 && !view->exportButton("csv")->isEnabled(),
        "Incomplete cutoff retained exportable predictions");
  extreme->setText("1e10");
  emit extreme->editingFinished();
  check(table->model()->rowCount() == 49 && view->exportButton("csv")->isEnabled(), "Corrected cutoff did not refresh");
  auto *gap = widget<QDoubleSpinBox>(*view, "causalityGap");
  gap->setValue(1.1);
  check(!next->isEnabled() && status->text().contains("Insufficient") &&
        table->model()->index(24,2).data().toString() == "Short band", "Short band presented as tested");
  gap->setValue(3.);
  select_station(window, "B");
  check(!next->isEnabled() && status->text().contains("0 flagged"), "Stale flags after navigation");
  review(window, *tabs);
  widget<QCheckBox>(*tabs->currentWidget(), "causalityYX")->setChecked(true);
  check(!widget<QAction>(window, "actionUndo")->isEnabled(), "Read-only checks changed the project history");
  widget<QAction>(window, "actionSave_project")->trigger();
  MainWindow restored;
  restored.openProject(file);
  auto *saved = widget<WorkspaceTabs>(restored, "workspaceTabs")->currentWidget();
  check(dynamic_cast<CausalityWindow *>(saved) && widget<QComboBox>(*saved,"causalityRelation")->currentIndex() == 1 &&
        widget<QDoubleSpinBox>(*saved,"causalitySigma")->value() == 3.5 &&
        widget<QDoubleSpinBox>(*saved,"causalityEdge")->value() == 1.2 &&
        widget<QCheckBox>(*saved,"causalityCheckEdges")->isChecked() &&
        widget<QCheckBox>(*saved,"causalityXY")->isChecked() && widget<QCheckBox>(*saved,"causalityYX")->isChecked() &&
        widget<QTableView>(*saved, "causalityValues")->model()->rowCount() == 98,
        "Project lost dispersion settings");
}
