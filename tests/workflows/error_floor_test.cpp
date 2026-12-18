#include "UiFixtures.h"
#include "core/PeriodResampling.h"
#include "core/SurveyExport.h"
#include "ui/dialogs/ErrorFloorDialog.h"
#include <boost/archive/binary_oarchive.hpp>

namespace {
using namespace UiFixtures;

std::string bytes(const MTSurveyData &survey)
{
  std::ostringstream stream(std::ios::binary);
  { boost::archive::binary_oarchive archive(stream); archive << survey; }
  return stream.str();
}

double error(const MTStationData &s, RealDataType type, unsigned i = 0)
{
  double value, sigma;
  check(s.scalar_value(type, i, value, sigma), "Missing scalar");
  return sigma;
}

void independentErrors()
{
  MTStationData s;
  s.set_size(3, true);
  s.set_frequencies({1., 2., 3.});
  s.set_data(1., {RealZxx, ImagZxx, RealZxy, ImagZxy, RealZyx, ImagZyx, RealZyy, ImagZyy,
                  RealTzx, ImagTzx, RealTzy, ImagTzy},
                 {1., 0., 3., 4., -5., -12., 1., 0., 0., .1, .2, .3},
                 {1e30, .1, 1., 1e30, .8, .9, 1e30, .3, 1e30, .1, NAN, -1.});
  s.set_data(2., {RealZxx, ImagZxx, RealTzx}, {1., 2., 0.}, {1e30, INFINITY, 0.});
  s.set_data(3., {RealZxy, ImagZxy}, {0., 0.}, {1e30, 1e30});
  s.calculate_apparent_resistivity();
  s.calculate_phase();
  s.calculate_phase_tensor();
  s.set_error_floor(.05);
  check(error(s, RealZxx) == 1e30 && error(s, RealTzx) == 1e30 && error(s, PTxy) > 1e20,
        "Ordinary floor lowered a large uncertainty");
  s.set_scalar(RhoZyx, 0, 100., 17.); // A supplied uncertainty on an unrelated component.
  s.set_data_mask(RealZxy, 1., false);
  s.set_active(false);
  ErrorFloor::Options options{.05, 1.};
  s.set_error_floor(options);
  check(!s.active() && !s.impedance_mask(true)[1][0], "Threshold edit affected station or mask");
  s.set_active(true);
  s.set_data_mask(RealZxy, 1., true);
  checkNear(error(s, RealZxx), .25);
  checkNear(error(s, ImagZxx), .25);
  checkNear(error(s, RealZxy), 1.); // Strict boundary, independent of imaginary.
  checkNear(error(s, ImagZxy), .25);
  checkNear(error(s, RealZyy), .65);
  checkNear(error(s, RealZyx), .8);
  checkNear(error(s, RhoZyx), 17.);
  checkNear(error(s, PhsZxy), 180. / std::acos(-1.) * std::hypot(4., .75) / 25.);
  check(error(s, RhoZxy) < 1e10 && error(s, PTxy) < 100., "Derived errors were not propagated");
  check(error(s, RealTzx) == 1e30 && std::isnan(error(s, RealTzy)) && error(s, ImagTzy) == -1.,
        "Impedance cutoff changed tipper or invalid errors");
  check(error(s, RealZxx, 1) == 1e30 && std::isinf(error(s, ImagZxx, 1)) && error(s, RealZxy, 2) == 1e30,
        "A missing or zero reference created a floor");
  options.tipperAbove = .1;
  s.set_error_floor(options);
  checkNear(error(s, RealTzx), .05);
  checkNear(error(s, ImagTzx), .1);
  checkNear(error(s, RealTzx, 1), .05);
  s.set_error_floor(0.);
  check(error(s, RealZxx) == 1e30 && error(s, ImagZxy) == 1e30 && error(s, RealTzx) == 1e30,
        "Original scalar errors were lost");
  for(auto invalid : {ErrorFloor::Options{0., 1.}, ErrorFloor::Options{.05, -1.}, ErrorFloor::Options{.05, NAN}}) {
    bool rejected = false;
    try { s.set_error_floor(invalid); } catch(const std::invalid_argument &) { rejected = true; }
    check(rejected && s.error_floor_fraction() == 0., "Invalid settings changed a station");
  }
}

void resampledErrors(const QString &directory)
{
  // The missing diagonal is interpolated from two small errors. Its local
  // off-diagonal reference is larger than either endpoint's reference.
  const auto path = directory + "/sparse.gofem";
  write(path, "RealZxx 1 PW A 1 .1\nImagZxx 1 PW A 1 .1\n"
              "RealZxy 1 PW A 1 .1\nImagZxy 1 PW A 0 .1\n"
              "RealZxy 2 PW A 10 .1\nImagZxy 2 PW A 0 .1\n"
              "RealZxy 4 PW A 1 .1\nImagZxy 4 PW A 0 .1\n"
              "RealZxx 4 PW A 1 .1\nImagZxx 4 PW A 1 .1\n");
  MTSurveyData input;
  input.load_from_gofem(path.toStdString());
  input.set_error_floor(.05);
  auto survey = PeriodResampling::resample(input, {.5}, {4., true});
  const auto &station = survey->get_station_data("A");
  checkNear(error(station, RealZxx), .1);
  ErrorFloorDialog dialog(*survey);
  checkNear(dialog.options().fraction, .05);
  survey->set_error_floor(dialog.options());
  checkNear(error(station, RealZxx), .5);
  checkNear(error(station, ImagZxx), .5);
}

double barCount(QCustomPlot *plot, int index)
{
  auto *bars = qobject_cast<QCPBars *>(plot->plottable(index));
  check(bars != nullptr, "Missing histogram series");
  double count = 0.;
  for(auto it = bars->data()->constBegin(); it != bars->data()->constEnd(); ++it) count += it->value;
  return count;
}

void preview(const MTSurveyData &survey)
{
  const auto before = bytes(survey);
  ErrorFloorDialog dialog(survey);
  dialog.show();
  QApplication::processEvents();
  auto *percent = widget<QDoubleSpinBox>(dialog, "errorFloorPercent");
  auto *z = widget<QCheckBox>(dialog, "replaceImpedanceErrors");
  auto *limit = widget<QLineEdit>(dialog, "impedanceErrorLimit");
  auto *table = widget<QTableWidget>(dialog, "errorPeriods");
  auto *plot = widget<QCustomPlot>(dialog, "errorHistogram");
  auto *apply = widget<QPushButton>(dialog, "applyErrorFloor");
  check(percent->value() == 7. && !z->isChecked() && !limit->isEnabled(), "Unexpected defaults");
  check(table->rowCount() == 5 && table->item(0, 1)->text() == "4" && barCount(plot, 0) == 4.,
        "Histogram counted missing values or unknown errors");
  map_gesture(plot, plot->axisRect()->rect().center(), {});
  check(z->isChecked() && limit->isEnabled() && barCount(plot, 1) == 2., "Plot click did not set a cutoff");
  for(auto text : {"", "-1", "nan", "inf", "0", "1e", "1e999"}) {
    limit->setText(text);
    check(!apply->isEnabled() && barCount(plot, 1) == 0., "Invalid input left a stale preview");
  }
  limit->setText("1e+15");
  percent->setValue(0.);
  check(!apply->isEnabled(), "Zero replacement permitted");
  percent->setValue(7.);
  check(apply->isEnabled() && table->item(0, 4)->text() == "2" &&
        table->item(0, 2)->text().toDouble() > 1e20 && table->item(0, 3)->text().toDouble() < 1.,
        "Scientific threshold not accepted");
  auto *display = widget<QComboBox>(dialog, "errorHistogramSource");
  display->setCurrentIndex(2);
  check(plot->xAxis->range().upper < 1. && barCount(plot, 1) == 2., "Proposed histogram retained extreme errors");
  display->setCurrentIndex(1);
  check(plot->xAxis->range().upper > 20., "Current histogram included proposed settings");
  display->setCurrentIndex(0);
  table->setCurrentCell(4, 0);
  check(barCount(plot, 0) == 0. && barCount(plot, 1) == 2., "Wrong period histogram");
  table->setCurrentCell(3, 0);
  check(barCount(plot, 0) == 2. && barCount(plot, 1) == 0., "Period selection did not update histogram");
  auto *restrictPeriod = widget<QCheckBox>(dialog, "replaceAtPeriod");
  restrictPeriod->setChecked(true);
  check(table->item(0, 4)->text() == "0", "Limited edit included another period");
  table->setCurrentCell(0, 0);
  check(!apply->isEnabled(), "Period restriction silently broadened");
  table->setCurrentCell(4, 0);
  check(table->item(0, 4)->text() == "2", "Selected period excluded");
  auto copy = survey;
  copy.set_error_floor(dialog.options());
  table->setCurrentCell(3, 0);
  widget<QCheckBox>(dialog, "replaceTipperErrors")->setChecked(true);
  copy.set_error_floor(dialog.options());
  check(error(copy.get_station_data("station"), RealZxy) < 1. && error(copy.get_station_data("station"), RealTzx, 1) < 1.,
        "Period edit discarded a previous override elsewhere");
  restrictPeriod->setChecked(false);
  widget<QComboBox>(dialog, "errorHistogramFamily")->setCurrentIndex(0);
  table->setCurrentCell(2, 0);
  check(!plot->isEnabled(), "Unavailable errors were plotted");
  widget<QComboBox>(dialog, "errorHistogramFamily")->setCurrentIndex(1);
  table->setCurrentCell(0, 0);
  check(barCount(plot, 0) == 6. && barCount(plot, 1) == 2., "Tipper and impedance counts were combined");
  dialog.reject();
  check(bytes(survey) == before, "Preview mutated survey");
}

void review(MainWindow &window, bool accept)
{
  bool opened = false;
  QTimer::singleShot(0, [&] {
    auto *dialog = dynamic_cast<ErrorFloorDialog *>(QApplication::activeModalWidget());
    if(!dialog) return;
    opened = true;
    widget<QCheckBox>(*dialog, "replaceImpedanceErrors")->setChecked(true);
    widget<QLineEdit>(*dialog, "impedanceErrorLimit")->setText("1e12");
    widget<QCheckBox>(*dialog, "replaceTipperErrors")->setChecked(true);
    if(accept) widget<QPushButton>(*dialog, "applyErrorFloor")->click();
    else dialog->reject();
  });
  widget<QAction>(window, "actionSet_error_floor")->trigger();
  check(opened, "Error floor action did not open the editor");
}
}

void runTest(const QString &directory)
{
  using namespace UiFixtures;
  independentErrors();
  resampledErrors(directory);
  const auto edi = directory + "/station.edi", path = directory + "/test.mtd";
  write(edi, ">HEAD\nLAT=55\nLONG=9\nELEV=100\nEMPTY=1e32\n>=MTSECT\n>FREQ // 4\n1 2 4 8\n"
             ">ZXYR // 4\n3 6 1e32 3\n>ZXYI // 4\n4 8 1e32 4\n>ZXY.VAR // 4\n1e64 .01 1e64 1e32\n"
             ">TXR.EXP // 4\n0 0 0 0\n>TXI.EXP // 4\n.1 .2 .3 .4\n>TXVAR.EXP // 4\n.01 1e64 .02 .1\n>END\n");
  auto survey = std::make_shared<MTSurveyData>("Test");
  survey->load_from_edi({edi.toStdString()});
  survey->set_error_floor(.07);
  const double factor = 4e-4 * std::acos(-1.);
  const auto &s = survey->get_station_data("station");
  checkNear(error(s, RealZxy) / 1e32, factor);
  check(std::isnan(error(s, RealZxy, 3)), "EDI EMPTY variance changed");
  preview(*survey);
  ProjectFile::save(path, survey, {}, {}, {{"schema", 1}});
  MainWindow window;
  window.openProject(path);
  auto *undo = widget<QAction>(window, "actionUndo");
  auto *save = widget<QAction>(window, "actionSave_project");
  review(window, false);
  check(!undo->isEnabled(), "Cancel created undo history");
  review(window, true);
  review(window, true);
  undo->trigger();
  save->trigger();
  check(!undo->isEnabled() && bytes(*ProjectFile::load(path).survey) == bytes(*survey),
        "Undo failed to restore originals or repeated edit created history");
  widget<QAction>(window, "actionRedo")->trigger();
  save->trigger();
  auto loaded = ProjectFile::load(path).survey;
  const auto &edited = loaded->get_station_data("station");
  checkNear(error(edited, RealZxy), 5. * .07 * factor);
  checkNear(error(edited, ImagTzx, 1), .07);
  check(std::isnan(error(edited, RealZxy, 3)), "Replacement turned an unknown error into data");
  NativeMT::Options selection;
  selection.types = {RealZxy, ImagZxy, RealTzx, ImagTzx};
  selection.periods = {1., .5};
  for(auto format : {SurveyExport::Format::Native, SurveyExport::Format::GoFEM}) {
    auto result = SurveyExport::prepare(*loaded, selection, format);
    check(result.observations.size() == 8, "Edited observations missing from export");
    for(const auto &row : result.observations) check(row.error > 0. && row.error < 1., "Stale export error");
  }
  ErrorFloorDialog reopened(*loaded);
  auto *keep = widget<QCheckBox>(reopened, "keepErrorReplacements");
  check(keep->isChecked(), "Saved replacements not recognized");
  widget<QDoubleSpinBox>(reopened, "errorFloorPercent")->setValue(3.);
  loaded->set_error_floor(reopened.options());
  checkNear(error(edited, RealZxy), 5. * .03 * factor);
  keep->setChecked(false);
  loaded->set_error_floor(reopened.options());
  check(error(edited, RealZxy) == error(s, RealZxy) && error(edited, ImagTzx, 1) == error(s, ImagTzx, 1),
        "Could not restore reported errors after a project round trip");
}
