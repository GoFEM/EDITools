#include "UiFixtures.h"
#include "ReportFixtures.h"
#include <QDir>
#include <QSettings>
#include <QTabBar>
#include <QTabWidget>
#include <QTemporaryDir>
#include <fstream>
#include <iostream>

namespace {
using namespace UiFixtures;

void real_run(const QString &project, const QString &directory, const QString &screenshot, bool mixed)
{
  MainWindow window;
  file_action(window, "actionLoad_project", {project});
  for(const auto *name: {"plot11", "plot12", "plot21", "plot22"})
    for(auto *box: widget<QCustomPlot>(window, name)->findChildren<QCheckBox *>())
      check(box->isChecked(),
            "Older projects should show all components by default");
  QStringList paths;
  for(const auto &file: QDir(directory).entryList({"*_predicted_iter*.txt"}, QDir::Files, QDir::Name))
    paths.push_back(QDir(directory).filePath(file));
  check(!paths.isEmpty(), "No inversion files found");
  QTemporaryDir converted;
  if(mixed) {
    check(converted.isValid(), "Cannot create mixed-format fixture directory");
    for(int i = 0; i < paths.size(); ++i) {
      const auto path = converted.filePath(QFileInfo(paths[i]).fileName());
      if(i % 2) {
        std::ifstream input(paths[i].toStdString());
        write(path, gofem_text(NativeMT::read_observations(input)));
      } else check(QFile::copy(paths[i], path), "Cannot copy native fixture");
      paths[i] = path;
    }
    std::cout << "Testing one selection containing alternating native and GoFEM rows, all with .txt filenames.\n";
  }
  file_action(window, "actionLoad_responses", paths);
  auto *stations = widget<QTreeWidget>(window, "stationList");
  auto *responses = widget<QListWidget>(window, "responsesList");
  check(responses->count() >= paths.size(), "Real iterations failed to import");
  auto &rho = *widget<QCustomPlot>(window, "plot11");
  unsigned plotted = 0;
  for(int i = 0; i < stations->topLevelItemCount(); ++i) {
    stations->setCurrentItem(stations->topLevelItem(i));
    if(!rho.graph(9)->data()->isEmpty()) ++plotted;
  }
  check(plotted > 0, "No real station names matched");
  select_station(window, "LDG2010_01");
  // Independent conversion of the supplied run's latest impedance row.
  std::ifstream input(paths.back().toStdString());
  double real = 0, imag = 0;
  for(const auto &row: MTResponseData::read(input))
    if(row.receiver == "LDG2010_01" && row.frequency == .01) {
      if(row.type == RealZxy) real = row.value;
      if(row.type == ImagZxy) imag = row.value;
    }
  const double expected = (real*real + imag*imag) / (8e-7 * std::acos(-1.) * std::acos(-1.) * .01);
  checkNear(value(rho, 9, 100.), expected);
  if(!screenshot.isEmpty()) {
    window.showNormal();
    window.resize(1500, 1000);
    widget<QCheckBox>(window, "stationMapNames")->setChecked(false);
    QApplication::processEvents();
    check(window.grab().save(screenshot), "Could not save response preview");
    set_visibility(rho, 6);
    set_visibility(*widget<QCustomPlot>(window, "plot12"), 6);
    set_visibility(*widget<QCustomPlot>(window, "plot22"), 6);
    set_visibility(*widget<QCustomPlot>(window, "plot21"), 5);
    QApplication::processEvents();
    check(window.grab().save(screenshot + ".components.png"), "Could not save component preview");
    const auto checkboxPosition = component_box(rho, 0)->geometry();
    check(rho.savePdf(screenshot + ".legend.pdf", 640, 420), "Could not export checkbox legend");
    check(component_box(rho, 0)->geometry() == checkboxPosition, "Export displaced the on-screen legend controls");
    check(rho.toPixmap(640, 420).save(screenshot + ".legend.png"), "Could not export raster checkbox legend");
  }
  widget<QAction>(window, "actionFit_statistics")->trigger();
  auto *analysis = widget<WorkspaceView>(window, "fitStatisticsWindow");
  auto *checks = widget<QTreeWidget>(*analysis, "fitResponses");
  check(checks->topLevelItemCount() >= paths.size(), "Real statistics are missing iterations");
  // Independently check every loaded nRMS against the solver's history table.
  std::ifstream history(QDir(directory).filePath("inversion_history.csv").toStdString());
  std::map<int, double> expectedRms;
  std::string historyLine;
  std::getline(history, historyLine);
  while(std::getline(history, historyLine)) {
    std::istringstream stream(historyLine);
    std::vector<std::string> columns;
    std::string column;
    while(std::getline(stream, column, ',')) columns.push_back(column);
    if(columns.size() > 7) expectedRms[std::stoi(columns[0])] = std::stod(columns[7]);
  }
  for(int i = 0; i < checks->topLevelItemCount(); ++i) {
    const auto *item = checks->topLevelItem(i);
    const auto filename = QFileInfo(item->data(0, Qt::UserRole).toString()).baseName();
    bool ok = false;
    const int iteration = filename.section("iter", -1).toInt(&ok);
    if(ok && expectedRms.count(iteration)) checkNear(item->data(1, Qt::UserRole).toDouble(), expectedRms.at(iteration));
  }
  std::cout << "Initial/latest nRMS: " << checks->topLevelItem(0)->text(1).toStdString() << "/"
            << checks->topLevelItem(checks->topLevelItemCount()-1)->text(1).toStdString() << "; "
            << checks->topLevelItem(checks->topLevelItemCount()-1)->text(2).toStdString() << " scalars.\n";
  if(!screenshot.isEmpty()) {
    analysis->resize(1600, 1000);
    QApplication::processEvents();
    check(analysis->grab().save(screenshot + ".statistics.png"), "Could not save statistics preview");
    window.findChild<QTabBar *>("ribbonTabs")->setCurrentIndex(window.findChild<QTabBar *>("ribbonTabs")->count()-1);
    QApplication::processEvents(); window.grab().save(screenshot + ".ranges.png");
    widget<QComboBox>(*analysis, "fitColorMap")->setCurrentText("Thermal");
    widget<QCheckBox>(*analysis, "fitMapRangeAuto")->setChecked(false);
    widget<QDoubleSpinBox>(*analysis, "fitMapRangeMin")->setValue(.5);
    widget<QDoubleSpinBox>(*analysis, "fitMapRangeMax")->setValue(3.);
    widget<QCheckBox>(*analysis, "fitHeatRangeAuto")->setChecked(false);
    widget<QDoubleSpinBox>(*analysis, "fitHeatRangeMax")->setValue(5.);
    widget<QTabWidget>(*analysis, "fitTabs")->setCurrentIndex(2);
    QApplication::processEvents();
    check(analysis->grab().save(screenshot + ".heatmaps.png"), "Could not save heatmap preview");
    file_action(*analysis, "fitSavePdf", {screenshot + ".statistics.pdf"});
  }
  widget<QPushButton>(window, "openPeriodMaps")->click();
  auto *maps = widget<WorkspaceView>(window, "periodMapWindow");
  auto *mapPlot = widget<QCustomPlot>(*maps, "periodMapPlot");
  check(mapPlot->property("phaseTensorCount").toUInt() > 0 && mapPlot->property("realVectorCount").toUInt() > 0,
        "Real survey has no mapped tensors or vectors");
  std::cout << "Observed period map: " << widget<QLabel>(*maps, "mapSummary")->text().toStdString() << '\n';
  if(!screenshot.isEmpty()) {
    maps->resize(1200, 1000); QApplication::processEvents();
    check(maps->grab().save(screenshot + ".period-map.png"), "Could not save observed period map");
    file_action(*maps, "mapSavePdf", {screenshot + ".period-map.pdf"});
  }
  auto *mapDataset = widget<QComboBox>(*maps, "mapDataset");
  mapDataset->setCurrentIndex(mapDataset->count() - 1);
  check(mapPlot->property("phaseTensorCount").toUInt() > 0, "Real inversion response has no mapped tensors");
  std::cout << "Response period map: " << widget<QLabel>(*maps, "mapSummary")->text().toStdString() << '\n';
  if(!screenshot.isEmpty()) {
    widget<QCheckBox>(*maps, "mapStationNames")->setChecked(true);
    widget<QCheckBox>(*maps, "mapRealArrows")->setChecked(false);
    widget<QComboBox>(*maps, "mapColorBy")->setCurrentIndex(2);
    widget<QComboBox>(*maps, "mapColorMap")->setCurrentText("Polar");
    widget<QPushButton>(*maps, "mapNextPeriod")->click();
    QApplication::processEvents();
    check(maps->grab().save(screenshot + ".response-map.png"), "Could not save response period map");
  }
  std::cout << paths.size() << " real iterations loaded; " << plotted << " stations plotted.\n";
  if(!screenshot.isEmpty()) {
    export_report(window, screenshot + ".survey.pdf", nullptr, [](QDialog &dialog) {
      widget<QComboBox>(dialog, "reportTipperStyle")->setCurrentIndex(1);
      for(int mask: {1, 2, 4, 8}) widget<QAction>(dialog, QString("mapLayer%1").arg(mask).toUtf8().constData())->setChecked(true);
    });
    export_report(window, screenshot + ".selected-maps.pdf", nullptr, [](QDialog &dialog) {
      widget<QCheckBox>(dialog, "reportStationPages")->setChecked(false);
      widget<QCheckBox>(dialog, "reportPTMaps")->setChecked(true);
      widget<QCheckBox>(dialog, "reportInductionMaps")->setChecked(true);
      widget<QCheckBox>(dialog, "reportRealArrows")->setChecked(true);
      widget<QCheckBox>(dialog, "reportImagArrows")->setChecked(true);
      widget<QComboBox>(dialog, "reportMapData")->setCurrentIndex(2);
      widget<QLineEdit>(dialog, "reportMapPeriods")->setText("1, 10");
      for(int mask: {1, 2, 4, 8}) widget<QAction>(dialog, QString("mapLayer%1").arg(mask).toUtf8().constData())->setChecked(true);
    }, 5);
  }
  widget<QAction>(window, "actionPeriod_layout")->trigger();
  auto *layout = widget<WorkspaceView>(window, "periodLayoutWindow");
  widget<QPushButton>(*layout, "layoutPreview")->click();
  check(widget<QPushButton>(*layout, "layoutApply")->isEnabled(), "Real survey resampling preview has no usable samples");
  std::cout << "Period layout: " << widget<QLabel>(*layout, "layoutSummary")->text().toStdString() << '\n';
  if(!screenshot.isEmpty()) {
    layout->resize(1300, 950); QApplication::processEvents();
    check(layout->grab().save(screenshot + ".period-layout.png"), "Could not save source layout preview");
    widget<QTabWidget>(*layout, "layoutTabs")->setCurrentIndex(1); QApplication::processEvents();
    check(layout->grab().save(screenshot + ".resampling.png"), "Could not save resampling preview");
    widget<QTabWidget>(*layout, "layoutTabs")->setCurrentIndex(2); QApplication::processEvents();
    check(layout->grab().save(screenshot + ".coverage.png"), "Could not save coverage preview");
  }
}

} // namespace

int main(int argc, char **argv)
{
  QApplication::setAttribute(Qt::AA_DontUseNativeDialogs);
  QApplication app(argc, argv);
  QCoreApplication::setOrganizationName("EDIToolsTests");
  QCoreApplication::setApplicationName("ResponsePlots");
  QTemporaryDir directory;
  QSettings::setDefaultFormat(QSettings::IniFormat);
  QSettings::setPath(QSettings::IniFormat, QSettings::UserScope, directory.path());
  try {
    UiFixtures::check(directory.isValid(), "No temporary directory");

    if(argc < 3) throw std::invalid_argument("Usage: manual_response_run PROJECT DIRECTORY [SCREENSHOT [mixed]]");
    real_run(argv[1], argv[2], argc >= 4 ? argv[3] : QString(), argc >= 5 && QString(argv[4]) == "mixed");
  } catch(const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
