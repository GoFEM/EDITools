#include "UiFixtures.h"
#include "ReportFixtures.h"
#include "ui/workspace/WorkspaceTabs.h"
#include "ui/workspace/StationListDelegate.h"
#include <fstream>

namespace {
using namespace UiFixtures;

void main_axis_ranges(MainWindow &window, bool autoscale, const std::array<SurveyReport::Options::Axis, 4> &axes)
{
  widget<QAction>(window, "actionPlot_axis_ranges")->trigger();
  check(!QApplication::activeModalWidget(), "Axis settings opened a modal window");
  for(unsigned i = 0; i < 2; ++i) {
    widget<QComboBox>(window, "viewRangeAxis")->setCurrentIndex(i + 1);
    widget<QLineEdit>(window, "viewRangeMin")->setText(QString::number(axes[i].lower));
    widget<QLineEdit>(window, "viewRangeMax")->setText(QString::number(axes[i].upper));
    widget<QPushButton>(window, "viewRangeApply")->click();
    widget<QCheckBox>(window, "viewRangeAuto")->setChecked(autoscale);
  }
}

void check_visibility(QCustomPlot &plot, int mask, bool errorBars = true)
{
  const int checkboxCount = plot.findChildren<QCheckBox *>().size();
  const bool arrows = plot.graph(0)->property("tipperArrowRole").toInt() == 1;
  const bool ellipses = checkboxCount == 1;
  const int visibleMask = arrows ? (mask & 3 ? 1 : 0) | (mask & 12 ? 4 : 0) : ellipses ? (mask ? 1 : 0) : mask;
  for(int i = 0; i < plot.graphCount(); ++i) {
    check(plot.graph(i)->visible() == (bool(visibleMask & (1 << (i % 4))) && (!(arrows || ellipses) || i < 8)), "Component visibility is inconsistent");
    check(plot.graph(i)->selectable() == (i < 8 && plot.graph(i)->visible()
          ? QCP::stMultipleDataRanges : QCP::stNone), "Hidden or calculated curves are selectable");
  }
  int errorCount = 0;
  for(int i = 0; i < plot.plottableCount(); ++i)
    if(auto *bars = dynamic_cast<QCPErrorBars *>(plot.plottable(i))) {
      ++errorCount;
      check(bars->visible() == (errorBars && !arrows && !ellipses && bars->dataPlottable()->visible()), "Hidden component has visible error bars");
    }
  check(errorCount == 8, "Error bars were lost");
  const auto legends = plot.findChildren<QCPLegend *>();
  int legendItems = 0;
  for(auto *legend: legends) legendItems += legend->itemCount();
  check(legendItems == checkboxCount && checkboxCount == (arrows ? 2 : ellipses ? 1 : 4),
        "Each legend item must keep exactly one visibility checkbox");
  for(int i = 0; i < 4; ++i) {
    if((arrows && i % 2) || (ellipses && i != 0)) continue;
    auto *box = component_box(plot, i);
    check(box->isChecked() == bool(visibleMask & (1 << i)), "Legend checkbox is out of sync");
    check(!box->isHidden() && box->isEnabled() && std::any_of(legends.begin(), legends.end(),
          [box](QCPLegend *legend) { return legend->outerRect().contains(box->geometry()); }),
          "Legend checkbox cannot be used to restore a hidden component");
  }
}

void set_statistic_axis(QWidget &view, int plot, int axis, double lo, double hi) {
  widget<QComboBox>(view, "fitRangePlot")->setCurrentIndex(plot);
  widget<QComboBox>(view, "fitRangeAxis")->setCurrentIndex(axis);
  widget<QCheckBox>(view, "fitRangeAuto")->setChecked(false);
  widget<QDoubleSpinBox>(view, "fitRangeMin")->setValue(lo);
  widget<QDoubleSpinBox>(view, "fitRangeMax")->setValue(hi);
  QMetaObject::invokeMethod(widget<QDoubleSpinBox>(view, "fitRangeMax"), "editingFinished");
}

void statistics_controls(WorkspaceView &analysis)
{
  auto *periods = widget<QCustomPlot>(analysis, "fitPeriods");
  auto *checks = widget<QTreeWidget>(analysis, "fitResponses");
  const double originalRms = checks->topLevelItem(1)->data(1, Qt::UserRole).toDouble();
  const auto originalCount = checks->topLevelItem(1)->text(2);
  auto *map = widget<QCustomPlot>(analysis, "fitMapA");
  const int labels = map->itemCount(), points = map->graphCount();
  check(labels > 0, "RMS station labels are missing");
  widget<QCheckBox>(analysis, "fitStationNames")->setChecked(false);
  check(map->itemCount() == 0 && map->graphCount() == points, "Hiding RMS labels changed its station points");
  widget<QCheckBox>(analysis, "fitStationNames")->setChecked(true);
  check(map->itemCount() == labels, "RMS labels cannot be restored");
  set_statistic_axis(analysis, 0, 1, 0., 4.);
  set_statistic_axis(analysis, 1, 0, 0., 10.);
  check(!widget<QLabel>(analysis, "fitAxisRangeError")->text().isEmpty(), "Invalid log limits accepted");
  set_statistic_axis(analysis, 1, 0, .1, 10.);
  set_statistic_axis(analysis, 1, 1, 3., .5);
  check(!widget<QLabel>(analysis, "fitAxisRangeError")->text().isEmpty(), "Reversed limits accepted");
  set_statistic_axis(analysis, 1, 1, .5, 3.);
  set_statistic_axis(analysis, 2, 0, -2., 2.);
  set_statistic_axis(analysis, 3, 1, 0., 4.);
  set_statistic_axis(analysis, 4, 1, 0., 5.);
  auto check_ranges = [&] {
    checkNear(periods->xAxis->range().lower, .1); checkNear(periods->xAxis->range().upper, 10.);
    checkNear(periods->yAxis->range().lower, .5); checkNear(periods->yAxis->range().upper, 3.);
    auto *histogram = widget<QCustomPlot>(analysis, "fitHistogram");
    checkNear(histogram->xAxis->range().lower, -2.); checkNear(histogram->xAxis->range().upper, 2.);
    checkNear(widget<QCustomPlot>(analysis, "fitOverall")->yAxis->range().upper, 4.);
    checkNear(widget<QCustomPlot>(analysis, "fitComponents")->yAxis->range().upper, 4.);
    checkNear(widget<QCustomPlot>(analysis, "fitStations")->yAxis->range().upper, 5.);
  };
  check_ranges();
  widget<QComboBox>(analysis, "fitCurveColors")->setCurrentText("Thermal");
  QCPColorGradient curveGradient(QCPColorGradient::gpThermal);
  check(periods->graph(0)->pen().color() == QColor::fromRgb(curveGradient.color(0., QCPRange(0., 1.))),
        "Curve palette did not change");
  widget<QComboBox>(analysis, "fitColorMap")->setCurrentText("Grayscale");
  widget<QCheckBox>(analysis, "fitReverseColors")->setChecked(true);
  widget<QCheckBox>(analysis, "fitMapRangeAuto")->setChecked(false);
  widget<QDoubleSpinBox>(analysis, "fitMapRangeMin")->setValue(.5);
  widget<QDoubleSpinBox>(analysis, "fitMapRangeMax")->setValue(3.);
  widget<QCheckBox>(analysis, "fitHeatRangeAuto")->setChecked(false);
  widget<QDoubleSpinBox>(analysis, "fitHeatRangeMin")->setValue(.25);
  widget<QDoubleSpinBox>(analysis, "fitHeatRangeMax")->setValue(5.);
  auto check_colors = [&] {
    const auto expectedGradient = QCPColorGradient(QCPColorGradient::gpGrayscale).inverted();
    for(const auto *name: {"fitMapA", "fitMapB", "fitHeatmapA", "fitHeatmapB"}) {
      const bool heatmap = QString(name).contains("Heatmap");
      const auto expectedRange = heatmap ? QCPRange(.25, 5.) : QCPRange(.5, 3.);
      auto *plot = widget<QCustomPlot>(analysis, name);
      auto *scale = dynamic_cast<QCPColorScale *>(plot->plotLayout()->element(1, 1));
      check(scale && scale->dataRange() == expectedRange, "Color limits changed or differ between panels");
      check(scale->gradient() == expectedGradient, "Colormap or reversal was lost");
      if(heatmap) {
        auto *map = dynamic_cast<QCPColorMap *>(plot->plottable(0));
        check(map && map->gradient() == expectedGradient && map->dataRange() == expectedRange,
              "Heatmap did not follow its color scale");
      } else {
        check(plot->graph(0)->scatterStyle().brush().color() == QColor(Qt::white),
              "Station value below the color limit did not use the endpoint color");
      }
    }
  };
  // Use the exactly fitting response in both panels to check endpoint colors.
  widget<QComboBox>(analysis, "fitDetailB")->setCurrentIndex(0);
  check_colors();
  checks->topLevelItem(1)->setCheckState(0, Qt::Unchecked);
  check_ranges(); check_colors();
  checks->topLevelItem(1)->setCheckState(0, Qt::Checked);
  auto *normalization = widget<QComboBox>(analysis, "fitErrorSource");
  normalization->setCurrentIndex(1);
  check_ranges(); check_colors();
  normalization->setCurrentIndex(0);
  checkNear(checks->topLevelItem(1)->data(1, Qt::UserRole).toDouble(), originalRms);
  check(checks->topLevelItem(1)->text(2) == originalCount, "Display controls changed the comparison counts");
  auto *histogram = widget<QCustomPlot>(analysis, "fitHistogram");
  double retained = 0.;
  for(const auto &point: *histogram->graph(1)->data()) retained += point.value;
  checkNear(retained, originalCount.section(" / ", 0, 0).toDouble());
  widget<QPushButton>(analysis, "fitAxesAutoscale")->click();
  checkNear(periods->yAxis->range().lower, 0.);
  check(periods->yAxis->range().upper != 3., "Autoscale failed to clear fixed limits");
  widget<QCheckBox>(analysis, "fitMapRangeAuto")->setChecked(true);
  widget<QCheckBox>(analysis, "fitHeatRangeAuto")->setChecked(true);
  auto *scale = dynamic_cast<QCPColorScale *>(widget<QCustomPlot>(analysis, "fitMapA")->plotLayout()->element(1, 1));
  checkNear(scale->dataRange().lower, 0.);
  check(!widget<QDoubleSpinBox>(analysis, "fitMapRangeMin")->isEnabled(), "Auto color limits remain editable");
}

void workflow(const QString &directory)
{
  const QString observations = directory + "/observed.gofem";
  write(observations,
    "RealZxy 1 Plane_wave S01 .002 .0001\nImagZxy 1 Plane_wave S01 .002 .0001\n"
    "RealZxy 2 Plane_wave S01 .003 .0001\nImagZxy 2 Plane_wave S01 .003 .0001\n"
    "RealZxy 4 Plane_wave S01 .004 .0001\nImagZxy 4 Plane_wave S01 .004 .0001\n"
    "RealZxy 8 Plane_wave S01 .006 .0001\nImagZxy 8 Plane_wave S01 .006 .0001\n"
    "RealZxy 1 Plane_wave S02 .002 .0001\nImagZxy 1 Plane_wave S02 .002 .0001\n");
  auto survey = std::make_shared<MTSurveyData>();
  survey->load_from_gofem(observations.toStdString());
  survey->get_station_data("S01").set_position({{55., 12., 100.}});
  survey->get_station_data("S02").set_position({{55.1, 12.1, 100.}});
  const QString project = directory + "/survey.mtd";
  write_project(project, survey);
  const QString first = directory + "/inversion_predicted_iter0000.txt";
  const QString second = directory + "/inversion_predicted_iter0001.gofem";
  write(first, "1 S01 impedance_xy real .002 .0001\n1 S01 impedance_xy imag .002 .0001\n"
               "4 S01 impedance_xy real .004 .0001\n4 S01 impedance_xy imag .004 .0001\n");
  write(second, "# frequency_hz receiver observable component value error\n"
                "1 S01 apparent_resistivity_xy value 10 1\n"
                "4 S01 apparent_resistivity_xy value 40 1\n"
                "2 S01 phase_xy value 60 2\n"
                "1 S01 phase_yx value -135 2\n4 S01 phase_yx value -120 2\n"
                "1 S01 phase_tensor_xx value .5 .1\n4 S01 phase_tensor_xx value .75 .1\n"
                "1 S01 induction_x real 0 .01\n4 S01 induction_x real .2 .01\n");
  // A single selection may mix formats; they share every subsequent control.
  {
    std::ifstream input(second.toStdString());
    const auto rows = NativeMT::read_observations(input);
    input.close();
    write(second, gofem_text(rows));
  }
  MainWindow window;
  check(!widget<QCheckBox>(window, "stationMapNames")->isChecked(), "New sessions should start with map names hidden");
  file_action(window, "actionLoad_project", {project});
  select_station(window, "S01");
  const auto stationItem = [&] { return widget<QTreeWidget>(window, "stationList")->findItems("S01", Qt::MatchExactly).front(); };
  check(stationItem()->data(0, StationListDelegate::PeriodCount).toUInt() == 4 &&
        stationItem()->data(0, StationListDelegate::Coordinates).toString() == "Lat 55.0000°  Lon 12.0000°",
        "Station list omitted period count or geographic coordinates");
  check(stationItem()->text(0) == "S01" && widget<QLabel>(window, "tfStationName")->text() == "S01", "Station metadata changed identity");
  auto *stationMap = widget<QCustomPlot>(window, "mapPlot");
  const auto firstPosition = stationMap->graph(0)->data()->constBegin()->value;
  auto *mapMode = widget<QComboBox>(window, "mapCoordinateSwitch");
  auto *centerUtm = widget<QCheckBox>(window, "mapCenterUtm");
  auto *originInfo = widget<QLabel>(window, "mapCoordinateInfo");
  const auto table = widget<QTreeWidget>(window, "stationList");
  check(table->headerItem()->text(2) == "Latitude (°)" && table->headerItem()->text(3) == "Longitude (°)", "Geographic table headings incorrect");
  check(!centerUtm->isEnabled(), "Geographic map enabled UTM centering");
  mapMode->setCurrentIndex(1);
  check(centerUtm->isEnabled() && !centerUtm->isChecked(), "UTM centering unavailable");
  const auto absolute = SurveyCoordinates::calculate(survey->geographic_locations(), 33, true, false).transform(survey->geographic_locations());
  const auto coordinateText = [](const std::array<double, 3> &p) { return QString("E %1  N %2 m").arg(p[1], 0, 'f', 1).arg(p[0], 0, 'f', 1); };
  check(stationItem()->data(0, StationListDelegate::Coordinates).toString() == coordinateText(absolute.front()) &&
        stationItem()->toolTip(0).contains("UTM 33N"), "Station list does not follow UTM map coordinates");
  check(table->headerItem()->text(2) == "Easting (m)" && table->headerItem()->text(3) == "Northing (m)", "UTM table headings incorrect");
  checkNear(stationItem()->data(2, Qt::DisplayRole).toDouble(), absolute.front()[1]);
  checkNear(stationItem()->data(3, Qt::DisplayRole).toDouble(), absolute.front()[0]);
  const auto expectedCoordinates = SurveyCoordinates::calculate(survey->geographic_locations(), 33, true, true);
  centerUtm->setChecked(true);
  check(stationItem()->data(0, StationListDelegate::Coordinates).toString() ==
          coordinateText(expectedCoordinates.transform(survey->geographic_locations()).front()), "Station list did not subtract UTM origin");
  check(table->headerItem()->text(2) == "East offset (m)" && table->headerItem()->text(3) == "North offset (m)", "Centered table headings incorrect");
  const auto centered = expectedCoordinates.transform(survey->geographic_locations()).front();
  checkNear(stationItem()->data(2, Qt::DisplayRole).toDouble(), centered[1]);
  checkNear(stationItem()->data(3, Qt::DisplayRole).toDouble(), centered[0]);
  const QString expectedOrigin = QString::number(expectedCoordinates.origin_easting, 'f', 3);
  check(originInfo->text().contains(expectedOrigin) &&
        originInfo->text().contains(QString::number(expectedCoordinates.origin_northing, 'f', 3)),
        "Centered map omitted actual UTM origin");
  check(std::abs(stationMap->graph(0)->data()->constBegin()->value) < 10000., "Map did not subtract origin");
  widget<QAction>(window,"actionUndo")->trigger();
  check(!centerUtm->isChecked() && originInfo->text().contains("Origin E: 0.000 m"), "Shared undo did not restore map origin");
  widget<QAction>(window,"actionRedo")->trigger();
  check(centerUtm->isChecked() && originInfo->text().contains(expectedOrigin), "Shared redo did not restore map origin");
  centerUtm->setChecked(false);
  check(originInfo->text().contains("Origin E: 0.000 m") &&
        std::abs(stationMap->graph(0)->data()->constBegin()->value) > 100000., "Absolute UTM not restored");
  centerUtm->setChecked(true);
  mapMode->setCurrentIndex(0);
  check(stationItem()->data(0, StationListDelegate::Coordinates).toString() == "Lat 55.0000°  Lon 12.0000°",
        "Switching to Lat/Lon left projected station coordinates");
  check(!centerUtm->isEnabled() && centerUtm->isChecked() && originInfo->text().contains(expectedOrigin),
        "Geographic view lost shared survey origin");
  widget<QCheckBox>(window, "stationMapNames")->setChecked(true);
  check(stationMap->itemCount() == 2 && widget<QAction>(window, "actionShow_station_names")->isChecked(),
        "Map name checkbox and menu action are out of sync");
  widget<QAction>(window, "actionShow_station_names")->setChecked(false);
  check(stationMap->itemCount() == 0 && !widget<QCheckBox>(window, "stationMapNames")->isChecked(),
        "Names did not disappear from station map");
  checkNear(stationMap->graph(0)->data()->constBegin()->value, firstPosition);
  widget<QCheckBox>(window, "stationMapNames")->setChecked(true);
  file_action(window, "actionLoad_responses", {first, second});
  auto *list = widget<QListWidget>(window, "responsesList");
  check(list->count() == 2 && list->currentRow() == 1, "Iteration files were not loaded/selected");
  widget<QPushButton>(window, "openPeriodMaps")->click();
  auto *maps = widget<WorkspaceView>(window, "periodMapWindow");
  check(maps->isVisible() && widget<QComboBox>(*maps, "mapDataset")->count() == 3, "Maps button did not open loaded datasets");
  check(widget<QCheckBox>(*maps, "mapStationNames")->isChecked(), "Period map did not inherit main map station names");
  widget<QCheckBox>(*maps, "mapStationNames")->setChecked(false);
  widget<WorkspaceTabs>(window, "workspaceTabs")->setCurrentIndex(0);
  widget<QAction>(window, "actionPeriod_maps")->trigger();
  check(maps->isVisible(), "Data menu did not reopen period maps");
  check(!widget<QCheckBox>(*maps, "mapStationNames")->isChecked(), "Reopening period map reset its display choices");
  widget<WorkspaceTabs>(window, "workspaceTabs")->setCurrentIndex(0);
  auto &rho = *widget<QCustomPlot>(window, "plot11");
  auto &phase = *widget<QCustomPlot>(window, "plot12");
  auto &tipper = *widget<QCustomPlot>(window, "plot21");
  auto &tensor = *widget<QCustomPlot>(window, "plot22");
  const auto beforeReportRange = rho.xAxis->range();
  const auto beforeReportValue = value(rho, 9, 1.);
  export_report(window, directory + "/survey-report.pdf");
  checkNear(rho.xAxis->range().lower, beforeReportRange.lower); checkNear(rho.xAxis->range().upper, beforeReportRange.upper);
  checkNear(value(rho, 9, 1.), beforeReportValue);
  const std::array<SurveyReport::Options::Axis, 4> guiAxes{{
    {false, 1., 1000.}, {false, -10., 100.}, {true, -.4, .4}, {true, -2., 2.}}};
  main_axis_ranges(window, false, guiAxes);
  export_report(window, directory + "/survey-fixed-ranges.pdf", &guiAxes);
  main_axis_ranges(window, true, guiAxes);
  for(auto *plot: {&rho, &phase, &tipper, &tensor})
    for(int i = 8; i < 12; ++i) {
      check(plot->graph(i)->lineStyle() == QCPGraph::lsLine, "Responses must be lines");
      check(plot->graph(i)->scatterStyle().shape() == QCPScatterStyle::ssNone,
            "Responses must not have observation symbols");
      check(plot->graph(i)->selectable() == QCP::stNone, "Responses must not be maskable");
    }
  checkNear(value(rho, 9, 1.), 10.); checkNear(value(rho, 9, .25), 40.);
  check(std::isnan(value(rho, 9, .5)), "Missing response should break the line");
  checkNear(value(phase, 9, .5), 60.); checkNear(value(phase, 10, 1.), 45.);
  check(tipper.graph(8)->data()->isEmpty() && tensor.graph(8)->data()->isEmpty(),
        "TF strips retained scalar response curves");
  check(tipper.graph(9)->data()->isEmpty() && tensor.graph(9)->data()->isEmpty(),
        "Absent response component produced a curve");
  widget<QAction>(window, "actionFit_statistics")->trigger();
  auto *analysis = widget<WorkspaceView>(window, "fitStatisticsWindow");
  auto *checks = widget<QTreeWidget>(*analysis, "fitResponses");
  auto *fitPeriods = widget<QCustomPlot>(*analysis, "fitPeriods");
  check(checks->topLevelItemCount() == 2 && fitPeriods->graphCount() == 2, "Missing response comparisons");
  checkNear(checks->topLevelItem(0)->text(1).toDouble(), 0.);
  checks->topLevelItem(0)->setCheckState(0, Qt::Unchecked);
  check(fitPeriods->graphCount() == 1, "Unchecked response remained in fit plot");
  checks->topLevelItem(1)->setCheckState(0, Qt::Unchecked);
  check(fitPeriods->graphCount() == 0, "Unchecking all responses left fit curves");
  checks->topLevelItem(0)->setCheckState(0, Qt::Checked);
  checks->topLevelItem(1)->setCheckState(0, Qt::Checked);
  auto *distributions = widget<QCustomPlot>(*analysis, "fitHistogram");
  for(int i = 0; i < distributions->graphCount(); ++i) {
    double count = 0;
    for(const auto &point: *distributions->graph(i)->data()) count += point.value;
    const auto matched = checks->topLevelItem(i)->text(2).section(" / ", 0, 0).toDouble();
    checkNear(count, matched);
  }
  auto *normalization = widget<QComboBox>(*analysis, "fitErrorSource");
  normalization->setCurrentIndex(1);
  check(checks->topLevelItem(0)->text(2) == "4 / 4", "Normalization lost paired scalars");
  normalization->setCurrentIndex(0);
  // A map edit immediately refreshes both the main curves and the open fit window.
  widget<WorkspaceTabs>(window, "workspaceTabs")->setCurrentWidget(maps); QApplication::processEvents();
  auto *mapPlot = widget<QCustomPlot>(*maps, "periodMapPlot");
  widget<QComboBox>(*maps, "mapPeriod")->setCurrentIndex(3); // 1 s (four sorted periods)
  checkNear(widget<QComboBox>(*maps, "mapPeriod")->currentData().toDouble(), 1.);
  widget<QCheckBox>(*maps, "mapSelectStations")->setChecked(true);
  const auto stationPoint = widget<QCPGraph>(*mapPlot, "mapStations")->data()->constBegin();
  const QPointF stationPixel(mapPlot->xAxis->coordToPixel(stationPoint->key), mapPlot->yAxis->coordToPixel(stationPoint->value));
  map_gesture(mapPlot, stationPixel, stationPixel);
  widget<QComboBox>(*maps, "mapMaskGroup")->setCurrentIndex(2);
  const auto responsePointCount = rho.graph(9)->data()->size();
  widget<QPushButton>(*maps, "mapMask")->click();
  widget<WorkspaceTabs>(window, "workspaceTabs")->setCurrentWidget(analysis);
  check(checks->topLevelItem(0)->text(2) == "2 / 4", "Map mask did not refresh statistics");
  check(rho.graph(5)->data()->size() == 1 && phase.graph(5)->data()->size() == 1,
        "Map mask did not refresh observed curves");
  check(rho.graph(9)->data()->size() == responsePointCount, "Map mask modified computed curves");
  widget<QPushButton>(*maps, "mapUnmask")->click();
  check(checks->topLevelItem(0)->text(2) == "4 / 4" && rho.graph(5)->data()->isEmpty(),
        "Map unmask did not restore plots/statistics");
  widget<WorkspaceTabs>(window, "workspaceTabs")->setCurrentWidget(analysis);
  statistics_controls(*analysis);
  const auto pairedCount = checks->topLevelItem(1)->text(2);
  for(int mask: {6, 9, 1, 2, 4, 8, 0, 15}) {
    set_visibility(rho, mask);
    check_visibility(rho, mask);
    for(auto *plot: {&phase, &tensor}) check_visibility(*plot, 15);
    check_visibility(tipper, 15);
  }
  rho.graph(1)->setSelection(QCPDataSelection(QCPDataRange(0, 1)));
  auto *xy = component_box(rho, 1);
  const QPointF position(6, xy->height() / 2);
  QMouseEvent press(QEvent::MouseButtonPress, position, xy->mapToGlobal(position), Qt::LeftButton, Qt::LeftButton, Qt::NoModifier);
  QMouseEvent release(QEvent::MouseButtonRelease, position, xy->mapToGlobal(position), Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
  QApplication::sendEvent(xy, &press);
  QApplication::sendEvent(xy, &release);
  check(!xy->isChecked(), "Clicking a legend checkbox did not hide the component");
  check(rho.graph(1)->selection().isEmpty(), "Hiding a component left maskable selections");
  QKeyEvent spacePress(QEvent::KeyPress, Qt::Key_Space, Qt::NoModifier);
  QKeyEvent spaceRelease(QEvent::KeyRelease, Qt::Key_Space, Qt::NoModifier);
  QApplication::sendEvent(xy, &spacePress);
  QApplication::sendEvent(xy, &spaceRelease);
  check(xy->isChecked() && rho.graph(1)->visible(), "Keyboard cannot restore a hidden component");
  set_visibility(rho, 6);
  set_visibility(phase, 2);
  set_visibility(tensor, 9);
  widget<QAction>(window, "actionShow_error_bars")->setChecked(false);
  check_visibility(rho, 6, false); check_visibility(phase, 2, false); check_visibility(tensor, 9, false);
  widget<QAction>(window, "actionShow_error_bars")->setChecked(true);
  check_visibility(rho, 6); check_visibility(phase, 2); check_visibility(tensor, 9);
  for(int mask: {5, 10, 3, 12, 1, 2, 4, 8, 0, 15}) {
    set_visibility(tipper, mask);
    check_visibility(tipper, mask);
  }
  set_visibility(tipper, 1);
  check(tipper.graph(0)->visible() && !tipper.graph(2)->visible() && tipper.legend->itemCount() == 2 &&
        tipper.graph(0)->name() == "Real", "Tipper vector visibility is not identified");
  check(tipper.findChildren<QCheckBox *>().size() == 2, "Arrow legend should have one checkbox per vector");
  component_box(tipper, 0)->click();
  check(tipper.itemCount() == 0 && tipper.legend->itemCount() == 2, "Hidden arrows should leave usable legend controls");
  component_box(tipper, 0)->click();
  check(tipper.graph(0)->visible() && tipper.graph(0)->name() == "Real", "Restoring arrows lost the selected vector");
  check_visibility(tipper, 1);
  set_visibility(tipper, 5);
  check_visibility(tipper, 5);
  // Refresh the statistics to ensure component visibility never changes masks.
  normalization->setCurrentIndex(1);
  normalization->setCurrentIndex(0);
  check(checks->topLevelItem(1)->text(2) == pairedCount, "Component visibility changed fit coverage");
  const auto pdf = directory + "/fit.pdf";
  file_action(*analysis, "fitSavePdf", {pdf});
  check(QFileInfo(pdf).size() > 1000, "Fit PDF was not written");
  // Checkbox choices survive refresh and statistics react to station masks.
  checks->topLevelItem(1)->setCheckState(0, Qt::Unchecked);
  auto *observedStations = widget<QTreeWidget>(window, "stationList");
  observedStations->currentItem()->setCheckState(0, Qt::Unchecked);
  check(checks->topLevelItem(0)->text(2) == "0 / 4" &&
        checks->topLevelItem(1)->checkState(0) == Qt::Unchecked, "Fit refresh ignored station mask or checkbox state");
  observedStations->currentItem()->setCheckState(0, Qt::Checked);
  check(checks->topLevelItem(0)->text(2) == "4 / 4", "Fit refresh did not restore active station");
  widget<QAction>(window, "actionPhase_wrap")->setChecked(false);
  checkNear(value(phase, 10, 1.), -135.);
  list->setCurrentRow(0);
  checkNear(value(rho, 9, 1.), 1.0132118364233778);
  check(tipper.graph(8)->data()->isEmpty(), "Previous iteration's tipper was left on the plot");
  select_station(window, "S02");
  for(auto *plot: {&rho, &phase, &tipper, &tensor})
    for(int i = 8; i < 12; ++i)
      check(plot->graph(i)->data()->isEmpty(), "Unmatched station retained computed curves");
  select_station(window, "S01");
  check_visibility(rho, 6);
  check_visibility(tipper, 5);
  write(first, "1 S01 apparent_resistivity_xy value 99 1\n4 S01 apparent_resistivity_xy value 100 1\n");
  file_action(window, "actionLoad_responses", {first});
  check(list->count() == 2, "Reloading an iteration duplicated its list item");
  checkNear(value(rho, 9, 1.), 99.);

  // The response table is stored in the project, independently of source files.
  widget<QAction>(window, "actionLink_tensor_masks")->setChecked(false);
  widget<QAction>(window, "actionSave_project")->trigger();
  write(first, "invalid source file\n");
  MainWindow restored;
  file_action(restored, "actionLoad_project", {project});
  check(!widget<QAction>(restored, "actionLink_tensor_masks")->isChecked(), "Project lost independent masking option");
  check(widget<QCheckBox>(restored, "mapCenterUtm")->isChecked() &&
        widget<QLabel>(restored, "mapCoordinateInfo")->text().contains(expectedOrigin),
        "Project reload lost centered origin");
  check(widget<QCheckBox>(restored, "stationMapNames")->isChecked() &&
        widget<QCustomPlot>(restored, "mapPlot")->itemCount() == 2, "Project lost station-name visibility");
  auto *restoredList = widget<QListWidget>(restored, "responsesList");
  check(restoredList->count() == 2, "Project reload did not restore response list");
  restoredList->setCurrentRow(0);
  select_station(restored, "S01");
  check_visibility(*widget<QCustomPlot>(restored, "plot11"), 6);
  check_visibility(*widget<QCustomPlot>(restored, "plot12"), 2);
  check_visibility(*widget<QCustomPlot>(restored, "plot21"), 5);
  check_visibility(*widget<QCustomPlot>(restored, "plot22"), 9);
  checkNear(value(*widget<QCustomPlot>(restored, "plot11"), 9, 1.), 99.);
  widget<QAction>(restored, "actionFit_statistics")->trigger();
  auto *restoredAnalysis = widget<WorkspaceView>(restored, "fitStatisticsWindow");
  auto *restoredChecks = widget<QTreeWidget>(*restoredAnalysis, "fitResponses");
  check(restoredChecks->topLevelItem(0)->text(2) == "2 / 2", "Project lost native scalar response metadata");
  // Existing GoFEM import remains available and selects the loaded response.
  file_action(restored, "actionLoad_responses", {observations});
  check(restoredList->count() == 3, "GoFEM response import regressed");
  checkNear(value(*widget<QCustomPlot>(restored, "plot11"), 9, 1.), 1.0132118364233778);
  auto checkGoFEM = [&] {
    widget<QAction>(restored, "actionFit_statistics")->trigger();
    restoredAnalysis = widget<WorkspaceView>(restored, "fitStatisticsWindow");
    auto *tree = widget<QTreeWidget>(*restoredAnalysis, "fitResponses");
    QTreeWidgetItem *gofem = nullptr;
    for(int i = 0; i < tree->topLevelItemCount(); ++i)
      if(tree->topLevelItem(i)->data(0, Qt::UserRole).toString() == observations) gofem = tree->topLevelItem(i);
    check(gofem && gofem->text(2) == "10 / 10", "GoFEM statistics did not use the original scalar rows");
    checkNear(gofem->data(1, Qt::UserRole).toDouble(), 0.);
    for(int i = 8; i < 12; ++i)
      check(widget<QCustomPlot>(restored, "plot21")->graph(i)->data()->isEmpty(),
            "GoFEM file without tippers displayed zero response lines");
    const int before = widget<QCustomPlot>(*restoredAnalysis, "fitPeriods")->graphCount();
    gofem->setCheckState(0, Qt::Unchecked);
    check(widget<QCustomPlot>(*restoredAnalysis, "fitPeriods")->graphCount() == before - 1,
          "GoFEM statistics visibility control failed");
    gofem->setCheckState(0, Qt::Checked);
  };
  checkGoFEM();
  widget<QAction>(restored, "actionSave_project")->trigger();
  write(observations, "source no longer available\n");
  file_action(restored, "actionLoad_project", {project});
  select_station(restored, "S01");
  restoredList->setCurrentRow(2);
  checkGoFEM();

  // Projects saved with the shared toolbar controls retain their visibility.
  const auto legacyProject = directory + "/toolbar-v5.mtd";
  write_project(legacyProject, survey, 5);
  file_action(restored, "actionLoad_project", {legacyProject});
  check(widget<QAction>(restored, "actionLink_tensor_masks")->isChecked(), "Older projects should default to linked masking");
  select_station(restored, "S01");
  for(const auto *name: {"plot11", "plot12", "plot22"})
    check_visibility(*widget<QCustomPlot>(restored, name), 6);
  check_visibility(*widget<QCustomPlot>(restored, "plot21"), 5);
  const auto version6Project = directory + "/independent-legends-v6.mtd";
  auto *projectedTipper = widget<QCustomPlot>(restored, "plot21");
  check(projectedTipper->graph(0)->name() == "Real Tzx" && projectedTipper->graph(2)->name() == "Imaginary Tzx",
        "Legacy component choices lost their arrow projection");
  file_action(restored, "actionLoad_responses", {second});
  bool projectedResponse = false;
  for(int i = 0; i < projectedTipper->itemCount(); ++i)
    if(auto *arrow = dynamic_cast<QCPItemLine *>(projectedTipper->item(i)))
      if(arrow->pen().style() == Qt::DashLine && std::abs(arrow->end->coords().x() - 18.) < 1e-10) {
        checkNear(arrow->end->coords().y(), 0.); projectedResponse = true;
      }
  check(projectedResponse, "Legacy projected response arrows are missing");
  write_project(version6Project, survey, 6);
  widget<QAction>(restored, "actionLink_tensor_masks")->setChecked(false);
  file_action(restored, "actionLoad_project", {version6Project}); select_station(restored, "S01");
  check(widget<QAction>(restored, "actionLink_tensor_masks")->isChecked(), "Version 6 projects should default to linked masks");
  check_visibility(*widget<QCustomPlot>(restored, "plot11"), 6); check_visibility(*widget<QCustomPlot>(restored, "plot12"), 9);
  check_visibility(*widget<QCustomPlot>(restored, "plot21"), 5); check_visibility(*widget<QCustomPlot>(restored, "plot22"), 10);
  const auto version8Project = directory + "/tf-view-v8.mtd";
  write_project(version8Project, survey, 8);
  file_action(restored, "actionLoad_project", {version8Project}); select_station(restored, "S01");
  auto *oldRho = widget<QCustomPlot>(restored, "plot11");
  check(oldRho->yAxis->range() == QCPRange(2, 2000) && oldRho->graph(0)->valueAxis()->range() == QCPRange(2, 2000),
        "Version 8 fixed ranges were not migrated to both columns");
  check(widget<QAction>(restored, "actionShow_rho_plus")->isChecked() &&
        widget<QDoubleSpinBox>(restored, "viewMarkerSize")->value() == 5. &&
        widget<QComboBox>(restored, "viewColorMap")->currentText() == "Viridis", "Version 8 plot options were not preserved");
}

} // namespace

void runTest(const QString &directory)
{
  workflow(directory);
}
