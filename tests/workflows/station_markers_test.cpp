#include "UiFixtures.h"
#include "app/ProjectFile.h"
#include "core/PeriodResampling.h"
#include "ui/SurveyReport.h"
#include "ui/dialogs/EDIImportDialog.h"
#include "ui/maps/StationMarkers.h"
#include "ui/workspace/WorkspaceTabs.h"
#include <QColorDialog>
#include <QFile>
#include <QSpinBox>
#include <boost/archive/binary_oarchive.hpp>

namespace {
using namespace UiFixtures;
using Shape = StationMarker::Shape;
const StationMarker north{Shape::Triangle, 0x8045a2, 11, "North ridge"};
const StationMarker south{Shape::Diamond, 0x009e73, 9, "South ridge"};

void capture(QWidget &view, const QString &name)
{
  const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
  if(artifacts.isEmpty()) return;
  QApplication::processEvents();
  view.grab().save(artifacts + "/" + name + ".png");
}

std::string measurements(const MTSurveyData &survey)
{
  std::ostringstream bytes;
  { boost::archive::binary_oarchive archive(bytes); archive << survey; }
  return bytes.str();
}

void choose(QWidget &dialog, const StationMarker &marker)
{
  auto *preset = widget<QComboBox>(dialog, "stationMarkerPreset");
  if(!marker.custom()) { preset->setCurrentIndex(0); return; }
  preset->setCurrentIndex(1);
  auto *shape = widget<QComboBox>(dialog, "stationMarkerShape");
  shape->setCurrentIndex(shape->findData(int(marker.shape)));
  auto *color = widget<QComboBox>(dialog, "stationMarkerColor");
  color->setCurrentIndex(color->findData(int(marker.rgb)));
  widget<QSpinBox>(dialog, "stationMarkerSize")->setValue(marker.size);
  widget<QLineEdit>(dialog, "stationMarkerLabel")->setText(QString::fromStdString(marker.label));
}

void imports(const QString &dir)
{
  const auto old = dir + "/A.edi", b = dir + "/B.edi", c = dir + "/C.edi";
  for(const auto &file : {old, b, c}) write_edi(file, {1., 2., 4.});
  MTSurveyData survey("Field");
  survey.load_from_edi({old.toStdString()});
  survey.get_station_data("A").set_marker(north);
  const auto duplicates = survey.load_from_edi({old.toStdString(), b.toStdString(), c.toStdString()});
  check(duplicates.size() == 1, "Missing duplicate fixture");
  for(int mode : {0, 1, 2}) {
    auto staged = survey;
    const auto before = measurements(staged);
    for(bool accept : {false, true}) {
      QTimer::singleShot(0, [&] {
        auto *dialog = qobject_cast<QDialog *>(QApplication::activeModalWidget());
        auto *preset = widget<QComboBox>(*dialog, "stationMarkerPreset");
        check(preset->currentIndex() == 0 && preset->count() == 3 && preset->itemText(2) == "North ridge",
              "Import did not offer the default and existing marker");
        widget<QComboBox>(*dialog, "ediPeriodMode")->setCurrentIndex(mode);
        choose(*dialog, south);
        if(mode == 0 && accept) capture(*dialog, "import-markers");
        if(accept) dialog->accept(); else dialog->reject();
      });
      check(reviewEDIImport(nullptr, staged, {"B", "C"}, duplicates) == accept, "Unexpected import outcome");
      check(staged.get_station_data("A").marker() == north, "Duplicate or existing station restyled");
      for(const auto *name : {"B", "C"})
        check(staged.get_station_data(name).marker() == (accept ? south : StationMarker{}),
              "Incoming marker was lost or applied before acceptance");
      if(!accept || mode != 2) check(measurements(staged) == before, "Styling changed observations");
      else check(staged.resampling_source()->get_station_data("B").marker() == south,
                 "Open source would lose the marker assigned at import");
    }
  }
  // Exercise an actual additional EDI import and its single undo transaction.
  auto base = std::make_shared<MTSurveyData>(survey);
  base->remove_station("B"); base->remove_station("C");
  const auto project = dir + "/add.mtd";
  ProjectFile::save(project, base, {}, {}, {{"schema", 1}});
  MainWindow window;
  window.openProject(project);
  QTimer handle;
  QObject::connect(&handle, &QTimer::timeout, [&] {
    auto *dialog = qobject_cast<QDialog *>(QApplication::activeModalWidget());
    if(!dialog || dialog->objectName() != "ediImportDialog") return;
    handle.stop();
    widget<QComboBox>(*dialog, "stationMarkerPreset")->setCurrentIndex(2);
    dialog->accept();
  });
  handle.start(10);
  file_action(window, "actionLoad_EDI", {old, b, c});
  auto *list = widget<QTreeWidget>(window, "stationList");
  check(list->topLevelItemCount() == 3 && list->topLevelItem(2)->toolTip(0).contains("North ridge"),
        "Reusing an existing marker failed");
  widget<QAction>(window, "actionUndo")->trigger();
  check(list->topLevelItemCount() == 1 && list->topLevelItem(0)->toolTip(0).contains("North ridge"),
        "Undo of styled import lost the original survey");
  widget<QAction>(window, "actionRedo")->trigger();
  check(list->topLevelItemCount() == 3 && list->topLevelItem(1)->toolTip(0).contains("North ridge"),
        "Redo lost the imported marker");
}

void edit(MainWindow &window, std::function<void(QDialog &)> operation, bool accept = true)
{
  QTimer::singleShot(0, [&] {
    auto *dialog = qobject_cast<QDialog *>(QApplication::activeModalWidget());
    check(dialog && dialog->objectName() == "stationMarkerDialog", "No station marker editor");
    operation(*dialog);
    if(accept) dialog->accept(); else dialog->reject();
  });
  widget<QAction>(window, "actionStation_markers")->trigger();
}

void selection(const QString &dir)
{
  auto survey = std::make_shared<MTSurveyData>("Survey");
  for(const auto *name : {"A", "B", "C", "D", "E"}) {
    const auto file = dir + "/" + name + ".edi";
    write_edi(file, {1., 2., 4.});
    survey->load_from_edi({file.toStdString()});
  }
  survey->get_station_data("A").set_position({55.07, 9.40, 100.});
  survey->get_station_data("B").set_position({55.12, 9.00, 101.});
  survey->get_station_data("C").set_position({55.02, 9.22, 102.});
  survey->get_station_data("D").set_position({54.93, 9.00, 103.});
  survey->get_station_data("E").set_position({NAN, NAN, 104.});
  survey->set_active_flag("C", false);
  const auto project = dir + "/markers.mtd";
  write_project(project, survey, 8);
  const auto before = measurements(*ProjectFile::load(project).survey);
  MainWindow window;
  auto *action = widget<QAction>(window, "actionStation_markers");
  check(!action->isEnabled(), "Marker edit enabled without stations");
  window.openProject(project);
  window.showNormal(); window.resize(1500, 950); QApplication::processEvents();
  auto *list = widget<QTreeWidget>(window, "stationList");
  auto *map = widget<QCustomPlot>(window, "mapPlot");
  auto *undo = widget<QAction>(window, "actionUndo");
  auto *redo = widget<QAction>(window, "actionRedo");
  auto item = [&](const char *name) { return list->findItems(name, Qt::MatchExactly).front(); };
  list->sortItems(3, Qt::DescendingOrder);
  list->clearSelection();
  check(!action->isEnabled() && map->graphCount() == 2 && item("A")->icon(0).isNull(),
        "Legacy project changed default appearance or used the unselected current row");
  list->setCurrentItem(item("A"), 0, QItemSelectionModel::ClearAndSelect | QItemSelectionModel::Rows);
  item("C")->setSelected(true); item("E")->setSelected(true);
  map->xAxis->setRange(8.90, 9.52); map->yAxis->setRange(54.86, 55.2); map->replot();
  const auto x = map->xAxis->range(), y = map->yAxis->range();
  const auto apply = [](QDialog &dialog) { choose(dialog, north); };
  edit(window, apply, false);
  check(!undo->isEnabled() && item("A")->icon(0).isNull(), "Cancelled marker edit was committed");
  edit(window, [&](QDialog &dialog) { apply(dialog); capture(dialog, "marker-editor"); });
  check(list->selectedItems().size() == 3 && item("C")->checkState(0) == Qt::Unchecked &&
        !item("E")->icon(0).isNull() && item("E")->toolTip(0).contains("North ridge") &&
        !item("B")->toolTip(0).contains("North ridge"), "Style changed activity, selection or wrong rows");
  check(map->graph(0)->dataCount() == 4 && map->graph(1)->dataCount() == 2 &&
        map->graph(1)->scatterStyle().shape() == QCPScatterStyle::ssCircle && map->legend->itemCount() == 3,
        "Expected four valid positions, two selection rings and a grouped legend");
  auto groups = map->findChildren<QCPGraph *>("stationMarkerGroup");
  check(groups.size() == 2 && groups.back()->name() == "North ridge" && groups.back()->dataCount() == 2 &&
        groups.back()->scatterStyle().shape() == QCPScatterStyle::ssTriangle &&
        groups.back()->scatterStyle().brush().color() == QColor::fromRgb(north.rgb), "Map did not render the chosen shape and color");
  capture(*widget<QWidget>(window, "stationsPanel"), "station-list");
  capture(*map, "markers-map");
  edit(window, [](QDialog &) {});
  undo->trigger();
  check(!undo->isEnabled() && map->graphCount() == 2 && map->legend->itemCount() == 2 &&
        list->selectedItems().size() == 3 && item("A")->icon(0).isNull(), "No-op edit added history or undo failed");
  redo->trigger();
  check(map->xAxis->range() == x && map->yAxis->range() == y, "Marker edit reset the map viewport");
  const auto click = [&](const char *name) {
    const auto &p = survey->get_station_data(name).position();
    QPointF pixel(map->xAxis->coordToPixel(p[1]), map->yAxis->coordToPixel(p[0]));
    map_gesture(map, pixel, pixel);
    check(list->currentItem() == item(name), std::string("Picked the wrong station on the map: ") + name);
  };
  click("D"); click("C"); click("A");
  list->setCurrentItem(item("B")); click("A");
  widget<QAction>(window, "actionSelect_same_marker")->trigger();
  check(list->selectedItems().size() == 3 && item("A")->isSelected() && item("C")->isSelected() && item("E")->isSelected(),
        "Select same marker missed a disabled or unlocated station");
  item("B")->setSelected(true);
  edit(window, [](QDialog &dialog) {
    check(widget<QComboBox>(dialog, "stationMarkerPreset")->currentIndex() < 0, "Mixed edit silently picked one group");
  });
  list->setCurrentItem(item("B"), 0, QItemSelectionModel::ClearAndSelect | QItemSelectionModel::Rows);
  item("D")->setSelected(true);
  edit(window, [](QDialog &dialog) { choose(dialog, south); });
  check(map->legend->itemCount() == 3, "All-custom map retained a phantom default group");
  widget<QAction>(window, "actionSave_project")->trigger();
  auto saved = ProjectFile::load(project);
  check(measurements(*saved.survey) == before, "Visual edit changed numerical survey data");
  for(const auto *name : {"A", "B", "C", "D", "E"})
    check(saved.survey->get_station_data(name).marker() == ((name[0] == 'B' || name[0] == 'D') ? south : north),
          "Project lost or reassigned station markers");
  auto resampled = PeriodResampling::resample(*saved.survey, {.25, .5, 1.}, {2., true});
  resampled->rename_station("A", "Renamed");
  resampled->get_station_data("B").set_marker({});
  ProjectFile::save(dir + "/grid.mtd", resampled, {}, {}, {{"schema", 1}});
  auto reloaded = ProjectFile::load(dir + "/grid.mtd");
  check(reloaded.survey->get_station_data("Renamed").marker() == north &&
        !reloaded.survey->get_station_data("B").marker().custom() &&
        reloaded.survey->resampling_source()->get_station_data("B").marker() == south &&
        !reloaded.workspace.contains("stationMarkers"), "Source and current survey markers were conflated");
  MainWindow restored; restored.openProject(project);
  check(widget<QCustomPlot>(restored, "mapPlot")->legend->itemCount() == 3, "Reopen lost the marker legend");
  widget<QAction>(restored, "actionPeriod_maps")->trigger();
  auto *period = widget<QCustomPlot>(restored, "periodMapPlot");
  check(period->findChildren<QCPGraph *>("stationMarkerGroup").size() == 2, "Period maps lost marker groups");
  auto *tabs = widget<WorkspaceTabs>(restored, "workspaceTabs");
  widget<QComboBox>(*tabs->currentWidget(), "mapColorBy")->setCurrentIndex(7);
  auto *value = widget<QCPItemTracer>(*period, "impedanceMarker_A");
  check(value->brush().color() != QColor::fromRgb(north.rgb), "Station color replaced phase value");
  period->toPixmap(800, 600);
  widget<QAction>(restored, "actionFit_statistics")->trigger();
  auto *fit = widget<QCustomPlot>(restored, "fitMapA");
  bool found = false;
  for(int i = 0; i < fit->graphCount(); ++i) if(fit->graph(i)->name() == "A") {
    const auto symbol = fit->graph(i)->scatterStyle();
    found = symbol.shape() == QCPScatterStyle::ssTriangle && symbol.pen().color() == QColor::fromRgb(north.rgb)
         && symbol.brush().color() == QColor("#bbbbbb");
  }
  check(found, "RMS map lost marker outline or no-data fill");
  SurveyReport::Options report;
  report.phaseTensorMaps = true; report.mapPeriods = {1.};
  const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
  const auto path = (artifacts.isEmpty() ? dir : artifacts) + "/markers.pdf";
  check(SurveyReport::write_pdf(path, *saved.survey, nullptr, report), "Failed to write styled survey report");
  QFile file(project);
  check(file.open(QIODevice::ReadOnly), "Cannot read project fixture");
  auto bytes = file.readAll();
  file.close(); // Release the original before testing atomic replacement on Windows.
  check(bytes.contains("\"shape\":4"), "Custom markers missing from workspace");
  bytes.replace("\"shape\":4", "\"shape\":9");
  QFile future(dir + "/future.mtd");
  check(future.open(QIODevice::WriteOnly) && future.write(bytes) == bytes.size(), "Cannot write project fixture");
  future.close();
  auto fallback = ProjectFile::load(future.fileName());
  check(fallback.survey->get_station_data("A").marker() == north && !fallback.survey->get_station_data("B").marker().custom(),
        "Unrecognized future shape affected valid markers");
  widget<QAction>(window, "actionDelete_stations")->trigger();
  undo->trigger();
  check(item("D")->toolTip(0).contains("South ridge"), "Undo delete lost the station marker");
  list->selectAll();
  edit(window, [](QDialog &dialog) { choose(dialog, {}); });
  check(map->graphCount() == 2 && item("A")->icon(0).isNull(), "Restoring default did not clear custom markers");
  undo->trigger();
  check(item("A")->toolTip(0).contains("North ridge") && item("B")->toolTip(0).contains("South ridge"),
        "Undo of a mixed selection lost individual styles");
  edit(window, [](QDialog &dialog) {
    auto *shape = widget<QComboBox>(dialog, "stationMarkerShape");
    auto *color = widget<QComboBox>(dialog, "stationMarkerColor");
    for(int i = 0; i < shape->count(); ++i) {
      shape->setCurrentIndex(i);
      check(!shape->itemIcon(i).isNull(), "Missing marker icon");
    }
    shape->setCurrentIndex(shape->findData(int(Shape::Star)));
    widget<QSpinBox>(dialog, "stationMarkerSize")->setValue(16);
    for(bool accept : {true, false}) {
      QTimer::singleShot(0, [&] {
        auto *picker = qobject_cast<QColorDialog *>(QApplication::activeModalWidget());
        check(picker, "No custom color chooser");
        picker->setCurrentColor(accept ? QColor("#137bad") : QColor("#ffee11"));
        if(accept) picker->accept(); else picker->reject();
      });
      color->setCurrentIndex(color->count() - 1);
      color->activated(color->currentIndex());
      check(color->currentData().toInt() == 0x137bad, "Custom color or cancellation lost");
    }
    widget<QLineEdit>(dialog, "stationMarkerLabel")->setText(QString::fromUtf8("  Côte nord   Δ  "));
  });
  check(map->legend->iconSize().height() > map->graph(1)->scatterStyle().size(), "Legend cuts off large selection rings");
  widget<QAction>(window, "actionSave_project")->trigger();
  const auto custom = ProjectFile::load(project).survey->get_station_data("C").marker();
  check(custom == StationMarker{Shape::Star, 0x137bad, 16, "Côte nord Δ"}, "Custom color or Unicode label lost");
}
}

void runTest(const QString &directory)
{
  imports(directory);
  selection(directory);
}
