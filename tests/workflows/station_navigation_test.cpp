#include "UiFixtures.h"
#include "app/StationNavigator.h"
#include "ui/workspace/WorkspaceTabs.h"
#include <QListWidget>

namespace {
using namespace UiFixtures;

void station_name_width(const QString &directory)
{
  const auto file = directory + "/station-name.gofem";
  const QString station = "MT_section_024_prepared";
  write(file, "RealZxy 1 Plane_wave " + station.toStdString() + " .001 .0001\n");
  MTSurveyData survey;
  survey.load_from_gofem(file.toStdString());
  QTreeWidget list;
  StationNavigator nav(&list);
  nav.rebuild(survey, false);
  list.resize(900, 200);
  list.show();
  QApplication::processEvents();
  check(list.columnWidth(0) > list.fontMetrics().horizontalAdvance(station) &&
        list.columnViewportPosition(3) + list.columnWidth(3) <= list.viewport()->width(),
        "Long station names were truncated despite spare table space");
  list.setColumnWidth(0, 130);
  list.resize(760, 200);
  nav.rebuild(survey, true);
  QApplication::processEvents();
  check(list.columnWidth(0) == 130, "Automatic sizing overrode a manual station column width");
}

void station_selection_edits(const QString &directory)
{
  auto survey = std::make_shared<MTSurveyData>();
  const auto data = directory + "/delete-stations.gofem", project = directory + "/delete-stations.mtd";
  std::string rows;
  for(const auto *name : {"A", "B", "C"})
    rows += std::string("RealZxy 1 Plane_wave ") + name + " .002 .0001\nImagZxy 1 Plane_wave " + name + " .003 .0001\n";
  write(data, rows); survey->load_from_gofem(data.toStdString());
  for(const auto &name : survey->get_stations_names()) survey->get_station_data(name).set_position({{55., 9., 100.}});
  write_project(project, survey);
  MainWindow window;
  file_action(window, "actionLoad_project", {project});
  auto *list = widget<QTreeWidget>(window, "stationList");
  window.showNormal();
  window.resize(1400, 900);
  QApplication::processEvents();
  check(list->columnViewportPosition(3) + list->columnWidth(3) <= list->viewport()->width(),
        "The default station panel clips the last coordinate column");
  auto *remove = widget<QAction>(window, "actionDelete_stations");
  auto *undo = widget<QAction>(window, "actionUndo");
  auto *redo = widget<QAction>(window, "actionRedo");
  auto *map = widget<QCustomPlot>(window, "mapPlot");
  list->setCurrentItem(list->topLevelItem(1)); list->clearSelection();
  remove->trigger();
  check(list->topLevelItemCount() == 3 && !undo->isEnabled(), "Empty selection deleted the current station");
  list->topLevelItem(0)->setSelected(true); list->topLevelItem(2)->setSelected(true);
  remove->trigger();
  check(list->topLevelItemCount() == 1 && list->topLevelItem(0)->text(0) == "B" && map->graph(0)->dataCount() == 1,
        "Delete did not remove exactly the selected stations and update the map");
  undo->trigger();
  check(list->topLevelItemCount() == 3 && map->graph(0)->dataCount() == 3 && !undo->isEnabled(),
        "Batch deletion was not restored in one undo step");
  redo->trigger();
  check(list->topLevelItemCount() == 1 && list->topLevelItem(0)->text(0) == "B", "Redo did not repeat batch deletion");
  list->selectAll(); remove->trigger();
  check(list->topLevelItemCount() == 0 && map->graph(0)->dataCount() == 0 &&
        !widget<QAction>(window, "actionExport_native_MT")->isEnabled(), "Deleting the last station left stale survey state");
  remove->trigger(); undo->trigger();
  check(list->topLevelItemCount() == 1 && list->topLevelItem(0)->text(0) == "B", "Empty deletion added an undo step");
  undo->trigger(); list->selectAll(); remove->trigger();
  check(list->topLevelItemCount() == 0, "Delete all left stations behind");
  undo->trigger(); check(list->topLevelItemCount() == 3, "Undo did not restore all deleted stations");
  list->clearSelection();
  auto *groupMask = widget<QAction>(window, "actionGroup_masking");
  check(!groupMask->isEnabled(), "Group masking enabled without selected stations");
  list->topLevelItem(0)->setSelected(true); list->topLevelItem(2)->setSelected(true);
  QTimer::singleShot(0, [&] {
    auto *dialog = qobject_cast<QDialog *>(QApplication::activeModalWidget());
    check(dialog && dialog->objectName() == "groupMaskDialog", "Group masking action did not open dialog");
    check(widget<QCheckBox>(*dialog, "groupMaskLink")->isChecked(), "Group dialog ignored the main linkage setting");
    widget<QCheckBox>(*dialog, "groupMaskLink")->setChecked(false);
    widget<QCheckBox>(*dialog, "groupMaskZxy")->setChecked(true);
    check(widget<QTableWidget>(*dialog, "groupMaskPreview")->rowCount() == 2, "Group dialog ignored selected station scope");
    const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
    if(!artifacts.isEmpty()) { QApplication::processEvents(); dialog->grab().save(artifacts + "/group-mask.png"); }
    widget<QPushButton>(*dialog, "groupMaskApply")->click();
  });
  groupMask->trigger();
  check(list->selectedItems().size() == 2 && widget<QAction>(window, "actionLink_tensor_masks")->isChecked(),
        "Group masking changed selection or global linkage");
  const auto masked = [&](MainWindow &view, const QString &name) {
    select_station(view, name); return widget<QCustomPlot>(view, "plot11")->graph(5)->dataCount();
  };
  check(masked(window, "A") == 1 && masked(window, "C") == 1 && masked(window, "B") == 0, "Group edit did not refresh the correct station plots");
  undo->trigger();
  check(!undo->isEnabled() && masked(window, "A") == 0 && masked(window, "C") == 0, "Group masking was not one Undo step");
  redo->trigger();
  check(masked(window, "A") == 1 && masked(window, "C") == 1, "Group mask redo failed");
  widget<QAction>(window, "actionSave_project")->trigger();
  MainWindow restored; file_action(restored, "actionLoad_project", {project});
  check(masked(restored, "A") == 1 && masked(restored, "C") == 1 && masked(restored, "B") == 0, "Project lost group masking");
}

void analysis_navigation(MainWindow &window)
{
  auto *tabs = widget<WorkspaceTabs>(window, "workspaceTabs");
  auto *list = widget<QTreeWidget>(window, "stationList");
  const auto open = [&](const char *action) {
    widget<QAction>(window, action)->trigger();
    return tabs->currentWidget();
  };
  select_station(window, "C");
  list->findItems("A", Qt::MatchExactly).front()->setSelected(true);
  auto *validity = open("actionImpedance_validity");
  check(widget<QLabel>(*validity, "validityStation")->text() == "C" && list->selectedItems().size() == 2,
        "Rho+ did not use the current station in a sorted multiple selection");
  auto *copy = open("actionDuplicate_view");
  check(copy != validity && list->selectedItems().size() == 2, "Duplicating Rho+ changed the main selection");
  widget<QAction>(window, "actionAuto_mask_previous")->trigger();
  check(widget<QLabel>(*copy, "validityStation")->text() == "B", "Rho+ ignored sorted keyboard navigation");
  tabs->setCurrentWidget(validity);
  check(widget<QLabel>(*validity, "validityStation")->text() == "B", "Duplicate tabs disagreed on the current station");

  auto *polarity = open("actionPolarity_review");
  auto *stations = widget<QTableWidget>(*polarity, "polarityStations");
  auto *reverse = widget<QCheckBox>(*polarity, "polarityEx");
  auto *apply = widget<QPushButton>(*polarity, "polarityApply");
  check(stations->currentItem() && stations->currentItem()->text() == "B", "Polarity opened on a different station");
  reverse->setChecked(true);
  check(apply->isEnabled(), "Polarity preview did not start");
  select_station(window, "C");
  check(stations->currentItem()->text() == "C" && !reverse->isChecked() && !apply->isEnabled(),
        "Polarity carried a reversal to a different station");
  list->setCurrentItem(nullptr);
  widget<QDoubleSpinBox>(*polarity, "polarityRadius")->setValue(120.);
  check(stations->currentRow() == -1 && !reverse->isEnabled(), "Polarity reselected a station after clearing the main list");
  stations->setCurrentCell(stations->findItems("A", Qt::MatchExactly).front()->row(), 2);
  check(list->currentItem()->text(0) == "A", "A polarity result row did not navigate the main station table");

  auto *layout = open("actionPeriod_layout");
  widget<QComboBox>(*layout, "layoutGridMode")->setCurrentIndex(1);
  auto *reference = widget<QLabel>(*layout, "layoutReference");
  check(reference->text() == "A", "Resampling ignored the current reference");
  widget<QPushButton>(*layout, "layoutPreview")->click();
  auto *report = widget<QPushButton>(*layout, "layoutExportReport");
  check(report->isEnabled(), "Reference grid preview missing");
  select_station(window, "B");
  check(reference->text() == "B" && !report->isEnabled(), "Resampling retained the old reference grid");

  auto *average = open("actionSurvey_averages");
  auto *included = widget<QListWidget>(*average, "averageStations");
  included->item(2)->setCheckState(Qt::Unchecked);
  select_station(window, "C");
  check(included->currentRow() == 2 && included->item(2)->checkState() == Qt::Unchecked,
        "Station navigation modified averaging membership");
  tabs->setCurrentWidget(layout);
  check(reference->text() == "C", "Returning to resampling did not pick up a new reference");
  tabs->setCurrentWidget(validity);
  check(widget<QLabel>(*validity, "validityStation")->text() == "C", "Rho+ did not follow navigation in another tab");
  tabs->clearViews();
}

void station_table(const QString &directory)
{
  const auto source = directory + "/station-table.gofem", project = directory + "/station-table.mtd";
  std::string rows;
  const std::array<unsigned, 3> counts{{12, 2, 6}};
  const std::array<double, 3> latitudes{{55., 9., 35.}};
  for(unsigned i = 0; i < counts.size(); ++i)
    for(unsigned f = 1; f <= counts[i]; ++f)
      rows += "RealZxy " + std::to_string(f) + " Plane_wave " + char('A' + i) + " .002 .0001\n";
  write(source, rows);
  auto survey = std::make_shared<MTSurveyData>(); survey->load_from_gofem(source.toStdString());
  for(unsigned i = 0; i < counts.size(); ++i)
    survey->get_station_data(std::string(1, char('A' + i))).set_position({{latitudes[i], 12., 0.}});
  write_project(project, survey);
  MainWindow window; file_action(window, "actionLoad_project", {project});
  auto *table = widget<QTreeWidget>(window, "stationList");
  check(table->columnCount() == 4 && !table->isHeaderHidden() && !table->rootIsDecorated(), "Stations must display a flat table with four columns");
  auto *station = table->findItems("A", Qt::MatchExactly).front();
  table->setCurrentItem(station, 3);
  table->findItems("B", Qt::MatchExactly).front()->setSelected(true);
  table->sortByColumn(1, Qt::AscendingOrder);
  check(table->topLevelItem(0)->text(0) == "B" && table->topLevelItem(2)->text(0) == "A", "Period counts sorted as text");
  check(table->currentItem() == station && table->selectedItems().size() == 2 && widget<QLabel>(window, "tfStationName")->text() == "A", "Sorting or selecting a coordinate cell changed station identity");
  auto *previous = widget<QAction>(window, "actionAuto_mask_previous"), *next = widget<QAction>(window, "actionAuto_mask_next");
  check(previous->isEnabled() && !next->isEnabled(), "Navigation boundaries ignore the table sort order");
  previous->trigger();
  check(table->currentItem()->text(0) == "C" && table->selectedItems().size() == 1 && table->currentItem()->isSelected(), "Sorted navigation did not select the current station");
  next->trigger();
  check(table->currentItem() == station, "Sorted next navigation failed");
  table->sortByColumn(2, Qt::AscendingOrder);
  check(table->topLevelItem(0)->text(0) == "B" && table->topLevelItem(2)->text(0) == "A", "Coordinates sorted as text");
  checkNear(station->data(2, Qt::DisplayRole).toDouble(), 55.);
  checkNear(station->data(3, Qt::DisplayRole).toDouble(), 12.);
  table->findItems("B", Qt::MatchExactly).front()->setSelected(true);
  station->setCheckState(0, Qt::Unchecked);
  check(table->findItems("B", Qt::MatchExactly).front()->checkState(0) == Qt::Unchecked && table->findItems("C", Qt::MatchExactly).front()->checkState(0) == Qt::Checked, "Sorted table checkboxes changed the wrong stations");
  widget<QAction>(window, "actionUndo")->trigger();
  check(table->currentItem()->text(0) == "A" && table->currentItem()->checkState(0) == Qt::Checked, "Table checkbox undo lost station identity");
  table->sortByColumn(1, Qt::AscendingOrder);
  widget<QAction>(window, "actionDecimate")->trigger();
  check(table->currentItem()->data(1, Qt::DisplayRole).toUInt() == 6 && table->topLevelItem(0)->data(1, Qt::DisplayRole).toUInt() == 1, "Sorted period counts became stale after decimation");
  widget<QAction>(window, "actionUndo")->trigger();
  check(table->currentItem()->data(1, Qt::DisplayRole).toUInt() == 12, "Undo did not restore table period counts");
  analysis_navigation(window);

  widget<QComboBox>(window, "mapCoordinateSwitch")->setCurrentIndex(1);
  auto *tabs = widget<WorkspaceTabs>(window, "workspaceTabs");
  tabs->setTabText(0, "Previous survey");
  survey->get_station_data("C").set_position({{NAN, NAN, NAN}});
  write_project(project, survey);
  file_action(window, "actionLoad_project", {project});
  check(tabs->tabText(0) == "TF view" && table->selectedItems().size() == 1, "Legacy project inherited previous workspace");
  widget<QAction>(window, "actionPeriod_maps")->trigger();
  auto *details = widget<QTableWidget>(*tabs->currentWidget(), "periodMapDetails");
  select_station(window, "B");
  check(details->currentRow() == 1 && details->item(1, 0)->font().bold() &&
        !widget<QPushButton>(*tabs->currentWidget(), "mapClearSelection")->isEnabled(),
        "Map navigation changed the masking selection");
  select_station(window, "C");
  check(details->currentRow() == -1, "The map kept stale details for a station without coordinates");
  details->setCurrentCell(0, 0);
  check(table->currentItem()->text(0) == "A" && widget<QPushButton>(*tabs->currentWidget(), "mapClearSelection")->isEnabled(),
        "A map detail click did not navigate and select the station");
  widget<QPushButton>(*tabs->currentWidget(), "mapClearSelection")->click();
  check(details->selectedItems().isEmpty() && details->item(0, 0)->font().bold(),
        "Clearing a map mask selection lost the current station or kept a stale selection");
  check(table->headerItem()->text(2) == "Easting (m)" && table->findItems("A", Qt::MatchExactly).front()->text(2).toDouble() > 1000.,
        "A missing position prevented valid stations from displaying UTM coordinates");
  check(table->findItems("C", Qt::MatchExactly).front()->text(2) == "—", "Invalid station projected on period map");
  tabs->closeCurrent();
  check(table->headerItem()->text(2) == "Latitude (°)", "Closing the map did not restore the survey coordinates");
  widget<QComboBox>(window, "mapCoordinateSwitch")->setCurrentIndex(1);
  table->setCurrentItem(table->findItems("C", Qt::MatchExactly).front());
  const auto *map = widget<QCustomPlot>(window, "mapPlot");
  check(map->graph(0)->dataCount() == 2 && !map->graph(1)->dataCount(), "Missing coordinates became a selectable UTM point");
  check(table->headerItem()->text(2) == "Easting (m)" && table->currentItem()->text(2) == "—",
        "Selecting an unlocated site changed the shared map frame");
}

} // namespace

void runTest(const QString &directory)
{
  station_name_width(directory);
  station_table(directory);
  station_selection_edits(directory);
}
