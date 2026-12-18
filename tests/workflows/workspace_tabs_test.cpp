#include "UiFixtures.h"
#include "ui/masking/AutoMaskWorkflow.h"
#include "ui/workspace/WorkspaceTabs.h"
#include "ui/analysis/profile/ProfileWindow.h"
#include <QJsonArray>
#include <QMessageBox>
#include <QSpinBox>
#include <QSplitter>
#include <QStackedWidget>
#include <QTabBar>
#include <QTabWidget>

namespace {
using namespace UiFixtures;

void unsaved_project(const QString &directory)
{
  const auto original = directory + "/original.mtd", replacement = directory + "/replacement.mtd";
  const auto a = directory + "/A.edi", b = directory + "/B.edi";
  write_edi(a, {1., .1}); write_edi(b, {1., .1});
  auto survey = std::make_shared<MTSurveyData>("Original");
  std::vector<std::string> files{a.toStdString(), b.toStdString()};
  survey->load_from_edi(files);
  write_project(original, survey);
  survey->remove_station("B");
  write_project(replacement, survey);

  struct Prompts : QObject {
    int shown = 0;
    QMessageBox::StandardButton answer = QMessageBox::Cancel;
    bool eventFilter(QObject *object, QEvent *event) override {
      if(event->type() == QEvent::Show && object->objectName() == "unsavedProject") {
        auto *prompt = qobject_cast<QMessageBox *>(object);
        ++shown;
        // The shared file chooser helper already handles Discard on replacement.
        if(answer != QMessageBox::NoButton)
          QTimer::singleShot(0, prompt->button(answer), &QAbstractButton::click);
      }
      return false;
    }
  } prompts;
  qApp->installEventFilter(&prompts);
  MainWindow window;
  window.openProject(original);
  auto *table = widget<QTreeWidget>(window, "stationList");
  select_station(window, "B");
  widget<QCustomPlot>(window, "plot11")->xAxis->setRange(1., 5.);
  check(window.close() && prompts.shown == 0, "Opening, navigating or zooming marked a project modified");
  window.showNormal();

  table->currentItem()->setCheckState(0, Qt::Unchecked);
  check(!window.close() && prompts.shown == 1 && window.isVisible() &&
        table->currentItem()->checkState(0) == Qt::Unchecked, "Cancel lost the unsaved station edit");
  widget<QAction>(window, "actionUndo")->trigger();
  check(table->currentItem()->checkState(0) == Qt::Checked && window.close() && prompts.shown == 1,
        "Undo to the saved state still prompted on close");
  window.showNormal();

  widget<QAction>(window, "actionRedo")->trigger();
  prompts.answer = QMessageBox::Save;
  check(window.close() && prompts.shown == 2 && !ProjectFile::load(original).survey->is_active("B"),
        "Save on close did not persist the station edit");
  window.showNormal();
  table->currentItem()->setCheckState(0, Qt::Checked);
  prompts.answer = QMessageBox::Discard;
  check(window.close() && prompts.shown == 3 && !ProjectFile::load(original).survey->is_active("B"),
        "Discard on close changed the saved survey");

  MainWindow next;
  file_action(next, "actionLoad_project", {original});
  widget<QAction>(next, "actionProfile_analysis")->trigger();
  prompts.answer = QMessageBox::NoButton;
  file_action(next, "actionLoad_project", {replacement});
  check(prompts.shown == 4 && widget<QTreeWidget>(next, "stationList")->topLevelItemCount() == 1 &&
        ProjectFile::load(original).workspace["views"].toArray().size() == 1,
        "Replacing a project ignored or saved a discarded workspace change");
}

void mask_settings(const QString &directory)
{
  const auto edi = directory + "/mask.edi", path = directory + "/mask.mtd";
  const auto legacy = directory + "/mask-legacy.mtd", partial = directory + "/mask-partial.mtd";
  write_edi(edi, {1., .1, .01});
  auto survey = std::make_shared<MTSurveyData>("Mask settings");
  std::vector<std::string> files{edi.toStdString()};
  survey->load_from_edi(files);
  write_project(legacy, survey);
  ProjectFile::save(path, survey, {}, {}, {{"schema", 1}});
  const QJsonObject controls{{"autoMaskThreshold1", QJsonObject{{"value", 4.25}}}};
  const QJsonObject state{{"autoMask", QJsonObject{{"controls", controls}}}};
  const QJsonObject tf{{"id", "tf"}, {"type", "tf"}, {"state", state}};
  ProjectFile::save(partial, survey, {}, {}, {{"schema", 1}, {"views", QJsonArray{tf}}});

  MainWindow window;
  window.openProject(path);
  auto *workflow = window.findChild<AutoMaskWorkflow *>();
  check(workflow, "Missing auto-mask workflow");
  auto &settings = *workflow->settingsView();
  auto *preset = widget<QComboBox>(settings, "autoMaskPreset");
  auto *period = widget<QCheckBox>(settings, "autoMaskCriterion1");
  auto *multi = widget<QCheckBox>(settings, "autoMaskMultiscale");
  auto *scatter = widget<QCheckBox>(settings, "autoMaskEmpiricalScatter");
  auto *band = widget<QDoubleSpinBox>(settings, "autoMaskThreshold4");
  auto *bandCheck = widget<QAction>(window, "actionAuto_mask_check4");
  check(preset->currentText() == "Balanced" && multi->isChecked() && scatter->isChecked() &&
        band->isEnabled(), "New mask settings did not start with the balanced defaults");
  bandCheck->setChecked(false);
  check(!band->isEnabled(), "Disabling noisy bands left the threshold active");
  bandCheck->setChecked(true);
  period->setChecked(false);
  check(!multi->isEnabled() && scatter->isEnabled(), "Neighbours still require the scatter setting");
  widget<QDoubleSpinBox>(settings, "autoMaskRadius")->setValue(45.);
  widget<QCheckBox>(settings, "autoMaskCriterion2")->setChecked(false);
  check(!scatter->isEnabled(), "Scatter remained editable without period or neighbour checks");
  period->setChecked(true);
  widget<QCheckBox>(settings, "autoMaskXY")->setChecked(false);
  widget<QDoubleSpinBox>(settings, "autoMaskRhoError")->setValue(35.);
  check(preset->currentText() == "Balanced", "Changing targets or error limits cleared the preset");
  preset->setCurrentText("Conservative");
  const auto conservative = workflow->currentOptions();
  check(AutoMask::matchingPreset(conservative) == AutoMask::Preset::Conservative &&
        !conservative.components[0] && !conservative.criteria[2] && conservative.radiusKm == 45. &&
        conservative.maximumRelativeRhoError == .35, "Preset changed the search, checks or error limits");
  band->setValue(4.75);
  check(preset->currentText() == "Custom", "Manual noisy-band threshold did not switch to Custom");
  bandCheck->setChecked(false);
  multi->setChecked(false);
  scatter->setChecked(false);
  widget<QSpinBox>(settings, "autoMaskHighConfidence")->setValue(83);
  widget<QAction>(window, "actionAuto_mask_pair")->setChecked(false);
  widget<QAction>(window, "actionAuto_masking")->trigger();
  auto *tabs = widget<WorkspaceTabs>(window, "workspaceTabs");
  auto *review = widget<QComboBox>(*tabs->currentWidget(), "autoMaskPreset");
  check(review->currentText() == "Custom", "Review did not inherit the station settings");
  review->setCurrentText("Aggressive");
  check(preset->currentText() == "Custom", "Review preset changed station settings");
  widget<QAction>(window, "actionSave_project")->trigger();

  window.openProject(partial);
  const auto migrated = workflow->currentOptions();
  check(preset->currentText() == "Custom" && migrated.threshold[1] == 4.25 &&
        migrated.threshold[4] == 3. && migrated.highConfidence == 70 && migrated.multiscale &&
        migrated.empiricalScatter && migrated.criteria[2] && migrated.components[0] && bandCheck->isChecked(),
        "Legacy settings lost saved controls or inherited missing fields from the previous project");
  window.openProject(path);
  const auto restored = workflow->currentOptions();
  check(preset->currentText() == "Custom" && restored.threshold[4] == 4.75 &&
        restored.highConfidence == 83 && !restored.multiscale && !restored.empiricalScatter &&
        !restored.criteria[2] && !restored.components[0] && !workflow->pairDiagonals() && !bandCheck->isChecked(),
        "Custom settings were lost during project restore");
  check(widget<QComboBox>(*tabs->currentWidget(), "autoMaskPreset")->currentText() == "Aggressive",
        "Review did not restore its independent mask preset");
  window.openProject(legacy);
  check(preset->currentText() == "Balanced" && workflow->pairDiagonals() &&
        widget<QAction>(window, "actionAuto_mask_check2")->isChecked(),
        "Project without workspace inherited previous auto-mask settings");
}

void inactive_maps(const QString &directory)
{
  const auto path = directory + "/inactive-maps.mtd";
  const auto a = directory + "/MapA.edi", b = directory + "/MapB.edi";
  write_edi(a, {1., .1}); write_edi(b, {1., .1});
  auto survey = std::make_shared<MTSurveyData>("Inactive maps");
  std::vector<std::string> files{a.toStdString(), b.toStdString()};
  survey->load_from_edi(files);
  // Both stations lie on the central meridian, so all eastings are equal.
  survey->get_station_data("MapB").set_position({55.02, 9., 100.});
  write_project(path, survey);
  MainWindow window;
  window.openProject(path); window.showNormal(); window.resize(1450, 950);
  auto *tabs = widget<WorkspaceTabs>(window, "workspaceTabs");
  for(const auto *action: {"actionPeriod_maps", "actionFit_statistics", "actionImpedance_validity"}) {
    widget<QAction>(window, action)->trigger();
    QApplication::processEvents();
  }
  tabs->setCurrentIndex(0);
  widget<QComboBox>(window, "mapCoordinateSwitch")->setCurrentIndex(1);
  widget<QCheckBox>(window, "mapCenterUtm")->setChecked(true);
  // Save without ever refreshing either inactive map in the new frame.
  tabs->setCurrentIndex(3);
  widget<QAction>(window, "actionSave_project")->trigger();
  window.openProject(path);
  QApplication::processEvents();
  check(tabs->count() == 4 && tabs->currentIndex() == 3, "Missing saved inactive maps");
  for(int index: {1, 2}) {
    auto *view = dynamic_cast<WorkspaceView *>(tabs->widget(index));
    check(view && view->centralMapCoordinates().centered, "Reopened map lost the survey origin");
    tabs->setCurrentWidget(view);
    for(int i = 0; i < view->centralMaps().size(); ++i) {
      if(i) widget<QComboBox>(*view, "sharedMapChoice")->setCurrentIndex(i);
      QApplication::processEvents();
      auto *plot = qobject_cast<QCustomPlot *>(view->centralMap());
      check(plot && plot->isVisible(), "Reopened map is hidden");
      const auto x = plot->xAxis->range(), y = plot->yAxis->range();
      check(x.size() < 30. && y.size() < 30., "Hidden map layout expanded the restored survey");
      for(const auto &point: view->centralMapCoordinates().transform(survey->geographic_locations()))
        check(x.contains(point[1] / 1000.) && y.contains(point[0] / 1000.),
              "Changing the origin with an inactive map hid stations on reopen");
      for(int pass = 0; pass < 3; ++pass) {
        tabs->setCurrentIndex(3); QApplication::processEvents();
        tabs->setCurrentWidget(view); QApplication::processEvents();
      }
      checkNear(plot->xAxis->range().size(), x.size());
      checkNear(plot->yAxis->range().size(), y.size());
    }
  }
}

void workspace_tabs(const QString &directory)
{
  const auto path = directory + "/workspace.mtd";
  const auto a = directory + "/WS_A.edi", b = directory + "/WS_B.edi";
  write_edi(a, {1., .1, .01}); write_edi(b, {1., .1, .01});
  auto survey = std::make_shared<MTSurveyData>("Workspace"); std::vector<std::string> files{a.toStdString(), b.toStdString()};
  survey->load_from_edi(files); survey->get_station_data("WS_B").set_position({55.02, 9., 100.});
  write_project(path, survey);
  MainWindow window; file_action(window, "actionLoad_project", {path}); window.showNormal(); window.resize(1500, 950);
  auto *tabs = widget<WorkspaceTabs>(window, "workspaceTabs"); check(tabs->count() == 1 && tabs->type(tabs->currentWidget()) == "tf", "Legacy projects must open TF only");
  widget<QAction>(window, "actionProfile_analysis")->trigger(); QApplication::processEvents();
  auto *first = dynamic_cast<ProfileWindow *>(tabs->currentWidget()); check(first && !first->isWindow() && tabs->count() == 2, "Profile did not embed as a tab");
  auto *navigator = widget<QSplitter>(window, "splitter_3");
  auto *sharedMap = widget<QCustomPlot>(window, "mapPlot");
  check(!tabs->isAncestorOf(navigator) && navigator->isVisible() && sharedMap->isVisible(), "Station navigator must remain outside workspace tabs");
  check(widget<QSplitter>(window, "splitter_5")->indexOf(tabs) == 1, "Workspace tabs must be beside the shared navigator");
  const auto id = tabs->id(first);
  check(!first->findChild<QCustomPlot *>("profileMap") && !first->findChild<QCustomPlot *>("profileExportMap"), "Profile still constructs a duplicate map on open");
  const auto visibleOverlay = [&](const char *name) -> QCPLayerable * {
    for(auto *layer: sharedMap->findChildren<QCPLayerable *>(name)) if(layer->visible()) return layer;
    return nullptr;
  };
  auto *map = sharedMap;
  map->xAxis->setRange(8.99, 9.01); map->yAxis->setRange(54.995, 55.025); map->replot();
  check(visibleOverlay("profileMapOverlay") && !map->interactions().testFlag(QCP::iRangeDrag), "Profile did not activate central-map drawing");
  for(double latitude: {54.999, 55.021}) {
    const QPointF point(map->xAxis->coordToPixel(9.), map->yAxis->coordToPixel(latitude));
    map_gesture(map, point, point);
  }
  check(visibleOverlay("profileMapOverlay")->property("vertexCount").toInt() == 2, "Central map did not display profile vertices");
  const auto geographicLine = first->saveViewState()["vertices"].toArray();
  check(std::abs(geographicLine[0].toArray()[0].toDouble() - 54.999) < 1e-7, "Central map drawing changed geographic position");
  check(widget<QTableWidget>(*first, "profileStations")->rowCount() == 2, "Workspace corridor missing stations");
  widget<QDoubleSpinBox>(*first, "profileDistance")->setValue(1.5);
  widget<QCheckBox>(*first, "profileRotateStrike")->setChecked(true);
  widget<QComboBox>(*first, "profileStrikeMode")->setCurrentIndex(1);
  widget<QDoubleSpinBox>(*first, "profileStrikeAngle")->setValue(23.);
  widget<QAction>(window, "actionRename_view")->trigger();
  auto *rename = widget<QLineEdit>(*tabs, "workspaceRename"); rename->setText("North line"); QMetaObject::invokeMethod(rename, "editingFinished"); QApplication::processEvents();
  check(tabs->tabText(tabs->indexOf(first)) == "North line" && tabs->id(first) == id, "Renaming changed tab identity");
  widget<QAction>(window, "actionDuplicate_view")->trigger();
  auto *second = dynamic_cast<ProfileWindow *>(tabs->currentWidget()); check(second && second != first && tabs->count() == 3, "Duplicate did not create independent view");
  check(second->saveViewState()["vertices"].toArray().size() == 2, "Duplicate lost line geometry");
  widget<QDoubleSpinBox>(*second, "profileDistance")->setValue(3.);
  checkNear(widget<QDoubleSpinBox>(*first, "profileDistance")->value(), 1.5);
  auto *bar = widget<QTabBar>(*tabs, "workspaceTabBar"); bar->moveTab(2, 1); bar->moveTab(0, 2);
  check(tabs->type(tabs->widget(0)) == "tf", "TF tab moved from its pinned position");
  tabs->setCurrentIndex(0);
  check(!visibleOverlay("profileMapOverlay") && map->interactions().testFlag(QCP::iRangeDrag), "Leaving profile retained its overlay or drawing mode");
  const auto beforeClick = first->saveViewState()["vertices"].toArray();
  map_gesture(map, map->axisRect()->rect().center(), map->axisRect()->rect().center());
  check(first->saveViewState()["vertices"].toArray() == beforeClick, "Inactive profile handled shared-map clicks");
  widget<QComboBox>(window, "mapCoordinateSwitch")->setCurrentIndex(1); widget<QCheckBox>(window, "mapCenterUtm")->setChecked(true);
  tabs->setCurrentWidget(first);
  check(widget<QTableWidget>(*first, "profileStations")->rowCount() == 2, "Changing UTM origin erased corridor");
  widget<QTableWidget>(*first, "profileStations")->setCurrentCell(1, 0);
  check(tabs->currentWidget() == first && widget<QTreeWidget>(window, "stationList")->currentItem()->text(0) == "WS_B", "Profile station selection did not update TF in place");
  const auto *selectedStations = widget<QTreeWidget>(window, "stationList");
  check(selectedStations->currentItem()->isSelected() && selectedStations->selectedItems().size() == 1,
        "Profile selection left other stations highlighted");
  const int profileSamples = widget<QCustomPlot>(*first, "profileSection0")->property("profileSampleCount").toInt();
  tabs->setCurrentIndex(0); widget<QAction>(window, "actionLink_tensor_masks")->setChecked(false);
  auto *rho = widget<QCustomPlot>(window, "plot11"); rho->graph(1)->setSelection(QCPDataSelection(QCPDataRange(0, 1)));
  widget<QMenu>(*rho, "")->actions().front()->trigger();
  check(rho->graph(4)->dataCount() == 1 && rho->graph(5)->dataCount() == 1, "TF off-diagonal edit lost paired diagonal mask");
  tabs->setCurrentWidget(first);
  check(widget<QCustomPlot>(*first, "profileSection0")->property("profileSampleCount").toInt() < profileSamples, "Inactive profile did not refresh shared masks");
  widget<QAction>(window, "actionUndo")->trigger();
  check(widget<QCustomPlot>(*first, "profileSection0")->property("profileSampleCount").toInt() == profileSamples, "Shared Undo did not refresh active profile");
  widget<QCheckBox>(*first, "profileRotateStrike")->setChecked(false);
  widget<QCheckBox>(*first, "profileFilterTensor")->setChecked(false);
  auto *ribbon = dynamic_cast<CommandRibbon *>(widget<QToolBar>(window, "commandRibbon")); ribbon->showPage("Strike tools"); QApplication::processEvents();
  check(!widget<QComboBox>(*first, "profileStrikeMode")->isVisible() && !widget<QDoubleSpinBox>(*first, "profileMaxSkew")->isVisible(), "Irrelevant strike controls remained visible");
  widget<QCheckBox>(*first, "profileRotateStrike")->setChecked(true);
  check(widget<QDoubleSpinBox>(*first, "profileStrikeAngle")->isVisible(), "Manual strike editor did not reappear");
  checkNear(widget<QDoubleSpinBox>(*first, "profileStrikeAngle")->value(), 23.);
  const int ribbonHeight = widget<QWidget>(window, "ribbonPages")->height();
  for(const auto *action: {"actionPeriod_maps", "actionFit_statistics", "actionCompare_stations", "actionSurvey_averages", "actionPolarity_review", "actionPeriod_layout", "actionImpedance_validity", "actionAuto_masking"}) {
    widget<QAction>(window, action)->trigger(); QApplication::processEvents();
    check(dynamic_cast<WorkspaceView *>(tabs->currentWidget()) && !tabs->currentWidget()->isWindow(), "Analysis opened a separate window");
    check(widget<QWidget>(window, "ribbonPages")->height() == ribbonHeight, "Context changes resized ribbon");
    auto *mapHost = widget<QStackedWidget>(window, "sharedMapHost");
    check(navigator->isVisible() && mapHost->isVisible() && mapHost->currentWidget()->isVisible(), "Changing analysis tabs hid the shared map area");
    if(QString(action) == "actionPeriod_maps") {
      auto *view = dynamic_cast<WorkspaceView *>(tabs->currentWidget());
      check(mapHost->currentWidget() == view->centralMap() && !tabs->isAncestorOf(view->centralMap()) && !sharedMap->isVisible(), "Period map did not use the single shared map area");
      const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
      if(!artifacts.isEmpty()) window.grab().save(artifacts + "/workspace-period-map.png");
    }
    if(QString(action) == "actionFit_statistics") {
      auto *view = dynamic_cast<WorkspaceView *>(tabs->currentWidget());
      check(!view->findChild<QTabWidget *>("fitSpatialTabs"), "Redundant tabs around the embedded heatmaps");
      check(view->centralMaps().size() == 2 && mapHost->currentWidget() == view->centralMaps()[0], "RMS map A did not use the shared map area");
      widget<QComboBox>(*view, "sharedMapChoice")->setCurrentIndex(1);
      check(mapHost->currentWidget() == view->centralMaps()[1] && !view->centralMaps()[0]->isVisible(), "RMS selector displayed more than one map");
      const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
      if(!artifacts.isEmpty()) window.grab().save(artifacts + "/workspace-rms-map.png");
    }
    check(!visibleOverlay("profileMapOverlay"), "Profile overlay leaked into another analysis");
    if(QString(action) == "actionCompare_stations") {
      check(visibleOverlay("comparisonMapOverlay"), "Neighbour markers did not move to shared map");
      auto *comparison = dynamic_cast<WorkspaceView *>(tabs->currentWidget());
      check(comparison, "Missing comparison view");
      check(!comparison->findChild<QCustomPlot *>("compareMap") && !comparison->findChild<QCustomPlot *>("compareExportMap"), "Neighbours retained a duplicate map");
      auto *choices = widget<QListWidget>(*comparison, "compareStations");
      select_station(window, "WS_A");
      check(widget<QLabel>(*comparison, "compareReference")->text() == "WS_A" &&
            choices->item(0)->data(Qt::UserRole).toString() == "WS_A", "Main station table did not set comparison reference");
      check(!comparison->control<QComboBox>("compareAnchor"), "Embedded comparison retained separate reference selector");
      choices->setCurrentRow(1);
      check(widget<QLabel>(*comparison, "compareReference")->text() == "WS_A", "Neighbour highlight changed the reference");
      tabs->setCurrentIndex(0); select_station(window, "WS_B"); tabs->setCurrentWidget(comparison);
      check(widget<QLabel>(*comparison, "compareReference")->text() == "WS_B" &&
            choices->item(0)->data(Qt::UserRole).toString() == "WS_B", "Reactivating comparison did not follow the main station table");
      const auto old = choices->item(0)->checkState();
      const auto name = choices->item(0)->data(Qt::UserRole).toString();
      const auto location = survey->get_station_data(name.toStdString()).position();
      const auto coordinates = SurveyCoordinates::calculate(survey->geographic_locations(), 32, true, true);
      const auto p = coordinates.transform({location}).front();
      const QPointF point(sharedMap->xAxis->coordToPixel(p[1]), sharedMap->yAxis->coordToPixel(p[0]));
      map_gesture(sharedMap, point, point);
      check(choices->item(0)->checkState() != old, "Shared map click did not toggle neighbour curves");
      check(widget<QLabel>(*comparison, "compareReference")->text() == "WS_B", "Map visibility toggle changed the reference");
    } else check(!visibleOverlay("comparisonMapOverlay"), "Neighbour overlay leaked into another analysis");
  }
  widget<QAction>(window, "actionAuto_mask_pair")->setChecked(false);
  tabs->setCurrentWidget(first); widget<QAction>(window, "actionSave_project")->trigger();
  const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
  if(!artifacts.isEmpty()) { ribbon->showPage("Profile tools"); QApplication::processEvents(); window.grab().save(artifacts + "/workspace-profile.png"); }
  MainWindow restored; file_action(restored, "actionLoad_project", {path});
  auto *restoredTabs = widget<WorkspaceTabs>(restored, "workspaceTabs");
  check(!widget<QAction>(restored, "actionAuto_mask_pair")->isChecked(), "Project lost auto-mask diagonal option");
  check(!restoredTabs->isAncestorOf(widget<QSplitter>(restored, "splitter_3")) && widget<QCustomPlot>(restored, "mapPlot")->isVisible(), "Restored project hid or moved shared map into tab");
  check(restoredTabs->count() == tabs->count() && restoredTabs->id(restoredTabs->currentWidget()) == id, "Project lost tabs or active identity");
  for(int i = 0; i < tabs->count(); ++i) check(tabs->id(tabs->widget(i)) == restoredTabs->id(restoredTabs->widget(i)), "Project changed view order");
  auto *restoredProfile = dynamic_cast<ProfileWindow *>(restoredTabs->currentWidget());
  check(restoredProfile && restoredTabs->tabText(restoredTabs->currentIndex()) == "North line", "Project lost renamed profile");
  checkNear(widget<QDoubleSpinBox>(*restoredProfile, "profileDistance")->value(), 1.5);
  check(widget<QTableWidget>(*restoredProfile, "profileStations")->rowCount() == 2, "Project lost geographic corridor");
  WorkspaceView *restoredFit = nullptr;
  for(int i = 0; i < restoredTabs->count(); ++i) if(restoredTabs->type(restoredTabs->widget(i)) == "fit") restoredFit = dynamic_cast<WorkspaceView *>(restoredTabs->widget(i));
  check(restoredFit && widget<QComboBox>(*restoredFit, "sharedMapChoice")->currentIndex() == 1 && restoredFit->centralMap() == restoredFit->centralMaps()[1], "Project lost the active RMS map choice");
  restoredTabs->setCurrentWidget(restoredFit);
  QPointer<QWidget> closingMap = restoredFit->centralMap();
  widget<QAction>(restored, "actionClose_view")->trigger();
  check(closingMap.isNull(), "Closing an analysis left its map in the shared area");
  widget<QAction>(restored, "actionReopen_view")->trigger();
  auto *reopenedFit = dynamic_cast<WorkspaceView *>(restoredTabs->currentWidget());
  check(widget<QStackedWidget>(restored, "sharedMapHost")->currentWidget() == reopenedFit->centralMap() && widget<QComboBox>(*reopenedFit, "sharedMapChoice")->currentIndex() == 1, "Reopened RMS map did not restore its selector");
  restoredTabs->setCurrentWidget(restoredProfile);
  const int count = restoredTabs->count(); QPointer<QWidget> closing = restoredProfile;
  widget<QAction>(restored, "actionClose_view")->trigger(); check(closing.isNull() && restoredTabs->count() == count - 1, "Close did not release the view");
  widget<QAction>(restored, "actionReopen_view")->trigger(); check(restoredTabs->count() == count && restoredTabs->id(restoredTabs->currentWidget()) == id, "Reopen lost identity");
  auto *reopened = dynamic_cast<ProfileWindow *>(restoredTabs->currentWidget());
  check(reopened && widget<QTableWidget>(*reopened, "profileStations")->rowCount() == 2, "Reopen lost profile line");
  restoredTabs->setCurrentIndex(0); restoredTabs->closeCurrent(); check(restoredTabs->count() == count, "TF tab was closable");
  file_action(restored, "actionLoad_project", {path}); check(restoredTabs->count() == count, "Reload duplicated workspace views");
  restoredTabs->setCurrentIndex(0);
  auto *reopen = widget<QAction>(restored, "actionReopen_view");
  check(!reopen->isEnabled(), "Reopen retained the previous project's closed tabs");
  restoredTabs->tabCloseRequested(count - 1);
  check(reopen->isEnabled(), "Closing a background tab left Reopen disabled");
}

} // namespace

void runTest(const QString &directory)
{
  unsaved_project(directory);
  mask_settings(directory);
  inactive_maps(directory);
  workspace_tabs(directory);
}
