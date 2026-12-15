/*
 * The EDI Tools application.
 *
 * Copyright (C) 2024 Alexander Grayver
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#ifndef MAINWINDOW_H
#define MAINWINDOW_H

#include <QMainWindow>
#include <QJsonObject>
#include "ui/workspace/CommandRibbon.h"
#include <QListWidgetItem>
#include <QTreeWidgetItem>
#include <QMenu>
#include <QAction>
#include <QComboBox>
#include <QCheckBox>

#include <memory>
#include <vector>

#include "app/ProjectFile.h"
#include "ui/maps/MapPlot.h"
#include "ui/plots/MTDataPlot.h"
#include "core/ImpedanceAnalysis.h"

namespace Ui {
class MainWindow;
}
class MapBackground;
class QStackedWidget;
class RhoPlusOverlay;
class SurveyHistory;
class AutoMaskWorkflow;
class TFViewControls;
class WorkspaceTabs;
class WorkspaceView;

class MainWindow : public QMainWindow
{
  Q_OBJECT

public:
  explicit MainWindow(QWidget *parent = nullptr);
  ~MainWindow();

private slots:
  void createStationsList();
  void updateMap();
  void updatePlots(bool rescaleAxes = true);
  void stationSelected(const QCPDataSelection &selection);

  void maskDataType(bool on);
  void deleteStations();
  void renameStation();

  void on_actionLoad_EDI_triggered();
  void on_actionSave_project_triggered();
  void on_actionLoad_project_triggered();
  void on_actionDecimate_triggered();
  void on_actionExport_in_GoFEM_triggered();
  void on_actionExport_native_MT_triggered();
  void on_actionConvert_UTM_triggered();
  void on_actionGeographic_coordinates_triggered();
  void on_actionSet_error_floor_triggered();
  void on_actionShow_error_bars_toggled(bool on);

  void on_actionActivate_masking_mode_toggled(bool on);
  void on_actionPhase_wrap_toggled(bool on);
  void on_actionShow_station_names_toggled(bool on);
  void on_actionSave_as_PDF_triggered();
  void on_actionPlot_axis_ranges_triggered();

  void on_stationList_currentItemChanged(QTreeWidgetItem *current, QTreeWidgetItem *previous);
  void on_stationList_itemChanged(QTreeWidgetItem *item, int column);
  void on_stationList_itemSelectionChanged();
  void on_stationList_customContextMenuRequested(const QPoint &pos);

  void on_actionLoad_responses_triggered();
  void on_actionFit_statistics_triggered();
  void on_actionPeriod_maps_triggered();

  void on_responsesList_currentRowChanged(int currentRow);

  void on_actionAbout_EDI_Tools_triggered();

private:
  MapBackground *mapBackground;
  void setupListContextMenu();
  void setupRibbon();
  void setupWorkspace();
  QWidget *openWorkspace(const QString &type, bool create = false, const QJsonObject &saved = {});
  WorkspaceView *createWorkspaceView(const QString &type);
  WorkspaceView *activeAnalysis() const;
  QString currentStationName() const;
  void updateWorkspaceActions();
  void activateWorkspace();
  void syncCentralMap(bool refreshCoordinates = false);
  void updateStationCoordinates(const SurveyCoordinates &coordinates, const std::vector<std::array<double, 3>> &locations);
  QJsonObject workspaceSnapshot(QWidget *view) const;
  QJsonObject saveWorkspace() const;
  void restoreWorkspace(const QJsonObject &state);
  void clearWorkspace();
  void exportWorkspace(const QString &format);
  WorkspaceTabs *workspaces = nullptr;
  QStackedWidget *sharedMapHost = nullptr;
  std::vector<CommandRibbon::Page> tfTools;
  QList<QJsonObject> closedViews;
  bool restoringWorkspace = false;

  void updateStationDetails();
  TFViewRange viewRange(int index) const;
  void setViewRange(int index, TFViewRange range);
  void applyViewStyle();
  void fitViewRange(int index);
  void updateActionAvailability();
  std::vector<QAction *> surveyActions;
  void loadResponseFiles(const QStringList &files, MTResponseData::Format format);
  void createResponsesList();
  void refreshAnalysisWindows();
  void rememberDirectory(const QString &path);
  ProjectFile::PlotOptions currentPlotOptions() const;
  void applyPlotOptions(const ProjectFile::PlotOptions &options);
  void setupTransferFunctionView();
  bool syncingPeriods = false;
  TFViewRange periodRange;
  TFViewControls *viewControls = nullptr;
  CommandRibbon *ribbon = nullptr;
  QWidget *tfView = nullptr;
  QLabel *stationHeading = nullptr;

private:
  Ui::MainWindow *ui;

  std::shared_ptr<MTSurveyData> mtSurvey;
  std::unique_ptr<SurveyHistory> history;
  void restoreSurveyView();
  std::map<std::string, MTSurveyData> mtResponses;
  std::vector<std::shared_ptr<MTDataPlot>> plotHandlers;
  std::unique_ptr<MapPlot> mapHandler;

  QMenu* listContextMenu;
  QVector<QAction*> listContextActions;

  QTreeWidgetItem* pointedItem = nullptr;

  QCustomPlot *plot11;
  QCustomPlot *plot12;
  QCustomPlot *plot21;
  QCustomPlot *plot22;

  QString projectFile, lastDirectory;

  QLabel *coordinateInfoLabel;
  QComboBox *mapCoordinateSwitch;
  QCheckBox *mapCenterUtm;
  QCheckBox *mapStationNames;
  QAction *linkTensorMasksAction;
  SurveyCoordinates mapCoordinates;
  AutoMaskWorkflow *autoMaskWorkflow = nullptr;
  QAction *rhoPlusAction;
  std::unique_ptr<RhoPlusOverlay> rhoPlusOverlay;
  ImpedanceAnalysis::RhoPlusOptions rhoPlusOptions;
  void exportSurveyReport();
  void openSurveyCopy(std::shared_ptr<MTSurveyData> survey);
};

#endif // MAINWINDOW_H
