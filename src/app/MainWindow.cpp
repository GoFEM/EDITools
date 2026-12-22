#include "ui/maps/MapBackground.h"
#include "ui/dialogs/TopographyDialog.h"
#include "ui/FileLabels.h"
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

#include "app/MainWindow.h"
#include "core/FitStatistics.h"
#include "ui/plots/RhoPlusOverlay.h"
#include "ui_MainWindow.h"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <stdexcept>

#include <QMessageBox>
#include <QCloseEvent>
#include <QCoreApplication>
#include <QSettings>
#include <QFileInfo>
#include <QDir>
#include <QCheckBox>
#include <QDialog>
#include <QLineEdit>
#include <QVBoxLayout>
#include <QSignalBlocker>


#include "ui/plots/ApparentResistivityPlot.h"
#include "ui/plots/PhasePlot.h"
#include "ui/plots/PhaseTensorPlot.h"
#include "ui/plots/TipperPlot.h"
#include "ui/dialogs/ExportGOFEMDialog.h"
#include "ui/dialogs/ExportNativeMTDialog.h"
#include "ui/dialogs/ExportPreview.h"
#include "ui/masking/GroupMaskDialog.h"
#include "ui/masking/AutoMaskWorkflow.h"
#include "ui/masking/AutoMaskDialog.h"
#include "ui/dialogs/SurveyCoordinatesDialog.h"
#include "ui/workspace/SurveyHistory.h"
#include "ui/workspace/CommandRibbon.h"
#include "ui/workspace/TFViewControls.h"
#include "app/StationNavigator.h"
#include "ui/workspace/CommandIcons.h"
#include <QUndoView>
#include "ui/analysis/PeriodMapWindow.h"
#include "app/WorkspaceController.h"
#include "ui/workspace/WorkspaceView.h"
#include "ui/dialogs/EDIImportDialog.h"
#include "ui/dialogs/StationMarkerEditor.h"
#include "ui/dialogs/ErrorFloorDialog.h"
#include "ui/SurveyReport.h"

MainWindow::MainWindow(QWidget *parent) :
  QMainWindow(parent),
  ui(new Ui::MainWindow), session([this] { restoreSurveyView(); })
{
  ui->setupUi(this);
  navigator = std::make_unique<StationNavigator>(ui->stationList);
  auto *edit = new QMenu(tr("Edit"), this);
  ui->menuBar->insertMenu(ui->menuData->menuAction(), edit);
  auto *undo = session.history.stack().createUndoAction(this, tr("Undo"));
  undo->setObjectName("actionUndo"); undo->setShortcut(QKeySequence::Undo); edit->addAction(undo);
  auto *redo = session.history.stack().createRedoAction(this, tr("Redo"));
  redo->setObjectName("actionRedo"); redo->setShortcuts(QKeySequence::Redo); edit->addAction(redo);
  auto *historyDialog = new QDialog(this, Qt::Window);
  historyDialog->setObjectName("surveyHistory"); historyDialog->setWindowTitle(tr("Survey history"));
  auto *historyLayout = new QVBoxLayout(historyDialog);
  auto *view = new QUndoView(&session.history.stack(), historyDialog);
  view->setEmptyLabel(tr("Start of retained history")); historyLayout->addWidget(view);
  view->setToolTip(tr("Select a step to undo or redo edits. The latest 20 edits are retained for this session. Loading a project starts a new history. Resampling opens a separate survey with its own history."));
  auto *original = new QPushButton(tr("Open original survey"), historyDialog); historyLayout->addWidget(original);
  connect(original, &QPushButton::clicked, this, [this] { if(auto data=session.history.original()) openSurveyCopy(std::move(data)); });
  historyDialog->resize(420, 360);
  auto *historyAction = edit->addAction(tr("History…")); historyAction->setObjectName("actionSurvey_history");
  connect(historyAction, &QAction::triggered, historyDialog, [historyDialog] { historyDialog->show(); historyDialog->raise(); });
  ui->responsesList->setTextElideMode(Qt::ElideLeft);
  ui->responsesList->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
  auto *responsesPanel = ui->responsesList->parentWidget();
  ui->splitter_3->setCollapsible(ui->splitter_3->indexOf(responsesPanel), false);
  const auto setResponsesExpanded = [this, responsesPanel](bool expanded) {
    ui->responsesToggle->setArrowType(expanded ? Qt::DownArrow : Qt::RightArrow);
    ui->responsesList->setVisible(expanded);
    responsesPanel->setMaximumHeight(expanded ? QWIDGETSIZE_MAX : responsesPanel->sizeHint().height());
    if(expanded) {
      auto sizes = ui->splitter_3->sizes();
      const int index = ui->splitter_3->indexOf(responsesPanel);
      sizes[index] = std::max(sizes[index], 150);
      ui->splitter_3->setSizes(sizes);
    }
  };
  connect(ui->responsesToggle, &QToolButton::toggled, this, setResponsesExpanded);
  setResponsesExpanded(false);
  ui->actionShow_error_bars->setChecked(true);
  ui->actionPhase_wrap->setChecked(true);

  plot11 = new MyCustomPlot(ui->splitter_2);
  plot11->setObjectName(QStringLiteral("plot11"));
  ui->splitter_2->addWidget(plot11);
  plot12 = new MyCustomPlot(ui->splitter_2);
  plot12->setObjectName(QStringLiteral("plot12"));
  ui->splitter_2->addWidget(plot12);
  plot21 = new MyCustomPlot(ui->splitter);
  plot21->setObjectName(QStringLiteral("plot21"));
  ui->splitter->addWidget(plot21);
  plot22 = new MyCustomPlot(ui->splitter);
  plot22->setObjectName(QStringLiteral("plot22"));
  ui->splitter->addWidget(plot22);

  plotHandlers.push_back(std::shared_ptr<MTDataPlot>(new ApparentResistivityPlot(plot11)));
  plotHandlers.push_back(std::shared_ptr<MTDataPlot>(new PhasePlot(plot12)));
  plotHandlers.push_back(std::shared_ptr<MTDataPlot>(new TipperPlot(plot21)));
  plotHandlers.push_back(std::shared_ptr<MTDataPlot>(new PhaseTensorPlot(plot22)));

  plotHandlers[0]->set_associated_plot(*plotHandlers[1]);
  plotHandlers[1]->set_associated_plot(*plotHandlers[0]);
  rhoPlusAction = ui->menuPlot->addAction(tr("Show rho+ guides"));
  rhoPlusAction->setObjectName("actionShow_rho_plus"); rhoPlusAction->setCheckable(true);
  const auto rhoPlusHelp = tr("Thin XY/YX rho+ fits in the component colors: dashed for stable fits, dotted for provisional fits. Fits use enabled, unmasked observations and refresh after masking. Component checkboxes also hide the guides. These are 1-D consistency guides, not automatic validity judgments. Change grid density in the Rho+ analysis window.");
  rhoPlusAction->setToolTip(rhoPlusHelp); ui->menuPlot->setToolTipsVisible(true);
  rhoPlusOverlay.reset(new RhoPlusOverlay(plot11,plot12,[this,rhoPlusHelp](const QString &status) {
    rhoPlusAction->setToolTip(rhoPlusHelp + (status.isEmpty()?QString():"\n\n"+status));
  }));
  connect(rhoPlusAction,&QAction::toggled,this,[this]{updatePlots(false);});
  for(const auto &plot: plotHandlers) {
    connect(plot.get(), &MTDataPlot::observationsChanged, this, [this] { session.history.recordMasks(tr("Edit masks"), {navigator->current().toStdString()}); updatePlots(false); refreshAnalysisWindows(); });
    connect(plot.get(), &MTDataPlot::componentVisibilityChanged, this, [this] { updatePlots(); });
  }

  mapHandler = std::make_unique<MapPlot>(ui->mapPlot);
  connect(ui->mapPlot->graph(0), qOverload<const QCPDataSelection &>(&QCPGraph::selectionChanged),
          this, &MainWindow::stationSelected);
  mapBackground = new MapBackground(ui->mapPlot);
  auto *topography = ui->menuCoordinates->addAction(tr("Topography…"));
  topography->setObjectName("actionTopography");
  connect(topography, &QAction::triggered, this, [this] {
    if(!session.survey) { QMessageBox::information(this,tr("Topography"),tr("Load a survey first.")); return; }
    try {
      TopographyDialog dialog(this, *session.survey, [this] {
        syncTopography();
        ui->mapPlot->replot();
        refreshAnalysisWindows();
      });
      dialog.exec();
      session.history.recordTerrain(tr("Topography / elevations"));
    } catch(const std::exception &e) { QMessageBox::warning(this,tr("Topography"),QString::fromUtf8(e.what())); }
  });
  auto *mapControls = new QWidget(ui->splitter_3); mapControls->setObjectName("surveyMapControls");
  auto *mapControlsLayout = new QVBoxLayout(mapControls);
  mapControlsLayout->setContentsMargins(4, 0, 4, 0);
  auto *mapActions = new QHBoxLayout;
  mapStationNames = new QCheckBox(tr("Station names"), mapControls);
  mapStationNames->setObjectName("stationMapNames");
  mapActions->addWidget(mapStationNames);
  auto *layersButton = MapBackground::button(mapControls, mapBackground->layers(), [this](int layers) { mapBackground->setLayers(layers); ui->mapPlot->replot(); });
  topographyVisible = new QAction(tr("Topography"), layersButton->menu());
  topographyVisible->setObjectName("mapLayerTopography");
  topographyVisible->setCheckable(true);
  topographyVisible->setEnabled(false);
  topographyVisible->setToolTip(tr("Show or hide the loaded elevation grid on all survey maps. Load a grid in Map → Topography first."));
  MapBackground::addTopographyToggle(layersButton, topographyVisible);
  connect(topographyVisible, &QAction::toggled, this, [this](bool visible) {
    if(!session.survey || !session.survey->topography().grid ||
       session.survey->topography().style.visible == visible) return;
    session.survey->topography().style.visible = visible;
    session.history.recordTerrain(visible ? tr("Show topography") : tr("Hide topography"),
                                  [this] { refreshTopography(); });
    refreshTopography();
  });
  mapActions->addWidget(layersButton);
  auto *layersAction = ui->menuCoordinates->addAction(tr("Map layers…"));
  layersAction->setObjectName("actionMap_layers");
  layersAction->setMenu(layersButton->menu());
  layersAction->setToolTip(layersButton->toolTip());
  mapActions->addStretch();
  auto *mapsButton = new QPushButton(tr("Maps…"), mapControls);
  mapsButton->setObjectName("openPeriodMaps");
  mapsButton->setToolTip(tr("Induction vectors, phase tensors, apparent resistivity and phase at a selected period"));
  mapActions->addWidget(mapsButton);
  mapControlsLayout->addLayout(mapActions);
  connect(mapStationNames, &QCheckBox::toggled, ui->actionShow_station_names, &QAction::setChecked);
  connect(mapsButton, &QPushButton::clicked, ui->actionPeriod_maps, &QAction::trigger);
  connect(ui->actionPeriod_maps, &QAction::changed, mapsButton, [this, mapsButton] { mapsButton->setEnabled(ui->actionPeriod_maps->isEnabled()); });
  auto *profileAction = ui->menuCoordinates->addAction(tr("2D profile analysis…"));
  profileAction->setObjectName("actionProfile_analysis");
  profileAction->setToolTip(tr("Draw a profile corridor and view resistivity, phase, tensor sections and strike roses."));
  connect(profileAction, &QAction::triggered, this, [this] { workspace->openWorkspace("profile"); });
  auto *periodLayoutAction = ui->menuData->addAction(tr("Period layout / Resampling…"));
  periodLayoutAction->setObjectName("actionPeriod_layout");
  connect(periodLayoutAction, &QAction::triggered, this, [this] { workspace->openWorkspace("periods"); });
  auto *compare = ui->menuData->addAction(tr("Compare neighbouring stations…"));
  compare->setObjectName("actionCompare_stations");
  connect(compare, &QAction::triggered, this, [this] { workspace->openWorkspace("comparison"); });
  auto *validityAction = ui->menuData->addAction(tr("Impedance validity / Rho+…"));
  auto *causality = ui->menuData->addAction(tr("Causality / dispersion…"));
  causality->setObjectName("actionCausality");
  causality->setToolTip(tr("Compare measured and predicted imaginary parts or use apparent resistivity to check phase. Review original periods without changing data or masks."));
  connect(causality, &QAction::triggered, this, [this] { workspace->openWorkspace("causality"); });
  auto *polarityAction = ui->menuData->addAction(tr("Polarity review…"));
  polarityAction->setObjectName("actionPolarity_review");
  polarityAction->setToolTip(tr("Review likely polarity reversals against neighbouring stations, preview channel corrections and apply with Undo support."));
  connect(polarityAction, &QAction::triggered, this, [this] { workspace->openWorkspace("polarity"); });
  validityAction->setObjectName("actionImpedance_validity");
  connect(validityAction, &QAction::triggered, this, [this] { workspace->openWorkspace("validity"); });
  auto *averagesAction = ui->menuData->addAction(tr("Survey impedance averages…"));
  averagesAction->setObjectName("actionSurvey_averages");
  connect(averagesAction, &QAction::triggered, this, [this] { workspace->openWorkspace("average"); });
  linkTensorMasksAction = ui->menuData->addAction(tr("Link Z / PT masks"));
  linkTensorMasksAction->setObjectName("actionLink_tensor_masks");
  linkTensorMasksAction->setCheckable(true); linkTensorMasksAction->setChecked(true);
  linkTensorMasksAction->setToolTip(tr("Link mask and unmask edits at the same period: a selected Z component affects all PT entries; a selected PT entry affects all Z components. Phi = Re(Z)^-1 Im(Z), so there is no one-to-one mapping in general 3D. Independently, Zxy edits also affect Zxx, and Zyx edits also affect Zyy. Tippers remain independent. Toggling this option does not alter existing masks."));
  connect(linkTensorMasksAction, &QAction::toggled, this, [this](bool on) {
    for(const auto &plot: plotHandlers) plot->set_link_tensor_masks(on);
    if(workspace) workspace->setLinkTensorMasks(on);
  });
  auto *groupMasks = edit->addAction(tr("Group masking…"));
  groupMasks->setObjectName("actionGroup_masking");
  groupMasks->setToolTip(tr("Mask or unmask chosen periods and components across the selected stations, with one Undo step."));
  connect(groupMasks, &QAction::triggered, this, [this] {
    if(!session.survey) return;
    const auto names = navigator->selected();
    if(names.empty() || !editGroupMasks(this, *session.survey, names, linkTensorMasksAction->isChecked())) return;
    session.history.recordMasks(tr("Group masking"), names);
    updatePlots(false); refreshAnalysisWindows();
  });
  autoMaskWorkflow = new AutoMaskWorkflow(*this, session.history, plotHandlers, linkTensorMasksAction);
  connect(ui->stationList->model(), &QAbstractItemModel::layoutChanged, this, [this] { updateActionAvailability(); });
  connect(autoMaskWorkflow, &AutoMaskWorkflow::masksApplied, this, [this] { updatePlots(false); refreshAnalysisWindows(); });
  connect(autoMaskWorkflow, &AutoMaskWorkflow::reviewRequested, this, [this] { workspace->openWorkspace("automask"); });
  connect(autoMaskWorkflow, &AutoMaskWorkflow::findingsRequested, this, [this] {
    if(auto *review = qobject_cast<AutoMaskReview *>(workspace->openWorkspace("automask", true)))
      review->analyzeCurrent();
  });
  connect(autoMaskWorkflow, &AutoMaskWorkflow::settingsRequested, this, [this] { workspace->showTF(); ribbon->showPage("Mask settings"); });

  connect(autoMaskWorkflow, &AutoMaskWorkflow::navigateRequested, this,
          [this](int direction) { navigator->step(direction); });
  auto *autoMenu = new QMenu(tr("Auto mask"), this); ui->menuBar->insertMenu(ui->menuData->menuAction(), autoMenu);
  for(const char *name : {"actionAuto_mask_preview", "actionAuto_mask_settings", "actionAuto_masking", "actionAuto_mask_previous", "actionAuto_mask_next",
       "actionAuto_mask_apply", "actionAuto_mask_apply_next", "actionAuto_mask_selected", "actionAuto_mask_check0", "actionAuto_mask_check1",
       "actionAuto_mask_check2", "actionAuto_mask_check3", "actionAuto_mask_check4", "actionAuto_mask_XY", "actionAuto_mask_YX", "actionAuto_mask_Tzx", "actionAuto_mask_Tzy", "actionAuto_mask_pair"})
    autoMenu->addAction(findChild<QAction *>(name));
  auto *reportAction = ui->menuFile->addAction(tr("Export survey report…"));
  reportAction->setObjectName("actionExport_survey_report");
  connect(reportAction, &QAction::triggered, this, &MainWindow::exportSurveyReport);
  mapCoordinateSwitch = new QComboBox(mapControls);
  mapCoordinateSwitch->setObjectName("mapCoordinateSwitch");
  mapCoordinateSwitch->addItems({tr("Lat/Lon"), tr("UTM")});
  mapCoordinateSwitch->setToolTip(tr("Map coordinates only; export coordinates and the UTM origin are preserved."));
  auto *mapSwitchLayout = new QHBoxLayout;
  mapSwitchLayout->addWidget(new QLabel(tr("Map coordinates:"), mapControls));
  mapSwitchLayout->addWidget(mapCoordinateSwitch);
  mapCenterUtm = new QCheckBox(tr("Center UTM"), mapControls);
  mapCenterUtm->setObjectName("mapCenterUtm");
  mapCenterUtm->setEnabled(false);
  mapCenterUtm->setToolTip(tr("Subtract the midpoint of the projected survey bounds. The origin is saved with the survey and shared by maps, reports and exports. The chosen UTM zone is preserved; centering does not change projection distortion."));
  mapSwitchLayout->addWidget(mapCenterUtm);
  mapControlsLayout->addLayout(mapSwitchLayout);
  coordinateInfoLabel = new QLabel(tr("Latitude / longitude (degrees)"), mapControls);
  coordinateInfoLabel->setObjectName("mapCoordinateInfo");
  coordinateInfoLabel->setWordWrap(true);
  coordinateInfoLabel->setTextInteractionFlags(Qt::TextSelectableByMouse | Qt::TextSelectableByKeyboard);
  coordinateInfoLabel->setMaximumHeight(85);
  mapControlsLayout->addWidget(coordinateInfoLabel);
  mapControls->setMaximumHeight(155);
  ui->splitter_3->addWidget(mapControls);
  ui->splitter_3->setCollapsible(ui->splitter_3->indexOf(mapControls), false);
  connect(mapCoordinateSwitch, &QComboBox::currentIndexChanged, this, &MainWindow::updateMap);
  connect(mapCenterUtm, &QCheckBox::toggled, this, [this](bool centered) {
    if(!session.survey) return;
    try {
      const auto geographic = session.survey->geographic_locations();
      const auto settings = session.survey->coordinates().utm ? session.survey->coordinates() :
        SurveyCoordinates::suggested(geographic);
      session.survey->set_coordinates(SurveyCoordinates::calculate(geographic, settings.zone,
                                                            settings.north, centered));
      session.history.recordCoordinates(tr("Center UTM coordinates"));
      updateMap();
      refreshAnalysisWindows();
    } catch(const std::exception &e) {
      const QSignalBlocker blocker(mapCenterUtm);
      mapCenterUtm->setChecked(session.survey->coordinates().centered);
      QMessageBox::warning(this, tr("Map coordinates"), QString::fromUtf8(e.what()));
    }
  });

  setupListContextMenu();

  lastDirectory = QSettings().value("lastDirectory", QDir::homePath()).toString();

  setupTransferFunctionView();
  for(auto *plot: {plot11, plot12, plot21, plot22})
    connect(plot->xAxis, qOverload<const QCPRange &>(&QCPAxis::rangeChanged), this, [this](const QCPRange &range) {
      if(syncingPeriods) return;
      syncingPeriods = true;
      for(auto *other: {plot11, plot12, plot21, plot22}) {
        other->xAxis->setRange(range); other->replot(QCustomPlot::rpQueuedReplot);
      }
      syncingPeriods = false;
      if(viewControls) viewControls->refreshRange();
    });
  workspace = std::make_unique<WorkspaceController>(*this);
  setupRibbon();
  workspace->activateWorkspace();
  for(auto *plot: {plot11, plot12}) for(auto *rect: plot->axisRects())
    connect(rect->axis(QCPAxis::atLeft), qOverload<const QCPRange &>(&QCPAxis::rangeChanged), this,
            [this] { viewControls->refreshRange(); });
  this->showMaximized();
}

void MainWindow::setupTransferFunctionView()
{
  tfView = new QWidget;
  tfView->setObjectName("transferFunctionView");
  tfView->setSizePolicy(ui->splitter_4->sizePolicy());
  ui->splitter_5->replaceWidget(ui->splitter_5->indexOf(ui->splitter_4), tfView);
  auto *layout = new QVBoxLayout(tfView);
  layout->setContentsMargins(0, 0, 0, 0); layout->setSpacing(0);
  stationHeading = new QLabel(tr("No station selected"), tfView);
  stationHeading->setObjectName("tfStationName");
  stationHeading->setTextFormat(Qt::PlainText);
  stationHeading->setAlignment(Qt::AlignCenter);
  stationHeading->setMargin(5);
  stationHeading->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Fixed);
  auto font = stationHeading->font(); font.setBold(true);
  if(font.pointSizeF() > 0) font.setPointSizeF(font.pointSizeF() + 2);
  stationHeading->setFont(font);
  layout->addWidget(stationHeading);
  layout->addWidget(autoMaskWorkflow->reviewBanner());
  layout->addWidget(ui->splitter_4, 1);
  ui->splitter_2->setOrientation(Qt::Vertical);
  ui->splitter->setOrientation(Qt::Vertical);
  for(int i = 0; i < 2; ++i) plotHandlers[i]->set_split_components(true);
  for(int column = 0; column < 2; ++column) {
    auto *margins = new QCPMarginGroup(plot11);
    for(auto *plot: {plot11, plot12})
      plot->axisRect(column)->setMarginGroup(QCP::msLeft | QCP::msRight, margins);
  }
  static_cast<PhaseTensorPlot *>(plotHandlers[3].get())->set_ellipse_mode(true);
  static_cast<TipperPlot *>(plotHandlers[2].get())->set_arrow_mode(true);
  ui->splitter_4->setSizes({650, 350});
  ui->splitter_2->setSizes({350, 300});
  ui->splitter->setSizes({170, 180});
}

void MainWindow::updateActionAvailability()
{
  const bool hasData = session.survey && session.survey->n_stations();
  for(auto *action : surveyActions) action->setEnabled(hasData);
  const bool selected = hasData && !ui->stationList->selectedItems().isEmpty();
  for(const auto *name : {"actionGroup_masking", "actionStation_markers"})
    if(auto *action = findChild<QAction *>(name)) action->setEnabled(selected);
  if(auto *action = findChild<QAction *>("actionSelect_same_marker"))
    action->setEnabled(hasData && ui->stationList->currentItem());
  ui->actionSave_project->setEnabled(bool(session.survey));
  ui->actionSave_as_PDF->setEnabled(hasData && ui->stationList->currentItem());
  if(autoMaskWorkflow) {
    autoMaskWorkflow->setSelection(navigator->selected(), ui->stationList->currentIndex().row(),
                                   ui->stationList->topLevelItemCount());
  }
}

void MainWindow::exportSurveyReport()
{
  if(!session.survey) { QMessageBox::information(this, tr("Survey report"), tr("Load a survey first.")); return; }
  SurveyReport::Options options;
  options.errorBars = ui->actionShow_error_bars->isChecked();
  const auto plots = currentPlotOptions();
  options.phaseWrap = plots.phaseWrap;
  options.tipperArrows = true;
  options.mapLayers = mapBackground->layers();
  auto *map = workspace->reportMap();
  if(map) {
    options.mapSettings = map->displaySettings();
    options.useMapSettings = true;
  }
  options.components = plots.componentVisible;
  for(unsigned i = 0; i < options.axes.size() && i < plots.axes.size(); ++i)
    options.axes[i] = {plots.axes[i].autoscale, plots.axes[i].lower, plots.axes[i].upper};
  const auto *selected = ui->responsesList->currentItem();
  SurveyReport::show_dialog(this, *session.survey, session.responses, selected ? selected->toolTip() : QString(), options, lastDirectory);
  QSettings().setValue("lastDirectory", lastDirectory);
}

void MainWindow::rememberDirectory(const QString &path)
{
  if(path.isEmpty())
    return;

  const QFileInfo info(path);
  const QString dir = info.isDir() ? info.absoluteFilePath() : info.absolutePath();
  if(dir.isEmpty())
    return;

  lastDirectory = dir;
  QSettings().setValue("lastDirectory", lastDirectory);
}

ProjectFile::PlotOptions MainWindow::currentPlotOptions() const
{
  ProjectFile::PlotOptions options;
  options.style = viewControls->style();
  options.period = periodRange;
  options.errorBars = ui->actionShow_error_bars->isChecked();
  for(unsigned i = 0; i < 2; ++i) {
    const auto range = plotHandlers[i]->fixed_y_axis_range(true);
    options.diagonals[i] = {plotHandlers[i]->y_axis_autoscale(true), range.lower, range.upper};
  }
  options.rhoPlus = rhoPlusAction->isChecked();
  options.rhoPlusGridDensity = rhoPlusOptions.intervalsPerDecade;
  options.linkTensorMasks = linkTensorMasksAction->isChecked();
  for(unsigned i = 0; i < plotHandlers.size(); ++i)
    options.componentVisible[i] = plotHandlers[i]->component_visibility();
  options.axes.reserve(plotHandlers.size());

  for(const auto &plot: plotHandlers)
  {
    const QCPRange range = plot->fixed_y_axis_range();
    options.axes.push_back({plot->y_axis_autoscale(), range.lower, range.upper});
  }
  options.phaseWrap = ui->actionPhase_wrap->isChecked();
  options.showStationNames = ui->actionShow_station_names->isChecked();
  return options;
}

void MainWindow::applyPlotOptions(const ProjectFile::PlotOptions &options)
{
  viewControls->setStyle(options.style);
  applyViewStyle();
  periodRange = options.period;
  if(!std::isfinite(periodRange.lower) || !std::isfinite(periodRange.upper) || periodRange.lower <= 0. ||
     !QCPRange::validRange(periodRange.lower, periodRange.upper) || periodRange.lower >= periodRange.upper)
    periodRange = {};
  for(unsigned i = 0; i < 2; ++i) {
    plotHandlers[i]->set_y_axis_range(options.diagonals[i].lower, options.diagonals[i].upper, true);
    plotHandlers[i]->set_y_axis_autoscale(options.diagonals[i].automatic, true);
  }
  const QSignalBlocker errorsBlock(ui->actionShow_error_bars);
  ui->actionShow_error_bars->setChecked(options.errorBars);
  for(auto &plot: plotHandlers) plot->set_error_bars_visible(options.errorBars);
  const QSignalBlocker rhoPlusBlock(rhoPlusAction);
  rhoPlusAction->setChecked(options.rhoPlus);
  rhoPlusOptions.intervalsPerDecade = options.rhoPlusGridDensity >= 4 && options.rhoPlusGridDensity <= 48 ? options.rhoPlusGridDensity : 12;
  linkTensorMasksAction->setChecked(options.linkTensorMasks);
  const QSignalBlocker phaseBlock(ui->actionPhase_wrap);
  const QSignalBlocker namesBlock(ui->actionShow_station_names);
  const size_t nAxes = std::min(options.axes.size(), plotHandlers.size());
  for(size_t i = 0; i < nAxes; ++i)
  {
    plotHandlers[i]->set_y_axis_range(options.axes[i].lower, options.axes[i].upper);
    plotHandlers[i]->set_y_axis_autoscale(options.axes[i].autoscale);
  }

  for(size_t i = nAxes; i < plotHandlers.size(); ++i) plotHandlers[i]->set_y_axis_autoscale(true);
  ui->actionPhase_wrap->setChecked(options.phaseWrap);
  ui->actionShow_station_names->setChecked(options.showStationNames);
  {
    const QSignalBlocker block(mapStationNames);
    mapStationNames->setChecked(options.showStationNames);
  }
  static_cast<PhasePlot *>(plotHandlers[1].get())->set_phase_wrap(options.phaseWrap);
  mapHandler->set_station_names_visible(options.showStationNames);
  for(unsigned i = 0; i < plotHandlers.size(); ++i)
    plotHandlers[i]->set_component_visibility(options.componentVisible[i]);
}

MainWindow::~MainWindow()
{
  workspace->clearWorkspace();
  workspace.reset();
  delete ui;
}

void MainWindow::on_actionLoad_EDI_triggered()
{
  const auto files = QFileDialog::getOpenFileNames(this, tr("Select EDI files"), lastDirectory, tr("EDI files (*.edi)"));
  if(files.isEmpty()) return;
  QString surveyName;
  if(!session.survey) {
    bool accepted = false;
    surveyName = QInputDialog::getText(this, tr("New survey"), tr("Survey name:"), QLineEdit::Normal, "Survey", &accepted);
    if(!accepted) return;
  }
  rememberDirectory(files.first());
  try {
    // Parse and review a copy: cancellation or a failed file leaves the open project intact.
    auto candidate = session.survey ? std::make_shared<MTSurveyData>(*session.survey) : std::make_shared<MTSurveyData>(surveyName.toStdString());
    const auto oldNames = candidate->get_stations_names();
    const std::set<std::string> existing(oldNames.begin(), oldNames.end());
    std::vector<std::string> paths;
    for(const auto &file: files) paths.push_back(file.toStdString());
    const auto duplicates = candidate->load_from_edi(paths);
    std::set<std::string> incoming;
    for(const auto &name: candidate->get_stations_names()) if(!existing.count(name)) incoming.insert(name);
    if(!reviewEDIImport(this, *candidate, incoming, duplicates)) return;
    if(session.survey) { session.survey->restore(*candidate); session.history.recordStations(tr("Import EDI stations"), incoming); }
    else { session.survey = std::move(candidate); session.history.reset(session.survey); }
    session.path.clear();
    setWindowTitle(tr("MT Survey [%1]").arg(QString::fromStdString(session.survey->get_survey_name())));
    navigator->rebuild(*session.survey, false);
    updateMap();
    refreshAnalysisWindows();
    if(ui->stationList->topLevelItemCount()) ui->stationList->setCurrentItem(ui->stationList->topLevelItem(0));
  } catch(const std::exception &error) {
    QMessageBox::critical(this, tr("EDI import"), QString::fromUtf8(error.what()));
  }
}

void MainWindow::syncTopography()
{
  const auto &terrain = session.survey->topography();
  mapBackground->setTopography(terrain);
  topographyVisible->setEnabled(bool(terrain.grid));
  topographyVisible->setChecked(terrain.grid && terrain.style.visible);
}

void MainWindow::refreshTopography()
{
  syncTopography();
  ui->mapPlot->replot();
  // Toggling a loaded raster does not require recomputing fits or rebuilding
  // any station overlays. Hidden tabs use the same state on their next paint.
  for(auto *background : findChildren<MapBackground *>()) {
    if(background == mapBackground) continue;
    background->setTopography(session.survey->topography());
    if(background->parentPlot()->isVisible()) background->parentPlot()->replot();
  }
}

void MainWindow::updateMap()
{
  if(!session.survey) return;
  const auto geographic = session.survey->geographic_locations();
  SurveyCoordinates view;
  std::vector<std::array<double, 3>> locations;
  try {
    if(mapCoordinateSwitch->currentIndex() == 1 && !geographic.empty()) {
      view = session.survey->coordinates();
      if(!view.utm) {
        std::vector<std::array<double, 3>> valid;
        std::copy_if(geographic.begin(), geographic.end(), std::back_inserter(valid), SurveyCoordinates::validForUTM);
        view = SurveyCoordinates::suggested(valid);
      }
    }
    locations = view.transform(geographic, SurveyCoordinates::InvalidPosition::MarkMissing);
  } catch(const std::runtime_error &error) {
    // Imports and undo may replace the survey while the map is in UTM mode.
    // Always replace the previous map's position cache, even without a usable zone.
    view = {};
    locations = geographic;
    const QSignalBlocker blocker(mapCoordinateSwitch);
    mapCoordinateSwitch->setCurrentIndex(0);
    QMessageBox::warning(this, tr("Map coordinates"), QString::fromUtf8(error.what()));
  }
  mapCoordinates = view;
  {
    const QSignalBlocker blocker(mapCenterUtm);
    mapCenterUtm->setEnabled(view.utm);
    mapCenterUtm->setChecked(session.survey->coordinates().centered);
  }
  mapBackground->setCoordinates(view);
  syncTopography();
  const auto &coordinates = view.utm ? view : session.survey->coordinates();
  mapHandler->set_coordinate_labels(view.utm, view.centered);
  coordinateInfoLabel->setText(coordinates.utm ?
    tr("WGS84 / UTM %1%2\nOrigin E: %3 m\nOrigin N: %4 m")
      .arg(coordinates.zone).arg(coordinates.north ? "N" : "S")
      .arg(coordinates.origin_easting, 0, 'f', 3).arg(coordinates.origin_northing, 0, 'f', 3) :
    tr("Latitude / longitude (degrees)"));
  coordinateInfoLabel->setToolTip(QString::fromStdString(coordinates.description()));
  mapHandler->set_data(locations, *session.survey);
  workspace->syncCentralMap(true);
  on_stationList_itemSelectionChanged();
  if(auto *view = workspace->activeAnalysis()) view->setSharedMapActive(true, mapCoordinates);
}

void MainWindow::updatePlots(bool rescaleAxes)
{
  // Designer-connected actions can fire while the plots are being constructed.
  if(!rhoPlusOverlay) return;
  updateActionAvailability();
  rhoPlusOverlay->hide();
  QTreeWidgetItem* item = ui->stationList->currentItem();
  if(auto *view = workspace ? workspace->activeAnalysis() : nullptr) view->selectStation(navigator->current());
  if(stationHeading) {
    stationHeading->setText(item ? item->text(0) : tr("No station selected"));
    stationHeading->setToolTip(stationHeading->text());
  }
  if(autoMaskWorkflow) autoMaskWorkflow->setData(session.survey, item ? item->text(0) : QString());
  if(item == nullptr) {
    ui->label->setText(tr("Stations (%1)").arg(session.survey ? session.survey->n_stations() : 0));
    ui->statusBar->clearMessage();
    for(auto &plot: plotHandlers) plot->clear_observed_data();
    rhoPlusOverlay->update(nullptr,rhoPlusAction->isChecked(),ui->actionPhase_wrap->isChecked(),
      plotHandlers[0]->component_visibility(),plotHandlers[1]->component_visibility(),rhoPlusOptions);
    return;
  }

  MTStationData& data = session.survey->get_station_data(item->text(0).toStdString());
  for(auto &ph: plotHandlers) {
    ph->clear_predicted_data();
    ph->set_observed_data(data, rescaleAxes);
  }
  ui->label->setText(tr("Stations (%1):").arg(session.survey->n_stations()));

  // Display calculated responses if any were loaded
  QListWidgetItem* resp_item = ui->responsesList->currentItem();
  if(resp_item != nullptr)
  {
    auto it = session.responses.find(resp_item->toolTip().toStdString());
    if(it != session.responses.end())
    {
      MTSurveyData &survey = it->second;
      if(survey.is_station_present(item->text(0).toStdString()))
      {
        MTStationData& resp_data = survey.get_station_data(item->text(0).toStdString());

        for(auto &ph: plotHandlers)
          ph->set_predicted_data(resp_data);

        const auto fit = FitStatistics::station(data, survey);
        ui->label->setText(fit.count ? tr("nRMS %1  ·  Matched values %2").arg(fit.rms(), 0, 'g', 5).arg(fit.count)
                                    : tr("nRMS · no matching data"));
      }
      else
        ui->label->setText(tr("No response for this station"));
    }
  }

  ui->statusBar->showMessage("# frequencies: " + QString("%1").arg(data.frequencies().size()) +
                             "\t\t\t# path: " + data.file_path().c_str());
  rhoPlusOverlay->update(&data,rhoPlusAction->isChecked(),ui->actionPhase_wrap->isChecked(),
    plotHandlers[0]->component_visibility(),plotHandlers[1]->component_visibility(),rhoPlusOptions);
  if(rescaleAxes && periodRange.automatic && !data.frequencies().empty()) {
    const auto bounds = std::minmax_element(data.frequencies().begin(), data.frequencies().end());
    if(*bounds.first > 0. && std::isfinite(*bounds.second))
      plot11->xAxis->setRange(.5 / *bounds.second, 2. / *bounds.first);
  }
  if(!periodRange.automatic) plot11->xAxis->setRange(periodRange.lower, periodRange.upper);
  if(viewControls) viewControls->refreshRange();
}

void MainWindow::stationSelected(const QCPDataSelection &selection)
{
  if(selection.isEmpty()) return;
  const auto name = QString::fromStdString(mapHandler->station_name(selection.dataRange().begin()));
  navigator->select(name);
  // The list owns the selection. A subsequent click on this point must still
  // work after the user navigates elsewhere in the table.
  ui->mapPlot->graph(0)->setSelection(QCPDataSelection());
}

void MainWindow::maskDataType(bool on)
{
  const std::string station_name = pointedItem->text(0).toStdString();
  QAction* action = qobject_cast<QAction*>(sender());
  const RealDataType type = static_cast<RealDataType>(action->data().toInt());

  for(auto target: MTStationData::mask_edit_types(type, linkTensorMasksAction->isChecked()))
    session.survey->get_station_data(station_name).mask_type(target, on);
  session.history.recordMasks(tr("Edit component masks"), {station_name});

  updatePlots();
  refreshAnalysisWindows();
}

void MainWindow::deleteStations()
{
  const auto selected = ui->stationList->selectedItems();
  if(selected.isEmpty() || !session.survey) return;
  SurveyHistory::Names removed;
  for(const auto *item : selected) removed.insert(item->text(0).toStdString());
  for(const auto &name : removed) session.survey->remove_station(name);
  session.history.recordStations(tr("Delete %n station(s)", nullptr, selected.size()), removed);
  restoreSurveyView();
}

void MainWindow::restoreSurveyView()
{
  navigator->rebuild(*session.survey, true);
  updateMap(); updatePlots(false); refreshAnalysisWindows();
}

void MainWindow::renameStation()
{
  QTreeWidgetItem* item = ui->stationList->currentItem();

  if(!item || !session.survey) return;
  bool ok;
  QString newName = QInputDialog::getText(this, tr("Name"),
                                          tr("New name:"), QLineEdit::Normal,
                                          item->text(0), &ok);
  if (ok && !newName.isEmpty())
  {
    try {
      const auto oldName = item->text(0).toStdString();
      session.survey->rename_station(oldName, newName.toStdString());
      { const QSignalBlocker block(ui->stationList); item->setText(0, newName); }
      session.history.recordRename(tr("Rename station"), oldName, newName.toStdString());
      updateMap();
      updatePlots(false);
      refreshAnalysisWindows();
    } catch(const std::exception &e) {
      QMessageBox::warning(this,tr("Rename station"),QString::fromUtf8(e.what()));
    }
  }
}

void MainWindow::on_actionSave_project_triggered()
{
  saveProject();
}

bool MainWindow::saveProject()
{
  if(!session.survey) return false;
  QString path = session.path;
  if(path.isEmpty()) {
    QFileDialog chooser(this, tr("Save project"), lastDirectory, tr("Project file (*.mtd)"));
    chooser.setAcceptMode(QFileDialog::AcceptSave);
    chooser.setDefaultSuffix("mtd");
    if(chooser.exec() != QDialog::Accepted || chooser.selectedFiles().isEmpty()) return false;
    path = chooser.selectedFiles().first();
    // Qt has only confirmed replacement of the exact selected path.
    if(!path.endsWith(".mtd", Qt::CaseInsensitive)) {
      path += ".mtd";
      if(QFileInfo::exists(path) && QMessageBox::question(this, tr("Save project"),
          tr("Replace the existing project %1?").arg(path), QMessageBox::Yes | QMessageBox::No,
          QMessageBox::No) != QMessageBox::Yes) return false;
    }
  }
  try {
    session.save(path, currentPlotOptions(), workspace->saveWorkspace());
    rememberDirectory(path);
    return true;
  } catch(const std::exception &error) {
    QMessageBox::critical(this, tr("Save project"), QString::fromUtf8(error.what()));
    return false;
  }
}

bool MainWindow::confirmReplacement()
{
  if(!session.survey || !session.modified(currentPlotOptions(), workspace->saveWorkspace())) return true;
  QMessageBox prompt(QMessageBox::Question, tr("Unsaved changes"),
    tr("Save changes to %1?").arg(session.path.isEmpty() ? windowTitle() : QFileInfo(session.path).fileName()),
    QMessageBox::Save | QMessageBox::Discard | QMessageBox::Cancel, this);
  prompt.setTextFormat(Qt::PlainText);
  prompt.setObjectName("unsavedProject");
  prompt.setDefaultButton(QMessageBox::Save);
  prompt.setEscapeButton(QMessageBox::Cancel);
  const auto answer = prompt.exec();
  return answer == QMessageBox::Discard || (answer == QMessageBox::Save && saveProject());
}

void MainWindow::closeEvent(QCloseEvent *event)
{
  if(confirmReplacement()) QMainWindow::closeEvent(event);
  else event->ignore();
}

void MainWindow::on_actionLoad_project_triggered()
{
  openProject(QFileDialog::getOpenFileName(this, tr("Open project file"), lastDirectory, tr("Project file (*.mtd)")));
}

void MainWindow::openProject(const QString &path)
{
  if(path.isEmpty() || !confirmReplacement()) return;

  ProjectFile::Contents loaded;
  try {
    loaded = ProjectFile::load(path);
  } catch(const std::exception &error) {
    QMessageBox::critical(this, tr("Load project"), tr("Failed to load project file.\n%1").arg(QString::fromUtf8(error.what())));
    return;
  }
  workspace->clearWorkspace();
  {
    const QSignalBlocker stations(ui->stationList), coordinates(mapCoordinateSwitch);
    ui->stationList->clear();
    mapCoordinateSwitch->setCurrentIndex(0);
  }
  session.replace(path, loaded);
  applyPlotOptions(loaded.plots);
  rememberDirectory(path);
  setWindowTitle(tr("MT Survey [%1]").arg(QString::fromStdString(session.survey->get_survey_name())));
  createResponsesList();
  restoreSurveyView();
  workspace->restoreWorkspace(loaded.workspace);
  session.rememberSavedView(currentPlotOptions(), workspace->saveWorkspace());
}

void MainWindow::on_stationList_currentItemChanged(QTreeWidgetItem *, QTreeWidgetItem *)
{
  updatePlots();
}

void MainWindow::on_stationList_itemChanged(QTreeWidgetItem *item, int column)
{
  if(column != 0 || !session.survey) return;
  const QSignalBlocker blocker(ui->stationList);
  const auto state = item->checkState(0);
  auto selection = ui->stationList->selectedItems();
  if(!item->isSelected()) selection.append(item);
  for(auto *station : selection) {
    station->setCheckState(0, state);
    session.survey->set_active_flag(station->text(0).toStdString(), state == Qt::Checked);
  }

  session.history.recordActivity(tr("Enable / disable stations"));
  updatePlots();
  refreshAnalysisWindows();
}

void MainWindow::on_actionDecimate_triggered()
{
  if(session.survey == nullptr)
    return;

  session.survey->decimate();
  navigator->updateDetails(*session.survey);
  session.history.recordDecimation(tr("Decimate periods"));
  updatePlots();
  refreshAnalysisWindows();
}

void MainWindow::on_stationList_itemSelectionChanged()
{
  updateActionAvailability();
  if(!session.survey) return;
  std::vector<std::array<double, 3>> geographic;

  auto selection = ui->stationList->selectedItems();
  for(auto sitem: selection)
    geographic.push_back(session.survey->get_station_data(sitem->text(0).toStdString()).position());

  mapHandler->set_selected_points(mapCoordinates.transform(geographic, SurveyCoordinates::InvalidPosition::MarkMissing));
}

void MainWindow::on_actionExport_in_GoFEM_triggered()
{
  if(session.survey == nullptr)
    return;

  ExportGOFEMDialog dialog(*session.survey,this);
  if(dialog.exec()!=QDialog::Accepted) return;
  try {
    const auto path=saveSurveyExport(this,dialog.exportPreview().result(),SurveyExport::Format::GoFEM,lastDirectory);
    if(!path.isEmpty())rememberDirectory(path);
  } catch(const std::exception &e) { QMessageBox::warning(this,tr("Export data"),QString::fromUtf8(e.what())); }
}

void MainWindow::on_actionExport_native_MT_triggered()
{
  if(session.survey == nullptr) return;
  ExportNativeMTDialog dialog(*session.survey, lastDirectory, this);
  if(dialog.exec() == QDialog::Accepted) rememberDirectory(dialog.exportedFile());
}

void MainWindow::on_actionConvert_UTM_triggered()
{
  if(session.survey == nullptr) return;
  try {
    SurveyCoordinatesDialog dialog(*session.survey, this);
    if(dialog.exec() == QDialog::Accepted) {
      session.history.recordCoordinates(tr("UTM projection"));
      const QSignalBlocker blocker(mapCoordinateSwitch);
      mapCoordinateSwitch->setCurrentIndex(1);
      updateMap();
      refreshAnalysisWindows();
    }
  } catch(const std::exception &e) {
    QMessageBox::warning(this, tr("Coordinate conversion"), QString::fromUtf8(e.what()));
  }
}

void MainWindow::on_actionGeographic_coordinates_triggered()
{
  if(session.survey == nullptr) return;
  mapCoordinateSwitch->setCurrentIndex(0);
}

void MainWindow::on_actionSet_error_floor_triggered()
{
  if(!session.survey) return;
  ErrorFloorDialog dialog(*session.survey, this);
  if(dialog.exec() != QDialog::Accepted) return;
  session.survey->set_error_floor(dialog.options());
  if(!session.history.recordErrorFloor(tr("Error floors"))) return;
  updatePlots();
  refreshAnalysisWindows();
}

void MainWindow::on_actionShow_error_bars_toggled(bool on)
{
  if(plotHandlers.empty()) return;
  for(auto &plot: plotHandlers)
    plot->set_error_bars_visible(on);

  for(auto *plot: {plot11, plot12, plot21, plot22})
    plot->replot(QCustomPlot::rpQueuedReplot);
}

void MainWindow::on_actionPhase_wrap_toggled(bool on)
{
  if(plotHandlers.size() > 1)
  {
    if(auto *phasePlot = dynamic_cast<PhasePlot*>(plotHandlers[1].get()))
      phasePlot->set_phase_wrap(on);
  }

  updatePlots();
}

void MainWindow::on_actionShow_station_names_toggled(bool on)
{
  const QSignalBlocker block(mapStationNames);
  mapStationNames->setChecked(on);
  mapHandler->set_station_names_visible(on);
}

void MainWindow::on_stationList_customContextMenuRequested(const QPoint &pos)
{
  pointedItem = ui->stationList->itemAt(pos);
  if(pointedItem)
  {
    std::set<RealDataType> types = session.survey->get_active_types(pointedItem->text(0).toStdString());

    for(auto action: listContextActions)
    {
      RealDataType type = static_cast<RealDataType>(action->data().toInt());
      if(types.find(type) == types.end())
        action->setChecked(false);
      else
        action->setChecked(true);
    }

    listContextMenu->exec(ui->stationList->viewport()->mapToGlobal(pos));
  }
}

void MainWindow::setupListContextMenu()
{
  listContextMenu = new QMenu(this);
  QMenu* mask_menu = listContextMenu->addMenu(tr("Mask"));
  listContextMenu->addAction(findChild<QAction *>("actionGroup_masking"));
  listContextMenu->addAction(findChild<QAction *>("actionAuto_masking"));
  auto *markers = listContextMenu->addAction(tr("Station markers…"));
  markers->setObjectName("actionStation_markers");
  markers->setToolTip(tr("Choose a map symbol, color, size and legend label for the selected rows. Ctrl-click or Shift-click to select several stations."));
  connect(markers, &QAction::triggered, this, [this] {
    if(!session.survey) return;
    const auto names = navigator->selected();
    const auto marker = editStationMarkers(this, *session.survey, names);
    if(!marker) return;
    session.survey->set_station_markers(names, *marker);
    const auto refresh = [this] {
      navigator->updateDetails(*session.survey);
      mapHandler->set_markers(*session.survey);
      refreshAnalysisWindows();
    };
    if(session.history.recordMarkers(tr("Change station markers"), names, refresh)) refresh();
  });
  auto *same = listContextMenu->addAction(tr("Select same marker"));
  same->setObjectName("actionSelect_same_marker");
  same->setToolTip(tr("Select all stations with the current station's marker and legend label."));
  connect(same, &QAction::triggered, this, [this] {
    if(session.survey) navigator->selectMatchingMarker(*session.survey);
  });
  ui->menuCoordinates->addAction(markers);
  ui->menuCoordinates->addAction(same);
  listContextMenu->addSeparator();
  auto *remove = listContextMenu->addAction(tr("Delete"), this, &MainWindow::deleteStations);
  remove->setObjectName("actionDelete_stations");
  remove->setIcon(commandIcon("delete"));
  remove->setToolTip(tr("Delete all selected stations. Undo restores them together."));
  listContextMenu->addAction(tr("Rename"), this, &MainWindow::renameStation);

  std::vector<RealDataType> types = {RealZxx, RealZxy, RealZyx, RealZyy,
                                     RealTzx, RealTzy,
                                     PTxx, PTxy, PTyx, PTyy};
  for(auto type: types)
  {
    const auto type_name = QString::fromStdString(FitStatistics::component_name(type));
    QAction* action = mask_menu->addAction(type_name);
    action->setCheckable(true);
    action->setChecked(true);
    action->setData(int(type));
    connect(action, &QAction::triggered, this, &MainWindow::maskDataType);

    listContextActions.push_back(action);
  }
}

void MainWindow::on_actionActivate_masking_mode_toggled(bool on)
{
  for(auto &plot: plotHandlers)
    plot->set_masking_mode(on);
}

void MainWindow::on_actionSave_as_PDF_triggered()
{
  QTreeWidgetItem* item = ui->stationList->currentItem();

  if(!item)
    return;

  QString sname = item->text(0);

  QString exportFile = QFileDialog::getSaveFileName(
        this,
        "Save image",
        lastDirectory + "/" + sname + ".png",
        "Image file (*.png)");

  if(exportFile.length() == 0)
    return;

  rememberDirectory(exportFile);

  if(!tfView->grab().save(exportFile, "PNG"))
    QMessageBox::warning(this, tr("Export"), tr("Could not save the image."));
}

void MainWindow::on_actionPlot_axis_ranges_triggered()
{
  workspace->showTF();
  if(ribbon) ribbon->showPage("TF appearance");
  if(viewControls) viewControls->refreshRange();
}

void MainWindow::on_actionLoad_responses_triggered()
{
  const auto detect = tr("Auto-detect responses (*.txt *.data *.dat *.gofem)");
  const auto gofem = tr("GoFEM responses (*)");
  const auto native = tr("Native MT responses (*)");
  QString selected = detect;
  const auto files = QFileDialog::getOpenFileNames(this, tr("Open computed responses"), lastDirectory,
    QStringList{detect, gofem, native, tr("Auto-detect all files (*)")}.join(";;"), &selected);
  const auto format = selected == gofem ? MTResponseData::Format::GoFEM :
                      selected == native ? MTResponseData::Format::Native : MTResponseData::Format::Auto;
  loadResponseFiles(files, format);
}

void MainWindow::loadResponseFiles(const QStringList &files, MTResponseData::Format format)
{
  if(files.isEmpty()) return;
  rememberDirectory(files.front());
  QStringList errors;
  QListWidgetItem *selected = nullptr;
  auto sorted = files;
  sorted.sort();
  {
    const QSignalBlocker blocker(ui->responsesList);
    for(const auto &file: sorted) {
      const QString path = QFileInfo(file).absoluteFilePath();
      try {
        MTSurveyData responses;
        responses.load_responses(path.toStdString(), format);
        session.addResponse(path.toStdString(), std::move(responses));

        QListWidgetItem *item = nullptr;
        for(int i = 0; i < ui->responsesList->count(); ++i)
          if(ui->responsesList->item(i)->toolTip() == path)
            item = ui->responsesList->item(i);
        if(!item) {
          item = new QListWidgetItem(FileLabels::fileName(path), ui->responsesList);
          item->setToolTip(path);
        }
        selected = item;
      } catch(const std::exception &e) {
        errors.push_back(path + "\n" + QString::fromUtf8(e.what()));
      }
    }
    if(selected) ui->responsesList->setCurrentItem(selected);
  }
  if(selected) ui->responsesToggle->setChecked(true);
  updatePlots();
  if(!errors.isEmpty())
    QMessageBox::warning(this, tr("Load responses"), errors.join("\n\n"));
  refreshAnalysisWindows();
}

void MainWindow::on_actionFit_statistics_triggered() { workspace->openWorkspace("fit"); }

void MainWindow::refreshAnalysisWindows()
{
  updateActionAvailability();
  if(workspace) workspace->refresh();
}

MainWindow *MainWindow::openSurveyCopy(std::shared_ptr<MTSurveyData> data)
{
  auto *window = new MainWindow;
  window->setAttribute(Qt::WA_DeleteOnClose);
  window->setObjectName("resampledSurveyWindow");
  window->session.survey = std::move(data);
  window->session.history.reset(window->session.survey);
  window->session.responses = session.responses;
  window->lastDirectory = lastDirectory;
  window->session.path.clear();
  window->applyPlotOptions(currentPlotOptions());
  window->navigator->rebuild(*window->session.survey, false); window->createResponsesList(); window->updateMap();
  if(window->ui->stationList->topLevelItemCount()) window->ui->stationList->setCurrentItem(window->ui->stationList->topLevelItem(0));
  const auto name = QString::fromStdString(window->session.survey->get_survey_name()).trimmed();
  window->setWindowTitle(tr("EDITools — %1").arg(name.isEmpty() ? tr("Survey copy") : name));
  window->show();
  return window;
}

void MainWindow::on_actionPeriod_maps_triggered() { workspace->openWorkspace("map"); }

void MainWindow::createResponsesList()
{
  const QSignalBlocker blocker(ui->responsesList);
  ui->responsesList->clear();
  for(const auto &response: session.responses) {
    const QString path = QString::fromStdString(response.first);
    auto *item = new QListWidgetItem(FileLabels::fileName(path), ui->responsesList);
    item->setToolTip(path);
  }
  if(ui->responsesList->count())
    ui->responsesList->setCurrentRow(ui->responsesList->count() - 1);
  ui->responsesToggle->setChecked(ui->responsesList->count() > 0);
}

void MainWindow::on_responsesList_currentRowChanged(int /*currentRow*/)
{
  updatePlots();
}

void MainWindow::on_actionAbout_EDI_Tools_triggered()
{
    QMessageBox::about(
        this,
        tr("About EDITools"),
        QStringLiteral("<h3>EDITools v%1</h3>"
        "<p><b>Creator:</b> Alexander Grayver</p>"
        "<p><b>License:</b> GNU GPL 3.0</p>")
            .arg(QCoreApplication::applicationVersion().toHtmlEscaped()));
}
