#include "app/WorkspaceController.h"
#include "ui/masking/AutoMaskDialog.h"
#include "ui/masking/AutoMaskWorkflow.h"
#include "ui/analysis/FitStatisticsWindow.h"
#include "ui/analysis/CausalityWindow.h"
#include "ui/analysis/ImpedanceAnalysisWindows.h"
#include "ui/analysis/PeriodLayoutWindow.h"
#include "ui/analysis/PeriodMapWindow.h"
#include "ui/analysis/PolarityWindow.h"
#include "ui/analysis/profile/ProfileWindow.h"
#include "ui/analysis/StationComparisonWindow.h"
#include "ui/maps/MapBackground.h"
#include "ui/workspace/SurveyHistory.h"
#include "ui/workspace/WorkspaceTabs.h"
#include "ui/workspace/WorkspaceView.h"
#include "app/MainWindow.h"
#include "app/StationNavigator.h"
#include "ui_MainWindow.h"
#include <QAbstractButton>
#include <QFileDialog>
#include <QHeaderView>
#include <QStyle>
#include <QJsonArray>
#include <QMessageBox>
#include <QRegularExpression>
#include <QStackedWidget>
#include <QStatusBar>
#include <algorithm>
#include <iterator>

namespace {
struct WorkspaceKind {
  const char *id;
  const char *title;
};
const WorkspaceKind kinds[]{
    {"profile", QT_TR_NOOP("2D profile")},       {"map", QT_TR_NOOP("Period map")},
    {"fit", QT_TR_NOOP("Fit statistics")},       {"comparison", QT_TR_NOOP("Station comparison")},
    {"validity", QT_TR_NOOP("Rho+ validity")},   {"average", QT_TR_NOOP("Survey average")},
    {"polarity", QT_TR_NOOP("Polarity review")}, {"periods", QT_TR_NOOP("Period layout")},
    {"causality", QT_TR_NOOP("Causality")},       {"automask", QT_TR_NOOP("Auto-mask review")}};
} // namespace

WorkspaceController::WorkspaceController(MainWindow &window) : host(window), ui(window.ui) {
  sharedMapHost = new QStackedWidget;
  sharedMapHost->setObjectName("sharedMapHost");
  sharedMapHost->setSizePolicy(ui->mapPlot->sizePolicy());
  const int mapIndex = ui->splitter_3->indexOf(ui->mapPlot);
  ui->splitter_3->replaceWidget(mapIndex, sharedMapHost);
  sharedMapHost->addWidget(ui->mapPlot);
  ui->splitter_3->setStretchFactor(mapIndex, 3);
  workspaces = new WorkspaceTabs;
  ui->splitter_5->replaceWidget(ui->splitter_5->indexOf(host.tfView), workspaces);
  ui->splitter_5->setStretchFactor(0, 0);
  ui->splitter_5->setStretchFactor(1, 1);
  ui->splitter_5->setCollapsible(0, false);
  // Reserve the initial table width only once. The splitter stays draggable,
  // and a saved project's splitter position takes precedence on restore.
  const auto margins = ui->stationsPanel->layout()->contentsMargins();
  const int panelWidth = ui->stationList->header()->length() + 2 * ui->stationList->frameWidth() +
                         margins.left() + margins.right() +
                         ui->stationList->style()->pixelMetric(QStyle::PM_ScrollBarExtent);
  ui->splitter_5->setSizes({panelWidth, qMax(1, host.width() - panelWidth)});
  workspaces->addView(host.tfView, "tf", tr("TF view"), "tf");
  connect(workspaces, &QTabWidget::currentChanged, this, [this] { activateWorkspace(); });
  connect(workspaces, &WorkspaceTabs::closing, this, [this](QWidget *view) {
    if (auto *analysis = dynamic_cast<WorkspaceView *>(view))
      analysis->setSharedMapActive(false, host.mapCoordinates);
    if (!restoringWorkspace) {
      closedViews.append(workspaceSnapshot(view));
      host.findChild<QAction *>("actionReopen_view")->setEnabled(true);
      if (closedViews.size() > 20)
        closedViews.removeFirst();
    }
    if (host.ribbon)
      host.ribbon->releaseContext(workspaces->id(view));
  });
  connect(workspaces, &WorkspaceTabs::titleChanged, this,
          [](QWidget *view, const QString &title) { view->setProperty("viewTitle", title); });
  connect(workspaces, &WorkspaceTabs::duplicateRequested, this, [this](QWidget *view) {
    auto saved = workspaceSnapshot(view);
    saved.remove("id");
    saved["title"] = saved["title"].toString() + tr(" copy");
    openWorkspace(workspaces->type(view), true, saved);
  });
  connect(workspaces, &WorkspaceTabs::reopenRequested, this, [this] {
    if (closedViews.isEmpty())
      return;
    const auto saved = closedViews.takeLast();
    openWorkspace(saved["type"].toString(), true, saved);
  });
  auto *menu = host.menuBar()->addMenu(tr("Views"));
  auto *newView = menu->addAction(tr("New view"));
  newView->setObjectName("actionNew_view");
  auto *choices = new QMenu(menu);
  newView->setMenu(choices);
  for (const auto &kind : kinds) {
    const QString type = QString::fromLatin1(kind.id);
    connect(choices->addAction(tr(kind.title)), &QAction::triggered, this,
            [this, type] { openWorkspace(type, true); });
  }
  auto *duplicate = menu->addAction(tr("Duplicate view"));
  duplicate->setObjectName("actionDuplicate_view");
  connect(duplicate, &QAction::triggered, this,
          [this] { emit workspaces->duplicateRequested(workspaces->currentWidget()); });
  auto *rename = menu->addAction(tr("Rename tab"));
  rename->setObjectName("actionRename_view");
  connect(rename, &QAction::triggered, workspaces, &WorkspaceTabs::renameCurrent);
  auto *close = menu->addAction(tr("Close tab"));
  close->setObjectName("actionClose_view");
  connect(close, &QAction::triggered, workspaces, &WorkspaceTabs::closeCurrent);
  auto *reopen = menu->addAction(tr("Reopen closed tab"));
  reopen->setObjectName("actionReopen_view");
  connect(reopen, &QAction::triggered, this, [this] { emit workspaces->reopenRequested(); });
  auto *navigator = menu->addAction(tr("Station navigator"));
  navigator->setObjectName("actionStation_navigator");
  navigator->setCheckable(true);
  navigator->setChecked(true);
  connect(navigator, &QAction::toggled, ui->splitter_3, &QWidget::setVisible);
  for (const auto &format : {QString("png"), QString("pdf"), QString("csv")}) {
    auto *action = menu->addAction(tr("Active view %1…").arg(format.toUpper()));
    action->setObjectName("actionView_" + format);
    connect(action, &QAction::triggered, this, [this, format] { exportWorkspace(format); });
  }
}

WorkspaceView *WorkspaceController::createWorkspaceView(const QString &type) {
  const auto changed = [this] {
    host.updatePlots(false);
    host.refreshAnalysisWindows();
  };
  const auto copy = [this](std::shared_ptr<MTSurveyData> data) { host.openSurveyCopy(std::move(data)); };
  if (type == "profile") {
    auto *view = new ProfileWindow(&host, copy, ui->mapPlot);
    view->setMapLayers(host.mapBackground->layers());
    return view;
  }
  if (type == "map") {
    auto *view = new PeriodMapWindow(
        &host,
        [this, changed] {
          host.session.history.recordMasks(tr("Map masks"));
          changed();
        },
        true);
    auto settings = view->displaySettings();
    settings.mapLayers = host.mapBackground->layers();
    settings.names = host.mapStationNames->isChecked();
    view->setDisplaySettings(settings);
    view->setLinkTensorMasks(host.linkTensorMasksAction->isChecked());
    return view;
  }
  if (type == "fit")
    return new FitStatisticsWindow(
        &host, [this] { host.refreshAnalysisWindows(); }, true);
  if (type == "comparison")
    return new StationComparisonWindow(&host, ui->mapPlot);
  if (type == "validity") {
    auto *view = new ImpedanceValidityWindow(
        &host,
        [this](const ImpedanceAnalysis::RhoPlusOptions &options) {
          host.rhoPlusOptions = options;
          host.updatePlots(false);
        },
        changed);
    view->setLinkTensorMasks(host.linkTensorMasksAction->isChecked());
    view->setFitOptions(host.rhoPlusOptions);
    view->setHistory(&host.session.history);
    return view;
  }
  if (type == "average")
    return new SurveyAverageWindow(&host);
  if (type == "causality")
    return new CausalityWindow(&host, host.autoMaskWorkflow->currentOptions().dispersionOptions());
  if (type == "polarity")
    return new PolarityWindow(&host, host.session.history, changed);
  if (type == "periods")
    return new PeriodLayoutWindow(&host, copy);
  if (type == "automask") {
    auto selection = host.navigator->selected();
    if (selection.empty() && ui->stationList->currentItem())
      selection.insert(host.navigator->current().toStdString());
    auto *review = new AutoMaskReview(
        &host, host.session.survey, selection, host.linkTensorMasksAction->isChecked(),
        host.autoMaskWorkflow->currentOptions(), host.autoMaskWorkflow->pairDiagonals(),
        [this, changed] {
          host.session.history.recordMasks(tr("Auto masking"));
          changed();
        },
        &host.session.history);
    connect(review, &AutoMaskReview::inspectPolarity, this, [this](const QString &name, const QString &evidence) {
      host.navigator->select(name);
      if(auto *view = dynamic_cast<PolarityWindow *>(openWorkspace("polarity")))
        view->showEvidence(name, evidence);
    });
    connect(review, &AutoMaskReview::inspectDispersion, this,
            [this, review](const QString &name, int component, bool phase, double frequency) {
      const auto options = review->options().dispersionOptions();
      host.navigator->select(name);
      if(auto *view = dynamic_cast<CausalityWindow *>(openWorkspace("causality")))
        view->inspect(name, RealDataType(component), phase, frequency, options);
    });
    connect(review, &AutoMaskReview::openSource, this, [this, review](std::shared_ptr<MTSurveyData> data) {
      if(!host.session.survey || !host.session.survey->resampling_source()) return;
      auto *window = host.openSurveyCopy(std::move(data));
      window->autoMaskWorkflow->setOptions(review->options());
      window->navigator->select(host.navigator->current());
      if(auto *layout = dynamic_cast<PeriodLayoutWindow *>(window->workspace->openWorkspace("periods")))
        layout->useSavedGrid(*host.session.survey);
      window->workspace->showTF();
      window->statusBar()->showMessage(tr("Source copy. Review measurements here, then use Period layout to preview the saved grid and create a new survey."), 15000);
    });
    return review;
  }
  return nullptr;
}

QWidget *WorkspaceController::openWorkspace(const QString &type, bool create, const QJsonObject &saved) {
  if (!workspaces || !host.session.survey ||
      !std::any_of(std::begin(kinds), std::end(kinds),
                   [&](const WorkspaceKind &kind) { return type == kind.id; }))
    return nullptr;
  if (!create)
    for (int i = workspaces->count() - 1; i > 0; --i)
      if (workspaces->type(workspaces->widget(i)) == type) {
        workspaces->setCurrentIndex(i);
        return workspaces->widget(i);
      }
  auto *view = createWorkspaceView(type);
  if (!view)
    return nullptr;
  if (auto *layers = view->control<QToolButton>("mapLayers"))
    MapBackground::addTopographyToggle(layers, host.topographyVisible);
  for (auto *map : view->centralMaps())
    sharedMapHost->addWidget(map);
  connect(view, &WorkspaceView::centralMapChanged, this, [this, view] {
    if (workspaces->currentWidget() == view)
      syncCentralMap();
  });
  view->setEmbedded();
  view->markSurveyDirty();
  view->refreshSurvey(host.session.survey, host.session.responses);
  view->selectStation(host.navigator->current());
  QString title = saved["title"].toString();
  if (title.isEmpty()) {
    title = view->windowTitle();
    int number = 1;
    for (int i = 1; i < workspaces->count(); ++i)
      if (workspaces->type(workspaces->widget(i)) == type)
        ++number;
    if (number > 1)
      title += QString(" %1").arg(number);
  }
  view->setProperty("viewTitle", title);
  if (saved.contains("state")) {
    view->restoreViewState(saved["state"].toObject());
    view->markSurveyDirty();
  }
  connect(view, &WorkspaceView::toolsChanged, this, [this, view] {
    if (view == activeAnalysis())
      updateWorkspaceActions();
  });
  connect(view, &WorkspaceView::stationActivated, this, [this, view](const QString &name) {
    if (view != activeAnalysis())
      return;
    host.navigator->select(name);
  });
  workspaces->addView(view, type, title, saved["id"].toString());
  if (host.ribbon && !restoringWorkspace)
    host.ribbon->setContext(workspaces->id(view), view->toolPages(), true);
  return view;
}

WorkspaceView *WorkspaceController::activeAnalysis() const {
  return workspaces ? dynamic_cast<WorkspaceView *>(workspaces->currentWidget()) : nullptr;
}

void WorkspaceController::activateWorkspace() {
  if (!host.ribbon || !workspaces->currentWidget())
    return;
  auto *view = workspaces->currentWidget();
  auto *analysis = activeAnalysis();
  if (analysis)
    analysis->refreshSurvey(host.session.survey, host.session.responses);
  // Release the previous overlay before the next view captures map interactions.
  for (int i = 0; i < workspaces->count(); ++i)
    if (auto *analysis = dynamic_cast<WorkspaceView *>(workspaces->widget(i)))
      if (analysis != view)
        analysis->setSharedMapActive(false, host.mapCoordinates);
  if (analysis) {
    analysis->setSharedMapActive(true, host.mapCoordinates);
    analysis->selectStation(host.navigator->current());
  }
  syncCentralMap();
  host.ribbon->setContext(workspaces->id(view), analysis ? analysis->toolPages() : host.tfTools);
  updateWorkspaceActions();
}

void WorkspaceController::updateWorkspaceActions() {
  auto *analysis = activeAnalysis();
  for (const auto &name : {"actionClose_view", "actionDuplicate_view"})
    host.findChild<QAction *>(name)->setEnabled(analysis);
  host.findChild<QAction *>("actionReopen_view")->setEnabled(!closedViews.isEmpty());
  for (const auto &format : {QString("pdf"), QString("csv")}) {
    auto *button = analysis ? analysis->exportButton(format) : nullptr;
    host.findChild<QAction *>("actionView_" + format)->setEnabled(button && button->isEnabled());
  }
}

void WorkspaceController::syncCentralMap(bool refreshCoordinates) {
  if (!sharedMapHost || !workspaces)
    return;
  auto *view = activeAnalysis();
  auto *map = view ? view->centralMap() : nullptr;
  auto *target = map ? map : ui->mapPlot;
  if (!refreshCoordinates && target == sharedMapHost->currentWidget())
    return;
  sharedMapHost->setCurrentWidget(target);
  if (auto *controls = host.findChild<QWidget *>("surveyMapControls"))
    controls->setVisible(!map);
  if (!host.session.survey)
    return;
  if (map) {
    const auto coordinates = view->centralMapCoordinates();
    host.navigator->updateCoordinates(*host.session.survey, coordinates,
                                      coordinates.transform(host.session.survey->geographic_locations(),
                                                            SurveyCoordinates::InvalidPosition::MarkMissing));
  } else {
    host.navigator->updateCoordinates(*host.session.survey, host.mapCoordinates,
                                      host.mapHandler->locations());
  }
}

QJsonObject WorkspaceController::workspaceSnapshot(QWidget *view) const {
  QJsonObject state;
  if (auto *analysis = dynamic_cast<WorkspaceView *>(view))
    state = analysis->saveViewState();
  else
    state = {{"station", host.navigator->current()},
             {"response",
              ui->responsesList->currentItem() ? ui->responsesList->currentItem()->toolTip() : QString()},
             {"autoMask", host.autoMaskWorkflow->settingsView()->saveViewState()},
             {"pairDiagonals", host.autoMaskWorkflow->pairDiagonals()},
             {"mapLayers", host.mapBackground->layers() & ~MapBackground::OpenStreetMap},
             {"coordinates", host.mapCoordinateSwitch->currentIndex()},
             {"responses", ui->responsesToggle->isChecked()},
             {"navigator", host.findChild<QAction *>("actionStation_navigator")->isChecked()},
             {"splitter", QString::fromLatin1(ui->splitter_5->saveState().toBase64())},
             {"plots", WorkspaceView::savePlotRanges(host.tfView)}};
  return {{"id", workspaces->id(view)},
          {"type", workspaces->type(view)},
          {"title", workspaces->tabText(workspaces->indexOf(view))},
          {"state", state}};
}
QJsonObject WorkspaceController::saveWorkspace() const {
  QJsonArray views;
  for (int i = 0; i < workspaces->count(); ++i)
    views.append(workspaceSnapshot(workspaces->widget(i)));
  return {{"schema", 1}, {"views", views}, {"active", workspaces->id(workspaces->currentWidget())}};
}
void WorkspaceController::clearWorkspace() {
  restoringWorkspace = true;
  workspaces->clearViews();
  workspaces->setTabText(0, tr("TF view"));
  // A file must never turn on online tiles for its station locations.
  for (auto *action : host.findChild<QAction *>("actionMap_layers")->menu()->actions())
    if (action->data().toInt() == MapBackground::OpenStreetMap)
      action->setChecked(false);
  closedViews.clear();
  restoringWorkspace = false;
}
void WorkspaceController::restoreWorkspace(const QJsonObject &state) {
  restoringWorkspace = true;
  // The TF editors outlive the project. Older workspaces contain only a subset
  // of these controls, and projects predating tabs contain none.
  host.autoMaskWorkflow->resetOptions();
  const auto views = state["views"].toArray();
  auto *pair = host.findChild<QAction *>("actionAuto_mask_pair");
  if (views.isEmpty())
    pair->setChecked(true);
  for (const auto &entry : views) {
    const auto saved = entry.toObject();
    if (saved["type"].toString() == "tf") {
      const auto settings = saved["state"].toObject();
      pair->setChecked(settings["pairDiagonals"].toBool(true));
      host.autoMaskWorkflow->settingsView()->restoreViewState(settings["autoMask"].toObject());
      workspaces->setTabText(0, saved["title"].toString(tr("TF view")));
      host.findChild<QAction *>("actionStation_navigator")->setChecked(settings["navigator"].toBool(true));
      const auto layers = settings["mapLayers"].toInt(MapBackground::availableLayers());
      for (auto *action : host.findChild<QAction *>("actionMap_layers")->menu()->actions()) {
        const int bit = action->data().toInt();
        if (action->isCheckable() && bit && bit != MapBackground::OpenStreetMap)
          action->setChecked(action->isEnabled() && (layers & bit));
      }
      host.mapCoordinateSwitch->setCurrentIndex(settings["coordinates"].toInt());
      host.navigator->select(settings["station"].toString());
      for (int i = 0; i < ui->responsesList->count(); ++i)
        if (ui->responsesList->item(i)->toolTip() == settings["response"].toString())
          ui->responsesList->setCurrentRow(i);
      ui->responsesToggle->setChecked(settings["responses"].toBool());
      ui->splitter_5->restoreState(QByteArray::fromBase64(settings["splitter"].toString().toLatin1()));
      WorkspaceView::restorePlotRanges(host.tfView, settings["plots"].toObject());
    } else
      openWorkspace(saved["type"].toString(), true, saved);
  }
  workspaces->setCurrentIndex(0);
  for (int i = 0; i < workspaces->count(); ++i)
    if (workspaces->id(workspaces->widget(i)) == state["active"].toString())
      workspaces->setCurrentIndex(i);
  restoringWorkspace = false;
  activateWorkspace();
}

void WorkspaceController::exportWorkspace(const QString &format) {
  auto *view = workspaces->currentWidget();
  if (format != "png") {
    if (auto *analysis = dynamic_cast<WorkspaceView *>(view))
      if (auto *button = analysis->exportButton(format))
        button->click();
    return;
  }
  auto title = workspaces->tabText(workspaces->currentIndex());
  title.replace(QRegularExpression("[^\\w .-]"), "_");
  const auto path = QFileDialog::getSaveFileName(
      &host, tr("Export active view"), host.lastDirectory + "/" + title + ".png", tr("PNG image (*.png)"));
  if (path.isEmpty())
    return;
  host.rememberDirectory(path);
  auto image = (workspaces->type(view) == "tf" ? host.tfView : view)->grab();
  if (workspaces->type(view) == "map")
    image = sharedMapHost->currentWidget()->grab();
  else if (workspaces->type(view) == "profile" || workspaces->type(view) == "comparison" ||
           workspaces->type(view) == "fit") {
    const auto map = sharedMapHost->currentWidget()->grab();
    QPixmap combined(map.width() + image.width(), std::max(map.height(), image.height()));
    combined.setDevicePixelRatio(image.devicePixelRatio());
    combined.fill(host.palette().color(QPalette::Window));
    {
      QPainter painter(&combined);
      painter.drawPixmap(0, 0, map);
      painter.drawPixmap(QPointF(map.width() / map.devicePixelRatio(), 0), image);
    }
    image = combined;
  }
  if (!image.save(path, "PNG"))
    QMessageBox::warning(&host, tr("Export"), tr("Could not save the image."));
}

void WorkspaceController::showTF() { workspaces->setCurrentIndex(0); }

void WorkspaceController::setLinkTensorMasks(bool enabled) {
  for (int i = 1; i < workspaces->count(); ++i) {
    if (auto *view = dynamic_cast<PeriodMapWindow *>(workspaces->widget(i)))
      view->setLinkTensorMasks(enabled);
    if (auto *view = dynamic_cast<ImpedanceValidityWindow *>(workspaces->widget(i)))
      view->setLinkTensorMasks(enabled);
  }
}

PeriodMapWindow *WorkspaceController::reportMap() const {
  auto *map = dynamic_cast<PeriodMapWindow *>(activeAnalysis());
  for (int i = workspaces->count() - 1; !map && i > 0; --i)
    map = dynamic_cast<PeriodMapWindow *>(workspaces->widget(i));
  return map;
}

void WorkspaceController::refresh() {
  for (int i = 1; i < workspaces->count(); ++i)
    if (auto *view = dynamic_cast<WorkspaceView *>(workspaces->widget(i)))
      view->markSurveyDirty();
  if (auto *view = activeAnalysis()) {
    view->refreshSurvey(host.session.survey, host.session.responses);
    view->selectStation(host.navigator->current());
    if (view->centralMap())
      syncCentralMap(true);
  }
}
