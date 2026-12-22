#include "UiFixtures.h"
#include "app/ProjectFile.h"
#include "ui/maps/MapBackground.h"
#include "ui/workspace/WorkspaceTabs.h"
#include <QMenu>

void runTest(const QString &dir)
{
  using namespace UiFixtures;
  const auto file = dir + "/A.edi", project = dir + "/terrain.mtd";
  write_edi(file, {1., 2.});
  auto survey = std::make_shared<MTSurveyData>("Terrain");
  survey->load_from_edi({file.toStdString()});
  const auto empty = dir + "/no-terrain.mtd";
  ProjectFile::save(empty, survey, {}, {}, {{"schema", 1}});
  auto grid = std::make_shared<Topography::Grid>();
  grid->width = grid->height = 10;
  grid->epsg = 32632;
  grid->west = 499000; grid->north = 6095800; grid->spacing = 200;
  grid->source = "Synthetic terrain";
  for(int i = 0; i < 100; ++i) grid->values.push_back(100.f + i);
  auto &terrain = survey->topography();
  terrain.grid = grid;
  terrain.style.lower = 100.; terrain.style.upper = 200.;
  terrain.style.opacity = .42; terrain.style.contours = true; terrain.style.interval = 25.;
  ProjectFile::save(project, survey, {}, {}, {{"schema", 1}});
  MainWindow window;
  auto *layers = widget<QAction>(window, "actionMap_layers")->menu();
  auto *toggle = widget<QAction>(window, "mapLayerTopography");
  auto *online = widget<QAction>(window, "mapLayer16");
  auto *undo = widget<QAction>(window, "actionUndo");
  auto *redo = widget<QAction>(window, "actionRedo");
  auto *map = widget<QCustomPlot>(window, "mapPlot");
  check(layers->actions().contains(toggle) && layers->actions().contains(online) &&
        toggle->isCheckable() && !toggle->isEnabled(), "No disabled terrain switch in Map layers");
  window.openProject(empty);
  check(!toggle->isEnabled() && !toggle->isChecked(), "Terrain enabled without a DEM");
  window.openProject(project);
  window.showNormal(); window.resize(1450, 900); QApplication::processEvents();
  check(toggle->isEnabled() && toggle->isChecked() && !undo->isEnabled(), "Loading DEM lost visibility or made an edit");
  map->xAxis->setRange(8.99, 9.01); map->yAxis->setRange(54.995, 55.005); map->replot();
  const auto x = map->xAxis->range(), y = map->yAxis->range();
  const auto render = [=] { return map->toPixmap(550, 350).toImage(); };
  const auto shown = render();
  const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
  if(!artifacts.isEmpty()) {
    layers->ensurePolished(); layers->resize(layers->sizeHint());
    layers->grab().save(artifacts + "/map-layers.png");
  }
  toggle->trigger();
  const auto hidden = render();
  check(!toggle->isChecked() && shown != hidden && !online->isChecked() && undo->isEnabled(),
        "Terrain switch did not update rendered DEM independently of OSM");
  undo->trigger();
  check(toggle->isChecked() && render() == shown && !undo->isEnabled(), "Undo did not restore DEM exactly");
  redo->trigger();
  check(!toggle->isChecked() && render() == hidden && map->xAxis->range() == x && map->yAxis->range() == y,
        "Redo lost zoom or visibility");
  widget<QAction>(window, "actionSave_project")->trigger();
  auto loaded = ProjectFile::load(project);
  const auto &saved = loaded.survey->topography();
  check(saved.grid && saved.grid->values == grid->values && !saved.style.visible && saved.style.opacity == .42 &&
        saved.style.contours && saved.style.interval == 25. && loaded.survey->get_station_data("A").position()[2] == 100.,
        "Hiding terrain changed the grid, elevations or display settings");
  window.openProject(project);
  check(toggle->isEnabled() && !toggle->isChecked(), "Reopen did not restore hidden DEM");
  QTimer::singleShot(0, [&] {
    auto *dialog = qobject_cast<QDialog *>(QApplication::activeModalWidget());
    auto *show = widget<QCheckBox>(*dialog, "demVisible");
    check(!show->isChecked(), "Dialog disagrees with terrain menu");
    show->setChecked(true);
    check(toggle->isChecked(), "Topography dialog did not synchronize the menu");
    dialog->reject();
  });
  widget<QAction>(window, "actionTopography")->trigger();
  undo->trigger();
  check(!toggle->isChecked(), "Undo of dialog edit left terrain menu stale");
  redo->trigger();
  auto *tabs = widget<WorkspaceTabs>(window, "workspaceTabs");
  for(const auto *name : {"actionPeriod_maps", "actionFit_statistics"}) {
    widget<QAction>(window, name)->trigger();
    auto *button = widget<QToolButton>(*tabs->currentWidget(), "mapLayers");
    check(button->menu()->actions().contains(toggle) && toggle->isChecked(), "Analysis map lost shared terrain action");
    auto *view = dynamic_cast<WorkspaceView *>(tabs->currentWidget());
    auto *plot = qobject_cast<QCustomPlot *>(view->centralMap());
    QApplication::processEvents();
    const auto visible = plot->toPixmap(650, 400).toImage();
    if(plot->legend->visible())
      check(plot->axisRect()->insetLayout()->insetAlignment(0) & Qt::AlignLeft,
            "Analysis legend obscures the elevation scale");
    toggle->trigger();
    check(!toggle->isChecked() && !online->isChecked(), "Changing terrain affected other layers");
    check(plot->toPixmap(650, 400).toImage() != visible, "Analysis map still shows hidden DEM");
    toggle->trigger();
    check(plot->toPixmap(650, 400).toImage() == visible, "Analysis map lost terrain settings");
  }
  widget<QAction>(window, "actionSave_project")->trigger();
  MainWindow reopened;
  reopened.openProject(project);
  check(widget<QAction>(reopened, "mapLayerTopography")->isChecked() && !widget<QAction>(reopened, "actionUndo")->isEnabled(),
        "Workspace layer restoration overrode visible terrain");
  reopened.openProject(empty);
  check(!widget<QAction>(reopened, "mapLayerTopography")->isEnabled() &&
        !widget<QAction>(reopened, "mapLayerTopography")->isChecked(), "Changing projects retained old DEM");
}
