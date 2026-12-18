#include <QToolBar>
#include "UiFixtures.h"
#include "ui/plots/PhaseTensorPlot.h"
#include "ui/plots/PlotColorMaps.h"
#include "ui/workspace/StationListDelegate.h"
#include "ui/workspace/WorkspaceTabs.h"
#include <QEventLoop>
#include <QInputDialog>
#include <QSettings>
#include <QSpinBox>
#include <QSplitter>
#include <QTabBar>
#include <iomanip>

namespace {
using namespace UiFixtures;

void tensor_strip()
{
  MTStationData station;
  station.set_size(2, true); station.set_frequencies({1., .1});
  for(double f: station.frequencies()) {
    station.set_data(f, {PTxx, PTxy, PTyx, PTyy}, {2., .2, .2, 1.}, {.01, .01, .01, .01});
    station.set_data(f, {RealTzx, RealTzy, ImagTzx, ImagTzy}, {.1, .2, .3, .4}, {.01, .01, .01, .01});
  }
  QCustomPlot plot; plot.resize(800, 160); plot.show();
  PhaseTensorPlot handler(&plot); handler.set_link_tensor_masks(false);
  handler.set_ellipse_mode(true); handler.set_observed_data(station);
  check(plot.graph(0)->data()->size() == 2 && plot.graph(4)->data()->isEmpty(), "Explicit PT ellipse anchors missing");
  const auto before = plot.toPixmap().toImage();
  plot.graph(0)->setSelection(QCPDataSelection(QCPDataRange(0, 1)));
  handler.maskSelectedData();
  check(plot.graph(4)->data()->size() == 1, "Masked ellipse disappeared instead of becoming selectable grey data");
  for(const auto &mask: station.phase_tensor_mask()) check(mask[0] && !mask[1], "Ellipse masking missed a PT component");
  for(const auto &mask: station.tipper_mask()) check(mask[0] && mask[1], "Ellipse masking affected tippers");
  plot.graph(0)->setSelection(QCPDataSelection());
  plot.graph(4)->setSelection(QCPDataSelection(QCPDataRange(0, 1)));
  handler.unmaskSelectedData();
  handler.set_predicted_data(station);
  check(plot.toPixmap().toImage() != before, "Response ellipse outlines did not render");
  handler.clear_predicted_data(); handler.clear_observed_data();
  check(plot.graph(0)->data()->isEmpty() && plot.graph(4)->data()->isEmpty(), "Clearing a station left ellipse anchors");
  handler.set_ellipse_mode(false); handler.set_observed_data(station);
  checkNear(value(plot, 0, 1.), 2.); checkNear(value(plot, 3, 1.), 1.);
  check(plot.legend->itemCount() == 4, "Scalar PT controls were not restored");
}

void tf_view_controls(MainWindow &window, const QString &directory, const QString &project)
{
  select_station(window, "GUIDE");
  auto *heading = widget<QLabel>(window, "tfStationName");
  check(heading->text() == "GUIDE" && heading->textFormat() == Qt::PlainText, "TF heading is not the current station");
  auto *stations = widget<QTreeWidget>(window, "stationList");
  check(stations->currentItem()->data(0, StationListDelegate::PeriodCount).toUInt() == 12, "Missing station period count");
  widget<QAction>(window, "actionPlot_axis_ranges")->trigger();
  check(!QApplication::activeModalWidget() && widget<QTabBar>(window, "ribbonTabs")->tabText(widget<QTabBar>(window, "ribbonTabs")->currentIndex()) == "TF appearance",
        "View controls must be in the ribbon");
  auto *rho = widget<QCustomPlot>(window, "plot11"), *phase = widget<QCustomPlot>(window, "plot12");
  auto *tipper = widget<QCustomPlot>(window, "plot21"), *tensor = widget<QCustomPlot>(window, "plot22");
  const auto setRange = [&](int index, double minimum, double maximum) {
    widget<QComboBox>(window, "viewRangeAxis")->setCurrentIndex(index);
    widget<QLineEdit>(window, "viewRangeMin")->setText(QString::number(minimum));
    widget<QLineEdit>(window, "viewRangeMax")->setText(QString::number(maximum));
    widget<QPushButton>(window, "viewRangeApply")->click();
  };
  setRange(0, .03, 30.); setRange(1, 10., 500.); setRange(3, .1, 20.);
  setRange(2, -150., 100.); setRange(4, -170., 170.);
  check(rho->yAxis->range() == QCPRange(10, 500) && rho->graph(0)->valueAxis()->range() == QCPRange(.1, 20),
        "TF columns did not retain independent ranges");
  for(auto *plot: {rho, phase, tipper, tensor}) check(plot->xAxis->range() == QCPRange(.03, 30), "Ribbon period range is not shared");
  setRange(0, -1, 30);
  check(rho->xAxis->range() == QCPRange(.03, 30) && !widget<QLineEdit>(window, "viewRangeMin")->property("validInput").toBool(),
        "Invalid logarithmic range changed the view");
  setRange(0, 30, 1);
  check(rho->xAxis->range() == QCPRange(.03, 30), "Reversed limits changed the range");
  setRange(0, .03, 30);
  rho->graph(1)->setSelection(QCPDataSelection(QCPDataRange(0, 1)));
  const double observed = rho->graph(1)->data()->constBegin()->value;
  const auto points = rho->graph(1)->data()->size();
  const auto tensorBefore = tensor->toPixmap().toImage();
  const auto setColor = [&](int component, const QString &color) {
    widget<QComboBox>(window, "viewColorTarget")->setCurrentIndex(component);
    auto *editor = widget<QComboBox>(window, "viewColor"); editor->setEditText(color);
    QMetaObject::invokeMethod(editor->lineEdit(), "editingFinished");
  };
  setColor(1, "#15803d"); setColor(4, "#dc2626"); setColor(5, "#7c3aed"); setColor(7, "#dc2626");
  setColor(1, "invalid-color");
  check(rho->graph(1)->scatterStyle().pen().color() == QColor("#15803d"), "Invalid color replaced the applied color");
  setColor(1, "#15803d");
  widget<QDoubleSpinBox>(window, "viewMarkerSize")->setValue(9.);
  widget<QDoubleSpinBox>(window, "viewLineWidth")->setValue(2.);
  widget<QDoubleSpinBox>(window, "viewArrowScale")->setValue(120.);
  widget<QDoubleSpinBox>(window, "viewEllipseSize")->setValue(40.);
  widget<QComboBox>(window, "viewColorMap")->setCurrentText("Thermal");
  widget<QCheckBox>(window, "viewColorMapReverse")->setChecked(true);
  widget<QDoubleSpinBox>(window, "viewColorMin")->setValue(10.);
  widget<QDoubleSpinBox>(window, "viewColorMax")->setValue(70.);
  widget<QAction>(window, "actionShow_error_bars")->setChecked(false);
  QApplication::processEvents();
  check(rho->graph(1)->selection().dataPointCount() == 1 && rho->graph(1)->data()->size() == points &&
        rho->graph(1)->data()->constBegin()->value == observed && rho->graph(5)->data()->isEmpty(),
        "Appearance changes altered selection, observations or masks");
  check(rho->xAxis->range() == QCPRange(.03, 30) && rho->yAxis->range() == QCPRange(10, 500), "Appearance changed zoom");
  for(auto *plot: {rho, phase}) {
    check(plot->graph(1)->scatterStyle().size() == 9. && plot->graph(9)->pen().color() == QColor("#15803d") &&
          plot->graph(9)->pen().widthF() == 2. && plot->graph(5)->scatterStyle().pen().color() == QColor("#dc2626"),
          "Colors/sizes did not reach observations, masked points and responses");
    for(auto *bars: plot->findChildren<QCPErrorBars *>()) if(bars->dataPlottable() == plot->graph(1))
      check(!bars->visible() && bars->pen().color() == QColor("#15803d"), "Error bars ignored view settings");
  }
  check(widget<QCPCurve>(*rho, "rhoPlusXY")->pen().color() == QColor("#15803d"), "Rho+ guide color is stale");
  check(tipper->graph(0)->scatterStyle().pen().color() == QColor("#7c3aed"), "Tipper marker color is stale");
  bool reference = false;
  for(auto *arrow: tipper->findChildren<QCPItemLine *>())
    if(arrow->objectName() == "tipperReferenceArrow") {
      reference = true;
      checkNear(QLineF(arrow->start->pixelPosition(), arrow->end->pixelPosition()).length(), 120.);
      check(arrow->pen().color() == QColor("#7c3aed") && arrow->pen().widthF() == 2., "Tipper reference did not follow appearance");
    }
  check(reference, "Tipper reference missing after restyling");
  auto *scale = tensor->findChild<QCPColorScale *>();
  check(scale && scale->dataRange() == QCPRange(10, 70) && scale->gradient() == PlotColorMaps::gradient("Thermal").inverted(),
        "Tensor color scale does not match ribbon");
  check(tensor->toPixmap().toImage() != tensorBefore, "Ellipse appearance did not repaint");
  select_station(window, "OUTLIER"); select_station(window, "GUIDE");
  check(heading->text() == "GUIDE" && rho->xAxis->range() == QCPRange(.03, 30) &&
        rho->graph(0)->valueAxis()->range() == QCPRange(.1, 20), "Station navigation lost heading or fixed ranges");
  // Masking remains connected after recoloring and resizing; the paired diagonal follows XY.
  for(int i = 0; i < 8; ++i) rho->graph(i)->setSelection(QCPDataSelection());
  rho->graph(1)->setSelection(QCPDataSelection(QCPDataRange(0, 1)));
  widget<QMenu>(*rho, "")->actions().front()->trigger();
  check(rho->graph(4)->data()->size() == 1 && rho->graph(5)->data()->size() == 1, "Restyling broke paired masking");
  widget<QAction>(window, "actionUndo")->trigger();
  check(rho->graph(4)->data()->isEmpty() && rho->graph(5)->data()->isEmpty(), "Restyled masks cannot be undone");
  widget<QAction>(window, "actionSave_project")->trigger();
  {
    MainWindow restored; file_action(restored, "actionLoad_project", {project}); select_station(restored, "GUIDE");
    auto *plot = widget<QCustomPlot>(restored, "plot11");
    check(plot->xAxis->range() == QCPRange(.03, 30) && plot->graph(0)->valueAxis()->range() == QCPRange(.1, 20) &&
          plot->graph(1)->scatterStyle().size() == 9. && plot->graph(9)->pen().color() == QColor("#15803d"), "Project lost TF appearance/ranges");
    check(!widget<QAction>(restored, "actionShow_error_bars")->isChecked() &&
          widget<QComboBox>(restored, "viewColorMap")->currentText() == "Thermal" &&
          widget<QCheckBox>(restored, "viewColorMapReverse")->isChecked() &&
          widget<QDoubleSpinBox>(restored, "viewArrowScale")->value() == 120., "Project lost strip settings");
  }
  const auto imagePath = directory + "/tf-heading.png";
  file_action(window, "actionSave_as_PDF", {imagePath});
  const QImage exported(imagePath);
  check(!exported.isNull() && exported.height() > widget<QSplitter>(window, "splitter_4")->height(), "Plot image omitted station heading");
  const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
  if(!artifacts.isEmpty()) {
    window.showNormal(); window.resize(1400, 1000); QApplication::processEvents();
    check(window.grab().save(artifacts + "/view-ribbon.png"), "Could not save ribbon preview");
    window.resize(1000, 800); QApplication::processEvents();
    auto *referenceArrow = widget<QCPItemLine>(*tipper, "tipperReferenceArrow");
    check(tipper->axisRect()->rect().contains(referenceArrow->start->pixelPosition().toPoint()) &&
          tipper->axisRect()->rect().contains(referenceArrow->end->pixelPosition().toPoint()), "Narrow view clipped the reference arrow");
    check(window.grab().save(artifacts + "/view-ribbon-narrow.png"), "Could not save narrow ribbon preview");
  }
  widget<QAction>(window, "actionDecimate")->trigger();
  check(stations->currentItem()->data(0, StationListDelegate::PeriodCount).toUInt() == 6, "Decimation left stale period counts");
  widget<QAction>(window, "actionUndo")->trigger();
  check(stations->currentItem()->data(0, StationListDelegate::PeriodCount).toUInt() == 12, "Undo did not restore period counts");
  QTimer nameTimer;
  QObject::connect(&nameTimer, &QTimer::timeout, [&] {
    if(auto *dialog = qobject_cast<QInputDialog *>(QApplication::activeModalWidget())) {
      dialog->setTextValue("<renamed>"); nameTimer.stop(); dialog->accept();
    }
  });
  nameTimer.start(0); QMetaObject::invokeMethod(&window, "renameStation");
  check(heading->text() == "<renamed>", "Rename did not refresh the plain-text heading");
  widget<QAction>(window, "actionUndo")->trigger();
  check(heading->text() == "GUIDE", "Undo rename left a stale station heading");
  widget<QAction>(window, "actionFit_TF_axes")->trigger();
  check(rho->xAxis->range() != QCPRange(.03, 30) && widget<QCheckBox>(window, "viewRangeAuto")->isChecked(), "Fit axes did not restore automatic limits");
  widget<QAction>(window, "actionReset_TF_appearance")->trigger();
  check(rho->graph(1)->scatterStyle().size() == 5 && rho->graph(9)->pen().color() == PlotColors::componentColors()[1], "Reset appearance failed");
  stations->setCurrentItem(stations->topLevelItem(-1));
  check(heading->text() == "No station selected", "Empty selection retained previous station heading");
}

void rho_plus_overlay(const QString &directory)
{
  const auto input=directory+"/rho-guide.gofem", project=directory+"/rho-guide.mtd";
  std::ostringstream text; text << std::setprecision(17);
  const double pi=std::acos(-1.);
  for(const auto &name:{std::string("GUIDE"),std::string("OUTLIER")}) for(int i=0;i<12;++i) {
    const double f=std::pow(10.,-2.+4.*i/11), z=std::sqrt(pi*f*4e-7*pi*100.);
    for(const auto &part:{"Real","Imag"}) for(const auto &component:{"xy","yx"}) {
      double value=component==std::string("xy")?z:-z;
      if(name=="OUTLIER" && i==5 && component==std::string("xy") && part==std::string("Imag")) value=-value;
      text<<part<<'Z'<<component<<' '<<f<<" Plane_wave "<<name<<' '<<value<<' '<<.02*z<<'\n';
    }
    text << "RealZxx " << f << " Plane_wave " << name << ' ' << .1*z << ' ' << .01*z << '\n'
         << "ImagZxx " << f << " Plane_wave " << name << ' ' << .2*z << ' ' << .01*z << '\n'
         << "RealZyy " << f << " Plane_wave " << name << ' ' << .15*z << ' ' << .01*z << '\n'
         << "ImagZyy " << f << " Plane_wave " << name << ' ' << -.1*z << ' ' << .01*z << '\n';
    for(const auto &type: {"RealTzx", "RealTzy", "ImagTzx", "ImagTzy"})
      text << type << ' ' << f << " Plane_wave " << name << ' ' << .1*std::sin(i*.3) << " .01\n";
  }
  write(input,text.str());
  auto survey=std::make_shared<MTSurveyData>(); survey->load_from_gofem(input.toStdString());
  survey->get_station_data("GUIDE").set_position({55., 12., 100.});
  survey->get_station_data("OUTLIER").set_position({55.1, 12.1, 100.});
  write_project(project, survey, 7);
  auto settle=[] { QEventLoop loop; QTimer::singleShot(300,&loop,&QEventLoop::quit); loop.exec(); };
  MainWindow window; file_action(window,"actionLoad_project",{project}); select_station(window,"GUIDE");
  auto *toggle=widget<QAction>(window,"actionShow_rho_plus"); check(!toggle->isChecked(),"Legacy project enabled rho+ guides");
  auto *rho=widget<QCustomPlot>(window,"plot11"), *phase=widget<QCustomPlot>(window,"plot12");
  auto *xy=widget<QCPCurve>(*rho,"rhoPlusXY"), *yxPhase=widget<QCPCurve>(*phase,"rhoPlusYX");
  rho->xAxis->setRange(.02,20.); rho->yAxis->setRange(10.,1000.);
  const auto xRange=rho->xAxis->range(), yRange=rho->yAxis->range();
  toggle->setChecked(true); settle();
  check(xy->visible() && xy->data()->size()==201,"Rho+ guide missing");
  check(xy->pen().color()==PlotColors::componentColors()[1] && xy->pen().widthF()<1. && xy->pen().style()==Qt::DashLine,"Guide style differs from component");
  check(xy->selectable()==QCP::stNone && rho->legend->itemCount()==2 && rho->graphCount()==12,"Guide affects masking or legend layout");
  check(rho->xAxis->range()==xRange && rho->yAxis->range()==yRange,"Fitting changed zoom");
  check(std::abs(xy->data()->constBegin()->value-100.)<.01 &&
        std::abs(yxPhase->data()->constBegin()->value-45.)<.01,"Incorrect half-space guide");
  const double originalStart=xy->data()->constBegin()->key;
  file_action(window,"actionLoad_responses",{input}); settle();
  check(!rho->graph(9)->data()->isEmpty() && xy->visible(),"Loaded response and rho+ cannot coexist");
  check(!window.findChild<QAction *>("actionTransfer_function_view") && !window.findChild<QAction *>("actionTipper_arrows"),
        "The main view still offers alternative layouts");
  check(rho->axisRectCount() == 2 && phase->axisRectCount() == 2, "TF columns missing");
  check(rho->graph(0)->keyAxis() != rho->xAxis && rho->graph(1)->keyAxis() == rho->xAxis,
        "TF components assigned to wrong columns");
  check(rho->graph(8)->keyAxis() == rho->graph(0)->keyAxis() && xy->visible(), "TF responses or guides missing");
  {
    QSettings().setValue("plots/transferFunctionView", false);
    MainWindow remembered;
    check(widget<QCustomPlot>(remembered, "plot11")->axisRectCount() == 2 &&
          widget<QCustomPlot>(remembered, "plot21")->legend->itemCount() == 2 &&
          widget<QCustomPlot>(remembered, "plot22")->legend->itemCount() == 1,
          "An old preference disabled the default TF layout");
  }
  auto *rightAxis = rho->graph(0)->keyAxis();
  rightAxis->setRange(.1, 10.); settle();
  check(phase->xAxis->range() == rightAxis->range() &&
        widget<QCustomPlot>(window, "plot21")->xAxis->range() == rightAxis->range(), "TF period axes are not linked");
  const auto artifacts = qEnvironmentVariable("EDITOOLS_TEST_ARTIFACT_DIR");
  if(!artifacts.isEmpty()) {
    window.showNormal(); window.resize(1400, 1000); QMetaObject::invokeMethod(&window, "updatePlots"); settle();
    check(window.grab().save(artifacts + "/transfer-function-view.png"), "Could not save TF view preview");
    auto *tabs = widget<QTabBar>(window, "ribbonTabs");
    auto *ribbon = widget<QToolBar>(window, "commandRibbon");
    const int active = tabs->currentIndex();
    for(int i = 0; i < tabs->count(); ++i) {
      if(!tabs->isTabVisible(i)) continue;
      tabs->setCurrentIndex(i);
      QApplication::processEvents();
      const auto page = tabs->tabText(i).remove('&').toLower().replace(' ', '-');
      ribbon->grab().save(artifacts + "/loaded-" + page + ".png");
      if(page == "analysis") window.grab().save(artifacts + "/analysis-preview.png");
    }
    tabs->setCurrentIndex(active);
  }
  auto *menu=widget<QMenu>(*rho,"");
  rho->graph(0)->setSelection(QCPDataSelection(QCPDataRange(0,1)));
  menu->actions().front()->trigger(); settle();
  check(rho->graph(4)->data()->size() == 1 && rho->graph(5)->data()->isEmpty() &&
        rho->graph(6)->data()->isEmpty() && rho->graph(7)->data()->isEmpty(),
        "Masking a diagonal in TF view affected another impedance component");
  rho->graph(0)->setSelection(QCPDataSelection());
  rho->graph(4)->setSelection(QCPDataSelection(QCPDataRange(0,1)));
  menu->actions()[2]->trigger(); settle();
  rho->graph(4)->setSelection(QCPDataSelection());
  rho->graph(1)->setSelection(QCPDataSelection(QCPDataRange(0,1)));
  menu->actions().front()->trigger(); settle();
  check(xy->data()->constBegin()->key>originalStart && rho->graph(5)->data()->size()==1,"Masking did not refit the guide");
  check(!rho->graph(9)->data()->isEmpty(),"Masking cleared loaded responses");
  rho->graph(5)->setSelection(QCPDataSelection(QCPDataRange(0,1)));
  menu->actions()[2]->trigger(); settle();
  checkNear(xy->data()->constBegin()->key,originalStart);
  component_box(*rho,1)->setChecked(false);
  check(!xy->visible() && widget<QCPCurve>(*phase,"rhoPlusXY")->visible(),"Guide ignored independent component visibility");
  component_box(*rho,1)->setChecked(true);
  widget<QAction>(window,"actionPhase_wrap")->setChecked(false);
  check(std::abs(yxPhase->data()->constBegin()->value+135.)<.01,"Guide ignored phase wrapping");
  widget<QAction>(window,"actionImpedance_validity")->trigger();
  auto *validity=widget<WorkspaceView>(window, "impedanceValidityWindow");
  check(!validity->findChild<QDoubleSpinBox *>("validityErrorFloor"),"Rho+ still has an independent error floor");
  auto *station=widget<QLabel>(*validity,"validityStation");
  check(station->text()=="GUIDE" && !validity->control<QComboBox>("validityStation"),"Rho+ retained a separate station chooser");
  auto oldState=validity->saveViewState();
  auto controls=oldState["controls"].toObject();
  check(!controls.contains("validityStation"),"Rho+ saved a per-tab station");
  controls["validityStation"]=QJsonObject{{"text","OUTLIER"},{"index",1}};
  oldState["controls"]=controls;
  validity->restoreViewState(oldState);
  check(station->text()=="GUIDE","A legacy selector overrode the current station");
  widget<QSpinBox>(*validity,"validityGridDensity")->setValue(16); settle();
  widget<WorkspaceTabs>(window, "workspaceTabs")->setCurrentIndex(0);
  widget<QAction>(window,"actionSave_project")->trigger();
  MainWindow restored; file_action(restored,"actionLoad_project",{project}); select_station(restored,"GUIDE"); settle();
  check(widget<QAction>(restored,"actionShow_rho_plus")->isChecked(),"Project lost rho+ visibility");
  widget<QAction>(restored,"actionImpedance_validity")->trigger();
  auto *restoredValidity=widget<WorkspaceView>(restored, "impedanceValidityWindow");
  check(!restoredValidity->findChild<QDoubleSpinBox *>("validityErrorFloor"),"Project restored an obsolete floor control");
  check(widget<QSpinBox>(*restoredValidity,"validityGridDensity")->value()==16,"Project lost rho+ grid density");
  auto *list=widget<QTreeWidget>(window,"stationList"); list->currentItem()->setCheckState(0, Qt::Unchecked); settle();
  check(!xy->visible(),"Disabled station retained a guide");
  list->currentItem()->setCheckState(0, Qt::Checked); settle(); check(xy->visible(),"Re-enabled station lost its guide");
  toggle->setChecked(false); check(!xy->visible() && !yxPhase->visible(),"Overlay switch ignored");
  select_station(window,"OUTLIER");
  widget<QAction>(window,"actionImpedance_validity")->trigger();
  auto *preview=widget<QCheckBox>(*validity,"validityPreviewMasks");
  auto *apply=widget<QPushButton>(*validity,"validityApplyMasks");
  auto *undo=widget<QPushButton>(*validity,"validityUndoMasks");
  check(station->text()=="OUTLIER","Returning to Rho+ kept the previous station");
  preview->setChecked(true); settle(); check(apply->isEnabled(),"Main-window masking preview missing");
  auto *values=widget<QTableWidget>(*validity,"analysisValues");
  auto *csv=widget<QPushButton>(*validity,"validityCsv");
  select_station(window,"GUIDE");
  check(station->text()=="GUIDE" && !apply->isEnabled() && !csv->isEnabled() && !values->rowCount(),
        "Changing stations left a stale fit, export or mask action");
  settle();
  check(!apply->isEnabled() && csv->isEnabled() && values->rowCount()==24,"Rho+ did not refit the clean station");
  select_station(window,"OUTLIER");
  list->setCurrentItem(nullptr); settle();
  check(!apply->isEnabled() && !csv->isEnabled() && !values->rowCount(), "Empty station selection retained an old fit");
  select_station(window,"OUTLIER"); settle();
  check(station->text()=="OUTLIER" && apply->isEnabled(),"Returning to the outlier station did not refresh its mask preview");
  widget<QAction>(window,"actionLink_tensor_masks")->setChecked(false);
  check(!apply->isEnabled(),"Link setting left a stale masking preview");
  preview->setChecked(true); settle(); apply->click();
  check(rho->graph(5)->data()->size()>0 && phase->graph(5)->data()->size()>0,"Auto-masking did not refresh main plots");
  check(undo->isEnabled(),"Main-window refresh lost undo");
  undo->click(); check(rho->graph(5)->data()->isEmpty() && phase->graph(5)->data()->isEmpty(),"Undo did not refresh main plots");
  tf_view_controls(window, directory, project);
}

} // namespace

void runTest(const QString &directory)
{
  tensor_strip();
  rho_plus_overlay(directory);
}
