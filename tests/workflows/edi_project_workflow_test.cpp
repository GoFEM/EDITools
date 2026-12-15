#include "UiFixtures.h"
#include "core/EDIPeriodMerge.h"
#include "ui/dialogs/EDIImportDialog.h"
#include <QFileDialog>
#include <QInputDialog>
#include <QMessageBox>

namespace {
using namespace UiFixtures;

void edi_import_tests(const QString &directory)
{
  const auto a = directory + "/EDI_A.edi", b = directory + "/EDI_B.edi", c = directory + "/EDI_C.edi";
  write_edi(a, {1., .1}); write_edi(b, {1. / 1.0005, .1}); write_edi(c, {1. / 1.0013});
  std::vector<std::string> paths{a.toStdString(), b.toStdString(), c.toStdString()};
  MTSurveyData source("Import test"); source.load_from_edi(paths);
  const auto names = source.get_stations_names(); const std::set<std::string> all(names.begin(), names.end());
  auto plan = EDIPeriodMerge::analyze(source, all, .001);
  check(plan.before == 4 && plan.after == 3 && plan.mergeable == 1 && plan.changes.size() == 1,
        "EDI clustering must use the full group span, not chained nearest neighbours");
  auto merged = source;
  merged.get_station_data("EDI_B").set_data_mask(RealZxx, 1. / 1.0005, false);
  const auto masks = merged.get_station_data("EDI_B").impedance_mask();
  double z, error, rho, rhoError, result, resultError;
  source.get_station_data("EDI_B").scalar_value(RealZxy, 0, z, error);
  source.get_station_data("EDI_B").scalar_value(RhoZxy, 0, rho, rhoError);
  EDIPeriodMerge::apply(merged, plan);
  const auto &m = merged.get_station_data("EDI_B");
  check(m.frequencies()[0] == 1. && m.frequencies().size() == 2 && m.impedance_mask() == masks, "Merging changed samples or masks");
  check(m.scalar_value(RealZxy, 0, result, resultError) && result == z && resultError == error, "Merging averaged impedance or errors");
  check(m.scalar_value(RhoZxy, 0, result, resultError) && std::abs(result / rho - 1. / 1.0005) < 1e-12, "Resistivity did not follow the assigned period");
  check(source.get_station_data("EDI_B").frequencies()[0] != 1., "Merge mutated the original import");
  check(EDIPeriodMerge::analyze(source, all, 0.).changes.empty(), "Zero tolerance must preserve nearby periods");
  const auto anchored = EDIPeriodMerge::analyze(source, {"EDI_A", "EDI_C"}, .001);
  check(anchored.changes.size() == 1 && anchored.changes[0].station == "EDI_A" && anchored.changes[0].after == 1. / 1.0005, "Existing survey period was not retained as anchor");
  const auto conflict = EDIPeriodMerge::analyze(source, {"EDI_C"}, .005);
  check(conflict.blocked == 1 && conflict.changes.empty(), "Conflicting existing periods were merged");
  const auto collisionPath = directory + "/EDI_collision.edi";
  write_edi(collisionPath, {1., 1. / 1.0004}); paths = {collisionPath.toStdString()}; merged = source; merged.load_from_edi(paths);
  const auto collision = EDIPeriodMerge::analyze(merged, {"EDI_collision"}, .001);
  check(collision.blocked == 1 && collision.changes.empty(), "Two samples from the same station were collapsed");
  // The threshold is strict, including at a binary-exact boundary.
  const auto edgePath = directory + "/EDI_edge.edi";
  write_edi(edgePath, {1., 1. / 1.03125}); paths = {edgePath.toStdString()}; MTSurveyData edge; edge.load_from_edi(paths);
  const auto boundary = EDIPeriodMerge::analyze(edge, {"EDI_edge"}, .03125);
  check(boundary.groups.size()==2 && boundary.mergeable==0 && boundary.changes.empty(), "Exact tolerance boundary was included");

  // Already aligned surveys still need a populated review, not an empty table.
  const auto alignedPath=directory+"/EDI_aligned.edi"; write_edi(alignedPath,{1.,.1});
  MTSurveyData aligned; aligned.load_from_edi({a.toStdString(),alignedPath.toStdString()});
  const auto alignedNames=aligned.get_stations_names();
  QTimer::singleShot(0,[] {
    auto *dialog=qobject_cast<QDialog *>(QApplication::activeModalWidget()); check(dialog,"Import review missing");
    auto *periods=widget<QTableWidget>(*dialog,"ediPeriodGroups");
    check(periods->rowCount()==2,"Exact shared periods missing from import review");
    for(int r=0;r<2;++r) {
      check(periods->item(r,3)->text()=="1" && periods->item(r,4)->text()=="2","Shared-period counts incorrect");
      check(periods->item(r,5)->text()=="Keep (already shared)","Aligned periods offered a merge");
    }
    check(widget<QLabel>(*dialog,"ediPeriodStatus")->text().contains("No close periods to merge"),"No-merge explanation missing");
    dialog->accept();
  });
  check(reviewEDIImport(nullptr,aligned,{alignedNames.begin(),alignedNames.end()},{}),"Aligned import could not proceed");
  check(aligned.get_station_data("EDI_A").frequencies()==std::vector<double>({1.,.1}),"Aligned review changed frequencies");

  MainWindow window;
  auto import = [&](const QStringList &files, bool accept, int periodMode) {
    QTimer timer; bool reviewed = false;
    QObject::connect(&timer, &QTimer::timeout, [&] {
      for(auto *top: QApplication::topLevelWidgets()) if(auto *name = qobject_cast<QInputDialog *>(top)) {
        if(name->isVisible()) name->accept();
      }
      auto *dialog = window.findChild<QDialog *>("ediImportDialog");
      if(!dialog || !dialog->isVisible()) return;
      check(widget<QComboBox>(*dialog, "ediPeriodMode")->currentIndex() == 0, "EDI period changes must be opt-in");
      check(widget<QDoubleSpinBox>(*dialog, "ediPeriodTolerance")->value() == .1, "Default EDI tolerance must be 0.1%");
      check(widget<QLabel>(*dialog, "ediImportSummary")->text().contains("distinct periods"), "Import period statistics missing");
      widget<QComboBox>(*dialog, "ediPeriodMode")->setCurrentIndex(periodMode);
      reviewed = true; timer.stop(); if(accept) dialog->accept(); else dialog->reject();
    });
    timer.start(0); file_action(window, "actionLoad_EDI", files); check(reviewed, "EDI import did not show review dialog");
  };
  import({a, b}, false, true);
  check(widget<QTreeWidget>(window, "stationList")->topLevelItemCount() == 0, "Canceled import changed the survey");
  import({a, b}, true, true);
  check(widget<QTreeWidget>(window, "stationList")->topLevelItemCount() == 2, "Accepted EDI stations missing");
  auto *list = widget<QTreeWidget>(window, "stationList"); list->setCurrentItem(list->topLevelItem(1));
  const auto graph = widget<QCustomPlot>(window, "plot11")->graph(1)->data();
  check(graph->size() == 2 && graph->constBegin()->key == 1., "GUI import did not apply the period merge");
  const auto title = window.windowTitle(); import({c}, false, true);
  check(list->topLevelItemCount() == 2 && window.windowTitle() == title && list->indexOfTopLevelItem(list->currentItem()) == 1, "Canceled append changed the open survey");
  import({c}, true, false); list->setCurrentItem(list->topLevelItem(2));
  check(list->topLevelItemCount() == 3 && widget<QCustomPlot>(window, "plot11")->graph(1)->data()->constBegin()->key == 1.0013,
        "Keep-original import changed a period");
  const auto interpolatedPath = directory + "/EDI_interpolated.edi";
  write_edi(interpolatedPath, {2., 1., .5, .1});
  import({interpolatedPath}, false, 2);
  check(list->topLevelItemCount() == 3, "Canceled interpolation added a station");
  import({interpolatedPath}, true, 2);
  auto matches = list->findItems("EDI_interpolated", Qt::MatchExactly);
  check(matches.size() == 1, "Interpolated station missing"); list->setCurrentItem(matches.front());
  auto data = widget<QCustomPlot>(window, "plot11")->graph(1)->data();
  check(data->size() == 3 && std::abs(data->constBegin()->key - 1.) < 1e-12 &&
        std::abs((data->constBegin()+1)->key - 1.0013) < 1e-12, "Import did not use the existing-period union");
  // A cancelled Save on close must preserve the project. Qt must know the
  // default suffix before it asks whether to replace an existing file.
  QTimer cancelSave;
  bool suffixSet = false;
  QObject::connect(&cancelSave, &QTimer::timeout, [&] {
    auto *dialog = QApplication::activeModalWidget();
    if(auto *box = qobject_cast<QMessageBox *>(dialog)) {
      if(box->objectName() == "unsavedProject")
        QTimer::singleShot(0, box->button(QMessageBox::Save), &QAbstractButton::click);
      else box->reject();
    } else if(auto *chooser = qobject_cast<QFileDialog *>(dialog)) {
      suffixSet = chooser->defaultSuffix() == "mtd";
      chooser->reject();
    }
  });
  cancelSave.start(10);
  check(!window.close() && suffixSet && list->topLevelItemCount() == 4, "Cancelled project save lost the survey");
  cancelSave.stop();
  const auto saved = directory + "/appended.mtd";
  file_action(window, "actionSave_project", {saved});
  widget<QAction>(window, "actionUndo")->trigger();
  widget<QAction>(window, "actionSave_project")->trigger();
  auto undone = ProjectFile::load(saved);
  check(list->topLevelItemCount() == 3 && !undone.survey->resampling_source() &&
        undone.survey->resampling_info().records.empty(), "Undo retained the imported station or audit");
  widget<QAction>(window, "actionRedo")->trigger();
  widget<QAction>(window, "actionSave_project")->trigger();
  auto redone = ProjectFile::load(saved);
  check(list->topLevelItemCount() == 4 && redone.survey->resampling_source() &&
        !redone.survey->resampling_info().records.empty(), "Redo lost the imported station or audit");
}

void resampling_project_workflow(const QString &directory)
{
  auto survey = std::make_shared<MTSurveyData>();
  const auto input = directory + "/layout-source.gofem";
  write(input, "RealZxy 1 PW A 1 .1\nImagZxy 1 PW A 1 .1\n"
               "RealZxy .25 PW A 3 .3\nImagZxy .25 PW A 5 .3\n"
               "RealZxy .01 PW A 8 .5\nImagZxy .01 PW A 9 .5\n");
  survey->load_from_gofem(input.toStdString());
  for(const auto &name: survey->get_stations_names()) survey->get_station_data(name).set_position({{55., 9., 100.}});
  const auto original = directory + "/layout-original.mtd", saved = directory + "/layout-copy.mtd";
  write_project(original, survey);
  MainWindow window;
  file_action(window, "actionLoad_project", {original}); select_station(window, "A");
  widget<QAction>(window, "actionPeriod_layout")->trigger();
  auto *layout = widget<WorkspaceView>(window, "periodLayoutWindow");
  widget<QComboBox>(*layout, "layoutGridMode")->setCurrentIndex(2);
  widget<QLineEdit>(*layout, "layoutCustomPeriods")->setText("1 2 4");
  widget<QDoubleSpinBox>(*layout, "layoutMaximumRatio")->setValue(4.);
  widget<QPushButton>(*layout, "layoutPreview")->click();
  file_action(*layout, "layoutExportReport", {directory + "/resampling-audit.csv"});
  QFile audit(directory + "/resampling-audit.csv"); check(audit.open(QIODevice::ReadOnly), "Audit CSV missing");
  const auto text = audit.readAll();
  check(text.contains("\"A\",Zxy,2,\"Interpolated\",1,4"), "CSV omitted interpolation source brackets");
  widget<QPushButton>(*layout, "layoutApply")->click(); QApplication::processEvents();
  MainWindow *copy = nullptr;
  for(auto *top: QApplication::topLevelWidgets())
    if(top->objectName() == "resampledSurveyWindow") copy = qobject_cast<MainWindow *>(top);
  check(copy, "Apply did not open a separate survey window");
  select_station(*copy, "A");
  checkNear(value(*widget<QCustomPlot>(*copy, "plot12"), 1, 2.), std::atan2(3., 2.) * 180. / std::acos(-1.));
  check(widget<QCustomPlot>(window, "plot12")->graph(1)->data()->findBegin(2.)->key != 2., "Resampling modified the original window");
  file_action(*copy, "actionSave_project", {saved});
  copy->close(); QApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);
  MainWindow restored;
  file_action(restored, "actionLoad_project", {saved}); select_station(restored, "A");
  checkNear(value(*widget<QCustomPlot>(restored, "plot12"), 1, 2.), std::atan2(3., 2.) * 180. / std::acos(-1.));
  widget<QAction>(restored, "actionPeriod_layout")->trigger();
  auto *restoredLayout = widget<WorkspaceView>(restored, "periodLayoutWindow");
  check(!widget<QPushButton>(*restoredLayout, "layoutOpenSource")->isHidden(), "Saved project lost source access");
  widget<QPushButton>(*restoredLayout, "layoutOpenSource")->click(); QApplication::processEvents();
  copy = nullptr;
  for(auto *top: QApplication::topLevelWidgets())
    if(top->objectName() == "resampledSurveyWindow") copy = qobject_cast<MainWindow *>(top);
  check(copy, "Could not reopen the saved source survey");
  select_station(*copy, "A");
  checkNear(value(*widget<QCustomPlot>(*copy, "plot12"), 1, 100.), std::atan2(9., 8.) * 180. / std::acos(-1.));
  QTimer dismiss;
  QObject::connect(&dismiss, &QTimer::timeout, &dismiss, [&dismiss] {
    if(discard_unsaved()) dismiss.stop();
  });
  dismiss.start(10);
  check(copy->close(), "Could not discard the unsaved source copy");
  QApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);
}

} // namespace

void runTest(const QString &directory)
{
  edi_import_tests(directory);
  resampling_project_workflow(directory);
}
