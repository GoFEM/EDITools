#include "UiFixtures.h"
#include "ui/plots/ApparentResistivityPlot.h"
#include "ui/plots/PhasePlot.h"
#include "ui/plots/TipperPlot.h"

namespace {
using namespace UiFixtures;

void linked_mask_tests(const QString &directory)
{
  const auto path = directory + "/linked.edi"; write_edi(path, {1., .1});
  auto survey = std::make_shared<MTSurveyData>(); std::vector<std::string> paths{path.toStdString()}; survey->load_from_edi(paths);
  const auto original = survey->get_station_data("linked");
  const std::array<RealDataType, 4> zTypes{{RealZxx, RealZxy, RealZyx, RealZyy}}, ptTypes{{PTxx, PTxy, PTyx, PTyy}};
  // Exercise real rectangle selection: the plotting library tests hidden
  // graphs too unless they are explicitly made unselectable.
  for(bool linked: {false, true}) {
    auto edited = original;
    QCustomPlot plot; ApparentResistivityPlot handler(&plot);
    handler.set_link_tensor_masks(linked);
    handler.set_observed_data(edited);
    plot.resize(800, 600); plot.show(); QApplication::processEvents();
    set_visibility(plot, 3); // XX and XY only
    auto selectPeriod = [&](double period) {
      plot.replot();
      const auto rect = plot.axisRect()->rect();
      map_gesture(&plot, QPointF(plot.xAxis->coordToPixel(period / 1.1), rect.top() + 2),
                  QPointF(plot.xAxis->coordToPixel(period * 1.1), rect.bottom() - 2), true);
      check(plot.graph(0)->selected() || plot.graph(4)->selected(), "Rectangle missed visible XX data");
      for(int c: {2, 3, 6, 7}) check(!plot.graph(c)->selected(), "Rectangle selected a hidden component");
    };
    selectPeriod(1.); handler.maskSelectedData();
    for(unsigned c = 0; c < 4; ++c) {
      check(edited.impedance_mask()[c][0] == (c >= 2) && edited.impedance_mask()[c][1],
            "Rectangle mask changed hidden components or another period");
      check(edited.phase_tensor_mask()[c][0] == !linked, "Rectangle mask lost PT linkage");
    }
    selectPeriod(10.); handler.maskSelectedData();
    selectPeriod(1.); handler.unmaskSelectedData();
    selectPeriod(1.); handler.invMaskSelectedData();
    for(unsigned c = 0; c < 4; ++c)
      check(edited.impedance_mask()[c][0] && edited.impedance_mask()[c][1] == (c >= 2),
            "Repeated or inverted masking changed hidden components");
    check(edited.tipper_mask() == original.tipper_mask(), "Rectangle masking changed tippers");
    set_visibility(plot, 15);
    for(int c = 0; c < 8; ++c) check(plot.graph(c)->selectable() == QCP::stMultipleDataRanges,
                                    "Shown observations did not become selectable again");
    for(int c = 8; c < plot.graphCount(); ++c) check(plot.graph(c)->selectable() == QCP::stNone,
                                                  "Response curves became selectable");
  }
  // Real rectangle selections in both TF columns, including hidden paired
  // diagonals and masked observations, must use the same component/period plan.
  for(bool phase: {false, true}) for(bool linked: {false, true}) for(int off: {1, 2}) {
    auto edited = original;
    QCustomPlot plot; plot.resize(1000, 600);
    std::unique_ptr<MTDataPlot> handler(phase ? static_cast<MTDataPlot *>(new PhasePlot(&plot))
                                            : new ApparentResistivityPlot(&plot));
    handler->set_split_components(true); handler->set_link_tensor_masks(linked);
    handler->set_observed_data(edited); handler->set_predicted_data(original);
    plot.show(); QApplication::processEvents();
    const int diagonal = off == 1 ? 0 : 3;
    handler->set_mask_preview({{zTypes[off], 1.}, {zTypes[diagonal], 1.}});
    const auto markers = plot.findChildren<QCPItemTracer *>("autoMaskMarker");
    check(markers.size() == 2, "TF preview omitted the paired diagonal");
    std::set<QCPAxis *> markerAxes;
    for(auto *marker: markers) {
      markerAxes.insert(marker->position->keyAxis());
      check(marker->clipAxisRect() == marker->position->keyAxis()->axisRect(), "TF marker clipped to the wrong column");
      check(marker->position->keyAxis() == plot.graph(off)->keyAxis() ||
            marker->position->keyAxis() == plot.graph(diagonal)->keyAxis(), "TF marker uses an unrelated axis");
    }
    check(markerAxes.size() == 2, "TF previews did not appear in both columns");
    handler->set_mask_preview({});
    set_visibility(plot, 1 << off);
    auto selectPeriod = [&](int component, double period) {
      plot.replot();
      auto *axis = plot.graph(component)->keyAxis();
      const auto rect = axis->axisRect()->rect();
      map_gesture(&plot, QPointF(axis->coordToPixel(period / 1.1), rect.top() + 2),
                  QPointF(axis->coordToPixel(period * 1.1), rect.bottom() - 2), true);
      check(plot.graph(component)->selected() || plot.graph(component + 4)->selected(), "TF rectangle missed its component");
      for(int c = 0; c < 12; ++c) if(c != component && c != component + 4)
        check(!plot.graph(c)->selected(), "TF rectangle selected another column, hidden component or response");
    };
    selectPeriod(off, 1.); handler->maskSelectedData();
    for(unsigned c = 0; c < 4; ++c) {
      check(edited.impedance_mask()[c][0] == (c != off && c != diagonal) && edited.impedance_mask()[c][1],
            "TF mask missed a hidden paired diagonal or changed another component/period");
      check(edited.phase_tensor_mask()[c][0] == !linked && edited.phase_tensor_mask()[c][1], "TF mask ignored Z/PT linkage");
    }
    selectPeriod(off, 1.); handler->unmaskSelectedData();
    check(edited.impedance_mask() == original.impedance_mask() && edited.phase_tensor_mask() == original.phase_tensor_mask(),
          "TF unmask did not restore the paired diagonal and linked tensor");
    selectPeriod(off, 1.); handler->invMaskSelectedData();
    for(unsigned c = 0; c < 4; ++c) {
      check(edited.impedance_mask()[c][0] && edited.impedance_mask()[c][1] == (c != off && c != diagonal), "TF inverted mask missed the paired diagonal");
      check(edited.phase_tensor_mask()[c][0] && edited.phase_tensor_mask()[c][1] == !linked, "TF inverted mask lost Z/PT linkage");
    }
    check(edited.tipper_mask() == original.tipper_mask(), "TF impedance edit changed tipper masks");
    edited = original; handler->set_observed_data(edited); set_visibility(plot, 1 << diagonal);
    selectPeriod(diagonal, 1.); handler->maskSelectedData();
    check(!edited.impedance_mask()[diagonal][0] && edited.impedance_mask()[off][0], "Diagonal rectangle masked its off-diagonal partner");
    // Conflicting selections in the two columns: a mask must win for the
    // shared diagonal, regardless of component order or displayed quantity.
    edited = original; handler->set_observed_data(edited); set_visibility(plot, 15); plot.deselectAll();
    plot.graph(diagonal)->setSelection(QCPDataSelection(QCPDataRange(0, 1)));
    plot.graph(off)->setSelection(QCPDataSelection(QCPDataRange(1, 2))); handler->invMaskSelectedData();
    check(!edited.impedance_mask()[diagonal][0] && !edited.impedance_mask()[diagonal][1] &&
          !edited.impedance_mask()[off][0] && edited.impedance_mask()[off][1], "Conflicting TF inversion depends on component order");
  }
  {
    auto edited = original;
    QCustomPlot plot; TipperPlot handler(&plot); handler.set_arrow_mode(true); handler.set_observed_data(edited);
    plot.graph(0)->setSelection(QCPDataSelection(QCPDataRange(0, 1)));
    plot.graph(2)->setSelection(QCPDataSelection(QCPDataRange(1, 2))); handler.invMaskSelectedData();
    for(const auto &mask: edited.tipper_mask()) check(!mask[0] && !mask[1], "Inverted real/imaginary arrow masks conflict");
    check(edited.impedance_mask() == original.impedance_mask() && edited.phase_tensor_mask() == original.phase_tensor_mask(),
          "Inverted tipper arrows changed Z/PT masks");
  }
  // Z/PT edits must preserve both enabled and already-masked tipper samples.
  for(bool linked: {false, true}) for(auto type: {RealZxx, RealZxy, RealZyx, RealZyy,
      ImagZxx, ImagZxy, ImagZyx, ImagZyy, RhoZxx, RhoZxy, RhoZyx, RhoZyy,
      PhsZxx, PhsZxy, PhsZyx, PhsZyy, PTxx, PTxy, PTyx, PTyy}) {
    auto edited = original;
    edited.set_data_mask(RealTzx, .1, false);
    const auto before = edited.tipper_mask();
    for(bool enabled: {false, true}) {
      edited.set_data_mask(type, 1., enabled, linked);
      check(edited.tipper_mask() == before, "Point Z/PT edit changed tipper masks");
      edited.mask_type(type, enabled, linked);
      check(edited.tipper_mask() == before, "Whole-component Z/PT edit changed tipper masks");
    }
  }
  // Numerically check the dependency: perturb each real Z entry independently
  // in a nonsingular, non-2D tensor. Every PT entry must respond.
  for(auto zType: zTypes) {
    auto perturbed = original; double value, error; original.scalar_value(zType, 0, value, error);
    perturbed.set_data(1., {zType}, {value + 1e-6 * std::abs(value)}, {error}); perturbed.calculate_phase_tensor();
    for(auto ptType: ptTypes) {
      double before, after; original.scalar_value(ptType, 0, before, error); perturbed.scalar_value(ptType, 0, after, error);
      check(std::abs(after - before) > 1e-9, "Expected general 3D PT dependency on every real Z entry");
    }
  }
  auto station = original;
  station.set_data_mask(PhsZxy, 1., false, true);
  check(!station.impedance_mask()[1][0] && station.impedance_mask()[0][0] && station.impedance_mask()[2][0], "Linking recursively changed other Z components");
  for(unsigned c = 0; c < 4; ++c) check(!station.phase_tensor_mask()[c][0] && station.phase_tensor_mask()[c][1] && station.tipper_mask()[c][0], "Z mask affected wrong PT period or tippers");
  station.set_data_mask(RhoZxy, 1., true, true);
  station.set_data_mask(PTyx, 1., false, true);
  check(!station.phase_tensor_mask()[2][0] && station.phase_tensor_mask()[0][0] && station.phase_tensor_mask()[3][0], "PT linkage was recursive");
  for(unsigned c = 0; c < 4; ++c) check(!station.impedance_mask()[c][0] && station.impedance_mask()[c][1], "PT entry did not link to all real-Z dependencies");
  station.set_data_mask(PTyx, 1., true, true);
  station.mask_type(PhsZxy, false, true);
  for(unsigned c = 0; c < 4; ++c) for(unsigned f = 0; f < 2; ++f) check(!station.phase_tensor_mask()[c][f], "Whole-component mask did not link PT");
  station = original; station.set_data_mask(ImagTzx, 1., false, true);
  check(station.impedance_mask() == original.impedance_mask() && station.phase_tensor_mask() == original.phase_tensor_mask(), "Tipper masks must remain independent");
  station = original;
  QCustomPlot inversePlot; ApparentResistivityPlot inverse(&inversePlot); inverse.set_observed_data(station);
  inversePlot.graph(1)->setSelection(QCPDataSelection(QCPDataRange(0, 1)));
  inversePlot.graph(2)->setSelection(QCPDataSelection(QCPDataRange(1, 2))); inverse.invMaskSelectedData();
  for(unsigned c = 0; c < 4; ++c) check(!station.phase_tensor_mask()[c][0] && !station.phase_tensor_mask()[c][1], "Inverted linked mask depends on component iteration order");
  check(station.tipper_mask() == original.tipper_mask(), "Inverted Z selection changed tipper masks");

  const auto project = directory + "/linked.mtd";
  write_project(project, survey);
  MainWindow window; file_action(window, "actionLoad_project", {project}); select_station(window, "linked");
  auto *setting = widget<QAction>(window, "actionLink_tensor_masks"); check(setting->isChecked(), "Linking should be enabled by default");
  auto &rho = *widget<QCustomPlot>(window, "plot11"), &phase = *widget<QCustomPlot>(window, "plot12"), &pt = *widget<QCustomPlot>(window, "plot22");
  auto &tipper = *widget<QCustomPlot>(window, "plot21");
  auto checkTippers = [&] {
    for(unsigned c: {0u, 2u})
      check(tipper.graph(c + 4)->data()->isEmpty() && tipper.graph(c)->data()->size() == 2,
            "Z/PT plot masking changed displayed tipper samples");
  };
  auto action = [&](QCustomPlot &plot, int graph, const QString &name) {
    plot.deselectAll(); plot.graph(graph)->setSelection(QCPDataSelection(QCPDataRange(0, 1)));
    QMetaObject::invokeMethod(&plot, "customContextMenuRequested", Qt::DirectConnection, Q_ARG(QPoint, QPoint(100, 100)));
    auto *menu = qobject_cast<QMenu *>(QApplication::activePopupWidget()); check(menu, "Mask menu did not open");
    QAction *chosen = nullptr; for(auto *item: menu->actions()) if(item->text() == name) chosen = item;
    check(chosen, "Mask action missing"); menu->hide(); chosen->trigger(); plot.deselectAll();
  };
  const auto periodRange = rho.xAxis->range(); action(phase, 1, "Mask");
  checkTippers();
  check(rho.graph(5)->data()->size() == 1 && rho.graph(4)->data()->size() == 1 && rho.graph(7)->data()->isEmpty(), "Phase masking missed its paired diagonal or changed the other pair");
  check(pt.graph(4)->data()->size() == 1, "Linked PT ellipses did not refresh immediately");
  check(rho.xAxis->range() == periodRange, "Masking changed zoom limits");
  action(phase, 5, "Unmask"); action(pt, 0, "Mask");
  checkTippers();
  for(unsigned c = 0; c < 4; ++c) check(rho.graph(c + 4)->data()->size() == 1 && phase.graph(c + 4)->data()->size() == 1, "PT masking did not refresh all related Z plots");
  check(pt.graph(4)->data()->size() == 1, "Ellipse selection did not mask the whole tensor"); action(pt, 4, "Unmask");
  setting->setChecked(false); action(rho, 1, "Mask");
  for(unsigned c = 0; c < 4; ++c) check(pt.graph(c + 4)->data()->isEmpty(), "Disabling linked masks still changed PT");
  check(rho.graph(4)->dataCount() == 1 && rho.graph(5)->dataCount() == 1, "Unlinked plot edit omitted paired diagonal");
  widget<QAction>(window, "actionUndo")->trigger();
  check(rho.graph(4)->data()->isEmpty() && rho.graph(5)->data()->isEmpty(), "One undo did not restore both impedance masks");
  widget<QAction>(window, "actionRedo")->trigger();
  check(rho.graph(4)->dataCount() == 1 && rho.graph(5)->dataCount() == 1, "Redo omitted paired diagonal");
  auto *stations = widget<QTreeWidget>(window, "stationList");
  bool componentEdited = false;
  QTimer::singleShot(0, [&] {
    auto *menu = qobject_cast<QMenu *>(QApplication::activePopupWidget());
    if(!menu) return;
    for(auto *action: menu->findChildren<QAction *>()) if(action->data().isValid() && action->data().toInt() == RealZyx) {
      action->trigger(); componentEdited = true; break;
    }
    menu->close();
  });
  QMetaObject::invokeMethod(stations, "customContextMenuRequested", Qt::DirectConnection,
                            Q_ARG(QPoint, stations->visualItemRect(stations->currentItem()).center()));
  check(componentEdited && rho.graph(6)->dataCount() == 2 && rho.graph(7)->dataCount() == 2 &&
        rho.graph(4)->dataCount() == 1 && pt.graph(4)->data()->isEmpty(), "Station component mask lost pairing or changed unrelated masks");
  checkTippers();
  widget<QAction>(window, "actionUndo")->trigger();
  check(rho.graph(6)->data()->isEmpty() && rho.graph(7)->data()->isEmpty() && rho.graph(4)->dataCount() == 1,
        "Station component undo did not restore the whole pair");
  widget<QAction>(window, "actionSave_project")->trigger();
  MainWindow restored; file_action(restored, "actionLoad_project", {project}); select_station(restored, "linked");
  auto *restoredRho = widget<QCustomPlot>(restored, "plot11");
  check(restoredRho->axisRectCount() == 2 && restoredRho->graph(4)->dataCount() == 1 && restoredRho->graph(5)->dataCount() == 1,
        "Project round trip lost TF layout or paired masks");
}

} // namespace

void runTest(const QString &directory)
{
  linked_mask_tests(directory);
}
