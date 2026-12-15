#include "ReportFixtures.h"
#include "UiFixtures.h"
#include <QDialogButtonBox>
#include <QRegularExpression>

namespace UiFixtures {
QByteArray read_report(const QString &path)
{
  QFile file(path); check(file.open(QIODevice::ReadOnly), "Report missing"); return file.readAll();
}
void report_pages(const QString &path, unsigned expected)
{
  const auto pdf = read_report(path);
  check(pdf.startsWith("%PDF-"), "Report is not PDF");
  auto pages = QRegularExpression("/Type\\s*/Page\\b").globalMatch(QString::fromLatin1(pdf.constData(), pdf.size()));
  unsigned count = 0; while(pages.hasNext()) { pages.next(); ++count; }
  check(count == expected, "Report must have an overview and exactly one page per included station");
}
void check_report_axes(const std::array<SurveyReport::Options::Axis, 4> &axes)
{
  unsigned found = 0;
  for(auto *top: QApplication::topLevelWidgets()) {
    auto *plot = qobject_cast<QCustomPlot *>(top);
    if(!plot) continue;
    for(unsigned i = 0; i < axes.size(); ++i) if(plot->objectName() == QString("surveyReportPlot%1").arg(i)) {
      ++found;
      if(!axes[i].autoscale) check(plot->yAxis->range() == QCPRange(axes[i].lower, axes[i].upper), "PDF changed a fixed Y range");
      else check(plot->yAxis->range() != QCPRange(axes[i].lower, axes[i].upper), "PDF used stale fixed limits for an automatic Y axis");
    }
  }
  check(found == 4, "Could not inspect all rendered report panels");
}
void export_report(MainWindow &window, const QString &path,
                   const std::array<SurveyReport::Options::Axis, 4> *expectedAxes,
                   const std::function<void(QDialog &)> &configure, int expectedPages)
{
  auto *stations = widget<QTreeWidget>(window, "stationList");
  auto *responses = widget<QListWidget>(window, "responsesList");
  const int stationRow = stations->indexOfTopLevelItem(stations->currentItem()), responseRow = responses->currentRow();
  QTimer inspectTimer; unsigned inspected = 0;
  if(expectedAxes) {
    QObject::connect(&inspectTimer, &QTimer::timeout, [&] {
      for(auto *top: QApplication::topLevelWidgets()) if(top->objectName() == "surveyReportPlot0") {
        check_report_axes(*expectedAxes); ++inspected; break;
      }
    });
    inspectTimer.start(0);
  }
  QTimer timer; bool handled = false;
  QObject::connect(&timer, &QTimer::timeout, [&] {
    auto *dialog = window.findChild<QDialog *>("surveyReportDialog");
    if(!dialog || !dialog->isVisible()) return;
    check(widget<QComboBox>(*dialog, "reportResponse")->currentData().toString() ==
          (responses->currentItem() ? responses->currentItem()->toolTip() : QString()), "Report should select current response");
    check(widget<QCheckBox>(*dialog, "reportOverview")->toolTip().contains("overview"), "Report overview tooltip missing");
    auto *save = widget<QDialogButtonBox>(*dialog, "")->button(QDialogButtonBox::Save);
    widget<QCheckBox>(*dialog, "reportOverview")->setChecked(false);
    widget<QCheckBox>(*dialog, "reportStationPages")->setChecked(false);
    check(!save->isEnabled(), "Empty report sections accepted");
    widget<QCheckBox>(*dialog, "reportPTMaps")->setChecked(true);
    widget<QLineEdit>(*dialog, "reportMapPeriods")->setText("bad");
    check(!save->isEnabled(), "Invalid map period accepted");
    widget<QLineEdit>(*dialog, "reportMapPeriods")->setText("1, 10, 1");
    check(save->isEnabled() && widget<QLabel>(*dialog, "reportPageCount")->text() == "2 pages", "Map page count did not deduplicate periods");
    widget<QCheckBox>(*dialog, "reportInductionMaps")->setChecked(true);
    check(widget<QLabel>(*dialog, "reportPageCount")->text() == "2 pages", "Combined map layers added separate pages");
    widget<QCheckBox>(*dialog, "reportInductionMaps")->setChecked(false);
    widget<QCheckBox>(*dialog, "reportPTMaps")->setChecked(false);
    widget<QCheckBox>(*dialog, "reportOverview")->setChecked(true);
    widget<QCheckBox>(*dialog, "reportStationPages")->setChecked(true);
    if(configure) configure(*dialog);
    handled = true; timer.stop(); dialog->accept();
  });
  // Exercise the default suffix when the remaining filename has no other dots.
  const auto enteredPath = QFileInfo(path).completeBaseName().contains('.') ? path : path.chopped(4);
  timer.start(10); file_action(window, "actionExport_survey_report", {enteredPath});
  check(handled, "Report options did not open");
  check(!expectedAxes || inspected > 0, "GUI fixed ranges were not checked during export");
  report_pages(path, expectedPages < 0 ? stations->topLevelItemCount() + 1 : expectedPages);
  check(stations->indexOfTopLevelItem(stations->currentItem()) == stationRow && responses->currentRow() == responseRow, "Report changed current selection");
}

} // namespace UiFixtures
