#include "ui/analysis/profile/ProfileWindowImpl.h"
#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QFileDialog>
#include <QLabel>
#include <QMessageBox>
#include <QPdfWriter>
#include <QSaveFile>
#include <QTextStream>
#include <set>

namespace {
QString quoted(QString value) { return '"' + value.replace('"', "\"\"") + '"'; }
} // namespace

void ProfileWindow::Impl::extractSurvey() {
  if (!survey || offsets.empty())
    return;
  auto copy = std::make_shared<MTSurveyData>(*survey);
  std::set<std::string> keep;
  for (const auto &s : offsets)
    keep.insert(s.name);
  for (const auto &name : survey->get_stations_names())
    if (!keep.count(name))
      copy->remove_station(name);
  if (extracted)
    extracted(std::move(copy));
}
void ProfileWindow::Impl::saveCsv() {
  const auto path = QFileDialog::getSaveFileName(owner, tr("Export profile stations"), "profile-stations.csv",
                                                 tr("CSV (*.csv)"));
  if (path.isEmpty())
    return;
  QSaveFile file(path);
  if (!file.open(QIODevice::WriteOnly | QIODevice::Text)) {
    QMessageBox::warning(owner, tr("Export"), file.errorString());
    return;
  }
  QTextStream out(&file);
  out.setEncoding(QStringConverter::Utf8);
  out.setLocale(QLocale::c());
  out.setRealNumberPrecision(17);
  out << "# WGS84 / UTM " << coordinates.zone << (coordinates.north ? "N" : "S")
      << "; origin_easting_m=" << coordinates.origin_easting
      << "; origin_northing_m=" << coordinates.origin_northing << '\n';
  out << "# corridor_half_width_km=" << distance->value() << '\n';
  out << "# displayed_data_x_axis=" << frame()
      << "; strike_mode=" << (rotate->isChecked() ? strikeMode->currentText() : tr("Off")) << '\n';
  for (const auto &p : vertices)
    out << "# vertex_east_km=" << p[0] << ",north_km=" << p[1] << '\n';
  out << "station,along_km,offset_km,latitude,longitude\n";
  for (const auto &s : offsets) {
    const auto &p = survey->get_station_data(s.name).position();
    out << quoted(QString::fromStdString(s.name)) << ',' << s.along << ',' << s.across << ',' << p[0] << ','
        << p[1] << '\n';
  }
  out.flush();
  if (out.status() != QTextStream::Ok || !file.commit())
    QMessageBox::warning(owner, tr("Export"), file.errorString());
}
void ProfileWindow::Impl::savePdf() {
  const auto path = QFileDialog::getSaveFileName(owner, tr("Export profile analysis"),
                                                 owner->exportName("pdf"), tr("PDF (*.pdf)"));
  if (path.isEmpty())
    return;
  QSaveFile file(path);
  if (!file.open(QIODevice::WriteOnly)) {
    QMessageBox::warning(owner, tr("Export"), file.errorString());
    return;
  }
  bool ok = true;
  std::unique_ptr<CorridorMap> temporary;
  if (!map) {
    temporary = std::make_unique<CorridorMap>();
    temporary->refresh(*this);
    temporary->fit(stations);
  }
  auto *pdfMap = map ? map : temporary.get();
  const auto mapX = pdfMap->xAxis->range(), mapY = pdfMap->yAxis->range();
  {
    QPdfWriter pdf(&file);
    pdf.setCreator("EDITools");
    pdf.setTitle(owner->displayTitle());
    pdf.setResolution(120);
    pdf.setPageSize(QPageSize(QPageSize::A4));
    pdf.setPageOrientation(QPageLayout::Landscape);
    QCPPainter painter;
    if (!painter.begin(&pdf))
      ok = false;
    else {
      std::vector<std::pair<QString, QCustomPlot *>> pages{{tr("Profile corridor"), pdfMap}};
      for (unsigned i = 0; i < 4; ++i)
        if (i % 2 == 0 || quantities->currentIndex() != 2)
          pages.push_back({i < 2 ? tr("Apparent resistivity") : tr("Phase"), sections[i]});
      pages.push_back({tr("Phase tensor ellipses — glyph up = %1").arg(frame()), tensors});
      pages.push_back({tr("Strike direction roses"), roses});
      for (unsigned i = 0; i < pages.size(); ++i) {
        if (i && !pdf.newPage()) {
          ok = false;
          break;
        }
        painter.setPen(Qt::black);
        painter.setFont(QFont("Sans Serif", 10));
        painter.drawText(QRect(0, 0, pdf.width(), 50), Qt::AlignCenter,
                         pages[i].first + "\n" + (i == 0 ? coordinateLabel->text() + " · " : QString()) +
                             status->text());
        painter.save();
        painter.translate(0, 60);
        pages[i].second->toPainter(&painter, pdf.width(), pdf.height() - 65);
        painter.restore();
      }
      painter.end();
    }
  }
  if (!ok || !file.commit())
    QMessageBox::warning(owner, tr("Export"), tr("Could not write the profile PDF."));
  if (map) {
    map->xAxis->setRange(mapX);
    map->yAxis->setRange(mapY);
    map->replot();
  }
  for (auto *plot : sections)
    plot->replot();
  tensors->replot();
  roses->replot();
}
