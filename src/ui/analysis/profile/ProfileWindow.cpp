#include "ui/analysis/profile/ProfileWindowImpl.h"
#include "ui/FileLabels.h"
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QHeaderView>
#include <QJsonArray>
#include <QLabel>
#include <QPushButton>
#include <QSignalBlocker>
#include <QSplitter>
#include <QTableWidget>
#include <QVBoxLayout>
#include <algorithm>
#include <cmath>

ProfileWindow::Impl::Impl(ProfileWindow *w, std::function<void(std::shared_ptr<MTSurveyData>)> callback,
                          QCustomPlot *shared)
    : owner(w), extracted(std::move(callback)), sharedMap(shared), sharedInteraction(shared) {
  auto *layout = new QVBoxLayout(w);
  auto *split = new QSplitter(w);
  layout->addWidget(split, 1);
  auto *left = new QWidget(split);
  auto *ml = new QVBoxLayout(left);
  ml->setContentsMargins(0, 0, 0, 0);
  split->setObjectName("profileMainSplit");
  buildControls();
  setupMap(ml);
  coordinateLabel = new QLabel(w);
  coordinateLabel->setWordWrap(true);
  ml->addWidget(coordinateLabel);
  table = new QTableWidget(w);
  table->setObjectName("profileStations");
  table->setColumnCount(3);
  table->setHorizontalHeaderLabels({tr("Station"), tr("Along (km)"), tr("Offset (km)")});
  table->horizontalHeader()->setSectionResizeMode(0, QHeaderView::Stretch);
  table->setEditTriggers(QAbstractItemView::NoEditTriggers);
  table->setSelectionBehavior(QAbstractItemView::SelectRows);
  table->setSelectionMode(QAbstractItemView::SingleSelection);
  table->verticalHeader()->hide();
  ml->addWidget(table, 1);
  QObject::connect(table, &QTableWidget::currentCellChanged, w, [this](int row, int, int, int) {
    highlight(row >= 0 && table->item(row, 0) ? table->item(row, 0)->text() : QString());
  });
  buildDisplay(split);
  split->setSizes(sharedMap ? QList<int>{260, 1160} : QList<int>{420, 1000});
  status = new QLabel(w);
  status->setObjectName("profileStatus");
  status->setWordWrap(true);
  layout->addWidget(status);

  w->setStateRefresh([this] {
    configureMap();
    periods();
    select();
  });
}

const MTSurveyData *ProfileWindow::Impl::source() const {
  const auto key = dataset->currentData().toString();
  const auto found = responses.find(key);
  return key.isEmpty() ? survey.get() : (found == responses.end() ? nullptr : found->second);
}
void ProfileWindow::Impl::defaultDistance() {
  QSignalBlocker block(distance);
  distance->setValue(stationSpacing);
}
void ProfileWindow::Impl::periods() {
  const double low = periodMin->currentData().toDouble(), high = periodMax->currentData().toDouble();
  QSignalBlocker a(periodMin), b(periodMax);
  periodMin->clear();
  periodMax->clear();
  if (source())
    for (double p : source()->get_unique_periods())
      if (std::isfinite(p) && p > 0.)
        for (auto *c : {periodMin, periodMax})
          c->addItem(QString::number(p, 'g', 8), p);
  periodMin->setCurrentIndex(std::max(0, periodMin->findData(low)));
  const int index = periodMax->findData(high);
  periodMax->setCurrentIndex(index < 0 ? periodMax->count() - 1 : index);
  bands();
}
void ProfileWindow::Impl::bands() {
  const auto old = roseBand->currentText();
  QSignalBlocker block(roseBand);
  roseBand->clear();
  roseBand->addItem(tr("All selected periods"));
  const double low = periodMin->currentData().toDouble(), high = periodMax->currentData().toDouble();
  if (low > 0. && high >= low)
    for (int decade = std::max(-20, int(std::floor(std::log10(low))));
         decade <= std::min(20, int(std::floor(std::log10(high)))); ++decade)
      roseBand->addItem(
          QString("%1–%2 s").arg(std::pow(10., decade), 0, 'g', 4).arg(std::pow(10., decade + 1), 0, 'g', 4),
          decade);
  roseBand->setCurrentIndex(std::max(0, roseBand->findText(old)));
}
void ProfileWindow::Impl::highlight(const QString &name, bool notify) {
  int row = -1;
  for (unsigned i = 0; i < offsets.size(); ++i)
    if (QString::fromStdString(offsets[i].name) == name) {
      row = int(i);
      break;
    }
  selectedStation = row < 0 ? QString() : name;
  if (notify && !selectedStation.isEmpty())
    emit owner->stationActivated(selectedStation);
  const QSignalBlocker block(table);
  table->clearSelection();
  table->setCurrentCell(row, row < 0 ? -1 : 0);
  if (row >= 0) {
    table->selectRow(row);
    table->scrollToItem(table->item(row, 0));
  }
  for (auto *plot : sections)
    plot->setSelectedStation(selectedStation);
  tensors->setSelectedStation(selectedStation);
  updateMap();
}
void ProfileWindow::Impl::select() {
  offsets = ProfileAnalysis::select(stations, vertices, distance->value());
  const QSignalBlocker block(table);
  table->setRowCount(int(offsets.size()));
  for (unsigned i = 0; i < offsets.size(); ++i) {
    const auto &s = offsets[i];
    table->setItem(i, 0, new QTableWidgetItem(QString::fromStdString(s.name)));
    table->setItem(i, 1, new QTableWidgetItem(QString::number(s.along, 'f', 3)));
    table->setItem(i, 2, new QTableWidgetItem(QString::number(s.across, 'f', 3)));
  }
  extractButton->setEnabled(!offsets.empty());
  csvButton->setEnabled(!offsets.empty());
  plots(true);
  highlight(selectedStation);
}

ProfileWindow::ProfileWindow(QWidget *parent, std::function<void(std::shared_ptr<MTSurveyData>)> extracted,
                             QCustomPlot *sharedMap)
    : WorkspaceView(parent), impl(new Impl(this, std::move(extracted), sharedMap)) {
  setObjectName("profileWindow");
  setWindowTitle(tr("Profile analysis"));
  resize(1500, 950);
}
ProfileWindow::~ProfileWindow() = default;
void ProfileWindow::selectStation(const QString &name) { impl->highlight(name, false); }
void ProfileWindow::setData(const std::shared_ptr<MTSurveyData> &survey,
                            const std::map<std::string, MTSurveyData> &responses) {
  auto &s = *impl;
  const bool changed = s.survey != survey;
  const auto previous = s.coordinates.description();
  if (changed) {
    s.vertices.clear();
    s.selectedStation.clear();
    s.automaticDistance = true;
  }
  s.survey = survey;
  s.responses.clear();
  s.stations.clear();
  {
    const auto key = s.dataset->currentData().toString();
    QSignalBlocker block(s.dataset);
    s.dataset->clear();
    s.dataset->addItem(tr("Observed data"), QString());
    for (const auto &entry : responses) {
      const auto name = QString::fromStdString(entry.first);
      s.responses[name] = &entry.second;
      s.dataset->addItem(FileLabels::fileName(name), name);
    }
    s.dataset->setCurrentIndex(std::max(0, s.dataset->findData(key)));
  }
  QString error;
  try {
    if (survey) {
      std::vector<std::array<double, 3>> points;
      std::vector<std::string> names;
      for (const auto &name : survey->get_stations_names())
        if (survey->is_active(name)) {
          const auto &p = survey->get_station_data(name).position();
          if (SurveyCoordinates::validForUTM(p)) {
            points.push_back(p);
            names.push_back(name);
          }
        }
      if (!points.empty()) {
        auto frame = survey->coordinates();
        if (!frame.utm)
          frame = SurveyCoordinates::suggested(points);
        const auto projected = frame.transform(points, SurveyCoordinates::InvalidPosition::MarkMissing);
        if (!s.vertices.empty() && previous != frame.description()) {
          std::vector<std::array<double, 3>> oldLine;
          for (const auto &p : s.vertices)
            oldLine.push_back({{p[1] * 1000., p[0] * 1000., 0.}});
          const auto converted = frame.transform(s.coordinates.inverse(oldLine));
          for (unsigned i = 0; i < converted.size(); ++i)
            s.vertices[i] = {{converted[i][1] / 1000., converted[i][0] / 1000.}};
        }
        s.coordinates = frame;
        for (unsigned i = 0; i < projected.size(); ++i)
          if (std::isfinite(projected[i][0]) && std::isfinite(projected[i][1]))
            s.stations.push_back({names[i], {{projected[i][1] / 1000., projected[i][0] / 1000.}}});
      }
    }
  } catch (const std::exception &e) {
    error = QString::fromUtf8(e.what());
    s.stations.clear();
  }
  s.coordinateLabel->setText(tr("WGS84 / UTM %1%2 · origin E %3, N %4 m")
                                 .arg(s.coordinates.zone)
                                 .arg(s.coordinates.north ? 'N' : 'S')
                                 .arg(s.coordinates.origin_easting, 0, 'f', 1)
                                 .arg(s.coordinates.origin_northing, 0, 'f', 1));
  s.stationSpacing = ProfileAnalysis::medianSpacing(s.stations);
  if (s.stationSpacing <= 0.)
    s.stationSpacing = 1.;
  if (s.automaticDistance)
    s.defaultDistance();
  s.periods();
  s.select();
  if (changed || previous != s.coordinates.description())
    s.fitMap();
  if (!error.isEmpty())
    s.status->setText(tr("Cannot project profile stations: %1").arg(error));
}

QJsonObject ProfileWindow::saveViewState() const {
  auto state = WorkspaceView::saveViewState();
  std::vector<std::array<double, 3>> projected;
  for (const auto &point : impl->vertices)
    projected.push_back({{point[1] * 1000., point[0] * 1000., 0.}});
  QJsonArray vertices;
  for (const auto &p : impl->coordinates.inverse(projected))
    vertices.append(QJsonArray{p[0], p[1]});
  state["vertices"] = vertices;
  state["autoDistance"] = impl->automaticDistance;
  state["manualStrike"] = impl->manualStrike;
  state["manualStrikeSet"] = impl->manualStrikeSet;
  state["swappedStrike"] = impl->swappedStrike;
  state["station"] = impl->selectedStation;
  state["mapLayers"] = impl->mapLayers;
  return state;
}
void ProfileWindow::restoreViewState(const QJsonObject &state) {
  auto &s = *impl;
  s.automaticDistance = state["autoDistance"].toBool(true);
  s.manualStrike = state["manualStrike"].toDouble();
  s.manualStrikeSet = state["manualStrikeSet"].toBool();
  s.swappedStrike = state["swappedStrike"].toBool();
  std::vector<std::array<double, 3>> geographic;
  for (const auto &value : state["vertices"].toArray()) {
    const auto point = value.toArray();
    if (point.size() != 2)
      continue;
    geographic.push_back({{point[0].toDouble(), point[1].toDouble(), 0.}});
  }
  s.vertices.clear();
  s.selectedStation = state["station"].toString();
  QString error;
  try {
    for (const auto &p : s.coordinates.transform(geographic))
      s.vertices.push_back({{p[1] / 1000., p[0] / 1000.}});
  } catch (const std::exception &e) {
    error = tr("Could not restore profile: %1").arg(e.what());
  }
  if (state.contains("mapLayers"))
    setMapLayers(state["mapLayers"].toInt());
  WorkspaceView::restoreViewState(state);
  if (!error.isEmpty())
    s.status->setText(error);
}
