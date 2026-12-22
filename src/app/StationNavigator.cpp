#include "app/StationNavigator.h"
#include "ui/maps/StationMarkers.h"
#include "ui/workspace/StationListDelegate.h"
#include <QHeaderView>
#include <QStyle>
#include <cmath>

StationNavigator::StationNavigator(QTreeWidget *table) : table(table)
{
  table->setItemDelegate(new StationListDelegate(table));
  table->setHeaderLabels({tr("Station"), tr("# periods"), tr("Latitude (°)"), tr("Longitude (°)")});
  table->setRootIsDecorated(false);
  table->setItemsExpandable(false);
  table->setUniformRowHeights(true);
  table->setAlternatingRowColors(true);
  table->setSelectionBehavior(QAbstractItemView::SelectRows);
  table->header()->setSectionResizeMode(QHeaderView::Interactive);
  table->sortByColumn(0, Qt::AscendingOrder);
  // Start with room for both coordinate fields. Keep the header interactive
  // so long station identifiers can still be given more space.
  const int coordinateWidth = table->fontMetrics().horizontalAdvance("-9999999.9") + 16;
  for(int column = 0; column < 4; ++column) {
    const int labelWidth = table->header()->sectionSizeHint(column);
    const int contentWidth = column == 0 ? 108 : column == 1 ? 76 : coordinateWidth;
    const int width = qMax(contentWidth, labelWidth);
    table->setColumnWidth(column, width);
    if(column == 3) minimumLastWidth = width;
  }
  minimumNameWidth = preferredNameWidth = automaticNameWidth = table->columnWidth(0);
  connect(table->header(), &QHeaderView::geometriesChanged, this, &StationNavigator::fitStationNames, Qt::QueuedConnection);
}

void StationNavigator::fitStationNames()
{
  // Borrow only unused space from the stretched last column. A manual resize
  // of the name column takes precedence, including across survey refreshes.
  if(table->columnWidth(0) != automaticNameWidth) return;
  const int room = table->viewport()->width() - table->columnWidth(1) - table->columnWidth(2) - minimumLastWidth;
  const int width = qBound(minimumNameWidth, room, preferredNameWidth);
  if(automaticNameWidth == width) return;
  automaticNameWidth = width;
  table->setColumnWidth(0, automaticNameWidth);
}

QString StationNavigator::current() const
{
  return table->currentItem() ? table->currentItem()->text(0) : QString();
}

std::set<std::string> StationNavigator::selected() const
{
  std::set<std::string> result;
  for(const auto *item : table->selectedItems()) result.insert(item->text(0).toStdString());
  return result;
}

void StationNavigator::selectRow(QTreeWidgetItem *item)
{
  if(!item) return;
  table->setCurrentItem(item, 0, QItemSelectionModel::ClearAndSelect | QItemSelectionModel::Rows);
  table->scrollToItem(item);
}

void StationNavigator::select(const QString &name)
{
  const auto matches = table->findItems(name, Qt::MatchExactly);
  if(!matches.isEmpty()) selectRow(matches.front());
}

void StationNavigator::selectMatchingMarker(const MTSurveyData &survey)
{
  if(!table->currentItem()) return;
  const auto &marker = survey.get_station_data(current().toStdString()).marker();
  QItemSelection selection;
  for(int row = 0; row < table->topLevelItemCount(); ++row) {
    const auto *item = table->topLevelItem(row);
    if(survey.get_station_data(item->text(0).toStdString()).marker() == marker)
      selection.select(table->model()->index(row, 0), table->model()->index(row, table->columnCount() - 1));
  }
  table->selectionModel()->select(selection, QItemSelectionModel::ClearAndSelect);
}

void StationNavigator::step(int direction)
{
  selectRow(table->topLevelItem(table->currentIndex().row() + direction));
}

void StationNavigator::rebuild(const MTSurveyData &survey, bool preserveSelection)
{
  const QSignalBlocker block(table);
  const auto name = preserveSelection ? current() : QString();
  const auto selectedNames = preserveSelection ? selected() : std::set<std::string>{};
  table->clear();
  preferredNameWidth = minimumNameWidth;
  const auto metrics = table->fontMetrics();
  const int padding = table->style()->pixelMetric(QStyle::PM_IndicatorWidth) + 18;
  for(const auto &id : survey.get_stations_names()) {
    auto *item = new QTreeWidgetItem(table, {QString::fromStdString(id)});
    preferredNameWidth = qMax(preferredNameWidth, metrics.horizontalAdvance(item->text(0)) + padding);
    item->setCheckState(0, survey.is_active(id) ? Qt::Checked : Qt::Unchecked);
    if(selectedNames.count(id)) item->setSelected(true);
    if(item->text(0) == name) table->setCurrentItem(item, 0, QItemSelectionModel::NoUpdate);
  }
  fitStationNames();
  if(preserveSelection && !table->currentItem() && table->topLevelItemCount()) {
    auto *first = table->topLevelItem(0);
    table->setCurrentItem(first, 0, QItemSelectionModel::NoUpdate);
    if(name.isEmpty() && selectedNames.empty()) first->setSelected(true);
  }
}

void StationNavigator::updateCoordinates(const MTSurveyData &survey, const SurveyCoordinates &view, const std::vector<std::array<double, 3>> &locations)
{
  const auto reference = QString::fromStdString(view.description());
  const QSignalBlocker blocker(table);
  const bool sorting = table->isSortingEnabled();
  table->setSortingEnabled(false);
  const auto names = survey.get_stations_names();
  table->setHeaderLabels({tr("Station"), tr("# periods"),
    view.utm ? (view.centered ? tr("East offset (m)") : tr("Easting (m)")) : tr("Latitude (°)"),
    view.utm ? (view.centered ? tr("North offset (m)") : tr("Northing (m)")) : tr("Longitude (°)")});
  std::map<std::string, std::array<double, 3>> byName;
  for(size_t i = 0; i < names.size() && i < locations.size(); ++i) byName.emplace(names[i], locations[i]);
  for(int i = 0; i < table->topLevelItemCount(); ++i) {
    auto *item = table->topLevelItem(i);
    const auto found = byName.find(item->text(0).toStdString());
    const auto p = found == byName.end() ? std::array<double, 3>{NAN, NAN, NAN} : found->second;
    const auto text = !std::isfinite(p[0]) || !std::isfinite(p[1]) ? tr("Coordinates unavailable") :
      view.utm ? tr("E %1  N %2 m").arg(p[1], 0, 'f', 1).arg(p[0], 0, 'f', 1) :
                 tr("Lat %1°  Lon %2°").arg(p[0], 0, 'f', 4).arg(p[1], 0, 'f', 4);
    item->setData(0, StationListDelegate::Coordinates, text);
    item->setData(0, StationListDelegate::CoordinateReference, reference);
    for(int column = 2; column < 4; ++column) {
      const double value = p[view.utm ? 3 - column : column - 2];
      item->setData(column, Qt::DisplayRole, std::isfinite(value) ? QVariant(value) : QVariant(tr("—")));
      item->setData(column, StationListDelegate::CoordinatePrecision, view.utm ? 1 : 4);
      item->setTextAlignment(column, Qt::AlignRight | Qt::AlignVCenter);
    }
  }
  updateDetails(survey);
  table->setSortingEnabled(sorting);
}

void StationNavigator::updateDetails(const MTSurveyData &survey)
{
  const QSignalBlocker blocker(table);
  const bool sorting = table->isSortingEnabled();
  table->setSortingEnabled(false);
  std::map<StationMarker, QIcon> icons;
  for(const auto &name : survey.get_stations_names()) {
    const auto &marker = survey.get_station_data(name).marker();
    if(marker.custom() && !icons.count(marker)) icons.emplace(marker, StationMarkers::icon(marker));
  }
  if(!icons.empty()) icons.emplace(StationMarker{}, StationMarkers::icon({}));
  const int padding = table->style()->pixelMetric(QStyle::PM_IndicatorWidth) + 18 +
                      (icons.empty() ? 0 : table->style()->pixelMetric(QStyle::PM_SmallIconSize) + 4);
  preferredNameWidth = minimumNameWidth;
  for(int i = 0; i < table->topLevelItemCount(); ++i) {
    auto *item = table->topLevelItem(i);
    const auto &station = survey.get_station_data(item->text(0).toStdString());
    const auto count = station.frequencies().size();
    const auto &marker = station.marker();
    item->setIcon(0, icons.empty() ? QIcon() : icons.at(marker));
    preferredNameWidth = qMax(preferredNameWidth, table->fontMetrics().horizontalAdvance(item->text(0)) + padding);
    item->setData(0, StationListDelegate::PeriodCount, qulonglong(count));
    item->setData(1, Qt::DisplayRole, qulonglong(count));
    item->setTextAlignment(1, Qt::AlignRight | Qt::AlignVCenter);
    auto details = tr("%1\n%2 periods\n%3\n%4").arg(item->text(0)).arg(count)
      .arg(item->data(0, StationListDelegate::Coordinates).toString(), item->data(0, StationListDelegate::CoordinateReference).toString());
    if(marker.custom()) {
      if(!marker.label.empty()) details += "\n" + QString::fromStdString(marker.label);
      details += tr("\n%1 · %2 · %3 px").arg(StationMarkers::shapeName(marker.shape),
               QColor::fromRgb(marker.rgb).name().toUpper()).arg(marker.size);
    }
    for(int column = 0; column < 4; ++column) item->setToolTip(column, details);
    item->setData(0, Qt::AccessibleTextRole, details);
  }
  fitStationNames();
  table->setSortingEnabled(sorting);
}
