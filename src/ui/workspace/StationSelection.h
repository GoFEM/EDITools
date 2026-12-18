#pragma once

#include "core/MTSurveyData.h"
#include <QLabel>
#include <QSignalBlocker>
#include <QTableWidget>
#include <QTextDocument>

namespace StationSelection {
// The station comes from the main table. Keep the full identifier for
// lookups even when the ribbon has to abbreviate a long name.
class Label final : public QLabel {
public:
  Label(QWidget *parent, const char *id) : QLabel(parent) {
    setObjectName(id);
    setTextFormat(Qt::PlainText);
    auto labelFont = font();
    labelFont.setBold(true);
    setFont(labelFont);
    setText(tr("No station selected"));
    setToolTip(tr("Choose a station in the main station table."));
  }

  const QString &name() const { return station; }

  bool setStation(const QString &name) {
    if (station == name) return false;
    station = name;
    const auto full = name.isEmpty() ? tr("No station selected") : name;
    setText(fontMetrics().elidedText(full, Qt::ElideMiddle, 240));
    setAccessibleName(full);
    setToolTip(Qt::convertFromPlainText(full + "\n" + tr("Choose a station in the main station table.")));
    return true;
  }

  void setSurvey(const MTSurveyData *survey, const QString &preferred = {}) {
    const auto id = preferred.isEmpty() ? station : preferred;
    if (!survey || !survey->n_stations()) setStation({});
    else if (survey->is_station_present(id.toStdString())) setStation(id);
    else setStation(QString::fromStdString(survey->get_stations_names().front()));
  }

private:
  QString station;
};

// A programmatic row change must not feed back into the main table or
// replace a multi-station selection. The two tables can be sorted differently.
inline bool focusRow(QTableWidget *table, const QString &name, int column = 0) {
  const auto *current = table->item(table->currentRow(), column);
  if (current && current->text() == name) return false;
  const QSignalBlocker block(table);
  for (int row = 0; row < table->rowCount(); ++row) {
    auto *item = table->item(row, column);
    if (item && item->text() == name) {
      table->setCurrentCell(row, column);
      table->scrollToItem(item);
      return true;
    }
  }
  table->clearSelection();
  table->setCurrentCell(-1, -1);
  return current != nullptr;
}
} // namespace StationSelection
