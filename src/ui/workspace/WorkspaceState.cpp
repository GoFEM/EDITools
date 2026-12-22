#include "ui/workspace/WorkspaceView.h"
#include "ui/maps/SurveyMapPlot.h"
#include "qcustomplot.h"
#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QJsonArray>
#include <QLineEdit>
#include <QListWidget>
#include <QSignalBlocker>
#include <QSpinBox>
#include <QSplitter>
#include <QTabWidget>
#include <QTreeWidget>
#include <cmath>

namespace {
// A background tab may still be showing the previous survey origin. Record
// the coordinates it actually rendered, even if the survey has since changed.
QJsonArray mapFrame(QWidget *content) {
  const auto *view = dynamic_cast<WorkspaceView *>(content);
  if (!view)
    return {};
  const auto c = view->centralMapCoordinates();
  return {c.utm, c.zone, c.north, c.origin_easting, c.origin_northing};
}

QList<QCustomPlot *> plotsFor(QWidget *content) {
  auto plots = content->findChildren<QCustomPlot *>();
  if (auto *view = dynamic_cast<WorkspaceView *>(content))
    for (auto *map : view->centralMaps())
      if (auto *plot = qobject_cast<QCustomPlot *>(map))
        if (!plots.contains(plot))
          plots.append(plot);
  return plots;
}

// Lists and station/response trees share the same root-row checkbox state format.
QList<QAbstractItemView *> selectionViews(const QWidget *content) {
  QList<QAbstractItemView *> result;
  for (auto *view : content->findChildren<QAbstractItemView *>())
    if (!view->objectName().isEmpty() &&
        (qobject_cast<QListWidget *>(view) || qobject_cast<QTreeWidget *>(view)))
      result.append(view);
  return result;
}
QString selectionKey(const QModelIndex &index) {
  const auto id = index.data(Qt::UserRole);
  return id.isValid() ? id.toString() : index.data(Qt::DisplayRole).toString();
}
QJsonObject saveSelections(const QWidget *content) {
  QJsonObject selections;
  for (auto *view : selectionViews(content)) {
    QJsonObject checked;
    const auto *model = view->model();
    for (int row = 0; row < model->rowCount(); ++row) {
      const auto index = model->index(row, 0);
      const auto state = index.data(Qt::CheckStateRole);
      if (state.isValid())
        checked[selectionKey(index)] = state.toInt() == Qt::Checked;
    }
    selections[view->objectName()] = checked;
  }
  return selections;
}
void restoreSelections(QWidget *content, const QJsonObject &selections) {
  for (auto *view : selectionViews(content)) {
    if (!selections.contains(view->objectName()))
      continue;
    const QSignalBlocker block(view);
    const auto checked = selections[view->objectName()].toObject();
    auto *model = view->model();
    for (int row = 0; row < model->rowCount(); ++row) {
      const auto index = model->index(row, 0);
      const auto key = selectionKey(index);
      if (index.data(Qt::CheckStateRole).isValid() && checked.contains(key))
        model->setData(index, checked[key].toBool() ? Qt::Checked : Qt::Unchecked, Qt::CheckStateRole);
    }
  }
}
} // namespace

QJsonObject WorkspaceView::savePlotRanges(QWidget *content) {
  QJsonObject result;
  for (auto *plot : plotsFor(content))
    if (!plot->objectName().isEmpty()) {
      QJsonArray rects;
      if (auto *map = dynamic_cast<SurveyMapPlot *>(plot)) {
        const auto area = map->requestedExtent();
        rects.append(QJsonArray{area.x.lower, area.x.upper, area.y.lower, area.y.upper});
        result["mapFrame"] = mapFrame(content);
      } else {
        for (auto *rect : plot->axisRects()) {
          const auto x = rect->axis(QCPAxis::atBottom)->range(), y = rect->axis(QCPAxis::atLeft)->range();
          QJsonArray ranges{x.lower, x.upper, y.lower, y.upper};
          if (auto *right = rect->axis(QCPAxis::atRight); right && right->visible() && right->tickLabels()) {
            ranges.append(right->range().lower);
            ranges.append(right->range().upper);
          }
          rects.append(ranges);
        }
      }
      result[plot->objectName()] = rects;
    }
  return result;
}

void WorkspaceView::restorePlotRanges(QWidget *content, const QJsonObject &state) {
  for (auto *plot : plotsFor(content)) {
    const auto rects = state.value(plot->objectName()).toArray();
    for (int i = 0; i < rects.size() && i < plot->axisRectCount(); ++i) {
      const auto values = rects[i].toArray();
      if (values.size() != 4 && values.size() != 6)
        continue;
      if (auto *map = dynamic_cast<SurveyMapPlot *>(plot)) {
        if (state.contains("mapFrame") && state["mapFrame"].toArray() != mapFrame(content))
          continue;
        // Legacy ranges have no frame. Restore both axes together only if
        // at least one station would be in view, otherwise retain the fit.
        const double left = values[0].toDouble(NAN), right = values[1].toDouble(NAN);
        const double bottom = values[2].toDouble(NAN), top = values[3].toDouble(NAN);
        if (left < right && bottom < top && QCPRange::validRange(left, right) && QCPRange::validRange(bottom, top)) {
          const SurveyMapPlot::Extent area{{left, right}, {bottom, top}};
          if (map->containsStation(area))
            map->setExtent(area);
        }
        continue;
      }
      const QCPAxis::AxisType sides[] = {QCPAxis::atBottom, QCPAxis::atLeft, QCPAxis::atRight};
      for (int j = 0; j < values.size()/2; ++j) {
        const double lo = values[j * 2].toDouble(), hi = values[j * 2 + 1].toDouble();
        auto *axis = plot->axisRect(i)->axis(sides[j]);
        if (axis && std::isfinite(lo) && std::isfinite(hi) && lo < hi && QCPRange::validRange(lo, hi) &&
            (axis->scaleType() != QCPAxis::stLogarithmic || lo > 0))
          axis->setRange(lo, hi);
      }
    }
    plot->replot(QCustomPlot::rpQueuedReplot);
  }
}

QJsonObject WorkspaceView::saveViewState() const {
  QJsonObject values;
  for (const auto &entry : editors)
    if (auto *widget = entry.data()) {
      QJsonObject value;
      if (auto *c = qobject_cast<QComboBox *>(widget))
        value = {{"index", c->currentIndex()},
                 {"text", c->currentText()},
                 {"data", QJsonValue::fromVariant(c->currentData())},
                 {"hasData", c->currentData().isValid()}};
      else if (auto *s = qobject_cast<QDoubleSpinBox *>(widget))
        value["value"] = s->value();
      else if (auto *s = qobject_cast<QSpinBox *>(widget))
        value["value"] = s->value();
      else if (auto *c = qobject_cast<QCheckBox *>(widget))
        value["checked"] = c->isChecked();
      else if (auto *e = qobject_cast<QLineEdit *>(widget))
        value["text"] = e->text();
      if (!value.isEmpty())
        values[widget->objectName()] = value;
    }
  QJsonObject splitters, tabs;
  for (auto *split : findChildren<QSplitter *>())
    if (!split->objectName().isEmpty())
      splitters[split->objectName()] = QString::fromLatin1(split->saveState().toBase64());
  for (auto *tab : findChildren<QTabWidget *>())
    if (!tab->objectName().isEmpty())
      tabs[tab->objectName()] = tab->currentIndex();
  return {{"controls", values},
          {"plots", savePlotRanges(const_cast<WorkspaceView *>(this))},
          {"splitters", splitters},
          {"tabs", tabs},
          {"selections", saveSelections(this)}};
}

void WorkspaceView::restoreViewState(const QJsonObject &state) {
  const auto values = state.value("controls").toObject();
  std::vector<std::unique_ptr<QSignalBlocker>> blockers;
  for (const auto &entry : editors)
    if (entry)
      blockers.emplace_back(new QSignalBlocker(entry));
  for (const auto &entry : editors)
    if (auto *widget = entry.data()) {
      if (!values.contains(widget->objectName()))
        continue;
      const auto value = values.value(widget->objectName()).toObject();
      if (auto *c = qobject_cast<QComboBox *>(widget)) {
        int index = value.value("hasData").toBool() ? c->findData(value.value("data").toVariant())
                                                    : c->findText(value.value("text").toString());
        if (index < 0 && value.value("hasData").toBool()) {
          c->addItem(tr("Unavailable: %1").arg(value.value("text").toString()),
                     value.value("data").toVariant());
          index = c->count() - 1;
        }
        if (index >= 0)
          c->setCurrentIndex(index);
      } else if (auto *s = qobject_cast<QDoubleSpinBox *>(widget)) {
        if (value.value("value").isDouble())
          s->setValue(value.value("value").toDouble());
      } else if (auto *s = qobject_cast<QSpinBox *>(widget)) {
        if (value.value("value").isDouble())
          s->setValue(value.value("value").toInt());
      } else if (auto *c = qobject_cast<QCheckBox *>(widget))
        c->setChecked(value.value("checked").toBool());
      else if (auto *e = qobject_cast<QLineEdit *>(widget))
        e->setText(value.value("text").toString());
    }
  blockers.clear();
  restoreSelections(this, state["selections"].toObject());
  if (refreshState)
    refreshState();
  const auto splits = state.value("splitters").toObject(), tabs = state.value("tabs").toObject();
  for (auto *split : findChildren<QSplitter *>())
    if (splits.contains(split->objectName()))
      split->restoreState(QByteArray::fromBase64(splits.value(split->objectName()).toString().toLatin1()));
  for (auto *tab : findChildren<QTabWidget *>())
    if (tabs.contains(tab->objectName()))
      tab->setCurrentIndex(tabs.value(tab->objectName()).toInt());
  const auto ranges = state.value("plots").toObject();
  restorePlotRanges(this, ranges);
  if (hasDeferredPlots())
    pendingPlotRanges = ranges;
}
