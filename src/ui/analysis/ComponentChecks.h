#pragma once

#include "core/Datum.h"
#include "qcustomplot.h"
#include <QCheckBox>
#include <vector>
class QHBoxLayout;

// Inline key for analysis plots. A station comparison uses symbols and
// line styles for components, leaving colour free to identify the station.
class ComponentChecks final : public QWidget {
  Q_OBJECT
public:
  struct Style {
    QColor color;
    QCPScatterStyle::ScatterShape marker;
    Qt::PenStyle line;
  };
  struct Choice {
    RealDataType type;
    QCheckBox *box;
    bool selected() const { return !box->isHidden() && box->isChecked(); }
  };
  static Style styleFor(RealDataType component);
  ComponentChecks(QWidget *parent, const QString &prefix, bool stationColors = false);
  QCheckBox *add(RealDataType component, const QString &key, const QString &title, bool checked);
  const std::vector<Choice> &choices() const { return items; }
  void selectOnly(RealDataType component);
signals:
  void changed();
private:
  void selectAll(bool on);
  QString prefix;
  bool stationColors;
  QHBoxLayout *row;
  std::vector<Choice> items;
};
