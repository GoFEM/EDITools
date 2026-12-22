#include "ui/analysis/ComponentChecks.h"
#include "ui/plots/MTDataPlot.h"
#include <QHBoxLayout>
#include <QToolButton>

ComponentChecks::Style ComponentChecks::styleFor(RealDataType component) {
  const auto &colors = PlotColors::componentColors();
  switch(component) {
    case RealZxy: return {colors[1], QCPScatterStyle::ssCircle, Qt::SolidLine};
    case RealZyx: return {colors[2], QCPScatterStyle::ssSquare, Qt::DashLine};
    case RealZxx: return {colors[0], QCPScatterStyle::ssTriangle, Qt::DotLine};
    case RealZyy: return {colors[3], QCPScatterStyle::ssTriangleInverted, Qt::DashDotLine};
    case RealTzx: return {QColor("#00796b"), QCPScatterStyle::ssDiamond, Qt::SolidLine};
    case RealTzy: return {QColor("#7e46aa"), QCPScatterStyle::ssPlusSquare, Qt::DashLine};
    default: return {Qt::black, QCPScatterStyle::ssCircle, Qt::SolidLine};
  }
}

ComponentChecks::ComponentChecks(QWidget *parent, const QString &prefix, bool stationColors)
    : QWidget(parent), prefix(prefix), stationColors(stationColors), row(new QHBoxLayout(this)) {
  setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Fixed);
  row->setContentsMargins(0, 0, 0, 0);
  row->setSpacing(8);
  for(bool on : {true, false}) {
    auto *button = new QToolButton(this);
    button->setObjectName(prefix + (on ? "All" : "None"));
    button->setText(on ? tr("All") : tr("None"));
    button->setAccessibleName(on ? tr("Show all components") : tr("Hide all components"));
    button->setAutoRaise(true);
    row->addWidget(button);
    connect(button, &QToolButton::clicked, this, [this, on] { selectAll(on); });
  }
  row->addStretch();
}

QCheckBox *ComponentChecks::add(RealDataType component, const QString &key, const QString &title, bool checked) {
  auto *box = new QCheckBox(title, this);
  box->setObjectName(prefix + key);
  box->setChecked(checked);
  const auto style = styleFor(component);
  const QColor color = stationColors ? palette().color(QPalette::WindowText) : style.color;
  const QSize size(stationColors ? 34 : 14, 14);
  QPixmap icon(size*2);
  icon.setDevicePixelRatio(2.);
  icon.fill(Qt::transparent);
  QCPPainter painter(&icon);
  painter.setAntialiasing(true);
  if(stationColors) {
    painter.setPen(QPen(color, 1.4, style.line));
    painter.drawLine(QPointF(1, 7), QPointF(size.width()-1, 7));
  }
  const QCPScatterStyle symbol(style.marker, QPen(color, 1.5), QBrush(color), 8.);
  symbol.applyTo(&painter, QPen(color));
  symbol.drawShape(&painter, .5*size.width(), 7.);
  painter.end();
  box->setIcon(QIcon(icon));
  box->setIconSize(size);
  row->insertWidget(int(items.size()), box);
  items.push_back({component, box});
  connect(box, &QCheckBox::toggled, this, &ComponentChecks::changed);
  return box;
}

void ComponentChecks::selectAll(bool on) {
  bool modified = false;
  for(const auto &item : items) {
    if(item.box->isHidden() || item.box->isChecked() == on) continue;
    const QSignalBlocker block(item.box);
    item.box->setChecked(on);
    modified = true;
  }
  if(modified) emit changed();
}

void ComponentChecks::selectOnly(RealDataType component) {
  for(const auto &item : items) {
    const QSignalBlocker block(item.box);
    item.box->setChecked(item.type == component);
  }
}
