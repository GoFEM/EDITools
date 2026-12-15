#include "ui/workspace/CommandIcons.h"
#include <QApplication>
#include <QIconEngine>
#include <QPainter>
#include <QFile>
#include <QPalette>

namespace {
class CommandIconEngine final : public QIconEngine
{
public:
  CommandIconEngine(const QString &path, QColor accent) : glyph(path), accent(accent) {}
  QIconEngine *clone() const override { return new CommandIconEngine(*this); }
  bool isNull() override { return glyph.isNull(); }
  QPixmap scaledPixmap(const QSize &size, QIcon::Mode mode, QIcon::State state, qreal scale) override
  {
    auto result = glyph.pixmap(size, scale, QIcon::Normal, state);
    if(result.isNull()) return result;
    const auto group = mode == QIcon::Disabled ? QPalette::Disabled : QPalette::Active;
    const auto role = mode == QIcon::Selected ? QPalette::HighlightedText : QPalette::ButtonText;
    QPainter tint(&result);
    tint.setCompositionMode(QPainter::CompositionMode_SourceIn);
    const auto palette = QApplication::palette();
    QColor ink = palette.color(group, role);
    if(accent.isValid() && (mode == QIcon::Normal || mode == QIcon::Active)) {
      ink = accent;
      if(palette.color(QPalette::Base).lightness() < 128) ink = ink.lighter(180);
    }
    tint.fillRect(result.rect(), ink);
    return result;
  }
  QPixmap pixmap(const QSize &size, QIcon::Mode mode, QIcon::State state) override
  {
    return scaledPixmap(size, mode, state, 1);
  }
  void paint(QPainter *painter, const QRect &rect, QIcon::Mode mode, QIcon::State state) override
  {
    painter->drawPixmap(rect, scaledPixmap(rect.size(), mode, state, painter->device()->devicePixelRatioF()));
  }
private:
  QIcon glyph;
  QColor accent;
};
}

QIcon commandIcon(const char *name, bool accent)
{
  // Explicit initialization also retains the resource object when linking the UI library.
  static const bool initialized = [] { Q_INIT_RESOURCE(icons); return true; }();
  Q_UNUSED(initialized);
  const QString key = QLatin1String(name);
  QColor color;
  if(accent) {
    color = QColor("#216499");
    if(key == "folder-open" || key == "edit" || key == "filter") color = QColor("#ab5a11");
    if(key == "document-pdf" || key == "close") color = QColor("#b7424e");
    if(key == "map" || key == "layer" || key == "profile" || key.startsWith("checkmark") ||
       key.startsWith("document-arrow") || key == "mountain-location-top") color = QColor("#08796b");
  }
  const auto custom = QStringLiteral(":/Icons/tools/%1.svg").arg(key);
  const auto path = QFile::exists(custom) ? custom : QStringLiteral(":/Icons/fluent/%1.svg").arg(key);
  return QIcon(new CommandIconEngine(path, color));
}
