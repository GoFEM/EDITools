#pragma once
#include "core/AutoMask.h"
#include <QString>

class QCustomPlot;
class QCPAxisRect;
class QCPItemRect;
class QTextStream;

namespace AutoMaskDisplay {
QString interval(const AutoMask::Finding &f);
QString title(const AutoMask::Finding &f);
QString sourceText(const AutoMask::Point &p);
QString planText(const AutoMask::Edits &edits);
QString dispersionText(const AutoMask::Result &result);
struct Overlay {
  RealDataType component;
  double first, last; // seconds on the displayed grid
  QString help;
  bool stripe;
};
std::vector<Overlay> overlays(const AutoMask::Result &result);
QCPItemRect *shade(QCustomPlot *plot, QCPAxisRect *axis, double first, double last, bool stripe = false);
void writeAudit(QTextStream &out, const AutoMask::Result &result, const AutoMask::Options &options,
                const std::vector<bool> &checked, const std::vector<bool> &keepDiagonal,
                bool paired, bool linked, const AutoMask::Edits &edits);
}
