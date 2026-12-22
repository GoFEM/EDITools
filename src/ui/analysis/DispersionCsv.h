#pragma once

#include "core/Dispersion.h"
class QString;
class QTextStream;

namespace DispersionCsv {
// The mask audit uses the same columns as the station export, prefixed
// with "# dispersion," to keep existing point-table readers compatible.
enum class Format { Station, Audit };
void header(QTextStream &out, Format format = Format::Station);
void rows(QTextStream &out, const QString &station, RealDataType component, Dispersion::Relation relation,
          const Dispersion::Options &options, const Dispersion::Result &result, bool fromSavedSource,
          Format format = Format::Station);
}
