#ifndef EDITOOLS_EXPORT_PREVIEW_H
#define EDITOOLS_EXPORT_PREVIEW_H
#include "core/SurveyExport.h"
#include <QWidget>
#include <functional>
class QLabel;
class QCheckBox;
class QListWidget;
class QTableWidget;
class ExportPreview : public QWidget {
  Q_OBJECT
public:
  explicit ExportPreview(QWidget *parent = nullptr);
  static void populatePeriods(QListWidget *list, const MTSurveyData &survey);
  bool update(const MTSurveyData &survey, const NativeMT::Options &options, SurveyExport::Format format);
  const NativeMT::Export &result() const { return prepared; }
signals:
  void optionsChanged();

private:
  NativeMT::Export prepared;
  QLabel *summary, *details;
  QCheckBox *compatibleNames;
  QTableWidget *stations, *periods, *components;
};
// Writes a complete set, asking once before replacing existing outputs.
// Returns false on cancellation. Throws on failure after attempting rollback.
bool writeSurveyExport(const QString &path, const NativeMT::Export &result, SurveyExport::Format format,
                       const std::function<bool(const QStringList &)> &confirmReplace);
// Returns the chosen observation path, or empty on cancellation.
QString saveSurveyExport(QWidget *parent, const NativeMT::Export &result, SurveyExport::Format format,
                         const QString &directory);
#endif
