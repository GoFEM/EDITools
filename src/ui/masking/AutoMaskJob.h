#pragma once
#include "core/AutoMask.h"
#include <QFutureWatcher>
#include <QPointer>
#include <memory>

class QProgressDialog;

// A single cancellable analysis. Only the immutable input and promise cross
// threads. Superseded jobs may finish, but can never publish their results.
class AutoMaskJob : public QObject {
public:
  struct Outcome {
    AutoMask::Result result;
    QString error;
  };
  ~AutoMaskJob() override;
  void cancel();
  void start(std::shared_ptr<const MTSurveyData> snapshot, std::set<std::string> targets,
             AutoMask::Options options, std::function<void(Outcome)> finished,
             QProgressDialog *dialog = nullptr);

private:
  std::weak_ptr<const MTSurveyData> indexedSnapshot;
  std::shared_ptr<const AutoMask::SourceIndex> sourceIndex;
  QFutureWatcher<Outcome> *watcher = nullptr;
  QPointer<QProgressDialog> progress;
};
