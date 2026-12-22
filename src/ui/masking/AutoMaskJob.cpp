#include "ui/masking/AutoMaskJob.h"
#include "core/AutoMaskSource.h"
#include <QProgressDialog>
#include <QPromise>
#include <QThreadPool>

AutoMaskJob::~AutoMaskJob() { cancel(); }

void AutoMaskJob::cancel() {
  if (watcher) {
    watcher->cancel();
    watcher->disconnect();
    watcher->deleteLater();
    watcher = nullptr;
  }
  if (progress) {
    progress->hide();
    progress->deleteLater();
    progress = nullptr;
  }
}

void AutoMaskJob::start(std::shared_ptr<const MTSurveyData> snapshot, std::set<std::string> targets,
                        AutoMask::Options options, std::function<void(Outcome)> finished,
                        QProgressDialog *dialog) {
  cancel();
  if(indexedSnapshot.lock() != snapshot) {
    indexedSnapshot = snapshot;
    sourceIndex = std::make_shared<AutoMask::SourceIndex>(*snapshot);
  }
  watcher = new QFutureWatcher<Outcome>(this);
  progress = dialog;
  if (progress) {
    // A modal QProgressDialog pumps nested events on setValue().
    progress->setAutoClose(false);
    progress->setAutoReset(false);
    progress->setRange(0, int(targets.size()));
    progress->setValue(0);
    connect(watcher, &QFutureWatcherBase::progressValueChanged, progress, &QProgressDialog::setValue);
    connect(progress, &QProgressDialog::canceled, watcher, &QFutureWatcherBase::cancel);
    progress->show();
  }
  connect(watcher, &QFutureWatcherBase::finished, this, [this, finished = std::move(finished)] {
    Outcome outcome;
    if (watcher->isCanceled() || (progress && progress->wasCanceled()))
      outcome.result.cancelled = true;
    else
      outcome = watcher->future().takeResult();
    cancel();
    finished(std::move(outcome));
  });

  QPromise<Outcome> promise;
  promise.start();
  promise.setProgressRange(0, int(targets.size()));
  watcher->setFuture(promise.future());
  QThreadPool::globalInstance()->start([snapshot = std::move(snapshot), targets = std::move(targets),
                                        options, index = sourceIndex, promise = std::move(promise)]() mutable {
    Outcome outcome;
    try {
      outcome.result = AutoMask::analyse(*snapshot, targets, options, [&](unsigned done, unsigned) {
        promise.setProgressValue(int(done));
        return !promise.isCanceled();
      }, index.get());
    } catch (const std::exception &error) {
      outcome.error = QString::fromUtf8(error.what());
    } catch (...) {
      outcome.error = tr("Auto-mask analysis failed.");
    }
    promise.addResult(std::move(outcome));
    promise.finish();
  });
}
