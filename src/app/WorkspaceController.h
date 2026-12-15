#pragma once

#include <QJsonObject>
#include <QList>
#include <QObject>

class MainWindow;
class PeriodMapWindow;
class QStackedWidget;
class WorkspaceTabs;
class WorkspaceView;
namespace Ui { class MainWindow; }

// Owns the tab lifecycle and hands the shared map and ribbon to the active view.
class WorkspaceController final : public QObject {
public:
  explicit WorkspaceController(MainWindow &window);
  QWidget *openWorkspace(const QString &type, bool create = false, const QJsonObject &saved = {});
  WorkspaceView *activeAnalysis() const;
  void activateWorkspace();
  void syncCentralMap(bool refreshCoordinates = false);
  void showTF();
  void setLinkTensorMasks(bool enabled);
  PeriodMapWindow *reportMap() const;
  void refresh();
  QJsonObject saveWorkspace() const;
  void restoreWorkspace(const QJsonObject &state);
  void clearWorkspace();

private:
  WorkspaceView *createWorkspaceView(const QString &type);
  void updateWorkspaceActions();
  QJsonObject workspaceSnapshot(QWidget *view) const;
  void exportWorkspace(const QString &format);

  MainWindow &host;
  Ui::MainWindow *ui;
  WorkspaceTabs *workspaces = nullptr;
  QStackedWidget *sharedMapHost = nullptr;
  QList<QJsonObject> closedViews;
  bool restoringWorkspace = false;
};
