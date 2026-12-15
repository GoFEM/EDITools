#pragma once

#include <QPointer>
#include <QToolBar>
#include <vector>

class QCompleter;
class QLineEdit;
class QMainWindow;
class QStackedWidget;
class QTabBar;
class QToolButton;

// Menus, shortcuts, quick access and ribbon buttons share the same actions.
class CommandRibbon : public QToolBar
{
public:
  enum class Layout { Large, Compact };
  struct Group {
    QString title;
    std::vector<QAction *> actions;
    QWidget *controls = nullptr;
    Layout layout = Layout::Large;
  };
  struct Page { QString title; std::vector<Group> groups; QString id; };

  CommandRibbon(QMainWindow &window, const std::vector<QAction *> &quickActions,
                const std::vector<Page> &pages, QAction *about);
  static QWidget *controlPage(const Page &page, QWidget *parent);
  void showPage(int index);
  void showPage(const QString &id);
  void setContext(const QString &key, const std::vector<Page> &pages, bool select = false);
  void releaseContext(const QString &key);

private:
  bool eventFilter(QObject *object, QEvent *event) override;
  void resizeEvent(QResizeEvent *event) override;
  void resizeBody(int height, bool save);
  QWidget *resizeHandle = nullptr;
  int defaultBodyHeight = 120;
  int dragStartY = 0, dragStartHeight = 0;
  bool dragging = false;
  void updateDisplay();
  void appendPage(const Page &page, const QString &context = {});
  void setupSearch(QWidget *panel);
  void refreshSearch();
  struct BorrowedControl { QPointer<QWidget> widget, parent; };
  struct PageRecord { QString id, context; QPointer<QWidget> widget; std::vector<BorrowedControl> controls; };
  std::vector<PageRecord> records;
  QMainWindow &window;
  QTabBar *tabs;
  QStackedWidget *body;
  QToolButton *collapseButton;
  QLineEdit *search;
  QCompleter *completion;
  struct Destination { QPointer<QWidget> page, target; };
  QMap<QString, Destination> destinations;
  QAction *classic;
  QAction *collapsed;
};
