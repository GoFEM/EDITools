#include "ui/workspace/CommandRibbon.h"

#include <QAction>
#include <QGridLayout>
#include <QLabel>
#include <QMainWindow>
#include <QMenu>
#include <QMenuBar>
#include <QScrollArea>
#include <QScrollBar>
#include <QSettings>
#include <QStackedWidget>
#include <QTabBar>
#include <QToolButton>
#include <QMouseEvent>
#include <QKeyEvent>

#include <QCompleter>
#include <QAbstractItemView>
#include <QLineEdit>
#include <QShortcut>
#include <QStringListModel>
#include <QToolTip>

namespace {
enum class ButtonStyle { Quick, Large, Compact };

QToolButton *commandButton(QAction *action, QWidget *parent, ButtonStyle style)
{
  auto *tool = new QToolButton(parent);
  tool->setDefaultAction(action);
  const bool large = style == ButtonStyle::Large && !action->icon().isNull();
  tool->setToolButtonStyle(style == ButtonStyle::Quick ? Qt::ToolButtonIconOnly :
                           large ? Qt::ToolButtonTextUnderIcon : Qt::ToolButtonTextBesideIcon);
  const int size = large ? 36 : 22;
  tool->setIconSize(QSize(size, size));
  tool->setAutoRaise(true);
  tool->setProperty("command", true);
  tool->setProperty("large", large);
  tool->setAccessibleName(action->text().remove('&'));
  if(action->menu()) tool->setPopupMode(QToolButton::InstantPopup);
  tool->setVisible(action->isVisible());
  QObject::connect(action, &QAction::changed, tool, [tool, action] { tool->setVisible(action->isVisible()); });
  return tool;
}

// A conditional group takes its separator and caption with it when hidden.
class RibbonGroup : public QWidget {
public:
  RibbonGroup(const CommandRibbon::Group &group, QWidget *parent) : QWidget(parent) {
    setProperty("section", true);
    auto *column = new QVBoxLayout(this);
    column->setContentsMargins(7, 4, 7, 4);
    column->setSpacing(2);
    if(!group.title.isEmpty()) {
      auto *caption = new QLabel(group.title, this);
      caption->setProperty("caption", true);
      caption->setAlignment(Qt::AlignCenter);
      caption->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Fixed);
      column->addWidget(caption);
    }
    if(!group.actions.empty()) {
      const bool compact = group.layout == CommandRibbon::Layout::Compact;
      auto *grid = new QGridLayout;
      grid->setSpacing(2);
      const int rows = compact ? (group.actions.size() > 4 ? 3 : 2) : 1;
      int index = 0;
      for(auto *action : group.actions) {
        auto *tool = commandButton(action, this, compact ? ButtonStyle::Compact : ButtonStyle::Large);
        if(rows == 3) tool->setProperty("dense", true);
        grid->addWidget(tool, index % rows, index / rows);
        ++index;
      }
      column->addLayout(grid, 1);
    }
    if(group.controls) {
      auto *controls = group.controls;
      column->addWidget(controls, 1);
      controls->installEventFilter(this);
      controls->show();
      setVisible(!controls->property("ribbonHidden").toBool());
    }
  }
protected:
  bool eventFilter(QObject *object, QEvent *event) override {
    if(event->type() == QEvent::DynamicPropertyChange &&
       static_cast<QDynamicPropertyChangeEvent *>(event)->propertyName() == "ribbonHidden")
      setVisible(!object->property("ribbonHidden").toBool());
    return false;
  }
};
}

QWidget *CommandRibbon::controlPage(const Page &page, QWidget *parent)
{
  auto *content = new QWidget;
  content->setObjectName("ribbonContent");
  auto *row = new QHBoxLayout(content);
  row->setContentsMargins(2, 2, 0, 0);
  row->setSpacing(0);
  for(const auto &group : page.groups) row->addWidget(new RibbonGroup(group, content));
  row->addStretch();
  auto *scroll = new QScrollArea(parent);
  scroll->setFrameShape(QFrame::NoFrame);
  scroll->setWidgetResizable(true);
  scroll->setWidget(content);
  return scroll;
}

void CommandRibbon::appendPage(const Page &page, const QString &context)
{
  PageRecord record{page.id.isEmpty() ? QString(page.title).remove('&') : page.id, context, {}, {}};
  for(const auto &group : page.groups) {
    for(auto *action : group.actions)
      if(!window.actions().contains(action)) window.addAction(action);
    if(group.controls) record.controls.push_back({group.controls, group.controls->parentWidget()});
  }
  record.widget = controlPage(page, body);
  body->addWidget(record.widget);
  records.push_back(std::move(record));
  tabs->addTab(page.title);
}

void CommandRibbon::setupSearch(QWidget *panel)
{
  search = new QLineEdit(panel);
  search->setObjectName("ribbonSearch");
  search->setClearButtonEnabled(true);
  search->setPlaceholderText(tr("Find a command   Ctrl+K"));
  search->setAccessibleName(tr("Find a command"));
  search->setToolTip(tr("Find a command or setting on the available pages. Select a result to reveal it."));
  search->setFixedWidth(qMax(186, fontMetrics().horizontalAdvance(search->placeholderText()) + 32));
  completion = new QCompleter(new QStringListModel(search), search);
  completion->setCaseSensitivity(Qt::CaseInsensitive);
  completion->setFilterMode(Qt::MatchContains);
  completion->setMaxVisibleItems(12);
  completion->popup()->setMinimumWidth(360);
  search->setCompleter(completion);
  search->installEventFilter(this);
  connect(search, &QLineEdit::textEdited, this, [this] { refreshSearch(); });
  connect(completion, qOverload<const QString &>(&QCompleter::activated), this, [this](const QString &result) {
    const auto destination = destinations.value(result);
    search->clear();
    if(!destination.page || !destination.target) return;
    showPage(body->indexOf(destination.page));
    auto *scroll = qobject_cast<QScrollArea *>(destination.page.data());
    if(scroll) scroll->ensureWidgetVisible(destination.target, 20, 10);
    destination.target->setFocus(Qt::ShortcutFocusReason);
    if(!destination.target->isEnabled()) tabs->setFocus();
    QToolTip::showText(destination.target->mapToGlobal(destination.target->rect().bottomLeft()),
                       result, destination.target, {}, 2000);
  });
  const QKeySequence key(Qt::CTRL | Qt::Key_K);
  for(auto *action : window.findChildren<QAction *>())
    if(action->shortcuts().contains(key)) return;
  auto *shortcut = new QShortcut(key, &window);
  connect(shortcut, &QShortcut::activated, this, [this] {
    search->show();
    search->setFocus(Qt::ShortcutFocusReason);
    search->selectAll();
  });
}

void CommandRibbon::refreshSearch()
{
  destinations.clear();
  for(int i = 0; i < tabs->count(); ++i) {
    if(!tabs->isTabVisible(i)) continue;
    auto *page = body->widget(i);
    const auto title = tabs->tabText(i).remove('&');
    for(auto *widget : page->findChildren<QWidget *>()) {
      if(!widget->isVisibleTo(page)) continue;
      QString label = widget->accessibleName();
      if(auto *button = qobject_cast<QAbstractButton *>(widget)) {
        if(auto *tool = qobject_cast<QToolButton *>(button); tool && tool->defaultAction())
          label = tool->defaultAction()->iconText();
        else label = button->text();
      } else if(auto *caption = qobject_cast<QLabel *>(widget); caption && caption->buddy()) {
        label = caption->text().remove(':');
        widget = caption->buddy();
      } else if(widget->focusPolicy() == Qt::NoFocus) continue;
      label = label.remove('&').trimmed();
      if(!label.isEmpty()) destinations.insert(title + "  ›  " + label, {page, widget});
    }
  }
  auto *model = static_cast<QStringListModel *>(completion->model());
  if(model->stringList() != destinations.keys()) model->setStringList(destinations.keys());
}

void CommandRibbon::resizeEvent(QResizeEvent *event)
{
  QToolBar::resizeEvent(event);
  search->setVisible(width() >= 1130 || search->hasFocus());
}

CommandRibbon::CommandRibbon(QMainWindow &window, const std::vector<QAction *> &quickActions,
                             const std::vector<Page> &pages, QAction *about)
  : QToolBar(tr("Commands"), &window), window(window)
{
  setObjectName("commandRibbon");
  // Keep the native palette for inputs and menus. The selected tab, command
  // toggles and keyboard focus use the desktop's highlight colour.
  setStyleSheet(R"(
    QToolBar#commandRibbon { border: 0; padding: 0; spacing: 0; background: palette(window); }
    #ribbonTabs::tab { background: transparent; padding: 9px 13px 8px; border-bottom: 3px solid transparent; }
    #ribbonTabs::tab:hover { background: palette(alternate-base); }
    #ribbonTabs::tab:selected { background: palette(base); border-bottom-color: palette(highlight); font-weight: bold; }
    #ribbonSearch { border: 1px solid palette(midlight); border-radius: 6px; padding: 5px 8px; background: palette(base); }
    #ribbonSearch:focus { border-color: palette(highlight); }
    #ribbonContent { background: palette(base); }
    QWidget[section="true"] { border-right: 1px solid palette(midlight); }
    QLabel[caption="true"] { font-weight: 600; color: palette(text); padding: 1px 5px; }
    QToolButton[command="true"] { border: 1px solid transparent; border-radius: 5px; padding: 3px 6px; }
    QToolButton[large="true"] { padding: 4px 9px; min-width: 62px; }
    QToolButton[dense="true"] { padding: 0px 4px; }
    QToolButton[command="true"]:hover { background: palette(alternate-base); border-color: palette(mid); }
    QToolButton[command="true"]:checked { background: palette(alternate-base); border-color: palette(highlight); }
    QToolButton[command="true"]:pressed { background: palette(midlight); }
    QToolButton[command="true"]:focus { border: 2px solid palette(highlight); }
    #ribbonResizeHandle { background: palette(window); border: 0; border-top: 1px solid palette(midlight); }
    #ribbonResizeHandle:hover, #ribbonResizeHandle:focus { background: palette(highlight); }
  )");
  setMovable(false);
  setFloatable(false);
  setAllowedAreas(Qt::TopToolBarArea);
  setContextMenuPolicy(Qt::PreventContextMenu);
  toggleViewAction()->setEnabled(false);
  auto *panel = new QWidget(this);
  panel->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);
  auto *layout = new QVBoxLayout(panel);
  layout->setContentsMargins(4, 0, 4, 0);
  layout->setSpacing(0);
  auto *header = new QHBoxLayout;
  header->setSpacing(2);
  layout->addLayout(header);
  for(auto *action : quickActions) {
    window.addAction(action);
    header->addWidget(commandButton(action, panel, ButtonStyle::Quick));
  }
  if(!quickActions.empty()) header->addSpacing(12);
  tabs = new QTabBar(panel);
  tabs->setObjectName("ribbonTabs");
  tabs->setAccessibleName(tr("Command categories"));
  tabs->setExpanding(false);
  tabs->setDrawBase(false);
  tabs->setUsesScrollButtons(true);
  header->addWidget(tabs, 1);
  setupSearch(panel);
  header->addWidget(search);
  header->addSpacing(6);

  auto *menu = new QMenu(this);
  collapsed = menu->addAction(tr("Collapse ribbon"));
  collapsed->setObjectName("actionCollapse_ribbon");
  collapsed->setCheckable(true);
  collapsed->setShortcut(QKeySequence(Qt::CTRL | Qt::Key_F1));
  collapsed->setToolTip(tr("Show only the tab row. Select a tab to expand the commands. Ctrl+F1 toggles this setting."));
  window.addAction(collapsed);
  collapseButton = commandButton(collapsed, panel, ButtonStyle::Quick);
  collapseButton->setToolButtonStyle(Qt::ToolButtonIconOnly);
  header->addWidget(collapseButton);
  classic = menu->addAction(tr("Classic menus"));
  classic->setObjectName("actionClassic_menus");
  classic->setCheckable(true);
  classic->setToolTip(tr("Use the traditional menu bar. Open, Save, Undo and Redo stay available below it."));
  menu->addSeparator();
  menu->addAction(about);
  auto *interface = new QToolButton(panel);
  interface->setObjectName("ribbonInterface");
  interface->setText(tr("Interface"));
  interface->setToolTip(tr("Choose classic menus or collapse the ribbon"));
  interface->setAutoRaise(true);
  interface->setMenu(menu);
  interface->setPopupMode(QToolButton::InstantPopup);
  header->addWidget(interface);

  body = new QStackedWidget(panel);
  body->setObjectName("ribbonPages");
  layout->addWidget(body);
  for(const auto &page : pages) appendPage(page);
  defaultBodyHeight = qMax(112, fontMetrics().height() * 3 + 68);
  resizeBody(QSettings().value("interface/ribbonHeight", defaultBodyHeight).toInt(), false);
  auto *grip = new QFrame(panel);
  resizeHandle = grip;
  grip->setObjectName("ribbonResizeHandle");
  grip->setFrameShape(QFrame::HLine);
  grip->setFixedHeight(7);
  grip->setCursor(Qt::SplitVCursor);
  grip->setMouseTracking(true);
  grip->setFocusPolicy(Qt::StrongFocus);
  grip->setAccessibleName(tr("Ribbon height"));
  grip->setToolTip(tr("Drag to resize the ribbon. Up/Down adjusts its height; Home or double-click restores the default."));
  grip->installEventFilter(this);
  layout->addWidget(grip);
  addWidget(panel);
  window.addToolBar(Qt::TopToolBarArea, this);

  QSettings settings;
  classic->setChecked(settings.value("interface/classicMenus", false).toBool());
  collapsed->setChecked(settings.value("interface/ribbonCollapsed", false).toBool());
  tabs->setCurrentIndex(qBound(0, settings.value("interface/ribbonTab", 0).toInt(), tabs->count() - 1));
  body->setCurrentIndex(tabs->currentIndex());
  connect(tabs, &QTabBar::currentChanged, this, [this](int index) {
    body->setCurrentIndex(index);
    collapsed->setChecked(false);
    QSettings().setValue("interface/ribbonTab", index);
  });
  connect(tabs, &QTabBar::tabBarClicked, this, [this](int index) { if(index >= 0) collapsed->setChecked(false); });
  connect(tabs, &QTabBar::tabBarDoubleClicked, this, [this](int index) { if(index >= 0) collapsed->toggle(); });
  connect(classic, &QAction::toggled, this, [this](bool checked) {
    QSettings().setValue("interface/classicMenus", checked);
    updateDisplay();
  });
  connect(collapsed, &QAction::toggled, this, [this](bool checked) {
    QSettings().setValue("interface/ribbonCollapsed", checked);
    updateDisplay();
  });
  updateDisplay();
}

void CommandRibbon::updateDisplay()
{
  window.menuBar()->setVisible(classic->isChecked());
  tabs->setVisible(!classic->isChecked());
  collapseButton->setVisible(!classic->isChecked());
  collapsed->setEnabled(!classic->isChecked());
  collapseButton->setArrowType(collapsed->isChecked() ? Qt::DownArrow : Qt::UpArrow);
  body->setVisible(!classic->isChecked() && !collapsed->isChecked());
  resizeHandle->setVisible(!classic->isChecked() && !collapsed->isChecked());
}

void CommandRibbon::resizeBody(int height, bool save)
{
  body->setFixedHeight(qBound(48, height, 600));
  if(save) QSettings().setValue("interface/ribbonHeight", body->minimumHeight());
}

bool CommandRibbon::eventFilter(QObject *object, QEvent *event)
{
  if(object == search) {
    if(event->type() == QEvent::FocusIn) refreshSearch();
    if(event->type() == QEvent::FocusOut && width() < 1130) search->hide();
    if(event->type() == QEvent::KeyPress && static_cast<QKeyEvent *>(event)->key() == Qt::Key_Escape) {
      search->clear(); tabs->setFocus(); return true;
    }
  }
  if(object == resizeHandle) {
    if(event->type() == QEvent::MouseButtonDblClick) {
      if(static_cast<QMouseEvent *>(event)->button() == Qt::LeftButton) {
        dragging = false; resizeBody(defaultBodyHeight, true); return true;
      }
    } else if(event->type() == QEvent::MouseButtonPress) {
      auto *mouse = static_cast<QMouseEvent *>(event);
      if(mouse->button() == Qt::LeftButton) {
        dragging = true; dragStartY = qRound(mouse->globalPosition().y()); dragStartHeight = body->minimumHeight();
        resizeHandle->setFocus(); return true;
      }
    } else if(event->type() == QEvent::MouseMove && dragging) {
      resizeBody(dragStartHeight + qRound(static_cast<QMouseEvent *>(event)->globalPosition().y()) - dragStartY, false);
      return true;
    } else if(event->type() == QEvent::MouseButtonRelease && dragging) {
      dragging = false; resizeBody(body->minimumHeight(), true); return true;
    } else if(event->type() == QEvent::KeyPress) {
      const auto *key = static_cast<QKeyEvent *>(event);
      const int step = key->modifiers().testFlag(Qt::ShiftModifier) ? 32 : 8;
      if(key->key() == Qt::Key_Up || key->key() == Qt::Key_Down) {
        resizeBody(body->minimumHeight() + (key->key() == Qt::Key_Up ? -step : step), true); return true;
      }
      if(key->key() == Qt::Key_Home) { resizeBody(defaultBodyHeight, true); return true; }
    }
  }
  return QToolBar::eventFilter(object, event);
}

void CommandRibbon::showPage(int index)
{
  classic->setChecked(false);
  collapsed->setChecked(false);
  tabs->setCurrentIndex(index);
}

void CommandRibbon::showPage(const QString &id)
{
  for(unsigned i = 0; i < records.size(); ++i)
    if(records[i].id == id && tabs->isTabVisible(i)) { showPage(int(i)); return; }
}
void CommandRibbon::setContext(const QString &key, const std::vector<Page> &pages, bool select)
{
  const bool wasContext = tabs->currentIndex() >= 0 && !records[tabs->currentIndex()].context.isEmpty();
  bool exists = false;
  for(const auto &record: records) if(record.context == key) exists = true;
  if(!exists) for(const auto &page: pages) appendPage(page, key);
  int first = -1;
  for(unsigned i = 0; i < records.size(); ++i) {
    const bool visible = records[i].context.isEmpty() || records[i].context == key;
    tabs->setTabVisible(i, visible);
    if(records[i].context == key && first < 0) first = int(i);
  }
  if(first >= 0 && (select || wasContext)) showPage(first);
}
void CommandRibbon::releaseContext(const QString &key)
{
  for(int i = int(records.size()) - 1; i >= 0; --i) if(records[i].context == key) {
    for(const auto &control: records[i].controls) if(control.widget) {
      control.widget->hide(); control.widget->setParent(control.parent);
    }
    auto *page = records[i].widget.data(); body->removeWidget(page); tabs->removeTab(i);
    records.erase(records.begin() + i); delete page;
  }
}
