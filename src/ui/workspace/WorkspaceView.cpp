#include "ui/workspace/WorkspaceView.h"
#include "core/MTSurveyData.h"
#include "ui/ToolTips.h"
#include <algorithm>
#include <QAbstractButton>
#include <QComboBox>
#include <QEvent>
#include <QGridLayout>
#include <QLabel>
#include <QRegularExpression>
#include <QTabWidget>

WorkspaceView::WorkspaceView(QWidget *parent) : QWidget(parent) {}
WorkspaceView::~WorkspaceView() {
  // These widgets may be reparented to the main window while displayed there.
  for (const auto &map : sharedMaps)
    delete map.data();
  for (const auto &group : groups)
    delete group.widget.data();
}

void WorkspaceView::refreshSurvey(const std::shared_ptr<MTSurveyData> &survey, const Responses &responses) {
  if (!surveyDirty)
    return;
  const auto coordinates = survey ? QString::fromStdString(survey->coordinates().description()) : QString();
  const bool preserveRanges = surveyInitialized && surveyCoordinates == coordinates;
  const auto ranges = preserveRanges ? savePlotRanges(this) : QJsonObject();
  pendingPlotRanges = {};
  surveyDirty = false;
  refreshData(survey, responses);
  surveyCoordinates = coordinates;
  surveyInitialized = true;
  if (preserveRanges) {
    restorePlotRanges(this, ranges);
    if (hasDeferredPlots())
      pendingPlotRanges = ranges;
  }
}

void WorkspaceView::restorePendingPlotRanges() {
  if (pendingPlotRanges.isEmpty())
    return;
  restorePlotRanges(this, pendingPlotRanges);
  pendingPlotRanges = {};
}

void WorkspaceView::setCentralMaps(const QList<QWidget *> &maps, const QStringList &labels,
                                   const QString &toolPage) {
  for (auto *map : maps) {
    map->hide();
    map->setParent(this);
    map->setMinimumSize(0, 0);
    sharedMaps.append(map);
  }
  if (maps.size() > 1) {
    auto *choice = new QComboBox(this);
    sharedMapChoice = choice;
    choice->setObjectName("sharedMapChoice");
    choice->addItems(labels);
    connect(choice, QOverload<int>::of(&QComboBox::currentIndexChanged), this,
            [this] { emit centralMapChanged(); });
    addToolGroup(toolPage, tr("Shared map"), {{tr("Map"), choice}});
  }
}
QWidget *WorkspaceView::centralMap() const {
  const int index = sharedMapChoice ? sharedMapChoice->currentIndex() : 0;
  return index >= 0 && index < sharedMaps.size() ? sharedMaps[index].data() : nullptr;
}
QList<QWidget *> WorkspaceView::centralMaps() const {
  QList<QWidget *> result;
  for (const auto &map : sharedMaps)
    if (map)
      result.append(map);
  return result;
}

void WorkspaceView::setEmbedded() {
  embedded = true;
  if (standaloneTools)
    standaloneTools->hide();
}

std::vector<CommandRibbon::Page> WorkspaceView::toolPages() const {
  std::vector<CommandRibbon::Page> result;
  for (const auto &group : groups) {
    if (!group.widget)
      continue;
    auto page = std::find_if(result.begin(), result.end(), [&](const CommandRibbon::Page &p) {
      return p.title == group.page;
    });
    if (page == result.end()) {
      result.push_back({group.page, {}});
      page = result.end() - 1;
    }
    page->groups.push_back({group.title, {}, group.widget});
  }
  return result;
}

void WorkspaceView::registerEditor(QWidget *widget) {
  if (!widget->objectName().isEmpty())
    editors.push_back(widget);
}

void WorkspaceView::addToolGroup(const QString &page, const QString &title, const Tools &tools) {
  auto *group = new QWidget(this);
  group->hide();
  groups.push_back({page, title, group});
  auto *grid = new QGridLayout(group);
  grid->setContentsMargins(0, 0, 0, 0);
  grid->setHorizontalSpacing(10);
  grid->setVerticalSpacing(5);
  int position = 0;
  for (const auto &tool : tools) {
    auto *widget = tool.widget;
    QWidget *unit = widget;
    if (!tool.help.isEmpty())
      ToolTips::set(widget, tool.help);
    if (!tool.label.isEmpty()) {
      unit = new QWidget(group);
      auto *pair = new QHBoxLayout(unit);
      pair->setContentsMargins(0, 0, 0, 0);
      pair->setSpacing(5);
      auto *label = new QLabel(tool.label, unit);
      label->setBuddy(widget);
      label->setToolTip(widget->toolTip());
      label->setAccessibleDescription(widget->accessibleDescription());
      pair->addWidget(label);
      pair->addWidget(widget);
    }
    if (auto *combo = qobject_cast<QComboBox *>(widget)) {
      combo->setMinimumWidth(0);
      combo->setMaximumWidth(240);
      combo->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
      combo->setMinimumContentsLength(10);
    }
    containers[widget] = unit;
    registerEditor(widget);
    grid->addWidget(unit, position % 2, position / 2, Qt::AlignLeft);
    ++position;
  }
}

void WorkspaceView::setToolVisible(QWidget *control, bool visible) {
  auto *unit = containers.value(control).data();
  if (!unit) {
    if (control)
      control->setVisible(visible);
    return;
  }
  if (unit->isHidden() == !visible)
    return;
  unit->setVisible(visible);
  auto *group = unit->parentWidget();
  auto *grid = group->layout();
  bool anyVisible = false;
  for (int i = 0; i < grid->count() && !anyVisible; ++i)
    anyVisible = !grid->itemAt(i)->widget()->isHidden();
  group->setProperty("ribbonHidden", !anyVisible);
  if (group->parentWidget() != this)
    group->setVisible(anyVisible);
}

void WorkspaceView::showEvent(QShowEvent *event) {
  if (!embedded && !groups.empty() && !standaloneTools) {
    standaloneTools = new QTabWidget(this);
    for (const auto &page : toolPages())
      standaloneTools->addTab(CommandRibbon::controlPage(page, standaloneTools), page.title);
    standaloneTools->setMaximumHeight(qMax(140, fontMetrics().height() * 5 + 60));
    if (auto *box = qobject_cast<QBoxLayout *>(layout()))
      box->insertWidget(0, standaloneTools);
  }
  QWidget::showEvent(event);
}

void WorkspaceView::setExportButton(const QString &format, QAbstractButton *button) {
  exports[format] = button;
  button->installEventFilter(this);
}
QAbstractButton *WorkspaceView::exportButton(const QString &format) const { return exports.value(format); }
bool WorkspaceView::eventFilter(QObject *object, QEvent *event) {
  if (event->type() == QEvent::EnabledChange)
    emit toolsChanged();
  return QWidget::eventFilter(object, event);
}
QString WorkspaceView::displayTitle() const {
  const auto title = property("viewTitle").toString();
  return title.isEmpty() ? windowTitle() : title;
}
QString WorkspaceView::exportName(const QString &extension) const {
  auto name = displayTitle();
  name.replace(QRegularExpression("[^\\w .-]"), "_");
  return name + "." + extension;
}
