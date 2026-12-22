#include "ui/dialogs/StationMarkerEditor.h"
#include "core/MTSurveyData.h"
#include "ui/ToolTips.h"
#include "ui/maps/StationMarkers.h"
#include <QColorDialog>
#include <QComboBox>
#include <QDialogButtonBox>
#include <QGridLayout>
#include <QLineEdit>
#include <QPushButton>
#include <QSpinBox>
#include <QVBoxLayout>
#include <algorithm>
#include <iterator>

namespace {
using Shape = StationMarker::Shape;
constexpr Shape shapes[] = {Shape::Circle, Shape::Square, Shape::Triangle, Shape::Diamond,
                            Shape::InvertedTriangle, Shape::Star};
struct Color { const char *name; std::uint32_t rgb; };
constexpr Color markerColors[] = {{"Blue", 0x0072b2}, {"Vermilion", 0xd55e00}, {"Green", 0x009e73},
                             {"Purple", 0x8045a2}, {"Orange", 0xe69f00}, {"Pink", 0xcc79a7},
                             {"Sky blue", 0x56b4e9}, {"Black", 0x000000}};

StationMarker suggestion(const std::set<StationMarker> &used)
{
  // Vary both attributes first, then try the remaining combinations.
  for(size_t offset = 0; offset < std::size(shapes); ++offset)
    for(size_t i = 0; i < std::size(markerColors); ++i) {
      const auto shape = shapes[(i + 1 + offset) % std::size(shapes)];
      const auto rgb = markerColors[i].rgb;
      if(std::none_of(used.begin(), used.end(), [&](const StationMarker &m) {
           return m.shape == shape && m.rgb == rgb;
         })) return {shape, rgb, 9, {}};
    }
  return {Shape::Square, markerColors[0].rgb, 9, {}};
}

QIcon colorIcon(std::uint32_t rgb)
{
  return StationMarkers::icon({Shape::Circle, rgb, 9, {}});
}
}

StationMarkerEditor::StationMarkerEditor(QWidget *parent, const MTSurveyData &survey,
                                         const QString &title, std::optional<StationMarker> current)
  : QGroupBox(title, parent)
{
  setObjectName("stationMarkerEditor");
  auto *grid = new QGridLayout(this);
  preset = new QComboBox(this); preset->setObjectName("stationMarkerPreset");
  preset->setPlaceholderText(tr("Mixed markers"));
  preset->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
  preset->setMinimumContentsLength(15);
  preset->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Fixed);
  label = new QLineEdit(this); label->setObjectName("stationMarkerLabel");
  label->setMaxLength(StationMarker::maxLabelLength);
  label->setPlaceholderText(tr("Optional survey name"));
  shape = new QComboBox(this); shape->setObjectName("stationMarkerShape");
  for(auto value : shapes) shape->addItem(StationMarkers::shapeName(value), int(value));
  color = new QComboBox(this); color->setObjectName("stationMarkerColor");
  for(const auto &value : markerColors) color->addItem(colorIcon(value.rgb), tr(value.name), int(value.rgb));
  color->addItem(tr("Choose color…"));
  size = new QSpinBox(this); size->setObjectName("stationMarkerSize");
  size->setRange(StationMarker::minSize, StationMarker::maxSize); size->setSuffix(tr(" px"));

  grid->addWidget(ToolTips::label(preset, tr("Marker"), tr("Choose a suggested new marker, reuse a marker from this project, or return to Default. Editing a setting changes only the target stations.")), 0, 0);
  grid->addWidget(preset, 0, 1);
  grid->addWidget(ToolTips::label(label, tr("Legend label"), tr("A short name for this subset on the survey map. Leave blank to use the shape and color.")), 0, 2);
  grid->addWidget(label, 0, 3, 1, 3);
  grid->addWidget(ToolTips::label(shape, tr("Shape"), tr("Station symbol in the list and on maps.")), 1, 0);
  grid->addWidget(shape, 1, 1);
  grid->addWidget(ToolTips::label(color, tr("Color"), tr("Choose a palette color or pick any custom color.")), 1, 2);
  grid->addWidget(color, 1, 3);
  grid->addWidget(ToolTips::label(size, tr("Size"), tr("Marker diameter on the survey map in screen pixels.")), 1, 4);
  grid->addWidget(size, 1, 5);
  grid->setColumnStretch(1, 1); grid->setColumnStretch(3, 1);

  std::set<StationMarker> used;
  for(const auto &name : survey.get_stations_names()) {
    const auto &marker = survey.get_station_data(name).marker();
    if(marker.custom()) used.insert(marker);
  }
  choices = {{}, suggestion(used)};
  choices.insert(choices.end(), used.begin(), used.end());
  preset->addItem(StationMarkers::icon(choices[0]), tr("Default"));
  preset->addItem(StationMarkers::icon(choices[1]), tr("New marker"));
  int index = current ? 0 : -1;
  for(size_t i = 2; i < choices.size(); ++i) {
    const auto &value = choices[i];
    preset->addItem(StationMarkers::icon(value), StationMarkers::name(value));
    preset->setItemData(int(i), tr("%1 · %2 · %3 px").arg(StationMarkers::name(value),
      QColor::fromRgb(value.rgb).name().toUpper()).arg(value.size), Qt::ToolTipRole);
    if(current && *current == value) index = int(i);
  }
  preset->setCurrentIndex(index);
  showMarker(current.value_or(choices[1]));
  connect(preset, &QComboBox::currentIndexChanged, this, [this](int i) {
    if(i >= 0) showMarker(choices.at(i));
  });
  connect(shape, &QComboBox::currentIndexChanged, this, &StationMarkerEditor::edited);
  connect(size, &QSpinBox::valueChanged, this, &StationMarkerEditor::edited);
  connect(label, &QLineEdit::textChanged, this, &StationMarkerEditor::edited);
  connect(color, &QComboBox::currentIndexChanged, this, [this] {
    if(color->currentData().isValid()) edited();
  });
  connect(color, &QComboBox::activated, this, [this] {
    if(color->currentData().isValid()) return;
    const auto old = QColor::fromRgb(choices[preset->currentIndex() < 0 ? 1 : preset->currentIndex()].rgb);
    const auto value = QColorDialog::getColor(old, this, tr("Station marker color"));
    setColor(value.isValid() ? value : old);
    if(value.isValid()) edited();
  });
}

void StationMarkerEditor::setColor(const QColor &value)
{
  const QSignalBlocker block(color);
  const int rgb = int(value.rgb() & 0xffffff);
  int index = color->findData(rgb);
  if(index < 0) {
    index = color->count() - 1;
    color->insertItem(index, colorIcon(rgb), value.name().toUpper(), rgb);
  }
  color->setCurrentIndex(index);
}

void StationMarkerEditor::showMarker(const StationMarker &value)
{
  const QSignalBlocker a(shape), b(size), c(label);
  setColor(QColor::fromRgb(value.rgb));
  shape->setCurrentIndex(value.custom() ? shape->findData(int(value.shape)) : 0);
  label->setText(QString::fromStdString(value.label));
  size->setValue(value.size);
  refreshIcons();
}

void StationMarkerEditor::refreshIcons()
{
  for(int i = 0; i < shape->count(); ++i)
    shape->setItemIcon(i, StationMarkers::icon({Shape(shape->itemData(i).toInt()),
                                               color->currentData().toUInt(), size->value(), {}}));
}

void StationMarkerEditor::edited()
{
  const QSignalBlocker block(preset);
  choices[1] = {Shape(shape->currentData().toInt()), color->currentData().toUInt(),
                size->value(), label->text().simplified().toStdString()};
  preset->setItemIcon(1, StationMarkers::icon(choices[1]));
  preset->setItemText(1, tr("Custom"));
  preset->setCurrentIndex(1);
  refreshIcons();
}

std::optional<StationMarker> StationMarkerEditor::marker() const
{
  if(preset->currentIndex() < 0) return std::nullopt;
  return choices.at(preset->currentIndex());
}

std::optional<StationMarker> editStationMarkers(QWidget *parent, const MTSurveyData &survey,
                                                const std::set<std::string> &selection)
{
  if(selection.empty()) return std::nullopt;
  std::optional<StationMarker> current = survey.get_station_data(*selection.begin()).marker();
  for(const auto &name : selection)
    if(!(survey.get_station_data(name).marker() == *current)) { current.reset(); break; }
  QDialog dialog(parent);
  dialog.setObjectName("stationMarkerDialog"); dialog.setWindowTitle(QObject::tr("Station markers"));
  auto *layout = new QVBoxLayout(&dialog);
  const auto title = selection.size() == 1 ? QObject::tr("Station %1").arg(QString::fromStdString(*selection.begin())) :
                                             QObject::tr("%1 selected stations").arg(selection.size());
  auto *editor = new StationMarkerEditor(&dialog, survey, dialog.fontMetrics().elidedText(title, Qt::ElideMiddle, 440), current);
  layout->addWidget(editor);
  auto *hint = new QLabel(current ? QObject::tr("Choose Default to restore the usual station symbols.") :
    QObject::tr("These stations have different markers. Choose one to apply to the entire selection."), &dialog);
  hint->setWordWrap(true); layout->addWidget(hint);
  auto *buttons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel, &dialog);
  buttons->button(QDialogButtonBox::Ok)->setText(QObject::tr("Apply"));
  QObject::connect(buttons, &QDialogButtonBox::accepted, &dialog, &QDialog::accept);
  QObject::connect(buttons, &QDialogButtonBox::rejected, &dialog, &QDialog::reject);
  layout->addWidget(buttons);
  if(dialog.exec() != QDialog::Accepted) return std::nullopt;
  return editor->marker();
}
