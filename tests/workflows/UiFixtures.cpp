#include "UiFixtures.h"
#include <QFileDialog>
#include <QMessageBox>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/serialization/array.hpp>
#include <boost/serialization/complex.hpp>
#include <boost/serialization/shared_ptr.hpp>
#include <boost/serialization/vector.hpp>
#include <fstream>
#include <iomanip>
#include <locale>

namespace UiFixtures {
void check(bool ok, const std::string &message)
{
  if(!ok) throw std::runtime_error(message);
}

void map_gesture(QCustomPlot *plot, QPointF start, QPointF end, bool drag,
                 Qt::KeyboardModifiers modifiers)
{
  QMouseEvent press(QEvent::MouseButtonPress, start, plot->mapToGlobal(start), Qt::LeftButton, Qt::LeftButton, modifiers);
  QMouseEvent move(QEvent::MouseMove, end, plot->mapToGlobal(end), Qt::NoButton, Qt::LeftButton, modifiers);
  QMouseEvent release(QEvent::MouseButtonRelease, end, plot->mapToGlobal(end), Qt::LeftButton, Qt::NoButton, modifiers);
  QApplication::sendEvent(plot, &press);
  if(drag) QApplication::sendEvent(plot, &move);
  QApplication::sendEvent(plot, &release);
  QApplication::processEvents();
}

bool discard_unsaved()
{
  auto *prompt = qobject_cast<QMessageBox *>(QApplication::activeModalWidget());
  if(!prompt || prompt->objectName() != "unsavedProject") return false;
  prompt->button(QMessageBox::Discard)->click();
  return true;
}

void file_action(QWidget &window, const char *name, const QStringList &paths)
{
  bool handled = false;
  QTimer timer;
  QObject::connect(&timer, &QTimer::timeout, [&] {
    // Loading a replacement can prompt after the file chooser has closed.
    if(discard_unsaved() || handled) return;
    for(auto *top: QApplication::topLevelWidgets()) {
      auto *dialog = qobject_cast<QFileDialog *>(top);
      if(!dialog || !dialog->isVisible()) continue;
      dialog->setDirectory(QFileInfo(paths.front()).absolutePath());
      QStringList quoted;
      for(const auto &path: paths) quoted.push_back('"' + QFileInfo(path).fileName() + '"');
      auto *nameEdit = dialog->findChild<QLineEdit *>("fileNameEdit");
      if(!nameEdit) continue;
      nameEdit->setText(quoted.join(' '));
      handled = true;
      QMetaObject::invokeMethod(dialog, "accept", Qt::QueuedConnection);
      return;
    }
  });
  timer.start(10);
  if(auto *action = window.findChild<QAction *>(name)) action->trigger();
  else widget<QPushButton>(window, name)->click();
  timer.stop();
  check(handled, std::string("File dialog did not open: ") + name);
}
void write(const QString &path, const std::string &contents)
{
  std::ofstream output(path.toStdString());
  output << contents;
  check(bool(output), "Failed writing fixture");
}
void write_edi(const QString &path, const std::vector<double> &frequencies)
{
  std::ostringstream edi; edi << std::setprecision(17);
  edi << ">HEAD\nDATAID=fixture\nLAT=55\nLONG=9\nELEV=100\nEMPTY=1e32\n>=MTSECT\n>FREQ // " << frequencies.size() << '\n';
  for(double f: frequencies) edi << f << ' ';
  edi << '\n';
  unsigned component = 0;
  for(const auto *name: {"ZXXR", "ZXXI", "ZXYR", "ZXYI", "ZYXR", "ZYXI", "ZYYR", "ZYYI"}) {
    edi << '>' << name << " // " << frequencies.size() << '\n';
    for(unsigned i = 0; i < frequencies.size(); ++i) edi << ++component << ' ';
    edi << '\n';
  }
  for(const auto *name: {"ZXX.VAR", "ZXY.VAR", "ZYX.VAR", "ZYY.VAR", "TXR.EXP", "TXI.EXP", "TYR.EXP", "TYI.EXP", "TXVAR.EXP", "TYVAR.EXP"}) {
    edi << '>' << name << " // " << frequencies.size() << '\n';
    for(unsigned i = 0; i < frequencies.size(); ++i) edi << ".01 ";
    edi << '\n';
  }
  edi << ">END\n"; write(path, edi.str());
}

namespace {
struct LegacyAxisV5 {
  bool automatic = true;
  double lower = 0., upper = 1.;
  template<class Archive> void serialize(Archive &ar, const unsigned int) { ar & automatic & lower & upper; }
};

struct LegacyOptionsV5 {
  bool phaseWrap = true, showStationNames = true, tipperArrows = false;
  std::vector<LegacyAxisV5> axes = std::vector<LegacyAxisV5>(4);
  std::array<bool, 4> impedance{{false, true, true, false}}, tipper{{true, false, true, false}};
  template<class Archive> void serialize(Archive &ar, const unsigned int) {
    ar & phaseWrap & showStationNames & tipperArrows & axes & impedance & tipper;
  }
};
struct LegacyOptionsV6 {
  bool phaseWrap = true, showStationNames = false, tipperArrows = false;
  std::vector<LegacyAxisV5> axes = std::vector<LegacyAxisV5>(4);
  std::array<std::array<bool, 4>, 4> visible{{{{false, true, true, false}}, {{true, false, false, true}},
                                            {{true, false, true, false}}, {{false, true, false, true}}}};
  template<class Archive> void serialize(Archive &ar, const unsigned int) {
    ar & phaseWrap & showStationNames & tipperArrows & axes & visible;
  }
};

struct LegacyOptionsV7 : LegacyOptionsV6 {
  bool linkTensorMasks = true;
  template<class Archive> void serialize(Archive &ar, const unsigned int version) {
    LegacyOptionsV6::serialize(ar,version); ar & linkTensorMasks;
  }
};
struct LegacyOptionsV8 : LegacyOptionsV7 {
  bool rhoPlus = true;
  double obsoleteFloor = 0.;
  unsigned density = 16;
  template<class Archive> void serialize(Archive &ar, const unsigned int version) {
    LegacyOptionsV7::serialize(ar, version); ar & rhoPlus & obsoleteFloor & density;
  }
};

} // namespace

void write_project(const QString &path, const std::shared_ptr<MTSurveyData> &survey, unsigned version)
{
  std::ofstream file(path.toStdString(), std::ios::binary);
  check(bool(file), "Cannot create test project");
  boost::archive::binary_oarchive archive(file);
  const std::uint32_t magic = 0x45444954;
  if(version) archive << magic << version;
  archive << survey << std::map<std::string, MTSurveyData>{};
  switch(version) {
  case 0: break;
  case 5: archive << LegacyOptionsV5{}; break;
  case 6: archive << LegacyOptionsV6{}; break;
  case 7: {
    LegacyOptionsV7 options;
    for(auto &visible: options.visible) visible.fill(true);
    archive << options;
    break;
  }
  case 8: {
    LegacyOptionsV8 options;
    options.axes[0] = {false, 2., 2000.};
    options.axes[1] = {false, -160., 160.};
    archive << options;
    break;
  }
  default: throw std::invalid_argument("Unknown project fixture version");
  }
}

std::string gofem_text(const std::vector<NativeMT::Observation> &rows)
{
  std::ostringstream text;
  text.imbue(std::locale::classic());
  text << std::setprecision(17) << "  # GoFEM response fixture\n\n";
  for(const auto &row: rows)
    text << Datum::convert_type_to_string(row.type) << ' ' << row.frequency << " Plane_wave "
         << row.receiver << ' ' << row.value << ' ' << row.error << '\n';
  return text.str();
}
double value(QCustomPlot &plot, int graph, double period)
{
  const auto data = plot.graph(graph)->data();
  const auto it = data->findBegin(period, false);
  check(it != data->end() && it->key == period, "Missing response period");
  return it->value;
}
void checkNear(double actual, double expected)
{
  check(std::isfinite(actual) && std::abs(actual - expected) < 1e-10, "Unexpected plotted value");
}
void select_station(MainWindow &window, const QString &name)
{
  auto *list = widget<QTreeWidget>(window, "stationList");
  const auto items = list->findItems(name, Qt::MatchExactly);
  check(items.size() == 1, "Station name did not match observations");
  list->setCurrentItem(items.front());
}

QCheckBox *component_box(QCustomPlot &plot, int component)
{
  return widget<QCheckBox>(plot, ("componentVisibility" + QString::number(component)).toUtf8().constData());
}

void set_visibility(QCustomPlot &plot, int mask)
{
  const auto boxes = plot.findChildren<QCheckBox *>();
  for(auto *box: boxes) {
    const int component = box->objectName().mid(QStringLiteral("componentVisibility").size()).toInt();
    const int bits = boxes.size() == 1 ? 15 : boxes.size() == 2 ? 3 << component : 1 << component;
    if(box->isChecked() != bool(mask & bits)) box->click();
  }
}

} // namespace UiFixtures
