#include <QApplication>
#include <QSettings>
#include <QTemporaryDir>
#include <iostream>

void runTest(const QString &directory);

int main(int argc, char **argv)
{
  QApplication::setAttribute(Qt::AA_DontUseNativeDialogs);
  QApplication app(argc, argv);
  QCoreApplication::setOrganizationName("EDIToolsTests");
  QTemporaryDir directory;
  if(!directory.isValid()) return 1;
  QSettings::setDefaultFormat(QSettings::IniFormat);
  QSettings::setPath(QSettings::IniFormat, QSettings::UserScope, directory.path());
  try {
    runTest(directory.path());
  } catch(const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
