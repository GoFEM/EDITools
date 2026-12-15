#include "UiFixtures.h"
#include "core/FitStatistics.h"
#include "core/MTMapData.h"
#include <fstream>
#include <iomanip>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/serialization/array.hpp>
#include <boost/serialization/complex.hpp>
#include <boost/serialization/shared_ptr.hpp>
#include <boost/serialization/vector.hpp>

namespace {
using namespace UiFixtures;

void statistics(const QString &directory)
{
  const auto observedPath = directory + "/statistics-observed.txt";
  const auto responsePath = directory + "/statistics-response.txt";
  write(observedPath, "1 S01 impedance_xy real 1 .1\n1 S01 impedance_xy imag 2 .1\n");
  write(responsePath, "1 S01 impedance_xy real 2 .2\n1 S01 impedance_xy imag 4 .4\n"
                      "1 S99 impedance_xy real 5 .2\n2 S01 impedance_xy real 5 .2\n");
  MTSurveyData observed, response;
  observed.load_from_native_responses(observedPath.toStdString());
  response.load_from_native_responses(responsePath.toStdString());
  auto result = FitStatistics::compare(observed, response, FitStatistics::ErrorSource::Response);
  check(result.total.count == 2 && result.available == 4, "Fit comparison lost sparse coverage counts");
  checkNear(result.total.rms(), 5.);
  check(result.residuals == std::vector<double>({5., 5.}), "Scalar response errors or residual sign changed");
  checkNear(result.periods.at(1.).rms(), 5.);
  checkNear(result.components.at("Zxy").rms(), 5.);
  checkNear(result.stations.at("S01").rms(), 5.);
  checkNear(result.station_periods.at("S01").at(1.).rms(), 5.);
  result = FitStatistics::compare(observed, response, FitStatistics::ErrorSource::Observed);
  checkNear(result.total.rms(), std::sqrt(250.));
  observed.get_station_data("S01").set_data_mask(RealZxy, 1., false);
  result = FitStatistics::compare(observed, response, FitStatistics::ErrorSource::Response);
  check(result.total.count == 0 && std::isnan(result.total.rms()), "Masked comparisons must be empty");
  observed.get_station_data("S01").set_data_mask(RealZxy, 1., true);
  observed.set_active_flag("S01", false);
  check(FitStatistics::compare(observed, response, FitStatistics::ErrorSource::Response).total.count == 0,
        "Disabled stations entered the statistics");
  check(FitStatistics::component_name(RhoZxy) == "Rho xy" &&
        FitStatistics::component_name(PTyx) == "PTyx" &&
        FitStatistics::component_name(ImagTzy) == "Tzy", "Component grouping is incorrect");

  observed.set_active_flag("S01", true);
  write(responsePath, "1.0000001 S01 impedance_xy real .9 .2\n");
  response.load_from_native_responses(responsePath.toStdString());
  result = FitStatistics::compare(observed, response, FitStatistics::ErrorSource::Response);
  checkNear(result.residuals.at(0), -.5);
  check(result.periods.count(1.) == 1, "Rounded frequency did not align with observed periods");
  write(observedPath, "1 S01 phase_xy value 45 2\n");
  write(responsePath, "1 S01 phase_xy value 405 2\n");
  observed.load_from_native_responses(observedPath.toStdString());
  response.load_from_native_responses(responsePath.toStdString());
  checkNear(FitStatistics::compare(observed, response, FitStatistics::ErrorSource::Response).total.rms(), 0.);
}

void gofem_responses(const QString &directory)
{
  const auto path = directory + "/sparse.gofem", observedPath = directory + "/gofem-observed.txt";
  write(path, " \t#! response header\r\n #\r\n \t\r\n"
              " ImagZxy 1 Plane_wave S01 4 .4\r\n"
              "RealTzx 1 Plane_wave S01 0 .02 # valid zero\r\n"
              "RealZxy 4 Plane_wave S01 3 0\r\n"
              "RealZxy 1 Plane_wave S01 2 .2\r\n");
  write(observedPath, "1 S01 impedance_xy real 1 .1\n1 S01 impedance_xy imag 2 .1\n"
                      "1 S01 induction_x real .1 .01\n4 S01 impedance_xy real 1 .2\n");
  MTSurveyData response, observed;
  response.load_responses(path.toStdString());
  observed.load_from_native_responses(observedPath.toStdString());
  const auto &station = response.get_station_data("S01");
  check(station.frequencies() == dvector({1., 4.}) && response.response_observations().size() == 4,
        "GoFEM sparse keys or source rows were lost");
  checkNear(response.response_observations()[0].error, .4);
  checkNear(response.response_observations()[3].error, .2);
  double scalar, error;
  check(station.scalar_value(RealTzx, 0, scalar, error) && scalar == 0., "GoFEM discarded a valid zero");
  for(auto type: {ImagTzx, RealTzy, ImagTzy, RealZxx, ImagZxx, PTxx})
    check(!station.scalar_value(type, 0, scalar, error), "GoFEM fabricated a missing component");
  check(!station.scalar_value(ImagZxy, 1, scalar, error) && !station.scalar_value(RhoZxy, 1, scalar, error),
        "Incomplete GoFEM impedance produced a derived curve");
  MTMapData::PhaseTensor tensor;
  std::array<double, 2> vector;
  check(!MTMapData::phase_tensor(station, 0, tensor) && !MTMapData::induction_vector(station, 0, false, vector),
        "Incomplete GoFEM components produced map glyphs");
  auto fit = FitStatistics::compare(observed, response, FitStatistics::ErrorSource::Response);
  check(fit.available == 4 && fit.total.count == 3, "GoFEM statistics invented scalars or counted zero errors");
  checkNear(fit.total.rms(), 5.);
  check(fit.residuals == std::vector<double>({5., -5., 5.}), "GoFEM merged real/imaginary response errors");
  fit = FitStatistics::compare(observed, response, FitStatistics::ErrorSource::Observed);
  check(fit.total.count == 4, "Zero-error GoFEM response cannot use observed errors");
  checkNear(fit.total.rms(), std::sqrt(175.));
  observed.get_station_data("S01").set_data_mask(RealZxy, 1., false);
  fit = FitStatistics::compare(observed, response, FitStatistics::ErrorSource::Response);
  check(fit.total.count == 1, "GoFEM statistics ignored observed masks");
  observed.get_station_data("S01").set_data_mask(RealZxy, 1., true);

  // Both missing values and individual scalar errors must survive a project archive.
  std::stringstream saved;
  { boost::archive::binary_oarchive archive(saved); archive << response; }
  MTSurveyData restored;
  { boost::archive::binary_iarchive archive(saved); archive >> restored; }
  checkNear(FitStatistics::compare(observed, restored, FitStatistics::ErrorSource::Response).total.rms(), 5.);
  check(restored.response_observations().size() == 4 &&
        !restored.get_station_data("S01").scalar_value(ImagTzx, 0, scalar, error), "Project lost sparse GoFEM data");

  // Reloads replace all prior rows; malformed input leaves the current data intact.
  write(path, "RealTzy 1e-8 Plane_wave station:03 0 .01\nRealTzy 1.005e-8 Plane_wave station:03 .1 .02\n");
  response.load_from_gofem(path.toStdString());
  check(response.n_stations() == 1 && !response.is_station_present("S01") && response.response_observations().size() == 2,
        "GoFEM reload retained old response data");
  check(response.get_station_data("station:03").scalar_value(RealTzy, 1, scalar, error), "GoFEM collapsed distinct small frequencies");
  checkNear(scalar, .1);
  for(const auto *invalid: {"RealZxy 0 Plane_wave S01 1 .1", "RealZxy 1 Plane_wave S01 1 -.1",
                           "RealZxy 1 Plane_wave S01 nan .1", "RealZxy 1 Plane_wave S01 1 inf",
                           "RealZxy 1 Plane_wave S01 1", "RealZxy 1 Plane_wave S01 1 .1extra",
                           "Unknown 1 Plane_wave S01 1 .1", "log10RhoZxy 1 Plane_wave S01 1 .1",
                           "RealZxy 1 Plane_wave S01 1 .1\nRealZxy 1 Other_source S01 2 .2"}) {
    write(path, std::string("# invalid input\n") + invalid + '\n');
    bool rejected = false;
    try { response.load_from_gofem(path.toStdString()); }
    catch(const std::exception &e) { rejected = std::string(e.what()).find("GoFEM line ") == 0; }
    check(rejected && response.is_station_present("station:03") && response.response_observations().size() == 2,
          "Invalid GoFEM input was accepted or changed existing data");
  }
  write(path, " # empty file\n\n");
  bool rejected = false;
  try { response.load_from_gofem(path.toStdString()); }
  catch(const std::exception &e) { rejected = std::string(e.what()).find("Empty GoFEM") == 0; }
  check(rejected, "Empty GoFEM file was accepted");

  // Explicit rho/phase/tensor values across frequencies must survive derivation.
  // Every supported scalar must have identical native and GoFEM representations.
  std::vector<NativeMT::Observation> rows;
  for(double frequency: {1., 2.})
    for(const auto &mapping: NativeMT::mappings())
      rows.push_back({frequency, "S01", mapping.type, double(rows.size() + 1), .01 * (rows.size() + 1)});
  std::reverse(rows.begin(), rows.end());
  write(path, gofem_text(rows));
  response.load_from_gofem(path.toStdString());
  check(response.response_observations().size() == rows.size(), "GoFEM lost a scalar type");
  const auto expected = MTResponseData::stations(rows);
  for(const auto &row: rows) {
    const auto index = row.frequency == 1. ? 0 : 1;
    double expectedValue, expectedError;
    check(response.get_station_data("S01").scalar_value(row.type, index, scalar, error) &&
          expected.at("S01").scalar_value(row.type, index, expectedValue, expectedError), "Missing scalar after GoFEM import");
    checkNear(scalar, row.value); checkNear(scalar, expectedValue); checkNear(error, expectedError);
  }
  const auto &preserved = response.response_observations();
  for(unsigned i = 0; i < rows.size(); ++i) {
    checkNear(preserved[i].value, rows[i].value); checkNear(preserved[i].error, rows[i].error);
  }
}

} // namespace

void runTest(const QString &directory)
{
  statistics(directory);
  gofem_responses(directory);
}
