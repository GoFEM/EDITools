#include "core/NativeMT.h"
#include "core/FitStatistics.h"
#include "core/ImpedanceAnalysis.h"
#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>

using namespace NativeMT;
namespace {
void check(bool ok, const std::string &message)
{
  if(!ok) throw std::runtime_error(message);
}
void near(double a, double b)
{
  check(std::abs(a-b) <= 1e-13 * std::max({1., std::abs(a), std::abs(b)}), "Unexpected numeric value");
}
void rejects(const std::function<void()> &action, const std::string &part)
{
  try { action(); }
  catch(const std::exception &e) {
    check(std::string(e.what()).find(part) != std::string::npos,
          "Wrong diagnostic: " + std::string(e.what()) + "; wanted " + part);
    return;
  }
  throw std::runtime_error("Expected rejection: " + part);
}
const Receivers receivers{{"S01", {{1.5, 1.5, 1.5}}}, {"S02", {{2., 2., 2.}}}};
std::vector<Observation> parse(const std::string &text)
{
  std::istringstream input(text);
  return read_observations(input);
}
std::vector<Observation> example()
{
  std::ifstream input(NATIVE_MT_TEST_DATA "/native_mt_example.data");
  return read_observations(input);
}
MTStationData station(const std::string &name = "S01", const std::set<double> &frequencies = {1.})
{
  MTStationData s;
  s.set_name(name); s.set_size(frequencies.size()); s.set_frequencies(frequencies);
  for(double f: frequencies) {
    s.set_data(f, {RealZxx, ImagZxx, RealZxy, ImagZxy, RealZyx, ImagZyx, RealZyy, ImagZyy,
                   RealTzx, ImagTzx, RealTzy, ImagTzy},
                  {.001, .001, .002, .002, -.002, -.002, .001, .001, 0., .1, -.2, 0.},
                  {.0001, .0001, .0001, .0001, .0001, .0001, .0001, .0001, .01, .01, .02, .02});
  }
  s.calculate_apparent_resistivity(); s.calculate_phase(); s.calculate_phase_tensor();
  s.set_error_floor(0.);
  return s;
}
Options options()
{
  Options o;
  for(const auto &m: mappings()) o.types.push_back(m.type);
  o.periods = {1.}; o.receivers = receivers;
  o.coordinate_description = "Test model frame: origin E=0 N=0 elevation=0, local datum";
  o.horizontal_axes_confirmed = true; o.conventions_confirmed = true;
  return o;
}
const Observation &find(const Export &result, RealDataType type)
{
  for(const auto &row: result.observations) if(row.type == type) return row;
  throw std::runtime_error("Missing expected type");
}

void format_roundtrip()
{
  auto rows = example();
  check(rows.size() == 24, "Expected 24 example scalars");
  for(unsigned i = 0; i < 24; ++i) check(rows[i].type == mappings()[i].type, "Incorrect mapping order");
  auto result = encode(rows, receivers, "Example");
  auto reread = parse(result.data_text);
  check(reread.size() == rows.size(), "Round trip dropped rows");
  for(unsigned i = 0; i < rows.size(); ++i) {
    check(rows[i].type == reread[i].type && rows[i].receiver == reread[i].receiver &&
          rows[i].frequency == reread[i].frequency && rows[i].value == reread[i].value &&
          rows[i].error == reread[i].error, "Round trip changed key, units or precision");
  }
  check(result.receivers.size() == 1 && result.frequencies == std::vector<double>{1.}, "Wrong companion coverage");
  check(result.data_text.find("Plane_wave") == std::string::npos, "Legacy source token leaked");
  // Predicted rows can be shuffled and have unpaired complex scalars.
  std::reverse(rows.begin(), rows.end());
  rows.erase(rows.begin() + 5);
  for(auto &row: rows) row.value *= .5;
  auto predicted = parse(encode(rows, receivers, "Prediction").data_text);
  check(predicted.size() == 23, "Prediction pairing lost sparse rows");
  for(const auto &row: rows) {
    auto it = std::find_if(predicted.begin(), predicted.end(), [&](const Observation &p) {return p.type == row.type;});
    check(it != predicted.end() && it->value == row.value && it->error == row.error, "Prediction reverse mapping failed");
  }
  auto phase_rows = parse("1 S01 phase_yx value 225 2\n1 S01 phase_xy value 0 3\n");
  check(parse(encode(phase_rows, receivers, "Phases").data_text)[1].value == 225, "Unwrapped observed phase changed");
}
void invalid_format()
{
  for(const std::string &line: {
    "1 S01 impedance_xy real 1 0", "1 S01 impedance_xy real 1 -1",
    "0 S01 impedance_xy real 1 1", "-1 S01 impedance_xy real 1 1",
    "1 S01 impedance_xy imaginary 1 1", "1 S01 impedance_xy value 1 1",
    "1 S01 phase_xy real 1 1", "1 S01 log10RhoZxy value 1 1",
    "1 S01 apparent_resistivity_xy value -1 1", "1 S01 impedance_xy real nan 1",
    "1 S01 impedance_xy real 1 inf", "1D0 S01 impedance_xy real 1 1",
    "1,0 S01 impedance_xy real 1 1", "1 S01 impedance_xy real 1 1 extra",
    "1 S01 impedance_xy real 1 1 # comment", "1 S#01 impedance_xy real 1 1",
    "1 S01 impedance_xy real 1", "\xEF\xBB\xBF" "1 S01 impedance_xy real 1 1"})
    rejects([&] {parse(line);}, "line 1");
  rejects([] {parse(" # only a comment\n");}, "Empty");
  rejects([] {parse("1 S01 phase_xy value 1 2\n1 S01 phase_xy value 1 2");}, "Duplicate");
  auto rows = example();
  rows[0].receiver = "unknown";
  rejects([&] {encode(rows, receivers, "");}, "Missing model coordinates");
  rows = example(); rows[0].type = log10RhoZxx;
  rejects([&] {encode(rows, receivers, "");}, "Unsupported");
  rows = example(); rows[0].value = std::numeric_limits<double>::infinity();
  rejects([&] {encode(rows, receivers, "");}, "Non-finite");
  rows[0].value = std::numeric_limits<double>::quiet_NaN();
  rejects([&] {encode(rows, receivers, "");}, "Non-finite");
  auto invalid_receivers = receivers;
  invalid_receivers["S01"][0] = std::numeric_limits<double>::infinity();
  rejects([&] {encode(example(), invalid_receivers, "");}, "Non-finite model coordinates");
  rejects([&] {encode({}, receivers, "");}, "Empty export");
}
struct DecimalComma: std::numpunct<char> {
  char do_decimal_point() const override {return ',';}
  char do_thousands_sep() const override {return '.';}
  std::string do_grouping() const override {return "\3";}
};
void precision_and_comments()
{
  const auto saved = std::locale();
  std::locale::global(std::locale(saved, new DecimalComma));
  try {
    auto rows = parse(" \t# comment\r\n\r\n1.2345678901234567 S01 phase_xy value -135.12345678901235 1.2345678901234567\r\n");
    auto result = encode(rows, receivers, "first line\nsecond line");
    auto reread = parse(result.data_text);
    check(reread[0].frequency == rows[0].frequency && reread[0].value == rows[0].value && reread[0].error == rows[0].error,
          "Lost double precision");
    check(result.data_text.find(',') == std::string::npos, "Locale-dependent decimal");
    check(result.frequency_text.find("1.2345678901234567") != std::string::npos, "Frequency text differs");
    check(result.receiver_text.find("# second line") != std::string::npos, "Uncommented provenance");
  } catch(...) {std::locale::global(saved); throw;}
  std::locale::global(saved);
}
void coordinates()
{
  auto converted = model_coordinates({{501234., 6123456., 320.}}, {{500000., 6123000., 400.}});
  check(converted == std::array<double,3>{{456., 1234., 80.}}, "Wrong N/E order or depth sign");
  std::istringstream projected("# name E N elevation\r\nS01 501234 6123456 320\r\n");
  check(read_projected_receivers(projected, {{500000., 6123000., 400.}}).at("S01") == converted, "Projected reader");
  std::istringstream direct("  # receivers\r\nDipole S01 1 456 1234 80\r\n");
  check(read_receivers(direct).at("S01") == converted, "Receiver reader");
  for(const auto &text: {"Dipole S01 1 0 0 nan", "Dipole S01 2 0 0 0", "Intersite S01 2 0 0 0 1 1 1",
                         "Dipole S01 1 0 0 0 extra", "Dipole S01 1 0 0 0\nDipole S01 1 1 1 1"})
    rejects([&] {std::istringstream stream(text); read_receivers(stream);}, "Receiver line");
}
void frequencies_and_distortion()
{
  auto rows = example();
  rows.push_back({2., "S02", RealZxy, 0., .1});
  rows.push_back({.1, "S02", ImagTzx, -.1, .1});
  auto result = encode(rows, receivers, "Sparse");
  check(result.frequencies == std::vector<double>({.1,1.,2.}), "Sparse frequency union");
  rows.back().frequency = 1. + 5e-13;
  rejects([&] {encode(rows, receivers, "");}, "Near-duplicate frequencies");
  auto full = example(); full.resize(16);
  encode(full, receivers, "", true);
  full.erase(full.begin());
  rejects([&] {encode(full, receivers, "", true);}, "missing impedance_xx real");
  rejects([&] {encode(example(), receivers, "", true);}, "does not support apparent resistivity or phase");
  encode({{1., "S01", PTxy, 0., .1}}, receivers, "", true);
  encode({{1., "S01", RhoZxy, 0., .1}}, receivers, "");
}
void station_export()
{
  auto s = station(); auto o = options();
  auto result = prepare({&s}, o);
  check(result.observations.size() == 24, "Station export missing scalar types");
  near(find(result, RealZxy).value, .002); near(find(result, RealZxy).error, .0001);
  near(find(result, PhsZxy).value, 45.); near(find(result, PhsZyx).value, -135.);
  near(find(result, PhsZxy).error, 180. / std::acos(-1.) * .0001 / std::abs(std::complex<double>(.002,.002)));
  near(find(result, RealTzx).value, 0.); near(find(result, RealTzx).error, .01);
  near(find(result, RhoZxy).value, 1.0132118364233778);
  o.negative_time_convention = true; o.vertical_magnetic_up = true;
  auto changed = prepare({&s}, o);
  near(find(changed, ImagZxy).value, -.002); near(find(changed, PhsZyx).value, 135.);
  near(find(changed, PTxx).value, -find(result, PTxx).value);
  near(find(changed, RealTzy).value, .2); near(find(changed, ImagTzx).value, .1);
  near(find(changed, RhoZxy).value, find(result, RhoZxy).value);
  for(const auto &row: changed.observations) near(row.error, find(result, row.type).error);
  o = options(); o.types = {RealZxy, PhsZxy, RhoZxy};
  s.set_error_floor(.1);
  result = prepare({&s}, o);
  near(find(result, RealZxy).error, std::abs(std::complex<double>(.002,.002)) * .1);
  near(find(result, PhsZxy).error, 180. / std::acos(-1.) * .1);
  o.horizontal_axes_confirmed = false;
  rejects([&] {prepare({&s}, o);}, "Confirm responses");
  o.horizontal_axes_confirmed = true; o.conventions_confirmed = false;
  rejects([&] {prepare({&s}, o);}, "Specify verified source");
}
void masks_and_missing()
{
  auto s1 = station("S01", {1., 2.}); auto s2 = station("S02", {2., 4.});
  auto o = options(); o.types = {RealZxy, ImagTzx}; o.periods = {1., .5, .25};
  s1.set_data_mask(RealZxy, 1., false);
  auto result = prepare({&s2, &s1}, o);
  check(result.observations.size() == 7 && result.masked == 1, "Mask or sparse station selection ignored");
  check(result.frequencies == std::vector<double>({1.,2.,4.}), "Station frequency coverage");
  s2.set_active(false); o.periods = {.5}; o.types = {RealZxy};
  result = prepare({&s1, &s2}, o);
  check(result.observations.size() == 1 && result.frequencies == std::vector<double>{2.}, "Disabled station / selection ignored");
  s1.set_data(2., {RealZxy}, {std::numeric_limits<double>::quiet_NaN()}, {.1});
  o.types = {RealZxy, RealTzx};
  result = prepare({&s1}, o);
  check(result.missing == 1 && result.observations.size() == 1, "EDI missing sentinel not omitted");
  s1.set_data(2., {RealZxy}, {std::numeric_limits<double>::infinity()}, {.1});
  rejects([&] {prepare({&s1}, o);}, "Non-finite value");
  s1.set_data(2., {RealZxy}, {0.}, {0.});
  rejects([&] {prepare({&s1}, o);}, "Standard error");
  s1.set_data(2., {RealZxy, ImagZxy}, {0., 0.}, {.1, .1});
  o.types = {RealZxy, ImagZxy, PhsZxy};
  result = prepare({&s1}, o);
  check(result.undefined_phase == 1 && result.observations.size() == 2, "Undefined phase or valid zero handling");
  s1.set_data(2., {RealZxy}, {1.}, {.1});
  result = prepare({&s1}, o);
  near(find(result, PhsZxy).value, 0.);
  o.types = {PhsZxy}; s1.set_data_mask(RealZxy, 2., false);
  rejects([&] {prepare({&s1}, o);}, "Empty export");
}

void halfspace_and_selection_validation()
{
  auto s = station();
  s.set_data(1., {RealZxx, ImagZxx, RealZyy, ImagZyy}, {0.,0.,0.,0.}, {.0001,.0001,.0001,.0001});
  s.calculate_apparent_resistivity(); s.calculate_phase(); s.calculate_phase_tensor(); s.set_error_floor(0.);
  auto o = options();
  o.types = {RealZxx, ImagZxx, PhsZxx, PhsZxy, PhsZyx, PTxx, PTxy, PTyx, PTyy};
  auto result = prepare({&s}, o);
  check(result.undefined_phase == 1, "Halfspace diagonal phase must be omitted");
  near(find(result, RealZxx).value, 0.); near(find(result, ImagZxx).value, 0.);
  near(find(result, PhsZxy).value, 45.); near(find(result, PhsZyx).value, -135.);
  near(find(result, PTxx).value, 1.); near(find(result, PTyy).value, 1.);
  near(find(result, PTxy).value, 0.); near(find(result, PTyx).value, 0.);
  o.types = {RealZxy, RealZxy};
  rejects([&] {prepare({&s}, o);}, "Duplicate selected data type");
  o.types = {log10RhoZxy};
  rejects([&] {prepare({&s}, o);}, "Log-resistivity");
  o.types = {RealZxy}; o.periods = {1.,1.};
  rejects([&] {prepare({&s}, o);}, "Duplicate selected period");
  o.periods = {-1.};
  rejects([&] {prepare({&s}, o);}, "Selected periods");
  o.periods = {1.};
  rejects([&] {prepare({&s, &s}, o);}, "Duplicate observation");
  auto other = station("S02", {1. + 5e-13});
  o.periods.push_back(1. / other.frequencies()[0]);
  rejects([&] {prepare({&s, &other}, o);}, "Near-duplicate frequencies");
}

void resistivity_phase_contract()
{
  const auto rows = parse(
    "# frequency_Hz receiver observable component value standard_error\n"
    "1.0 S01 apparent_resistivity_xy value 100 5\n"
    "1.0 S01 apparent_resistivity_yx value 100 5\n"
    "1.0 S01 phase_xy value 45 2\n"
    "1.0 S01 phase_yx value -135 2\n");
  const auto exported = parse(encode(rows, receivers, "Contract example").data_text);
  check(exported.size() == 4, "Resistivity/phase export added companion impedance rows");
  for(unsigned i = 0; i < rows.size(); ++i)
    check(exported[i].type == rows[i].type && exported[i].value == rows[i].value &&
          exported[i].error == rows[i].error, "Linear values, degree phases or absolute errors changed");

  auto s = station();
  auto o = options();
  for(const auto &selection: std::vector<std::vector<RealDataType>>{
        {RhoZxy, RhoZyx}, {PhsZxy, PhsZyx}, {RhoZxy, RhoZyx, PhsZxy, PhsZyx}}) {
    o.types = selection;
    const auto result = prepare({&s}, o);
    check(result.observations.size() == selection.size(), "Standalone selection requires impedance");
    for(const auto &row: result.observations)
      check(std::find(selection.begin(), selection.end(), row.type) != selection.end(),
            "Unexpected companion row");
  }
  auto result = prepare({&s}, o);
  const double sigma_rho = 2. * 1.0132118364233778 * .0001 / std::hypot(.002, .002);
  near(find(result, RhoZxy).error, sigma_rho);
  s.set_data_mask(RealZxy, 1., false);
  result = prepare({&s}, o);
  check(result.observations.size() == 2 && result.masked == 2, "Derived data did not respect impedance masks");
  for(const auto &row: result.observations)
    check(row.type == RhoZyx || row.type == PhsZyx, "Masked xy observation exported");
}

void response_detection()
{
  const std::string text = "# header\n\n113 2 Plane_wave S01 .4 .02\n114 2 Plane_wave S01 .1 .03";
  std::istringstream input(text);
  const auto rows = MTResponseData::read(input);
  check(rows.size() == 2 && rows[0].type == RealZxy && rows[1].type == ImagZxy &&
        rows[0].frequency == 2. && rows[0].receiver == "S01", "Numeric GoFEM type mistaken for frequency");
  std::istringstream native("113 2 impedance_xy real .4 .02");
  const auto nativeRows = MTResponseData::read(native);
  check(nativeRows.size() == 1 && nativeRows[0].frequency == 113. && nativeRows[0].receiver == "2",
        "Numeric native receiver mistaken for frequency");
  std::istringstream ambiguous(native.str());
  const auto forced = MTResponseData::read(ambiguous, MTResponseData::Format::GoFEM);
  check(forced.size() == 1 && forced[0].frequency == 2. && forced[0].receiver == "real" &&
        forced[0].type == RealZxy, "Explicit GoFEM format did not override native detection");
  std::istringstream offset("skip\n133 2 PW S01 0 .01");
  offset.seekg(5);
  check(MTResponseData::read(offset).front().type == RealTzx, "Detection ignored initial stream position");
  struct Pipe : std::stringbuf {
    using std::stringbuf::stringbuf;
    pos_type seekoff(off_type, std::ios_base::seekdir, std::ios_base::openmode) override { return pos_type(-1); }
  } buffer(text);
  std::istream pipe(&buffer);
  check(MTResponseData::read(pipe).size() == 2, "Non-seekable input lost rows");
  std::istringstream malformed("# header\n\n113x 2 Plane_wave S01 .4 .02\n");
  rejects([&] { MTResponseData::read(malformed); }, "GoFEM line 3");
}

void response_import()
{
  auto rows = example();
  std::reverse(rows.begin(), rows.end());
  std::istringstream all(encode(rows, receivers, "Responses").data_text);
  auto stations = read_responses(all);
  check(stations.size() == 1, "Response receiver grouping");
  auto &s = stations.at("S01");
  std::vector<dvector> values, errors;
  for(const auto &row: rows) {
    const std::string observable = mapping(row.type).observable;
    const auto c = type_to_column_table.at(row.type);
    if(observable.find("apparent_resistivity_") == 0) s.get_apparent_resistivity(values, errors);
    else if(observable.find("phase_tensor_") == 0) s.get_phase_tensor(values, errors);
    else if(observable.find("phase_") == 0) s.get_phase(values, errors);
    else continue;
    near(values[c][0], row.value);
    near(errors[c][0], row.error);
  }

  std::istringstream sparse(
    " # frequency_hz receiver observable component value error\r\n"
    "100 S02 phase_yx value -135 2\r\n"
    "2 S01 induction_x real 0 0.01\r\n"
    "1 S01 impedance_xy imag 0.002 0.0001\r\n"
    "4 S01 impedance_xy real 0.004 0.0001\r\n"
    "1 S01 phase_tensor_xy value 0.75 0.1\r\n"
    "1 S01 impedance_xy real 0.002 0.0001\r\n");
  stations = read_responses(sparse);
  check(stations.size() == 2 && stations.at("S01").frequencies() == dvector({1., 2., 4.}),
        "Sparse, shuffled response keys were not preserved");
  stations.at("S01").get_apparent_resistivity(values, errors);
  near(values[1][0], 1.0132118364233778);
  near(errors[1][0], 2.*values[1][0]*.0001/std::hypot(.002,.002));
  check(std::isnan(values[0][0]) && std::isnan(values[1][1]) && std::isnan(values[1][2]),
        "Missing impedance components were filled with zero");
  stations.at("S01").get_phase(values, errors);
  near(values[1][0], 45.);
  near(errors[1][0], 180./std::acos(-1.)*.0001/std::hypot(.002,.002));
  check(std::isnan(values[1][2]), "Incomplete impedance yielded a phase");
  stations.at("S01").get_phase_tensor(values, errors);
  near(values[1][0], .75);
  check(std::isnan(values[0][0]), "Incomplete tensor yielded a phase tensor");
  stations.at("S01").get_tipper(values, errors);
  near(values[0][1], 0.);
  check(std::isnan(values[2][1]) && std::isnan(values[1][1]), "Missing tipper scalar became a zero");
  stations.at("S02").get_phase(values, errors);
  near(values[2][0], -135.);

  std::istringstream close_frequencies(
    "1e-8 S01 apparent_resistivity_xy value 10 1\n"
    "1.005e-8 S01 apparent_resistivity_xy value 20 1\n");
  auto close = read_responses(close_frequencies);
  close.at("S01").get_apparent_resistivity(values, errors);
  near(values[1][0], 10.); near(values[1][1], 20.);

  auto dense = example();
  dense.resize(12); // Impedance and tipper only; the other curves must be derived.
  std::istringstream derived(encode(dense, receivers, "Derived").data_text);
  auto calculated = read_responses(derived);
  calculated.at("S01").get_phase_tensor(values, errors);
  for(const auto &component: values)
    check(std::isfinite(component[0]), "Full impedance did not produce a phase tensor");
}

void response_rms()
{
  MTSurveyData response;
  response.load_from_native_responses(NATIVE_MT_TEST_DATA "/native_mt_example.data");
  auto survey = response;
  auto &observed = survey.get_station_data("S01");
  observed.set_size(2, true);
  observed.set_frequencies({1., 8.});
  observed.set_data(1., {RealZxy, ImagZxy}, {.0021, .0022}, {.00005, .0002});
  observed.set_data(8., {RealZxy}, {99.}, {.0001});
  auto bin = FitStatistics::station(observed, response);
  check(bin.count == 2, "Station RMS included unmatched samples");
  near(bin.rms(), std::sqrt(2.5));
  const auto full = FitStatistics::compare(survey, response);
  check(full.available == 24 && full.stations.at("S01").count == bin.count, "Station and survey counts differ");
  near(full.total.rms(), bin.rms());

  observed.set_data(1., {ImagZxy}, {.0022}, {.00005});
  bin = FitStatistics::station(observed, response, FitStatistics::ErrorSource::Observed);
  near(bin.rms(), std::sqrt(10.));
  near(bin.rms(), FitStatistics::compare(survey, response, FitStatistics::ErrorSource::Observed).total.rms());
  observed.set_data(1., {RealZxy}, {.0021}, {NAN});
  check(FitStatistics::station(observed, response, FitStatistics::ErrorSource::Observed).count == 1,
        "An invalid real error suppressed the imaginary residual");
  check(FitStatistics::station(observed, response).count == 2, "Response normalization required observed errors");
  observed.set_data_mask(RealZxy, 1., false);
  check(std::isnan(FitStatistics::station(observed, response).rms()), "RMS included masked observations");

  observed.set_size(1, true); observed.set_frequencies({1.0000001});
  observed.set_scalar(RealZxy, 0, .0021, .0001);
  near(FitStatistics::station(observed, response).rms(), 1.);
  observed.set_scalar(RealZxy, 0, NAN, .0001);
  observed.set_scalar(PhsZxy, 0, 405., 2.);
  near(FitStatistics::station(observed, response).rms(), 0.);
  observed.set_active(false);
  check(std::isnan(FitStatistics::station(observed, response).rms()), "RMS included disabled station");
}

void independent_errors()
{
  const auto rows = parse(
    "1 S01 impedance_xy imag .004 .0004\n"
    "1 S01 impedance_xy real .003 .0001\n"
    "1 S01 induction_x real .1 .01\n"
    "1 S01 induction_x imag .2 .08\n");
  auto s = MTResponseData::stations(rows).at("S01");
  auto config = options();
  config.types = {RealZxy, ImagZxy, RealTzx, ImagTzx, RhoZxy, PhsZxy};
  auto checkErrors = [&](const MTStationData &sample, double real, double imaginary, double tx, double ty) {
    auto output = prepare({&sample}, config);
    near(find(output, RealZxy).error, real);
    near(find(output, ImagZxy).error, imaginary);
    near(find(output, RealTzx).error, tx);
    near(find(output, ImagTzx).error, ty);
    const double rho = find(output, RhoZxy).value;
    near(find(output, RhoZxy).error, 2. * rho * std::hypot(.6 * real, .8 * imaginary) / .005);
    near(find(output, PhsZxy).error, 180. / std::acos(-1.) * std::hypot(.8 * real, .6 * imaginary) / .005);
    std::vector<dvector> values, errors;
    sample.get_tipper(values, errors);
    near(errors[0][0], tx); near(errors[2][0], ty);
    const auto xy = ImpedanceAnalysis::sample(sample, ImpedanceAnalysis::Quantity::XY, 0);
    near(xy.error, real); near(xy.imagError, imaginary);
    near(xy.rhoError, find(output, RhoZxy).error); near(xy.phaseError, find(output, PhsZxy).error);
  };
  checkErrors(s, .0001, .0004, .01, .08);
  s.set_error_floor(.05);
  checkErrors(s, .00025, .0004, .05, .08);
  std::stringstream bytes;
  { boost::archive::binary_oarchive archive(bytes); archive << s; }
  MTStationData loaded;
  { boost::archive::binary_iarchive archive(bytes); archive >> loaded; }
  checkErrors(loaded, .00025, .0004, .05, .08);
  loaded.set_error_floor(0.);
  loaded.decimate();
  checkErrors(loaded, .0001, .0004, .01, .08);

  // A v0 station stored only the shared error. Exercise its old wire fields.
  auto old = station();
  old.set_error_floor(.05);
  std::stringstream legacy;
  { boost::archive::binary_oarchive archive(legacy); boost::serialization::access::serialize(archive, old, 0); }
  { boost::archive::binary_iarchive archive(legacy); boost::serialization::access::serialize(archive, loaded, 0); }
  auto exported = prepare({&loaded}, config);
  near(find(exported, RealZxy).error, find(exported, ImagZxy).error);
  near(find(exported, RealTzx).error, find(exported, ImagTzx).error);
  loaded.set_error_floor(0.);
  near(find(prepare({&loaded}, config), ImagTzx).error, .01);
}

void tensor_errors()
{
  // X is the identity, so each output row has its own independent errors.
  auto data = MTResponseData::stations(parse(
    "1 S01 impedance_xx real 1 .01\n1 S01 impedance_xx imag 2 .02\n"
    "1 S01 impedance_xy real 0 .03\n1 S01 impedance_xy imag 3 .04\n"
    "1 S01 impedance_yx real 0 .05\n1 S01 impedance_yx imag 4 .06\n"
    "1 S01 impedance_yy real 1 .07\n1 S01 impedance_yy imag 5 .08\n")).at("S01");
  std::vector<dvector> values, errors;
  data.get_phase_tensor(values, errors);
  near(errors[0][0], std::hypot(.02, std::hypot(2.*.01, 4.*.03)));
  near(errors[1][0], std::hypot(.04, std::hypot(3.*.01, 5.*.03)));
  near(errors[2][0], std::hypot(.06, std::hypot(2.*.05, 4.*.07)));
  near(errors[3][0], std::hypot(.08, std::hypot(3.*.05, 5.*.07)));
  using namespace ImpedanceAnalysis;
  const auto rotated = sample(data, Quantity::XY, 0, 90.);
  near(rotated.error, .05); near(rotated.imagError, .06);
  near(rotated.rhoError, 2. * rotated.resistivity() * .06 / 4.);
  near(rotated.phaseError, 180. / std::acos(-1.) * .05 / 4.);
  const auto mean = sample(data, Quantity::Berdichevsky, 0);
  near(mean.error, std::hypot(.03, .05) / 2.);
  near(mean.imagError, std::hypot(.04, .06) / 2.);
}

void station_initialization()
{
  auto s = station();
  double value, error;
  rejects([&] { s.set_data(1., {RealZxy, ImagZxy}, {.3}, {.01, .01}); }, "same length");
  check(s.scalar_value(RealZxy, 0, value, error), "Rejected update changed station"); near(value, .002);
  s.set_error_floor(.1);
  s.set_data(1., {PTxy}, {.2}, {.03});
  check(s.scalar_value(RealTzx, 0, value, error), "Lost tipper after setting tensor");
  near(error, .1);
  check(s.scalar_value(RealZxy, 0, value, error), "Lost impedance after setting tensor");
  near(error, std::hypot(.002, .002) * .1);
  s.set_active(false); s.set_data_mask(RealTzx, 1., false);
  s.set_size(3, true); s.set_frequencies({1., 2., 3.});
  check(s.active() && s.tipper_mask()[0].size() == 3 && s.tipper_mask()[0][2], "Reinitialization left stale masks or sizes");
  check(!s.scalar_value(RealZxy, 0, value, error), "Reinitialization retained old values");
  s.set_data(3., {RealZxy, ImagZxy}, {.3, .4}, {.01, .01});
  check(s.scalar_value(ImagZxy, 2, value, error), "Reinitialized rows were not resized"); near(value, .4);
}
}

int main(int argc, char **argv)
{
  try {
    format_roundtrip(); invalid_format(); precision_and_comments(); coordinates();
    frequencies_and_distortion(); station_export(); masks_and_missing(); halfspace_and_selection_validation();
    resistivity_phase_contract();
    response_detection(); response_import(); response_rms(); independent_errors(); tensor_errors(); station_initialization();
    if(argc == 2) {
      const auto output = encode(example(), receivers, "Specification example in local Cartesian model coordinates");
      std::ofstream(std::string(argv[1]) + ".data") << output.data_text;
      std::ofstream(std::string(argv[1]) + ".recvs") << output.receiver_text;
      std::ofstream(std::string(argv[1]) + ".freqs") << output.frequency_text;
    }
    std::cout << "Native MT format, validation, conventions, masks and round-trip checks passed.\n";
  } catch(const std::exception &e) {
    std::cerr << e.what() << '\n'; return 1;
  }
}
