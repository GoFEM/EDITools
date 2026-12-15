#include "core/AutoMask.h"
#include "core/MTSurveyData.h"
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <stdexcept>

namespace {
constexpr unsigned periods = 25;
const double pi = std::acos(-1.);
using Complex = std::complex<double>;
double frequency(unsigned i) { return std::ldexp(1., 9 - int(i)); }

struct Change {
  double phase = 0.; // degrees
  double gain = 1.;
  double error = .015; // one sigma for each complex part, relative to |Z|
};
struct Case {
  const char *name;
  double layerMetres;
  std::map<unsigned, Change> changes;
  // Detection floors in Conservative / Balanced / Aggressive order. Isolated
  // endpoint deviations can legitimately remain for review without support.
  std::array<unsigned, 3> minimumHits{};
};

const Case cases[] = {
  {"Clean half-space", 0., {}},
  {"Clean two-layer", 1500., {}},
  {"Clean thin layer", 15., {}},
  {"Interior spikes", 0., {{6, {23.}}, {12, {0., 1.7}}, {18, {-11.}}}, {3, 3, 3}},
  {"Endpoint spikes", 0., {{0, {31.}}, {24, {-34.}}}},
  {"Short noisy band", 0., {{11, {8.}}, {12, {-12.}}, {13, {9.}}}, {1, 3, 3}},
  {"Broad noisy band", 0., {{8, {8.}}, {9, {-11.}}, {10, {7.}}, {11, {-9.}},
                           {12, {13.}}, {13, {-12.}}, {14, {6.}}}, {4, 7, 7}},
  {"Uncertain tail", 0., {{21, {15., 1., .35}}, {22, {-20., 1., .35}},
                         {23, {26., 1., .35}}, {24, {-23., 1., .35}}}, {0, 3, 4}},
  {"Layer and spikes", 1500., {{8, {29.}}, {15, {-21.}}}, {2, 2, 2}}
};

// Each reference is a 100 ohm-m half-space. For a layered target use the
// impedance recursion for 10 ohm-m over a 1000 ohm-m basement. A 15 m layer
// puts the phase departure at the shortest period, without a faulty endpoint.
void fill(MTStationData &station, unsigned site, const Case &test)
{
  station.set_position({40. + .03*site, -115., 0.});
  std::set<double> frequencies;
  for(unsigned i = 0; i < periods; ++i) frequencies.insert(frequency(i));
  station.set_size(periods, true);
  station.set_frequencies(frequencies);
  for(unsigned i = 0; i < periods; ++i) {
    const double f = frequency(i);
    const Complex iwMu(0., 2.*pi*f * 4e-7*pi);
    Complex z = std::sqrt(iwMu * 100.);
    if(site == 0 && test.layerMetres > 0.) {
      const auto top = std::sqrt(iwMu * 10.), bottom = std::sqrt(iwMu * 1000.);
      const auto k = std::tanh(test.layerMetres * std::sqrt(iwMu / 10.));
      z = top * (bottom + top*k) / (top + bottom*k);
    }
    const auto it = test.changes.find(i);
    const Change change = site == 0 && it != test.changes.end() ? it->second : Change{};
    z *= std::polar(change.gain, change.phase*pi/180.);
    const double error = change.error * std::abs(z);
    // Reproducible scatter below one sigma, including at the endpoints.
    z += .5 * error * Complex(std::sin(i*1.7 + site), std::cos(i*2.7 + site));
    station.set_data(f, {RealZxy, ImagZxy}, {z.real(), z.imag()}, {error, error});
  }
  station.calculate_apparent_resistivity();
  station.calculate_phase();
  station.set_error_floor(0.);
}

MTSurveyData surveyWithNeighbours()
{
  // Only the station names are needed. All sample arrays are replaced by fill().
  const auto path = "synthetic-mask-" + std::to_string(std::random_device{}()) + ".data";
  auto *file = std::fopen(path.c_str(), "wx");
  if(!file) throw std::runtime_error("Cannot create synthetic station list");
  struct Cleanup {
    const std::string &path;
    ~Cleanup() { std::remove(path.c_str()); }
  } cleanup{path};
  for(unsigned site = 1; site <= 6; ++site)
    std::fprintf(file, "1 S0%u impedance_xy real .01 .001\n", site);
  if(std::fclose(file)) throw std::runtime_error("Cannot write synthetic station list");
  MTSurveyData survey;
  survey.load_from_native_responses(path);
  if(survey.n_stations() != 6) throw std::runtime_error("Expected five neighbours and one target");
  return survey;
}

struct Counts {
  unsigned hits = 0, missed = 0, falsePositives = 0, falseEndpoints = 0;
  void add(const Counts &c) {
    hits += c.hits;
    missed += c.missed;
    falsePositives += c.falsePositives;
    falseEndpoints += c.falseEndpoints;
  }
  std::string summary() const {
    return std::to_string(hits) + "/" + std::to_string(missed) + "/" +
           std::to_string(falsePositives) + "/" + std::to_string(falseEndpoints);
  }
};

Counts assess(const MTSurveyData &survey, const Case &test, AutoMask::Preset preset)
{
  auto options = AutoMask::preset(preset);
  options.components = {{true, false, false, false}};
  const auto result = AutoMask::analyse(survey, {"S01"}, options);
  if(result.points.size() != periods) throw std::runtime_error("Expected one assessment per period");
  Counts counts;
  for(unsigned i = 0; i < periods; ++i) {
    const auto &p = result.points[i];
    if(p.frequency != frequency(i)) throw std::runtime_error("Unexpected sample grid");
    if(p.evidence > 100 || p.candidate != (p.confidence == AutoMask::Confidence::High) ||
       (p.candidate && p.evidence < options.highConfidence))
      throw std::runtime_error("Inconsistent confidence and mask suggestion");
    // Count only suggested edits. A diagnostic shown for review is not an edit.
    if(test.changes.count(i)) {
      if(p.candidate) ++counts.hits;
      else ++counts.missed;
    } else if(p.candidate) {
      ++counts.falsePositives;
      if(i == 0 || i+1 == periods) ++counts.falseEndpoints;
    }
  }
  return counts;
}
}

int main()
{
  try {
    auto network = surveyWithNeighbours();
    MTSurveyData solo;
    solo.load_from_native_responses(NATIVE_MT_TEST_DATA "/native_mt_example.data");
    using AutoMask::Preset;
    constexpr Preset presets[] = {Preset::Conservative, Preset::Balanced, Preset::Aggressive};
    std::array<Counts, 3> totals{};
    unsigned assessed = 0, injected = 0;
    bool passed = true;
    std::cout << periods << " XY periods per case. Hits / missed / false positives / false positives at endpoints\n";
    std::cout << std::left << std::setw(22) << "Case" << "Neighbours";
    for(auto preset : presets) std::cout << std::right << std::setw(16) << AutoMask::presetName(preset);
    std::cout << '\n';
    for(auto survey : {&network, &solo}) for(const auto &test : cases) {
      unsigned site = 0;
      for(const auto &name : survey->get_stations_names())
        fill(survey->get_station_data(name), site++, test);
      assessed += periods;
      injected += test.changes.size();
      std::cout << std::left << std::setw(22) << test.name << std::right << std::setw(10) << site - 1;
      for(unsigned i = 0; i < totals.size(); ++i) {
        const auto counts = assess(*survey, test, presets[i]);
        totals[i].add(counts);
        std::cout << std::setw(16) << counts.summary();
        if(counts.falsePositives || counts.hits < test.minimumHits[i]) {
          std::cerr << test.name << " with " << site-1 << " neighbours, " << AutoMask::presetName(presets[i])
                    << " expected at least " << test.minimumHits[i] << " hits and no false positives\n";
          passed = false;
        }
      }
      std::cout << '\n';
    }
    const auto total = std::to_string(assessed) + " assessed, " + std::to_string(injected) + " injected";
    std::cout << std::left << std::setw(32) << total << std::right;
    for(const auto &counts : totals) std::cout << std::setw(16) << counts.summary();
    std::cout << '\n';
    return passed ? 0 : 1;
  } catch(const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
