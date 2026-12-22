#include "core/AutoMaskSource.h"
#include "core/MTSurveyData.h"
#include <numeric>
#include <stdexcept>

namespace AutoMask {
namespace {
using namespace detail;
using Complex = std::complex<double>;
using Periods = std::vector<std::pair<double, unsigned>>;
constexpr double precision = 32. * std::numeric_limits<double>::epsilon();

bool close(double a, double b, double tolerance = precision) {
  return std::abs(a-b) <= tolerance * std::max(a, b);
}

Periods periods(const MTStationData &site) {
  Periods grid;
  for(unsigned i = 0; i < site.frequencies().size(); ++i) {
    const double t = 1. / site.frequencies()[i];
    if(std::isfinite(t) && t > 0.) grid.emplace_back(t, i);
  }
  std::sort(grid.begin(), grid.end());
  return grid;
}

// Neither a near-duplicate nor a nearest substitute is a unique match.
const unsigned *unique(const Periods &grid, double t, double tolerance = precision) {
  const auto it = std::lower_bound(grid.begin(), grid.end(), t * (1.-tolerance),
    [](const std::pair<double, unsigned> &a, double b) { return a.first < b; });
  if(it == grid.end() || !close(it->first, t, tolerance)) return nullptr;
  auto next = std::next(it);
  if(next != grid.end() && close(next->first, t, tolerance)) return nullptr;
  return &it->second;
}

bool complexValue(const MTStationData &site, unsigned c, unsigned i, Complex &z) {
  double x, y, e;
  if(!site.scalar_value(realTypes[c], i, x, e) || !site.scalar_value(imagTypes[c], i, y, e)) return false;
  z = {x, y};
  return true;
}

bool sameValue(Complex actual, Complex predicted, double scale) {
  return std::abs(actual - predicted) <= 1.e-10 * scale;
}

std::string baseName(const std::string &name) {
  const std::string suffix = "_invprep";
  if(name.size() > suffix.size() && name.compare(name.size()-suffix.size(), suffix.size(), suffix) == 0)
    return name.substr(0, name.size()-suffix.size());
  return name;
}

std::vector<std::string> csvRow(const std::string &line) {
  std::vector<std::string> row(1);
  bool quote = false;
  for(unsigned i = 0; i < line.size(); ++i) {
    const char ch = line[i];
    if(ch == '"') {
      if(quote && i+1 < line.size() && line[i+1] == '"') { row.back() += ch; ++i; }
      else quote = !quote;
    } else if(!quote && ch == ',') row.emplace_back();
    else if(ch != '\r') row.back() += ch;
  }
  if(quote) throw std::invalid_argument("Incomplete quoted field in the station table.");
  return row;
}
}

void ReferenceData::readDelivery(std::istream &input) {
  std::string line;
  if(!std::getline(input, line)) throw std::invalid_argument("Cannot read the station table.");
  if(line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
  const auto header = csvRow(line);
  const auto column = [&](const std::string &key) {
    if(std::count(header.begin(), header.end(), key) > 1)
      throw std::invalid_argument("Duplicate station table column " + key);
    return std::size_t(std::find(header.begin(), header.end(), key) - header.begin());
  };
  const auto station = column("station");
  const std::size_t counts[]{column("invprep_zxy_cells"), column("invprep_zyx_cells"), column("invprep_tipper_cells")};
  if(station >= header.size() || *std::min_element(counts, counts+3) >= header.size())
    throw std::invalid_argument("Expected station and at least one invprep_zxy_cells, invprep_zyx_cells or invprep_tipper_cells column.");
  decltype(delivery) rows;
  while(std::getline(input, line)) {
    if(line.empty() || line == "\r") continue;
    const auto row = csvRow(line);
    if(row.size() != header.size() || row[station].empty())
      throw std::invalid_argument("Invalid station table row.");
    std::array<int, 3> cells{{-1, -1, -1}};
    for(unsigned c = 0; c < 3; ++c) {
      if(counts[c] == header.size() || row[counts[c]].empty()) continue;
      const auto &v = row[counts[c]];
      if(v.find_first_not_of("0123456789") != std::string::npos || v.size() > 9)
        throw std::invalid_argument("Expected non-negative integer cell counts for " + row[station]);
      cells[c] = std::stoi(v);
    }
    if(!rows.emplace(row[station], cells).second)
      throw std::invalid_argument("Ambiguous station table entry for " + row[station]);
  }
  if(rows.empty() || input.bad()) throw std::invalid_argument("No readable stations in the table.");
  delivery = std::move(rows);
}

std::string ReferenceData::matchName(const MTSurveyData &survey, const std::string &name) const {
  const auto base = baseName(name);
  if(base == name || survey.is_station_present(base)) return name;
  return base;
}

std::vector<SourceIndex::Layer> SourceIndex::layers(const std::string &name) const {
  std::call_once(indexed, [this] {
    for(auto *s = &survey; s; s = s->resampling_source()) {
      if(!index.emplace(s, std::map<std::string, Records>{}).second)
        throw std::runtime_error("Circular resampling history.");
      auto &stations = index.at(s);
      for(const auto &row : s->resampling_info().records)
        if(row.component < 6) stations[row.station][row.component].push_back(&row);
    }
  });
  std::vector<Layer> result;
  auto *current = &survey.get_station_data(name);
  for(auto *s = &survey; s; s = s->resampling_source()) {
    const auto &records = index.at(s);
    const auto it = records.find(name);
    const auto *parent = s->resampling_source();
    if(it == records.end()) {
      // Unselected stations retain their own grid. An orphaned audit can
      // indicate a rename. Do not treat those grid values as new observations.
      if(!parent || !parent->is_station_present(name)) {
        for(const auto &entry : records) if(!s->is_station_present(entry.first) && parent &&
            parent->is_station_present(entry.first) && (current->file_path().empty() ||
              current->file_path() == parent->get_station_data(entry.first).file_path())) {
          result.push_back({current, nullptr, nullptr});
          break;
        }
        break;
      }
      continue;
    }
    if(!parent || !parent->is_station_present(name)) {
      result.push_back({current, nullptr, nullptr});
      break;
    }
    const auto *input = &parent->get_station_data(name);
    result.push_back({current, input, &it->second});
    current = input;
  }
  return result;
}

const MTStationData *SourceIndex::original(const std::string &name) const {
  const auto chain = layers(name);
  return chain.empty() ? &survey.get_station_data(name) : chain.back().input;
}

const MTStationData &SourceIndex::native(const std::string &name) const {
  if(auto *site = original(name)) return *site;
  return survey.get_station_data(name);
}

SourceIndex::Parents SourceIndex::parents(const std::string &name, unsigned c) const {
  const auto chain = layers(name);
  const auto &station = survey.get_station_data(name);
  if(!chain.empty() && !chain.back().input) return Parents(station.frequencies().size());
  const auto &source = chain.empty() ? station : *chain.back().input;
  auto grid = periods(source);
  Parents result(source.frequencies().size());
  for(const auto &p : grid) if(unique(grid, p.first)) result[p.second].push_back(p.second);
  for(auto layer = chain.rbegin(); layer != chain.rend(); ++layer) {
    const auto &rows = (*layer->records)[c < 2 ? c+1 : c+2];
    const auto outputGrid = periods(*layer->output);
    Parents next(layer->output->frequencies().size());
    std::vector<unsigned> seen(next.size());
    for(const auto *row : rows) {
      using PeriodResampling::Status;
      const auto *target = unique(outputGrid, row->period);
      if(!target) continue;
      auto &dest = next[*target];
      if(++seen[*target] != 1) { dest.clear(); continue; }
      if(row->status == Status::Existing) {
        if(!close(row->lower, row->period) || !close(row->upper, row->period)) continue;
      } else if(row->status != Status::Interpolated || !(row->lower < row->period && row->period < row->upper)) continue;
      const auto *lo = unique(grid, row->lower), *hi = unique(grid, row->upper);
      if(!lo || !hi || result[*lo].empty() || result[*hi].empty()) continue;
      Complex a, b, actual;
      if(!complexValue(*layer->input, c, *lo, a) || !complexValue(*layer->input, c, *hi, b) ||
         !complexValue(*layer->output, c, *target, actual)) continue;
      const double w = row->status == Status::Existing ? 0. :
        (std::log(row->period)-std::log(row->lower))/(std::log(row->upper)-std::log(row->lower));
      if(!sameValue(actual, (1.-w)*a + w*b, std::max(std::abs(a), std::abs(b)))) continue;
      std::set_union(result[*lo].begin(), result[*lo].end(), result[*hi].begin(), result[*hi].end(),
                     std::back_inserter(dest));
    }
    result = std::move(next);
    grid = outputGrid;
  }
  return result;
}

namespace detail {
void addSourceErrors(Curve &curve, const MTStationData &station, unsigned c,
                     const Options &options, const MTStationData *reference) {
  const auto grid = reference ? periods(*reference) : Periods{};
  const auto originals = reference ? periods(station) : Periods{};
  for(auto &s : curve) {
    auto &source = s.source;
    source.frequency = s.frequency;
    for(unsigned k = 0; k < 2; ++k) {
      ErrorFloor::Sample sample;
      if(!station.measurement_error(k ? imagTypes[c] : realTypes[c], s.index, sample)) continue;
      source.reported[k] = sample.reported;
      source.effective[k] = sample.current;
      source.replaced |= sample.replaced();
      source.emptyMarker |= station.matches_edi_empty(sample);
      source.extreme |= !sample.tipper && std::isfinite(sample.reported) && sample.reported > options.extremeImpedanceError;
    }
    source.extreme |= source.emptyMarker;
    Complex measured, other;
    if(!complexValue(station, c, s.index, measured)) continue;
    source.signal = std::abs(measured);
    if(!reference || !unique(originals, s.period, options.periodTolerance)) continue;
    const auto *j = unique(grid, s.period, options.periodTolerance);
    if(!j || !complexValue(*reference, c, *j, other) ||
       !sameValue(measured, other, std::max(std::abs(measured), std::abs(other)))) continue;
    ErrorFloor::Sample a, b;
    if(reference->measurement_error(realTypes[c], *j, a) && reference->measurement_error(imagTypes[c], *j, b) &&
       error(a.reported) && error(b.reported)) source.referenceError = std::max(a.reported, b.reported);
  }
}

void sourceFindings(const Curve &curve, const Options &options, Coverage &stats,
                    std::vector<Finding> &findings) {
  std::vector<const Sample *> valid;
  unsigned extreme = 0, replaced = 0, markers = 0, matched = 0;
  for(const auto &s : curve) {
    if(!std::isfinite(s.source.signal)) continue;
    valid.push_back(&s);
    extreme += s.source.extreme;
    replaced += s.source.replaced;
    markers += s.source.emptyMarker;
    matched += error(s.source.referenceError);
  }
  stats.measured = valid.size();
  stats.matched = matched;
  stats.extreme = extreme;
  stats.replaced = replaced;
  if(valid.empty() || !options.sourceErrors) return;
  const auto delivered = stats.delivered;
  const auto count = valid.size();
  const auto coverage = std::string(" Main EDI ") + (options.references && options.references->edi ?
    std::to_string(matched) + "/" + std::to_string(count) + " matched." : "unavailable.") +
    " Delivery count " + (delivered < 0 ? std::string("unavailable") : std::to_string(delivered)) + ".";
  if(extreme == count || delivered == 0) {
    Finding f;
    f.scope = Scope::Component;
    f.code = extreme == count ? "EXTREME_COMPONENT" : "EMPTY_DELIVERY";
    f.action = Action::Priority;
    f.title = extreme == count ? "All reported errors extreme" : "No usable cells listed in delivery";
    f.support = extreme;
    f.tested = count;
    f.detail = std::to_string(extreme) + "/" + std::to_string(count) + " numeric pairs have extreme reported errors. " +
      std::to_string(replaced) + " pairs have replacements." + coverage;
    if(markers) f.detail += " " + std::to_string(markers) + " variances match the declared EDI EMPTY squared.";
    for(const auto *s : valid) f.sourceHz.push_back(s->frequency);
    findings.push_back(std::move(f));
    return;
  }
  if(!extreme) return;
  for(unsigned i = 0; i < curve.size();) {
    if(!std::isfinite(curve[i].source.signal) || !curve[i].source.extreme) { ++i; continue; }
    Finding f;
    f.code = "EXTREME_ERROR";
    f.title = "Extreme reported error";
    f.detail = stats.component == RealZxy || stats.component == RealZyx ?
      "Original standard error exceeds " + number(options.extremeImpedanceError) +
      " ohm or matches the declared missing marker." : "Tipper variance matches the declared EDI EMPTY squared.";
    f.detail += coverage;
    do {
      f.sourceHz.push_back(curve[i++].frequency);
    } while(i < curve.size() && adjacent(curve[i-1], curve[i], options.bandGapRatio) &&
            std::isfinite(curve[i].source.signal) && curve[i].source.extreme);
    f.support = f.sourceHz.size();
    f.tested = count;
    f.scope = f.support > 1 ? Scope::Band : Scope::Point;
    findings.push_back(std::move(f));
  }
}

void project(Result &result, const std::string &name, unsigned c, const Curve &native,
             const Curve &display, const SourceIndex *index, std::vector<Point> &points,
             std::vector<Finding> &findings) {
  const auto parents = index ? index->parents(name, c) : SourceIndex::Parents{};
  std::map<unsigned, std::size_t> byIndex;
  for(std::size_t i = 0; i < native.size(); ++i) byIndex.emplace(native[i].index, i);
  std::map<double, std::vector<std::size_t>> targets;
  std::set<double> partlyNominated;
  unsigned stale = 0;
  for(const auto &s : display) {
    if(!std::isfinite(s.value[0]) && !std::isfinite(s.value[1])) continue;
    const auto target = result.points.size();
    const auto &indices = index ? parents.at(s.index) : std::vector<unsigned>{s.index};
    std::vector<const Sample *> contributors;
    const Point *strongest = nullptr;
    unsigned nominated = 0;
    for(const auto j : indices) {
      const auto it = byIndex.find(j);
      if(it == byIndex.end() || points[it->second].station.empty()) continue;
      const auto &p = points[it->second];
      if(!strongest || std::tie(p.candidate, p.evidence, p.confidence) >
                       std::tie(strongest->candidate, strongest->evidence, strongest->confidence)) strongest = &p;
      nominated += p.candidate;
      contributors.push_back(&native[it->second]);
    }
    Point point;
    if(!strongest || contributors.size() != indices.size()) {
      ++stale;
      point.station = name;
      point.component = realTypes[c];
      point.targetVerified = false;
      point.confidence = Confidence::Suspicious;
      point.reason = "Cannot verify original measurement or interpolation. Check the source and any later edits.";
    } else {
      point = *strongest;
      point.scoredFrequency = strongest->frequency;
      for(const auto *sample : contributors) {
        targets[sample->frequency].push_back(target);
        point.sources.push_back(sample->source);
      }
      if(nominated && nominated < contributors.size()) {
        point.candidate = false;
        point.confidence = Confidence::Suspicious;
        point.reason += " Only some interpolation endpoints were nominated. Review only.";
        for(const auto *sample : contributors)
          if(points[byIndex.at(sample->index)].candidate) partlyNominated.insert(sample->frequency);
      }
    }
    point.frequency = s.frequency;
    result.points.push_back(std::move(point));
  }
  // One original spike may influence several display periods. Show it as
  // one selectable event, even when no band diagnostic covers the point.
  for(const auto &f : findings)
    if(f.scope == Scope::Point && f.action != Action::LowPrecision && f.action != Action::InspectDispersion)
      for(double hz : f.sourceHz) partlyNominated.erase(hz);
  for(const auto &s : native) if(partlyNominated.count(s.frequency)) {
    Finding f;
    f.code = "SUSPECT_ENDPOINT";
    f.title = "Suspect interpolation endpoint";
    f.sourceHz = {s.frequency};
    f.support = f.tested = 1;
    f.detail = "One contributing native measurement was nominated. " + points[byIndex.at(s.index)].reason;
    findings.push_back(std::move(f));
  }
  for(auto &f : findings) {
    f.station = name;
    f.component = realTypes[c];
    if(f.action != Action::InspectPolarity) {
      for(double hz : f.sourceHz) {
        const auto it = targets.find(hz);
        if(it != targets.end())
          f.currentPointIndices.insert(f.currentPointIndices.end(), it->second.begin(), it->second.end());
      }
      auto &v = f.currentPointIndices;
      std::sort(v.begin(), v.end());
      v.erase(std::unique(v.begin(), v.end()), v.end());
      if(f.action == Action::InspectDispersion)
        for(auto i : v) result.points[i].dispersionReview = true;
      if(f.action == Action::SuggestMask && (v.empty() ||
          !std::all_of(v.begin(), v.end(), [&](std::size_t i) { return result.points[i].candidate; })))
        f.action = Action::Review;
    }
    result.findings.push_back(std::move(f));
  }
  if(stale) {
    Finding f;
    f.station = name;
    f.component = realTypes[c];
    f.scope = Scope::Component;
    f.code = "UNVERIFIED_SOURCE";
    f.title = "Unverified measurement history";
    f.detail = std::to_string(stale) + " current values could not be linked uniquely to the source. These cannot be selected.";
    f.support = stale;
    result.findings.push_back(std::move(f));
  }
}
}
}
