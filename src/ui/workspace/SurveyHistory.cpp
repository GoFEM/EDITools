#include "ui/workspace/SurveyHistory.h"
#include <boost/archive/binary_oarchive.hpp>
#include <cmath>
#include <optional>
#include <sstream>

namespace {
template<class T> std::string encoded(const T &object)
{
  std::ostringstream stream(std::ios::binary);
  { boost::archive::binary_oarchive archive(stream); archive << object; }
  return stream.str();
}
}

class SurveyHistory::Command final : public QUndoCommand {
public:
  Command(SurveyHistory &history, const QString &description, Exchange exchange, std::function<void()> refresh)
    : QUndoCommand(description), history(history), exchange(std::move(exchange)), refresh(std::move(refresh)) {}
  void undo() override {
    exchange(*history.survey, history.previous);
    history.cached.reset();
    if(refresh) refresh();
    else if(history.restored) history.restored();
  }
  void redo() override {
    if(first) first = false; // The editor already applied the transaction.
    else undo();
  }
private:
  SurveyHistory &history;
  Exchange exchange;
  std::function<void()> refresh;
  bool first = true;
};

SurveyHistory::SurveyHistory(std::function<void()> callback) : restored(std::move(callback))
{
  commands.setUndoLimit(20);
}

void SurveyHistory::reset(std::shared_ptr<MTSurveyData> data)
{
  commands.clear();
  survey = std::move(data);
  initial = cached = survey ? std::make_shared<MTSurveyData>(*survey) : nullptr;
  previous = survey ? *survey : MTSurveyData{};
}

std::shared_ptr<const MTSurveyData> SurveyHistory::snapshot() const
{
  if(!cached && survey) cached = std::make_shared<MTSurveyData>(*survey);
  return cached;
}

std::shared_ptr<MTSurveyData> SurveyHistory::original() const
{
  return initial ? std::make_shared<MTSurveyData>(*initial) : nullptr;
}

bool SurveyHistory::push(const QString &description, Exchange exchange, std::function<void()> refresh)
{
  cached.reset();
  commands.push(new Command(*this, description, std::move(exchange), std::move(refresh)));
  return true;
}

bool SurveyHistory::recordMasks(const QString &description, const Names &stations)
{
  if(!survey) return false;
  struct Change {
    std::string name;
    std::vector<std::vector<bool>> MTStationData::*field;
    unsigned component;
    std::vector<unsigned> samples;
  };
  std::vector<Change> changes;
  const auto compare = [&](const std::string &name) {
    const auto &station = survey->get_station_data(name);
    auto &old = previous.get_station_data(name);
    for(auto field : {&MTStationData::Z_mask, &MTStationData::T_mask, &MTStationData::PT_mask}) {
      const auto &masks = station.*field;
      for(unsigned c = 0; c < masks.size(); ++c) {
        auto &prior = (old.*field)[c];
        if(masks[c] == prior) continue;
        auto &change = changes.emplace_back(Change{name, field, c, {}});
        for(unsigned i = 0; i < prior.size(); ++i)
          if(prior[i] != masks[c][i]) change.samples.push_back(i);
        prior = masks[c];
      }
    }
  };
  if(stations.empty()) {
    for(const auto &pair : survey->m_stations_data) compare(pair.first);
  } else {
    for(const auto &name : stations) compare(name);
  }
  if(changes.empty()) return false;
  return push(description, [changes = std::move(changes)](auto &live, auto &mirror) {
    for(const auto &change : changes)
      for(auto *data : {&live, &mirror}) {
        auto &mask = (data->get_station_data(change.name).*change.field)[change.component];
        for(auto index : change.samples) mask[index].flip();
      }
  });
}

bool SurveyHistory::recordMarkers(const QString &description, const Names &stations, std::function<void()> refresh)
{
  if(!survey) return false;
  std::map<std::string, StationMarker> saved;
  for(const auto &name : stations) {
    const auto &marker = survey->get_station_data(name).marker();
    auto &prior = previous.get_station_data(name);
    if(prior.marker() == marker) continue;
    saved.emplace(name, prior.marker());
    prior.set_marker(marker);
  }
  if(saved.empty()) return false;
  return push(description, [saved = std::move(saved)](auto &live, auto &mirror) mutable {
    for(auto &[name, old] : saved) {
      auto &marker = live.get_station_data(name).station_marker;
      std::swap(marker, old);
      mirror.get_station_data(name).set_marker(marker);
    }
  }, std::move(refresh));
}

bool SurveyHistory::recordActivity(const QString &description)
{
  Names changed;
  for(const auto &[name, station] : survey->m_stations_data)
    if(previous.is_active(name) != station.active()) {
      changed.insert(name);
      previous.set_active_flag(name, station.active());
    }
  if(changed.empty()) return false;
  return push(description, [changed = std::move(changed)](auto &live, auto &mirror) {
    for(const auto &name : changed) {
      const bool active = !live.is_active(name);
      live.set_active_flag(name, active);
      mirror.set_active_flag(name, active);
    }
  });
}

bool SurveyHistory::recordRename(const QString &description, const std::string &before, const std::string &after)
{
  if(before == after) return false;
  previous.rename_station(before, after);
  return push(description, [from = after, to = before](auto &live, auto &mirror) mutable {
    live.rename_station(from, to);
    mirror.rename_station(from, to);
    std::swap(from, to);
  });
}

bool SurveyHistory::recordCoordinates(const QString &description)
{
  auto coordinates = previous.m_coordinates;
  if(encoded(coordinates) == encoded(survey->m_coordinates)) return false;
  previous.m_coordinates = survey->m_coordinates;
  return push(description, [coordinates](auto &live, auto &mirror) mutable {
    std::swap(coordinates, live.m_coordinates);
    mirror.m_coordinates = live.m_coordinates;
  });
}

bool SurveyHistory::recordStations(const QString &description, const Names &stations)
{
  if(!survey) return false;
  std::map<std::string, std::optional<MTStationData>> saved;
  for(const auto &name : stations) {
    const bool present = survey->is_station_present(name);
    if(previous.is_station_present(name)) {
      auto &prior = previous.get_station_data(name);
      if(present && prior.marker() == survey->get_station_data(name).marker() &&
         encoded(prior) == encoded(survey->get_station_data(name))) continue;
      saved.emplace(name, std::move(prior));
    } else if(present) saved.emplace(name, std::nullopt);
    else continue;
    if(present) previous.m_stations_data[name] = survey->get_station_data(name);
    else previous.remove_station(name);
  }
  if(saved.empty()) return false;
  // Interpolating new EDI stations also installs a source survey and audit.
  // Exchange that metadata with the stations in a single undo step.
  Exchange audit;
  if(previous.m_resampling_source != survey->m_resampling_source) {
    audit = [source = previous.m_resampling_source, info = std::move(previous.m_resampling_info),
             rows = std::move(previous.m_response_observations)](auto &live, auto &mirror) mutable {
      std::swap(source, live.m_resampling_source);
      std::swap(info, live.m_resampling_info);
      std::swap(rows, live.m_response_observations);
      mirror.m_resampling_source = live.m_resampling_source;
      mirror.m_resampling_info = live.m_resampling_info;
      mirror.m_response_observations = live.m_response_observations;
    };
    previous.m_resampling_source = survey->m_resampling_source;
    previous.m_resampling_info = survey->m_resampling_info;
    previous.m_response_observations = survey->m_response_observations;
  }
  return push(description, [saved = std::move(saved), audit = std::move(audit)](auto &live, auto &mirror) mutable {
    if(audit) audit(live, mirror);
    for(auto &[name, old] : saved) {
      std::optional<MTStationData> next;
      if(live.is_station_present(name)) next = std::move(live.get_station_data(name));
      if(old) {
        live.m_stations_data[name] = std::move(*old);
        mirror.m_stations_data[name] = live.get_station_data(name);
      } else {
        live.remove_station(name);
        mirror.remove_station(name);
      }
      old = std::move(next);
    }
  });
}

bool SurveyHistory::recordErrorFloor(const QString &description)
{
  // Effective uncertainties can come from independent imported scalars.
  // Exchange only error vectors to restore those exact values on undo.
  auto exchange = [](MTStationData &a, MTStationData &b) {
    std::swap(a.error_floor, b.error_floor);
    for(auto field : {&MTStationData::Z_err_floor, &MTStationData::T_err_floor,
                      &MTStationData::Z_imag_err_floor, &MTStationData::T_imag_err_floor,
                      &MTStationData::Rho_err, &MTStationData::Phs_err, &MTStationData::PT_err})
      (a.*field).swap(b.*field);
  };
  std::map<std::string, MTStationData> errors;
  for(auto &[name, prior] : previous.m_stations_data) {
    const auto &station = survey->get_station_data(name);
    if(station.error_floor == prior.error_floor && encoded(station) == encoded(prior)) continue;
    exchange(prior, errors[name]);
    prior = station;
  }
  if(errors.empty()) return false;
  return push(description, [errors = std::move(errors), exchange](auto &live, auto &mirror) mutable {
    for(auto &[name, old] : errors) {
      auto &station = live.get_station_data(name);
      exchange(station, old);
      mirror.get_station_data(name) = station;
    }
  });
}

bool SurveyHistory::recordDecimation(const QString &description)
{
  // Pair the retained even samples with the removed odd samples. Undo
  // interleaves them, redo uses the same decimator as the original edit.
  const auto visit = [](MTStationData &station, MTStationData &odd, auto operation) {
    operation(station.freqs, odd.freqs);
    auto components = [&](auto &all, auto &removed) {
      removed.resize(all.size());
      for(size_t i = 0; i < all.size(); ++i) operation(all[i], removed[i]);
    };
    for(auto field : {&MTStationData::Z, &MTStationData::T}) components(station.*field, odd.*field);
    for(auto field : {&MTStationData::Z_err, &MTStationData::T_err, &MTStationData::Z_err_floor, &MTStationData::T_err_floor,
                      &MTStationData::Z_imag_err, &MTStationData::T_imag_err, &MTStationData::Z_imag_err_floor,
                      &MTStationData::T_imag_err_floor, &MTStationData::Rho, &MTStationData::Phs, &MTStationData::PT,
                      &MTStationData::Rho_err, &MTStationData::Phs_err, &MTStationData::PT_err})
      components(station.*field, odd.*field);
    for(auto field : {&MTStationData::Z_mask, &MTStationData::T_mask, &MTStationData::PT_mask})
      components(station.*field, odd.*field);
  };
  std::map<std::string, MTStationData> removed;
  for(auto &[name, prior] : previous.m_stations_data) {
    if(prior.freqs.size() < 2) continue;
    visit(prior, removed[name], [](auto &values, auto &odd) {
      odd.reserve(values.size() / 2);
      for(size_t i = 1; i < values.size(); i += 2) odd.push_back(values[i]);
    });
    prior = survey->get_station_data(name);
  }
  if(removed.empty()) return false;
  return push(description, [removed = std::move(removed), visit, undo = true](auto &live, auto &mirror) mutable {
    for(auto &[name, odd] : removed) {
      auto &station = live.get_station_data(name);
      if(undo) visit(station, odd, [](auto &values, const auto &dropped) {
        const auto count = values.size();
        values.resize(count + dropped.size());
        for(size_t i = count; i > 0; --i) values[2 * (i - 1)] = values[i - 1];
        for(size_t i = 0; i < dropped.size(); ++i) values[2 * i + 1] = dropped[i];
      });
      else station.decimate();
      mirror.get_station_data(name) = station;
    }
    undo = !undo;
  });
}

bool SurveyHistory::recordTerrain(const QString &description, std::function<void()> refresh)
{
  if(!survey) return false;
  std::map<std::string, double> elevations;
  for(auto &[name, prior] : previous.m_stations_data) {
    const auto value = survey->get_station_data(name).position()[2];
    auto &old = prior.location[2];
    if(value == old || (std::isnan(value) && std::isnan(old))) continue;
    elevations.emplace(name, old);
    old = value;
  }
  // Raster values are immutable. Never serialize or duplicate the DEM for undo.
  auto terrain = previous.topography();
  const auto &current = survey->topography();
  if(elevations.empty() && terrain.grid == current.grid && encoded(terrain.style) == encoded(current.style))
    return false;
  previous.topography() = current;
  return push(description, [terrain = std::move(terrain), elevations = std::move(elevations)]
                          (auto &live, auto &mirror) mutable {
    std::swap(terrain, live.topography());
    mirror.topography() = live.topography();
    for(auto &[name, value] : elevations) {
      auto &height = live.get_station_data(name).location[2];
      std::swap(value, height);
      mirror.get_station_data(name).location[2] = height;
    }
  }, std::move(refresh));
}
