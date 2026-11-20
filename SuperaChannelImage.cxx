#ifndef __SUPERACHANNELIMAGE_CXX__
#define __SUPERACHANNELIMAGE_CXX__

#include "SuperaChannelImage.h"
#include "larcv/core/DataFormat/EventVoxel2D.h"

#include "larcore/CoreUtils/ServiceUtil.h"
#include "larcorealg/Geometry/PlaneGeo.h"
#include "larcorealg/Geometry/WireGeo.h"
#include "lardata/DetectorInfoServices/DetectorClocksService.h"
#include "lardata/DetectorInfoServices/DetectorPropertiesService.h"
#include "larevt/CalibrationDBI/Interface/ChannelStatusProvider.h"
#include "larevt/CalibrationDBI/Interface/ChannelStatusService.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>

namespace larcv {

  static SuperaChannelImageProcessFactory __global_SuperaChannelImageProcessFactory__;

  SuperaChannelImage::SuperaChannelImage(const std::string name)
    : SuperaBase(name), _layout_ready(false), _num_ticks(0), _num_channels(0), _n_overflow(0)
  {}

  void SuperaChannelImage::configure(const PSet& cfg)
  {
    SuperaBase::configure(cfg);
    _output_producer = cfg.get<std::string>("OutputProducer");
    _status_producer = cfg.get<std::string>("ChannelStatusProducer", "");
    _geometry_file = cfg.get<std::string>("GeometryFile", "");
    _time_compression = cfg.get<size_t>("TimeCompression", 1);
    _num_ticks_cfg = cfg.get<size_t>("NumTicks", 0); // 0 = DetectorProperties NumberTimeSamples
    // Default keeps every sample inside the signal ROIs (including negative ringing).
    _adc_threshold = cfg.get<double>("ADCThreshold", -std::numeric_limits<double>::max());
    if (_time_compression < 1) {
      LARCV_CRITICAL() << "TimeCompression must be >= 1" << std::endl;
      throw larbys();
    }
  }

  void SuperaChannelImage::initialize()
  {
    SuperaBase::initialize();
    _n_overflow = 0;
  }

  // Services are not guaranteed to be ready at initialize(), so the layout is built on the
  // first event.
  void SuperaChannelImage::build_layout()
  {
    auto const& wireReadout = art::ServiceHandle<geo::WireReadout>()->Get();
    _num_channels = wireReadout.Nchannels();
    _num_ticks = (_num_ticks_cfg > 0 ? _num_ticks_cfg : supera::NumberTimeSamples());

    _ch_plane.assign(_num_channels, -1);
    int max_plane = -1;
    for (size_t ch = 0; ch < _num_channels; ++ch) {
      auto const wids = wireReadout.ChannelToWire(ch);
      if (wids.empty()) continue;
      _ch_plane[ch] = wids.front().Plane;
      max_plane = std::max(max_plane, (int)(wids.front().Plane));
    }

    size_t nrows = (_num_ticks + _time_compression - 1) / _time_compression;
    _meta_v.clear();
    for (int p = 0; p <= max_plane; ++p) {
      _meta_v.emplace_back(0.,
                           0.,
                           (double)_num_channels,
                           (double)(nrows * _time_compression),
                           nrows,
                           _num_channels,
                           (larcv::ProjectionID_t)p,
                           larcv::kUnitUnknown);
    }
    LARCV_NORMAL() << "Channel image layout: " << _num_channels << " channels, " << _num_ticks
                   << " ticks, compression " << _time_compression << ", " << _meta_v.size()
                   << " planes" << std::endl;

    if (!_geometry_file.empty()) dump_geometry(_geometry_file);
    _layout_ready = true;
  }

  void SuperaChannelImage::dump_geometry(const std::string& fname) const
  {
    auto const& wireReadout = art::ServiceHandle<geo::WireReadout>()->Get();
    auto const clockData =
      art::ServiceHandle<detinfo::DetectorClocksService const>()->DataForJob();
    auto const detp =
      art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataForJob(clockData);

    std::ofstream out(fname);
    if (!out) {
      LARCV_CRITICAL() << "Cannot open geometry file " << fname << std::endl;
      throw larbys();
    }
    out << std::setprecision(8);
    out << "# SuperaChannelImage geometry dump\n";
    out << "# GLOBAL num_channels num_ticks time_compression tick_period_us drift_velocity_cm_us"
           " trigger_offset_tpc_us\n";
    out << "GLOBAL " << _num_channels << " " << _num_ticks << " " << _time_compression << " "
        << clockData.TPCClock().TickPeriod() << " " << detp.DriftVelocity() << " "
        << clockData.TriggerOffsetTPC() << "\n";
    out << "# PLANE cryo tpc plane view nwires pitch_cm thetaz_rad center_x center_y center_z"
           " x_at_tick0_cm dx_per_tick_cm\n";
    out << "# WIRE channel cryo tpc plane wire start_x start_y start_z end_x end_y end_z\n";

    std::set<geo::PlaneID> planes;
    for (size_t ch = 0; ch < _num_channels; ++ch)
      for (auto const& wid : wireReadout.ChannelToWire(ch))
        planes.insert(wid.asPlaneID());

    for (auto const& pid : planes) {
      auto const& plane = wireReadout.Plane(pid);
      auto const& c = plane.GetCenter();
      double x0 = detp.ConvertTicksToX(0., pid);
      double x1 = detp.ConvertTicksToX(1000., pid);
      out << "PLANE " << pid.Cryostat << " " << pid.TPC << " " << pid.Plane << " "
          << (int)(plane.View()) << " " << plane.Nwires() << " " << plane.WirePitch() << " "
          << plane.ThetaZ() << " " << c.X() << " " << c.Y() << " " << c.Z() << " " << x0 << " "
          << (x1 - x0) / 1000. << "\n";
    }

    for (size_t ch = 0; ch < _num_channels; ++ch) {
      for (auto const& wid : wireReadout.ChannelToWire(ch)) {
        auto const& wire = wireReadout.Wire(wid);
        auto const s = wire.GetStart();
        auto const e = wire.GetEnd();
        out << "WIRE " << ch << " " << wid.Cryostat << " " << wid.TPC << " " << wid.Plane << " "
            << wid.Wire << " " << s.X() << " " << s.Y() << " " << s.Z() << " " << e.X() << " "
            << e.Y() << " " << e.Z() << "\n";
      }
    }
    LARCV_NORMAL() << "Wrote channel geometry to " << fname << std::endl;
  }

  bool SuperaChannelImage::process(IOManager& mgr)
  {
    SuperaBase::process(mgr);
    if (!_layout_ready) build_layout();

    std::vector<larcv::VoxelSet> vs_v(_meta_v.size());

    auto const& wire_v = LArData<supera::LArWire_t>();
    for (auto const& wire : wire_v) {
      size_t ch = wire.Channel();
      if (ch >= _num_channels) continue;
      int plane = _ch_plane[ch];
      if (plane < 0) continue;
      auto const& meta = _meta_v[plane];
      auto& vs = vs_v[plane];
      double xpos = (double)ch + 0.5;

      for (auto const& range : wire.SignalROI().get_ranges()) {
        size_t tick = range.begin_index();
        for (auto const& adc : range.data()) {
          if (tick >= _num_ticks) {
            ++_n_overflow;
            break;
          }
          if (adc > _adc_threshold) vs.emplace(meta.id(xpos, (double)tick + 0.5), adc, true);
          ++tick;
        }
      }
    }

    auto& ev_image = mgr.get_data<larcv::EventSparseTensor2D>(_output_producer);
    for (size_t p = 0; p < _meta_v.size(); ++p)
      ev_image.emplace(std::move(vs_v[p]), larcv::ImageMeta(_meta_v[p]));

    if (!_status_producer.empty()) {
      auto const* status = lar::providerFrom<lariov::ChannelStatusService>();
      std::vector<larcv::VoxelSet> st_v(_meta_v.size());
      std::vector<larcv::ImageMeta> st_meta_v;
      for (size_t p = 0; p < _meta_v.size(); ++p)
        st_meta_v.emplace_back(0.,
                               0.,
                               (double)_num_channels,
                               1.,
                               1,
                               _num_channels,
                               (larcv::ProjectionID_t)p,
                               larcv::kUnitUnknown);
      for (size_t ch = 0; ch < _num_channels; ++ch) {
        int plane = _ch_plane[ch];
        if (plane < 0) continue;
        float val = 0.;
        if (!status->IsPresent(ch))
          val = 3.;
        else if (status->IsBad(ch))
          val = 1.;
        else if (status->IsNoisy(ch))
          val = 2.;
        if (val > 0.) st_v[plane].emplace(st_meta_v[plane].id((double)ch + 0.5, 0.5), val, false);
      }
      auto& ev_status = mgr.get_data<larcv::EventSparseTensor2D>(_status_producer);
      for (size_t p = 0; p < _meta_v.size(); ++p)
        ev_status.emplace(std::move(st_v[p]), std::move(st_meta_v[p]));
    }

    return true;
  }

  void SuperaChannelImage::finalize()
  {
    if (_n_overflow)
      LARCV_WARNING() << _n_overflow << " ROI samples were beyond NumTicks=" << _num_ticks
                      << " and were dropped" << std::endl;
  }

}
#endif
