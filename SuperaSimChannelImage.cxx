#ifndef __SUPERASIMCHANNELIMAGE_CXX__
#define __SUPERASIMCHANNELIMAGE_CXX__

#include "SuperaSimChannelImage.h"
#include "larcv/core/DataFormat/EventVoxel2D.h"
#include "larcv/core/DataFormat/EventVoxel3D.h"

#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "lardata/DetectorInfoServices/DetectorClocksService.h"
#include "lardata/DetectorInfoServices/DetectorPropertiesService.h"

#include <cmath>
#include <map>
#include <tuple>
#include <unordered_map>

namespace larcv {

  static SuperaSimChannelImageProcessFactory __global_SuperaSimChannelImageProcessFactory__;

  SuperaSimChannelImage::SuperaSimChannelImage(const std::string name)
    : SuperaBase(name)
    , _layout_ready(false)
    , _num_ticks(0)
    , _num_channels(0)
    , _num_vol(0)
    , _n_out_of_window(0)
  {}

  void SuperaSimChannelImage::configure(const PSet& cfg)
  {
    SuperaBase::configure(cfg);
    _output_producer = cfg.get<std::string>("OutputProducer");
    _output3d_producer = cfg.get<std::string>("Output3DProducer", "");
    _output3d_true_producer = cfg.get<std::string>("Output3DTrueProducer", "");
    _ref_meta3d_cluster3d = cfg.get<std::string>("Meta3DFromCluster3D", "");
    _ref_meta3d_tensor3d = cfg.get<std::string>("Meta3DFromTensor3D", "");
    _time_compression = cfg.get<size_t>("TimeCompression", 1);
    _num_ticks_cfg = cfg.get<size_t>("NumTicks", 0);
    _tick_offset = cfg.get<int>("TickOffset", 0);
    _truth_plane = cfg.get<int>("TruthPlane", 2);
    _store_trackid = cfg.get<bool>("StoreTrackID", false);
    _use_orig_trackid = cfg.get<bool>("UseOrigTrackID", true);
    if (_time_compression < 1) {
      LARCV_CRITICAL() << "TimeCompression must be >= 1" << std::endl;
      throw larbys();
    }
    if ((!_output3d_producer.empty() || !_output3d_true_producer.empty()) &&
        _ref_meta3d_cluster3d.empty() &&
        _ref_meta3d_tensor3d.empty()) {
      LARCV_CRITICAL() << "Output3DProducer needs Meta3DFromCluster3D or Meta3DFromTensor3D"
                       << std::endl;
      throw larbys();
    }
  }

  void SuperaSimChannelImage::initialize()
  {
    SuperaBase::initialize();
    _n_out_of_window = 0;
  }

  // Same layout as SuperaChannelImage (built on the first event).
  void SuperaSimChannelImage::build_layout()
  {
    auto const& wireReadout = art::ServiceHandle<geo::WireReadout>()->Get();
    _num_channels = wireReadout.Nchannels();
    _num_ticks = (_num_ticks_cfg > 0 ? _num_ticks_cfg : supera::NumberTimeSamples());

    auto const clockData =
      art::ServiceHandle<detinfo::DetectorClocksService const>()->DataForJob();
    auto const detp =
      art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataForJob(clockData);

    _ch_plane.assign(_num_channels, -1);
    _ch_x0.assign(_num_channels, 0.);
    _ch_dxdt.assign(_num_channels, 0.);
    _ch_vol.assign(_num_channels, -1);
    // drift volume key: (cryostat, x at tick 0 rounded to mm, drift direction)
    std::map<std::tuple<unsigned int, long, int>, int> vol_index;
    int max_plane = -1;
    for (size_t ch = 0; ch < _num_channels; ++ch) {
      auto const wids = wireReadout.ChannelToWire(ch);
      if (wids.empty()) continue;
      auto const& wid = wids.front();
      _ch_plane[ch] = wid.Plane;
      max_plane = std::max(max_plane, (int)(wid.Plane));
      // All segments of a channel are in the same drift volume, so the tick -> x
      // conversion of the first one applies to all of them.
      double x0 = detp.ConvertTicksToX(0., wid.asPlaneID());
      double x1 = detp.ConvertTicksToX(1000., wid.asPlaneID());
      _ch_x0[ch] = x0;
      _ch_dxdt[ch] = (x1 - x0) / 1000.;
      // plane offsets within a volume are < 1 cm; round the anode-side x to 10 cm
      auto key = std::make_tuple(
        wid.Cryostat, std::lround(x0 / 10.), (_ch_dxdt[ch] > 0. ? 1 : -1));
      auto it = vol_index.find(key);
      if (it == vol_index.end()) it = vol_index.emplace(key, (int)vol_index.size()).first;
      _ch_vol[ch] = it->second;
    }
    _num_vol = vol_index.size();
    LARCV_NORMAL() << "SimChannel layout: " << _num_channels << " channels, " << _num_vol
                   << " drift volumes" << std::endl;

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
    _layout_ready = true;
  }

  bool SuperaSimChannelImage::process(IOManager& mgr)
  {
    SuperaBase::process(mgr);
    if (!_layout_ready) build_layout();

    larcv::Voxel3DMeta meta3d;
    const bool do3d_app = !_output3d_producer.empty();
    const bool do3d_true = !_output3d_true_producer.empty();
    const bool do3d = do3d_app || do3d_true;
    if (do3d) {
      if (!_ref_meta3d_cluster3d.empty())
        meta3d = mgr.get_data<larcv::EventClusterVoxel3D>(_ref_meta3d_cluster3d).meta();
      else
        meta3d = mgr.get_data<larcv::EventSparseTensor3D>(_ref_meta3d_tensor3d).meta();
    }

    std::vector<larcv::VoxelSet> vs_v(_meta_v.size());
    std::vector<larcv::VoxelSet> vs3d_ne(_num_vol), vs3d_e(_num_vol);
    larcv::VoxelSet vs3d_true;
    // pixel -> (track -> electrons), only filled when StoreTrackID is set
    std::vector<std::unordered_map<larcv::VoxelID_t, std::unordered_map<int, float>>> trk_v(
      _store_trackid ? _meta_v.size() : 0);

    auto const& simch_v = LArData<supera::LArSimCh_t>();
    for (auto const& sch : simch_v) {
      size_t ch = sch.Channel();
      if (ch >= _num_channels) continue;
      int plane = _ch_plane[ch];
      if (plane < 0) continue;
      auto const& meta = _meta_v[plane];
      const double xpos = (double)ch + 0.5;

      for (auto const& tdc_ides : sch.TDCIDEMap()) {
        double tick = std::floor(supera::TPCTDC2Tick((double)(tdc_ides.first))) + _tick_offset;
        const bool in_window = (tick >= 0. && tick < (double)_num_ticks);
        if (!in_window) ++_n_out_of_window;
        // apparent x at the center of this tick (includes particle time offset)
        const double x_app = _ch_x0[ch] + _ch_dxdt[ch] * (tick + 0.5);

        float ne_sum = 0.;
        for (auto const& ide : tdc_ides.second) {
          ne_sum += ide.numElectrons;
          // 3D truth does not depend on the readout window
          if (!do3d || plane != _truth_plane) continue;
          if (do3d_app && _ch_vol[ch] >= 0) {
            auto vid = meta3d.id(x_app, ide.y, ide.z);
            if (vid != larcv::kINVALID_VOXELID) {
              vs3d_ne[_ch_vol[ch]].emplace(vid, ide.numElectrons, true);
              vs3d_e[_ch_vol[ch]].emplace(vid, ide.energy, true);
            }
          }
          if (do3d_true) {
            auto vid = meta3d.id(ide.x, ide.y, ide.z);
            if (vid != larcv::kINVALID_VOXELID) vs3d_true.emplace(vid, ide.numElectrons, true);
          }
        }
        if (!in_window || ne_sum <= 0.) continue;

        auto pid = meta.id(xpos, tick + 0.5);
        vs_v[plane].emplace(pid, ne_sum, true);

        if (_store_trackid) {
          auto& trk_m = trk_v[plane][pid];
          for (auto const& ide : tdc_ides.second) {
            int tid = (_use_orig_trackid ? ide.origTrackID : ide.trackID);
            trk_m[tid] += ide.numElectrons;
          }
        }
      }
    }

    auto& ev_image = mgr.get_data<larcv::EventSparseTensor2D>(_output_producer);
    for (size_t p = 0; p < _meta_v.size(); ++p)
      ev_image.emplace(std::move(vs_v[p]), larcv::ImageMeta(_meta_v[p]));

    if (_store_trackid) {
      auto& ev_trk = mgr.get_data<larcv::EventSparseTensor2D>(_output_producer + "_trackid");
      for (size_t p = 0; p < _meta_v.size(); ++p) {
        larcv::VoxelSet vs_trk;
        for (auto const& pix : trk_v[p]) {
          int best_tid = 0;
          float best_ne = -1.;
          for (auto const& t : pix.second)
            if (t.second > best_ne) {
              best_ne = t.second;
              best_tid = t.first;
            }
          vs_trk.emplace(pix.first, (float)best_tid, false);
        }
        ev_trk.emplace(std::move(vs_trk), larcv::ImageMeta(_meta_v[p]));
      }
    }

    if (do3d_app) {
      for (size_t v = 0; v < _num_vol; ++v) {
        std::string name = _output3d_producer + "_dv" + std::to_string(v);
        mgr.get_data<larcv::EventSparseTensor3D>(name).set(vs3d_ne[v], meta3d);
        mgr.get_data<larcv::EventSparseTensor3D>(name + "_energy").set(vs3d_e[v], meta3d);
      }
    }
    if (do3d_true)
      mgr.get_data<larcv::EventSparseTensor3D>(_output3d_true_producer).set(vs3d_true, meta3d);

    return true;
  }

  void SuperaSimChannelImage::finalize()
  {
    if (_n_out_of_window)
      LARCV_WARNING() << _n_out_of_window
                      << " SimChannel TDC entries fell outside the readout window" << std::endl;
  }

}
#endif
