#ifndef __SUPERASIMCHANNELIMAGE_CXX__
#define __SUPERASIMCHANNELIMAGE_CXX__

#include "SuperaSimChannelImage.h"
#include "larcv/core/DataFormat/EventParticle.h"
#include "larcv/core/DataFormat/EventVoxel2D.h"
#include "larcv/core/DataFormat/EventVoxel3D.h"

#include "larcore/CoreUtils/ServiceUtil.h"
#include "larcore/Geometry/Geometry.h"
#include "larcore/Geometry/WireReadout.h"
#include "larcorealg/Geometry/PlaneGeo.h"
#include "larevt/SpaceChargeServices/SpaceChargeService.h"

#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "lardata/DetectorInfoServices/DetectorClocksService.h"
#include "lardata/DetectorInfoServices/DetectorPropertiesService.h"

#include <cmath>
#include <limits>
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
    _trackid2output_producer = cfg.get<std::string>("TrackID2OutputProducer", "");
    _particle_producer = cfg.get<std::string>("ParticleProducer", "");
    _particle_cluster3d_producer = cfg.get<std::string>("ParticleCluster3DProducer", "");
    _particle_pixel2d_producer = cfg.get<std::string>("ParticlePixel2DProducer", "");
    _particle_semantics3d_producer = cfg.get<std::string>("ParticleSemantics3DProducer", "");
    _apparent_particle_producer = cfg.get<std::string>("ApparentParticleProducer", "");
    _apply_sce_particles = cfg.get<bool>("ApplySCEToParticles", true);
    if ((!_particle_cluster3d_producer.empty() || !_particle_pixel2d_producer.empty() ||
         !_particle_semantics3d_producer.empty()) &&
        (_trackid2output_producer.empty() || _particle_producer.empty())) {
      LARCV_CRITICAL() << "Particle outputs need TrackID2OutputProducer and ParticleProducer" << std::endl;
      throw larbys();
    }
    if (!_particle_cluster3d_producer.empty() && _output3d_producer.empty()) {
      LARCV_CRITICAL() << "ParticleCluster3DProducer needs Output3DProducer (apparent 3D truth)" << std::endl;
      throw larbys();
    }
    if (!_apparent_particle_producer.empty() && _particle_producer.empty()) {
      LARCV_CRITICAL() << "ApparentParticleProducer needs ParticleProducer" << std::endl;
      throw larbys();
    }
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
    // drift volume key: (cryostat, x at tick 0 rounded to 10 cm, drift direction)
    auto& vol_index = _vol_index;
    vol_index.clear();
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

  // True point -> apparent point, with the same time reference as the SimChannel truth:
  // optional space-charge shift (LArSoft convention: x - dx, y + dy, z + dz), arrival time at the
  // truth plane = t + drift distance / drift velocity, tick = TPCTDC2Tick(TPCG4Time2TDC(arrival))
  // (as for SimChannel TDCs) + TickOffset, then x from that tick exactly as for the truth voxels.
  larcv::Vertex SuperaSimChannelImage::apparent_vertex(const larcv::Vertex& v, int part,
                                                       const std::vector<double>& sw,
                                                       const std::vector<double>& sd) const
  {
    double x = v.x(), y = v.y(), z = v.z();
    if (!std::isfinite(x) || std::abs(x) > 1.e6) return v; // unset / invalid vertex
    if (_apply_sce_particles) {
      auto const* sce = lar::providerFrom<spacecharge::SpaceChargeService>();
      if (sce && sce->EnableSimSpatialSCE()) {
        auto const off = sce->GetPosOffsets(geo::Point_t{x, y, z});
        x -= off.X();
        y += off.Y();
        z += off.Z();
      }
    }
    auto const* geom = lar::providerFrom<geo::Geometry>();
    geo::TPCID const tpcid = geom->FindTPCAtPosition(geo::Point_t(x, y, z));
    if (!tpcid.isValid) return larcv::Vertex(x, y, z, v.t()); // outside the TPCs: SCE only
    auto const clockData =
      art::ServiceHandle<detinfo::DetectorClocksService const>()->DataForJob();
    auto const detp =
      art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataForJob(clockData);
    auto const& wireReadout = art::ServiceHandle<geo::WireReadout>()->Get();
    geo::PlaneID const pid(tpcid, _truth_plane);
    double const x0 = detp.ConvertTicksToX(0., pid);
    double const dxdt = (detp.ConvertTicksToX(1000., pid) - x0) / 1000.;
    // preferred: the particle's own measured shift in this drift volume
    if (part >= 0 && !sw.empty()) {
      auto key = std::make_tuple(pid.Cryostat, std::lround(x0 / 10.), (dxdt > 0. ? 1 : -1));
      auto it = _vol_index.find(key);
      if (it != _vol_index.end()) {
        size_t k = (size_t)part * _num_vol + (size_t)it->second;
        if (k < sw.size() && sw[k] > 0.) return larcv::Vertex(x + sd[k] / sw[k], y, z, v.t());
      }
    }
    // fallback: clock-based estimate
    double const drift_cm = std::abs(x - wireReadout.Plane(pid).GetCenter().X());
    double const arrival_ns = v.t() + drift_cm / detp.DriftVelocity() * 1.e3;
    double const tick =
      clockData.TPCTDC2Tick(clockData.TPCG4Time2TDC(arrival_ns)) + _tick_offset;
    return larcv::Vertex(x0 + dxdt * tick, y, z, v.t());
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

    // ---- particle-level truth (optional) ----
    const bool do_part3d = !_particle_cluster3d_producer.empty();
    const bool do_sem3d = !_particle_semantics3d_producer.empty() && !_output3d_producer.empty();
    const bool do_part2d = !_particle_pixel2d_producer.empty();
    const bool do_app_part = !_apparent_particle_producer.empty() && !_trackid2output_producer.empty();
    // tid2out value: index (track is part of that particle) or -(index + 1) (inherited)
    std::unordered_map<int, int> tid2out;
    std::vector<int> part_shape;
    size_t n_part = 0;
    if (do_part3d || do_part2d || do_app_part || do_sem3d) {
      auto const& ev_map = mgr.get_data<larcv::EventSparseTensor2D>(_trackid2output_producer);
      if (!ev_map.as_vector().empty())
        for (auto const& vox : ev_map.as_vector().front().as_vector())
          tid2out[(int)vox.id()] = (int)std::lround(vox.value());
      auto const& part_v = mgr.get_data<larcv::EventParticle>(_particle_producer).as_vector();
      n_part = part_v.size();
      for (auto const& part : part_v)
        part_shape.push_back((int)part.shape());
    }
    auto raw_of = [&](int tid) {
      auto it = tid2out.find(std::abs(tid));
      return it == tid2out.end() ? std::numeric_limits<int>::min() : it->second;
    };
    auto particle_of = [&](int tid) {
      int v = raw_of(tid);
      if (v == std::numeric_limits<int>::min()) return -1;
      int idx = v >= 0 ? v : -v - 1;
      return idx < (int)n_part ? idx : -1;
    };
    // semantic class of a deposit: the particle's shape if the track is part of it. Deposits only
    // inherited from an ancestor take the ancestor's class if it is electromagnetic (shower,
    // Michel, delta: part of its cascade), else LE (secondaries around tracks/hadrons, e.g.
    // de-excitation gammas and neutron-induced Compton electrons).
    auto semantic_of = [&](int tid) {
      int v = raw_of(tid);
      if (v == std::numeric_limits<int>::min()) return -1;
      int idx = v >= 0 ? v : -v - 1;
      if (idx >= (int)n_part) return -1;
      int shape = part_shape[idx];
      if (v >= 0) return shape;
      bool em = shape == (int)larcv::kShapeShower || shape == (int)larcv::kShapeMichel ||
                shape == (int)larcv::kShapeDelta;
      return em ? shape : (int)larcv::kShapeLEScatter;
    };
    // per drift volume: voxel -> (semantic class -> electrons)
    std::vector<std::unordered_map<larcv::VoxelID_t, std::unordered_map<int, float>>> sem3d(
      do_sem3d ? _num_vol : 0);
    std::vector<larcv::VoxelSetArray> part3d(do_part3d ? _num_vol : 0);
    for (auto& vsa : part3d)
      vsa.resize(n_part);
    std::vector<larcv::VoxelSet> left3d(do_part3d ? _num_vol : 0);
    // per (particle, drift volume): electrons and electron-weighted (apparent x - true x)
    std::vector<double> shift_w(do_app_part ? n_part * _num_vol : 0, 0.);
    std::vector<double> shift_d(do_app_part ? n_part * _num_vol : 0, 0.);
    // pixel -> (particle -> electrons), particle -1 = no particle
    std::vector<std::unordered_map<larcv::VoxelID_t, std::unordered_map<int, float>>> part2d(
      do_part2d ? _meta_v.size() : 0);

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
              if (do_part3d || do_app_part || do_sem3d) {
                int out = particle_of(_use_orig_trackid ? ide.origTrackID : ide.trackID);
                if (do_part3d) {
                  if (out >= 0)
                    part3d[_ch_vol[ch]].writeable_voxel_set(out).emplace(vid, ide.numElectrons, true);
                  else
                    left3d[_ch_vol[ch]].emplace(vid, ide.numElectrons, true);
                }
                if (do_sem3d) {
                  int sem = semantic_of(_use_orig_trackid ? ide.origTrackID : ide.trackID);
                  if (sem >= 0) sem3d[_ch_vol[ch]][vid][sem] += ide.numElectrons;
                }
                if (do_app_part && out >= 0) {
                  size_t k = (size_t)out * _num_vol + (size_t)_ch_vol[ch];
                  shift_w[k] += ide.numElectrons;
                  shift_d[k] += ide.numElectrons * (x_app - ide.x);
                }
              }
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
        if (do_part2d) {
          auto& part_m = part2d[plane][pid];
          for (auto const& ide : tdc_ides.second)
            part_m[particle_of(_use_orig_trackid ? ide.origTrackID : ide.trackID)] +=
              ide.numElectrons;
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

    // ---- particle-level truth outputs ----
    if (do_part3d) {
      for (size_t v = 0; v < _num_vol; ++v) {
        std::string name = _particle_cluster3d_producer + "_dv" + std::to_string(v);
        auto& ev_cl = mgr.get_data<larcv::EventClusterVoxel3D>(name);
        ev_cl.meta(meta3d);
        ev_cl.resize(n_part);
        for (size_t k = 0; k < n_part; ++k)
          ev_cl.writeable_voxel_set(k).emplace(part3d[v].voxel_set(k), false);
        mgr.get_data<larcv::EventSparseTensor3D>(name + "_leftover").set(left3d[v], meta3d);
      }
    }
    if (do_sem3d) {
      for (size_t v = 0; v < _num_vol; ++v) {
        larcv::VoxelSet vs_sem;
        for (auto const& vox : sem3d[v]) {
          int best = -1;
          float best_ne = -1.;
          for (auto const& c : vox.second)
            if (c.second > best_ne) {
              best_ne = c.second;
              best = c.first;
            }
          if (best >= 0) vs_sem.emplace(vox.first, (float)best, false);
        }
        mgr.get_data<larcv::EventSparseTensor3D>(_particle_semantics3d_producer + "_dv" +
                                                 std::to_string(v))
          .set(vs_sem, meta3d);
      }
    }
    if (do_part2d) {
      auto& ev_p2d = mgr.get_data<larcv::EventSparseTensor2D>(_particle_pixel2d_producer);
      for (size_t p = 0; p < _meta_v.size(); ++p) {
        larcv::VoxelSet vs_p;
        for (auto const& pix : part2d[p]) {
          int best = -1;
          float best_ne = -1.;
          for (auto const& t : pix.second)
            if (t.second > best_ne) {
              best_ne = t.second;
              best = t.first;
            }
          if (best >= 0) vs_p.emplace(pix.first, (float)best, false);
        }
        ev_p2d.emplace(std::move(vs_p), larcv::ImageMeta(_meta_v[p]));
      }
    }
    if (!_apparent_particle_producer.empty()) {
      std::vector<larcv::Particle> parts =
        mgr.get_data<larcv::EventParticle>(_particle_producer).as_vector();
      for (size_t k = 0; k < parts.size(); ++k) {
        auto& part = parts[k];
        int pk = (k < n_part) ? (int)k : -1;
        part.position(apparent_vertex(part.position(), pk, shift_w, shift_d));
        part.end_position(apparent_vertex(part.end_position(), pk, shift_w, shift_d));
        part.first_step(apparent_vertex(part.first_step(), pk, shift_w, shift_d));
        part.last_step(apparent_vertex(part.last_step(), pk, shift_w, shift_d));
      }
      mgr.get_data<larcv::EventParticle>(_apparent_particle_producer).emplace(std::move(parts));
    }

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
