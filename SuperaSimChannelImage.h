/**
 * \file SuperaSimChannelImage.h
 *
 * \brief Stores sim::SimChannel truth in the same (channel, tick) layout as SuperaChannelImage.
 *
 * Outputs:
 *  - OutputProducer (EventSparseTensor2D): electrons reaching each channel per tick, one
 *    tensor per plane index. The layout is identical to SuperaChannelImage when NumTicks and
 *    TimeCompression match, so wire and truth images can be compared pixel by pixel.
 *  - OutputProducer + "_trackid" (optional, StoreTrackID): track ID that contributes the
 *    most electrons to each pixel.
 *  - Output3DProducer + "_dv<N>" (optional, EventSparseTensor3D, one per drift volume N):
 *    electrons arriving on TruthPlane, voxelized with the 3D meta from Meta3DFromCluster3D
 *    or Meta3DFromTensor3D, at the APPARENT position: y, z from the IDE, and x converted
 *    from the IDE's tick (so it includes the particle time offset, as seen by the wire
 *    images). A 3D->2D projector applied to this tensor reproduces the (channel, tick)
 *    truth. Drift volumes are kept separate because apparent x of late/early particles
 *    can cross the cathode into the other volume's x range. Also writes "_dv<N>_energy".
 *    Drift volume N is numbered by first appearance in channel order. Using a single
 *    plane avoids counting each deposit once per plane.
 *  - Output3DTrueProducer (optional): the same, but at the IDE's true (x, y, z).
 *
 * Particle-level truth (optional, all off unless configured). Needs TrackID2OutputProducer: the
 * Geant4 track ID -> output particle index map written by SuperaMCParticleCluster
 * (TrackID2OutputLabel), and ParticleProducer: that module's particle list (e.g. "pcluster").
 *  - ParticleCluster3DProducer + "_dv<N>" (cluster3d): the apparent 3D truth split by particle,
 *    one voxel set per particle of ParticleProducer (same indexing as SPINE's cluster3d_pcluster),
 *    plus "_dv<N>_leftover" (sparse3d) for charge whose track maps to no particle.
 *  - ParticlePixel2DProducer (sparse2d): per (channel, tick) pixel, the index of the particle that
 *    contributed most electrons.
 *  - ParticleSemantics3DProducer + "_dv<N>" (sparse3d): per apparent truth voxel, the semantic class
 *    (larcv ShapeType) carrying most electrons: the particle's shape for deposits of tracks that are
 *    part of the particle; for deposits only inherited from an ancestor, the ancestor's shape if it
 *    is electromagnetic (shower/Michel/delta), else kShapeLEScatter (secondaries around tracks and
 *    hadrons, e.g. Compton electrons from de-excitation gammas).
 *  - ApparentParticleProducer (particle): copy of ParticleProducer with position, end_position,
 *    first_step and last_step moved to apparent coordinates: space-charge shift (if
 *    ApplySCEToParticles), then x from the arrival tick = tick of the point at trigger time +
 *    the particle time offset (t / tick period) + TickOffset.
 */
#ifndef __SUPERASIMCHANNELIMAGE_H__
#define __SUPERASIMCHANNELIMAGE_H__

#include "FMWKInterface.h"
#include "SuperaBase.h"
#include "larcv/core/DataFormat/ImageMeta.h"
#include "larcv/core/DataFormat/Vertex.h"

#include <map>
#include <tuple>

namespace larcv {

  class SuperaSimChannelImage : public SuperaBase {

  public:
    SuperaSimChannelImage(const std::string name = "SuperaSimChannelImage");
    ~SuperaSimChannelImage() {}

    void configure(const PSet&);
    void initialize();
    bool process(IOManager& mgr);
    void finalize();

  private:
    void build_layout();
    /// True point -> apparent point. If the particle has SimChannel charge in the point's drift
    /// volume, x is shifted by that charge's mean (apparent x - true x); otherwise a clock-based
    /// estimate is used. sw/sd: per (particle, volume) electron sums / electron-weighted shifts.
    larcv::Vertex apparent_vertex(const larcv::Vertex& v, int part, const std::vector<double>& sw,
                                  const std::vector<double>& sd) const;

    std::string _output_producer;
    std::string _output3d_producer;
    std::string _output3d_true_producer;
    std::string _trackid2output_producer;   ///< sparse2d map from SuperaMCParticleCluster
    std::string _particle_producer;         ///< particle list (e.g. "pcluster")
    std::string _particle_cluster3d_producer;
    std::string _particle_pixel2d_producer;
    std::string _particle_semantics3d_producer;
    std::string _apparent_particle_producer;
    bool _apply_sce_particles;
    std::string _ref_meta3d_cluster3d;
    std::string _ref_meta3d_tensor3d;
    size_t _time_compression;
    size_t _num_ticks_cfg;
    int _tick_offset;
    int _truth_plane;
    bool _store_trackid;
    bool _use_orig_trackid;

    bool _layout_ready;
    size_t _num_ticks;
    size_t _num_channels;
    std::vector<int> _ch_plane;
    std::vector<double> _ch_x0;   ///< per channel: x at tick 0 (drift volume of its first wire)
    std::vector<double> _ch_dxdt; ///< per channel: dx per tick
    std::vector<int> _ch_vol;     ///< per channel: drift volume index (-1: none)
    std::map<std::tuple<unsigned int, long, int>, int> _vol_index; ///< drift volume key -> index
    size_t _num_vol;
    std::vector<larcv::ImageMeta> _meta_v;
    size_t _n_out_of_window;
  };

  class SuperaSimChannelImageProcessFactory : public ProcessFactoryBase {
  public:
    SuperaSimChannelImageProcessFactory()
    {
      ProcessFactory::get().add_factory("SuperaSimChannelImage", this);
    }
    ~SuperaSimChannelImageProcessFactory() {}
    ProcessBase* create(const std::string instance_name)
    {
      return new SuperaSimChannelImage(instance_name);
    }
  };

}
#endif
