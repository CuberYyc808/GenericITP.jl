"""
    GenericITP

Inspiral-transition-plunge (ITP) of a point particle into a Kerr black hole on a generic (eccentric, inclined) orbit,
and its gravitational waves through merger, ringdown and the late-time tail.

  Common/      Kerr potentials and separatrix, numerics, the trajectory-waveform interface, provenance, HDF5 output.
  Trajectory/  the ITP trajectory of the six parameters (a, e, x, mu, U_a, chi_a): a forced geodesic driven by the
               orbit-averaged fluxes (radiation profile), anchored at the last apocentre and integrated to both sides,
               joined at the light ring to the KerrGeodesics plunge geodesic; e = 0 from the ISSO.
  Waveform/    the waveform of any trajectory: SN-IBP source integral in Mino time with GSN (ISEM) radial functions and
               SWSH angular functions, adaptive frequency sampling, inverse transform.

The two parts meet only through `AbstractSourceTrajectory` (`source_state(T, lambda)` and a few landmarks).
"""
module GenericITP

using LinearAlgebra, Printf
import TOML, HDF5
using SpecialFunctions: erfc, erfinv, erfcinv
import Elliptic
import KerrGeodesics
import SpinWeightedSpheroidalHarmonics
import GeneralizedSasakiNakamura
import OrdinaryDiffEq

const KG = KerrGeodesics
const SWSH = SpinWeightedSpheroidalHarmonics
const GSN = GeneralizedSasakiNakamura
const DE = OrdinaryDiffEq

include("Common/Numerics.jl")
include("Common/Kerr.jl")
include("Common/Interface.jl")
include("Common/Provenance.jl")

include("Trajectory/Geodesic.jl")
include("Trajectory/FluxTable.jl")
include("Trajectory/TableBuilder.jl")
include("Trajectory/SeparatrixFluxes.jl")
include("Trajectory/FluxTable2D.jl")
include("Trajectory/LiveNorms.jl")
include("Trajectory/ForcedGeodesic.jl")
include("Trajectory/Anchor.jl")
include("Trajectory/ITPTrajectory.jl")
include("Trajectory/Crossing.jl")
include("Trajectory/Circular.jl")

include("Waveform/Window.jl")
include("Waveform/Nodes.jl")
include("Waveform/Segments.jl")
include("Waveform/SNKernel.jl")
include("Waveform/Spectrum.jl")
include("Waveform/IFT.jl")
include("Waveform/Waveform.jl")

include("Common/IO.jl")

include("Common/Precompile.jl")

# trajectory
export AbstractSourceTrajectory, SourceState, source_state, lambda_horizon, lambda_past, constants, landmarks, apocentres, lambda_at_radius
export SeparatrixFluxes, separatrix_fluxes, FluxSlice, flux_grid, FluxTable, FluxTable2D, LiveFlux, fluxes, norms, ITPModel, anchor_window, read_window, ITPTrajectory, itp_trajectory, trajectory_from_apocentre, crossing, cycle_fluxes
export gsn_fluxes, build_flux_table, write_flux_table, torus_norms
export ISSOData, isso_data, isso_data_cached, isso_trajectory, GeodesicTrajectory, plunge_geodesic, photon_ring_radius
# waveform
export WindowConfig, WindowSpec, make_window, default_window, turn_on_window, turn_on_lambda, window_value, SourceConfig, source_nodes, SegmentConfig, source_segments
export ConvolutionConfig, mode_amplitude, SpectrumConfig, SpectrumResult, adaptive_spectrum, IFTConfig, ModeWaveform, mode_waveform
export ITPWaveform, itp_waveform, save_result, provenance

end
