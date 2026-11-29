# API Reference

## Trajectories

```@docs
itp_trajectory
anchor_window
read_window
isso_trajectory
isso_data
isso_data_cached
crossing
cycle_fluxes
trajectory_from_apocentre
plunge_geodesic
photon_ring_radius
```

## Working with a trajectory

```@docs
AbstractSourceTrajectory
SourceState
source_state
landmarks
apocentres
constants
lambda_at_radius
lambda_horizon
lambda_past
```

## Flux models

```@docs
SeparatrixFluxes
separatrix_fluxes
FluxSlice
LiveFlux
flux_grid
FluxTable
FluxTable2D
torus_norms
gsn_fluxes
build_flux_table
write_flux_table
```

## Waveforms

```@docs
itp_waveform
ITPWaveform
default_window
turn_on_window
turn_on_lambda
make_window
window_value
WindowConfig
SourceConfig
source_nodes
SegmentConfig
source_segments
ConvolutionConfig
mode_amplitude
SpectrumConfig
adaptive_spectrum
IFTConfig
mode_waveform
```

## Output

```@docs
save_result
provenance
```
