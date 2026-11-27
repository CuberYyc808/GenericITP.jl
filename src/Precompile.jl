# Compile the trajectory pipeline while the package is precompiled, so that the first itp_trajectory of a session does not
# pay for it (about half a minute otherwise). One inclined and one equatorial trajectory.
if ccall(:jl_generating_output, Cint, ()) == 1
    itp_trajectory(0.9, 0.6, 0.5, 1e-5, 0.5, 1.0; n_back=1)
    itp_trajectory(0.9, 0.6, 1.0, 1e-5, 0.5, 0.0; n_back=1)
    _FLUXES[] = nothing                          # the table is read again at run time
end
