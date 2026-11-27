# Compile the trajectory and waveform pipelines while the package is precompiled, so that the first calls of a session do
# not pay for it (half a minute for a trajectory and about a minute for a waveform otherwise): one inclined and one
# equatorial eccentric trajectory, one ISSO trajectory (its GSN data written out here, a = 0.9, x = 0.5, so that nothing
# is computed with GSN), and a waveform cut short (a few dozen frequencies).
if ccall(:jl_generating_output, Cint, ()) == 1
    itp_trajectory(0.9, 0.6, 0.5, 1e-5, 0.5, 1.0; n_back=1)
    itp_trajectory(0.9, 0.6, 1.0, 1e-5, 0.5, 0.0; n_back=1)
    let I = ISSOData(0.9, 0.5, 3.7328559470918377, 0.9109433009143527, 1.4078141765856855, 6.049208016167347, 25.447406418264244,
                     0.006976884806400145, 0.03436098069379929, 0.20744821466003488, -0.17754362320187733, -0.8743978406452417,
                     -5.2790190291972285, 0.8115961202928794, 11.850963901581455, 7585, 61.72664499282837)
        isso_trajectory(0.9, 0.5, 1e-5, 1.0; isso=I, L0=-8.0)
    end
    let T = itp_trajectory(0.9, 0.6, 0.5, 1e-5, 0.5, 1.0; n_back=1)
        itp_waveform(T; source_check_omegas=(0.3,), spec=SpectrumConfig(max_evals=40))
    end
    _FLUXES[] = nothing                          # the table is read again at run time
end
