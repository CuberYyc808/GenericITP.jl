#!/bin/bash
# All tests and regressions on the Cluster, one job per independent piece, submitted at once (expansion, 1 core each).
#   test/full/cluster_tests.sh <task dir> [run script, default run1.sh] [more sbatch options, e.g. --dependency=afterok:ID]
# prints the job ids
T=$1; R=${2:-run1.sh}; shift; shift; cd $T
for s in publication_table live_flux a0_symmetry kerr_potentials trajectory_ecc trajectory_gen window_ecc window_gen waveform_amplitudes; do
    sbatch --parsable "$@" -J ITP_t_$s $R test/full/sets/$s.jl
done
for c in ecc gen; do
    sbatch --parsable "$@" -J ITP_r_$c $R test/full/regression_production.jl $c
    sbatch --parsable "$@" -J ITP_r_${c}_eig $R test/full/regression_production.jl $c eig
done
for p in waveform isso; do sbatch --parsable "$@" -J ITP_w_$p --mem=32G $R test/full/regression_waveform.jl $p; done
