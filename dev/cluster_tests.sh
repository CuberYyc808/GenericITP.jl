#!/bin/bash
# All tests and regressions on the Cluster, one job per independent piece, submitted at once (expansion, 1 core each).
#   dev/cluster_tests.sh <task dir with run1.sh>      prints the job ids
T=$1; cd $T
for s in publication_table live_flux a0_symmetry kerr_potentials trajectory_ecc trajectory_gen window_ecc window_gen waveform_amplitudes; do
    sbatch --parsable -J ITP_t_$s run1.sh test/full/sets/$s.jl
done
for c in ecc gen; do sbatch --parsable -J ITP_r_$c run1.sh test/full/regression_production.jl $c; done
for p in waveform isso; do sbatch --parsable -J ITP_w_$p --mem=32G run1.sh test/full/regression_waveform.jl $p; done
