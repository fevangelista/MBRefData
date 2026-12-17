# Can the direct–extrapolated difference guide early stopping?

December 17, 2026. Run `python3 evaluate.py` to reproduce [the results](results.json) from [the property histories](inputs.json). These histories combine the 13 converged Forte2 all-electron grids with pairwise zero-PT2 estimates from the parent study's extrapolate function, including the earliest HF pair. Each pair uses only its current and preceding complete thresholds, with separate intercepts for each geometry and fragment. Each prediction retains the direct HBCI properties. The reference is the final direct fit within this basis.

For each property, compare the absolute direct–extrapolated gap, the absolute change since the preceding direct fit, and the absolute direct error against the reference. Scores take the maximum across properties after division by 0.001 pm for equilibrium distance, 0.1 cm⁻¹ for both frequencies and 0.01 kcal/mol for D₀. The stopping decision uses only the first two quantities as specified by each rule. A false stop means any direct error exceeds tolerance.

## Results

At one grid early the gap test accepted 13/13. At two grids early it accepted 7/9, deferring Li₂ and OH. All 22 direct fits satisfied all tolerances at those checkpoints. Only nine controls have four or more grids. The current two-consecutive-change protocol selects controls whose penultimate grid already passes against the last grid by construction.

A sequential replay begins at the second grid and stops at the first qualifying pair. The full-tolerance gap missed HF's early anharmonicity error (gap 0.06581, error 0.18330 cm⁻¹). This is the only observed out-of-tolerance direct fit across the 23 trials. A gap of at most half tolerance on every property saved 17 grids with zero observed misses. One stable direct change saved 13 grids with zero observed misses, as did requiring both a stable change and the full-tolerance gap. Grid counts omit partial grids and do not measure CPU savings.

The half-tolerance margin was explored after observing HF. It needs prospective validation on new molecules. The gap is a diagnostic, not a calibrated error bound. The comparison measures agreement with the final HBCI fits and does not establish FCI accuracy.
