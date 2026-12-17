# Zero-PT2 extrapolation of the all-electron diatomics

Run extrapolate.py from an isolated directory on spark-66ea using the campaign Python environment. It reads the local dz-forte2 data and mirrors result JSON files from spark-6ad0. It includes B₂ in validation and refreshes results.json every 15 minutes while production continues.

For each of the 13 previously converged controls, withhold the final grid. Use the preceding two complete thresholds at each geometry and for each atomic fragment to extrapolate the total energy linearly to zero signed PT2. Use the original 19-point property fit. Compare the absolute errors of both the extrapolation and the last unextrapolated fit against the withheld values. All four tolerances must pass for every control. The held-out values measure numerical stability within the basis. Two-point extrapolation supplies no independent uncertainty estimate.

The species section uses the latest two complete grids for each available species. Estimates are diagnostic if validation fails and provisional if it passes. Direct calculations and convergence flags remain authoritative. Degenerate or nondecreasing PT2 magnitudes are flagged unless the final correction is negligible. The 33-species index includes pending entries.

## December 17 validation

All 13 extrapolations passed against the withheld final fits. The preceding direct fits also passed by construction because convergence requires two consecutive stable changes. The mean absolute D₀ difference fell from 0.00002536 to 0.00001286 kcal/mol. The mean harmonic frequency difference rose from 0.000551 to 0.000576 cm⁻¹.

The additional two_grids_earlier comparison excludes both finest grids from the inputs and uses the same final reference. Nine systems had at least four grids. All nine direct fits passed, while six extrapolated fits passed. Li₂, HF⁺ and B₂ exceeded the anharmonicity tolerance. These comparisons do not establish a safe general early-stopping rule. Raw and extrapolated errors, actual input thresholds and the withheld properties are in [results.json](results.json).
