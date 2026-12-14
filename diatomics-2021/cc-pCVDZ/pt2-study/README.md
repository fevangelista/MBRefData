# Zero-PT2 extrapolation of the all-electron diatomics

Run extrapolate.py from an isolated directory on spark-66ea using the campaign Python environment. It reads the local dz-forte2 data and mirrors result JSON files from spark-6ad0. It waits for completed B₂ and BF fits at 1.5625e-6 and 6.25e-6 Eh respectively, then refreshes results.json every 15 minutes while production continues.

For each of the 12 previously converged controls, withhold the final grid. Use the preceding two complete thresholds at each geometry and for each atomic fragment to extrapolate the total energy linearly to zero signed PT2. Use the original 19-point property fit. Compare the absolute errors of both the extrapolation and the last unextrapolated fit against the withheld values. All four tolerances must pass for every control. The held-out values measure numerical stability within the basis. Two-point extrapolation supplies no independent uncertainty estimate.

The species section uses the latest two complete grids for each available species. Estimates are diagnostic if validation fails and provisional if it passes. Direct calculations and convergence flags remain authoritative. Degenerate or nondecreasing PT2 magnitudes are flagged unless the final correction is negligible. The 33-species index includes pending entries.
