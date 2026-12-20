# Emory cluster validation for neutral BO

On December 20, 2026, Slurm job 1889918 built Forte2 2026.12.3 on node22. The isolated build combines main `e4db25d616202af302068f0ae8babbd3ba726211` and [PR #341](https://github.com/evangelistalab/forte2/pull/341) at `bee35dbfa37a4386a86b66cee09e3aad54e725f4`. The local merge retained both additions to tests/sci/test_rel_sci.py. Four focused tests passed. The job wrapper reports its own older environment. The calculation verified the isolated native library and `pt2_every_cycle=False`.

Run from a fresh copy of the [campaign](../../) at MBRefData `8703c738958cb75c0aa8ec81e4eb1079ca3ff200` with [this import change](compatibility.patch). Use 20 OpenMP threads, dynamic threading off, one BLAS thread, 16 selection batches per thread, selection tolerance 1e-15 Eh and 64 final zero-screening PT2 batches per thread. Generate all references with Forte2.

Job 1889919 ran `campaign.point("CH", 1.120, 0.0001)`. The [control](results.json) matches the Spark determinant count and agrees with −38.4183236458375 Eh within 1e-13 Eh. Raw logs and inputs remain in `projects/hb341/000006-validate-ch` under the cluster computations directory.

Job 1889920 started `python -u retry_campaign.py BO` on node22 in week-long-cpu with one task, 20 CPUs and 98 GiB. Its inputs and outputs are in `projects/hb341/000007-bo-neutral`. The CH control is separate from production property fits.
