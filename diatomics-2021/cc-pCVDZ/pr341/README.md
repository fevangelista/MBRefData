# Forte2 PR 341 timing check

Apply [the Python driver patch](https://github.com/evangelistalab/forte2/pull/341) at bee35dbf to a654c171. Both local commits have the same source tree. See [results](results.json) for full identifiers and measured wall times. The original native extension is reused.

Run the [campaign driver](../compute.py) with CH 1.120 0.0001 using the [saved reference](../CH/R-1.120/reference.json), three OpenMP threads, one OpenBLAS thread, 16 batches per thread for both stages and selection energy tolerance 1e-15 Eh. Each machine ran one original then one patched calculation alongside the production queue. Timings include the separate deterministic zero-screening correction. Both selected 83,645 determinants. Concurrent load limits the precision of these timing comparisons.

Production uses the patched default pt2_every_cycle=False, 20 OpenMP threads, 16 selection batches and 64 final PT2 batches per thread. The point-level forte2_revision identifies the driver used.
