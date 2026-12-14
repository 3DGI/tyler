# Tyler package reference scans (#165)

Compared crates.io 0.12.1 with the local cityjson-rs 0.12.2 candidate on
one CityJSONSeq index of 196,609 single-triangle features alternating Road
and Building. Each pass fetched three 65,536-record pages, one final record
and an empty page. Building selection retained 98,304 features. Both other
modes retained all 196,609. For each mode the serialized World was byte
identical across versions, including bounds, features and cell assignments.

Temporary instrumentation timed World::from_cjindex and index_with_grid
separately after input preparation, with timers around each package page
call. The CLI selects the highest LoD by default. To exercise the unfiltered
bounding-box path the benchmark also passed PackageFilter::default().

| Mode | Phase | 0.12.1 full pages (ms) | 0.12.2 full pages (ms) | Phase seconds 0.12.1 → 0.12.2 |
|---|---|---|---|---|
| Unfiltered | Extent | 111, 114, 118 | 125, 121, 124 | 0.380 → 0.383 |
| Unfiltered | Grid | 116, 133, 154 | 128, 122, 122 | 8.507 → 7.038 |
| Highest LoD | Extent | 113, 115, 122 | 126, 142, 116 | 7.234 → 7.337 |
| Highest LoD | Grid | 111, 114, 119 | 113, 112, 113 | 7.717 → 7.776 |
| Building | Extent | 116, 121, 124 | 114, 124, 135 | 6.885 → 8.214 |
| Building | Grid | 112, 115, 118 | 117, 118, 120 | 7.728 → 7.349 |

Empty page times fell from 6–10 ms to under 0.22 ms. These single debug
runs used one Rayon worker for deterministic integration and shared the
machine with other workloads. Full-page and phase timings varied too much
to establish a production speedup.
