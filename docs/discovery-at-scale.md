# Discovery at scale: geography and the whole archive

Two questions from 2026-09-11, answered by probing the ENA Portal API live rather than by
guess. Every claim below is reproducible with `curl`.

## Geography is on `read_run`

The first cut of `find` refused `--geo` on the belief that the `read_run` report carries no
coordinates. That was wrong. `read_run` carries geography, both filterable and returnable:

- `country` (filterable and returnable), values such as `USA:USA` or `United Kingdom: England`.
- `lat` and `lon`, numeric and returnable. The names matter: `lat`/`lon` are accepted while
  `latitude`, `longitude` and `lat_lon` are rejected as invalid fields.
- `location`, `location_start`, `location_end` as DMS strings, for example
  `37.182328 N 91.174914 W`.
- also `altitude`, `depth`, `collection_date`, `environment_biome`, `environmental_medium`,
  `environment_feature`, `environment_material`, `local_environmental_context`,
  `broad_scale_environmental_context`, `isolation_source`, `sampling_platform`.

Verified live:

```
country="USA"                             -> rows; country="USA:USA", location="37.182328 N 91.174914 W"
country="*United*"                        -> "United Kingdom: England"
country="Sweden" fields=lat,lon           -> 59.33258 N 18.0649 E ; lat=59.33258 lon=18.0649
environment_biome="*soil*"                -> soil
country="*Japan*" AND target_gene="16S*"  -> rows
```

What cannot be pushed: `lat` in a predicate ("Invalid column (lat) has been provided in
query"). So a place is sent to ENA as a `country` wildcard, while a radius search brings the
coordinates back and measures distance on this side with the haversine formula. The DMS
`location` parser is the fallback when the numeric columns are empty, which is common: the
Denmark rows carried `country` but blank `lat`/`lon`.

## The whole archive: no paging, so slice by date

The Portal API search endpoint cannot be paged:

- `offset` is rejected: `{"message":"Unsupported param offset"}` (also with `dataPortal=ena`).
- `start` and `page` are silently ignored.
- `limit` caps at 100,000 (500,000 returned 100,000).
- `limit=0` means no limit but truncates unpredictably: the same amplicon query returned
  3,357,090 rows on one run and 15,059,059 on another.
- `sortFields` is not supported, so ordering cannot be relied on either.

The archive is not small: `library_strategy="AMPLICON"` is on the order of ten million runs,
and a single year (2019) already exceeds the cap on its own.

The only complete path is predicate partitioning. `find --all` walks `first_public` in
slices, halves any slice that returns at the cap, and dedupes by run accession, so every
matching run is visited once. Slices compose: 2019-01 returned 55,182 rows, consistent with
the sum of its weekly slices over the range they cover (48,726 for 01-01 to 01-29).

Measured on thar, 2026-09-11 (real ENA):

| query | result |
| --- | --- |
| `find --geo Sweden --limit 2000` | 46 studies, 1,951 samples |
| `find --geo Sweden --geo-near 59.33,18.06 --radius-km 25 --limit 2000` | 4 studies, 70 samples |
| `find --all --geo Denmark` | 784 studies, 582,936 samples |
| `find --geo Denmark --limit 100000` (one capped window) | 603 studies, 94,500 samples |

The archive walk finds about six times the samples of one capped window on the same filter,
which is the point.

## Limits, stated

- A slice still at the cap after eight halvings (down to about a day) is taken as it is, so a
  single day with more than 100,000 matching runs would truncate. None was seen.
- Archive mode aggregates as it streams and does not materialise sample objects: the study
  and sample counts are exact, the per-sample list is empty by design.
- Radius search drops rows without coordinates, so it favours studies that report them.
- Matching stays a prefilter; a run is a candidate until its reads confirm it (the QC stage).
