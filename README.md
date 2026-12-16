# ANOTA-AVES

A community-annotated dataset of automated bird sound detections from passive
acoustic monitoring in Colombia.

## Status

This repository is a starting point for a data paper. The tables below are
empty templates, not a released dataset. Recording sources, collection and
annotation methods, quality-control results, dataset access, and the paper
citation still need to be documented before release.

## Repository contents

- [`data/recordings.csv`](data/recordings.csv): one row per recording.
- [`data/annotations.csv`](data/annotations.csv): one row per annotation of
  an automated detection. Multiple annotators can review the same detection.

The CSV files contain headers only. They propose a minimal exchange format;
adapt and document the schema as the study's methods are finalized. Use UTF-8,
comma-separated fields, and a header row. Leave unavailable values empty rather
than inventing them.

### Recordings

| Column | Description |
| --- | --- |
| `recording_id` | Unique, stable identifier used to link annotations to a recording. |
| `file_name` | Recording file name or relative path within the published audio archive. |
| `duration_seconds` | Recording duration in seconds. |
| `sample_rate_hz` | Audio sample rate in hertz. |
| `recorded_at_utc` | Start time in ISO 8601 format with a `Z` suffix, when known. |
| `location_id` | Identifier linking to separately documented site metadata. |

### Annotations

| Column | Description |
| --- | --- |
| `annotation_id` | Unique, stable identifier for this annotation. |
| `recording_id` | Identifier matching a row in `recordings.csv`. |
| `detection_id` | Stable identifier of the automated detection being reviewed; shared by reviews of the same detection. |
| `start_seconds` | Start offset in seconds from the beginning of the recording, inclusive. |
| `end_seconds` | End offset in seconds from the beginning of the recording, exclusive. |
| `scientific_name` | Scientific name of the taxon proposed by the detection. |
| `annotator_id` | Pseudonymous identifier for the reviewer. |
| `validation` | Review outcome: `correct`, `incorrect`, or `uncertain`. |

Offsets must satisfy `0 <= start_seconds < end_seconds <= duration_seconds`.
Document the taxonomy, detector and version, annotation instructions, handling
of disagreements, and quality-control procedures alongside a data release.
Avoid publishing sensitive site locations or personal information without
appropriate permissions.

## Data access and citation

Audio, annotations, site metadata, and the paper are not yet available in this
repository. When they are released, add their persistent links, versions,
access conditions, and recommended citations here. Document any restrictions
or licenses for recordings and annotations separately; the repository's
[MIT license](LICENSE) does not establish rights to third-party material.
