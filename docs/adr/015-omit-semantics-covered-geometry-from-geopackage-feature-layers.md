# Omit Semantics-Covered Geometry from GeoPackage Feature Layers

## Status

Accepted

## Related

- [Issue #154: Reduce the gpkg size](https://github.com/3DGI/tyler/issues/154)
- [ADR 012](012-define-cityjson-to-geopackage-schema-mapping.md) (superseded, original GeoPackage mapping)
- [ADR 013](013-define-shared-cityjson-tabular-projection-schema.md)
- [ADR 014](014-use-schema-driven-attribute-projection-and-serialization.md)

## Context

With `--gpkg-include-semantics`, the GeoPackage stored every geometry twice:
once as the `geom` blob of the CityObject feature row
(`<cityobject_type>_<geometry_family>[_lod<lod>]`), and once as semantic
surface records in the `semantics` layer. Issue #154 measured this on a public
four-tile 3DBAG sample: 68.1 MB raw / 9.0 MB gzipped with semantics, of which
the semantic geometry blobs are 25.0 MB and the BuildingPart CityObject
geometry blobs are 21.4 MB. Removing the CityObject geometry where the
`semantics` layer already contains the full geometry saved 38.9% raw and 30.5%
under gzip while retaining all BuildingPart rows. The same issue measured
splitting the `semantics` layer by CityObject type, geometry family, and LoD
(with all-NULL attribute columns pruned per layer): 0.16% smaller raw but 12.9%
larger under gzip, so splitting semantics does not pay off. Tiles are
distributed as `.gpkg.gz`, so gzip size is the size that matters.

## Decision

### Omit `geom` per geometry row, only when semantics are exported

When `--gpkg-include-semantics` is enabled, a feature row whose source geometry
is **fully semantically covered** is written with `geom = NULL`. "Fully
covered" means the resolved geometry has a semantics map and every one of its
primitives (points, linestrings, or surfaces, depending on the geometry type)
has a non-null semantic assignment. The `semantics` layer stores only assigned
primitives, so a partially covered geometry keeps its full `geom` — otherwise
the unassigned primitives would be lost. The same rule applies per geometry
handle, which is exactly one feature row.

When `--gpkg-include-semantics` is disabled, `geom` stays `NOT NULL` and is
always populated, because there is no `semantics` layer to recover geometry
from.

The decision granularity is the geometry handle (the row), not the CityObject
and not the layer:

- A CityObject with several geometries (e.g. a 3DBAG `BuildingPart` with
  `Solid` geometries at LoD 1.2, 1.3, 2.2) gets one row per geometry, each in
  its own `_lod<lod>` layer under `--gpkg-split-lod`; each row independently
  omits or keeps `geom`.
- A layer where most geometries are covered and a few are not keeps both kinds
  of rows: rows with `geom` and rows with `NULL`.

### Keep the layer and the `geom` column

The layer remains a registered `features` table with its `geom` column even
when every row in it has `NULL` geometry. The column is only made nullable when
semantics are exported. Converting such a layer to an attributes-only table
saves nothing measurable — a `NULL` geom costs about one byte per row, and the
size reduction comes from omitting the geometry blobs — while it would make the
layer kind data-dependent and complicate consumers.

The `gpkg_contents` extent of a feature layer covers only its non-`NULL`
geometries, which is correct per the GeoPackage Encoding Standard. The
`semantics` layer carries its own extent over the semantic primitives.

### Feature layers gain `geometry_id`

Every CityObject feature row gains a `geometry_id INTEGER NOT NULL` column with
the source geometry handle id. This makes the join to
`semantics.geometry_id` exact, which matters when `--gpkg-split-lod` is off and
one CityObject contributes several `NULL`-geometry rows to the same layer.

### Semantics layer gains the source primitive indices

The `semantics` table persists the source position of each semantic primitive as
nullable `INTEGER` columns: `solid_ix`, `shell_ix`, and `surface_ix` (plus the
always-present `primitive_ix`, which is the flattened index across all
primitives of the geometry). Together with `geometry_id`, this lets consumers
reassemble the original boundary of a fully covered geometry from its semantic
rows without parsing the original CityJSON nesting. See
[Reconstructing geometries from the `semantics` layer](#reconstructing-geometries-from-the-semantics-layer).

### One `semantics` table; feature layers stay split by geometry type and LoD

The `semantics` layer is never split by CityObject type, geometry family, or
LoD; `--gpkg-split-lod` applies only to the CityObject feature layers, and
`geometry_type`/`geometry_lod` remain filterable columns in `semantics`.

Why the `semantics` layer stays single:

1. **Measured size**: issue #154's benchmark shows splitting semantics by
   (CityObject type, geometry family, LoD) with all-NULL attribute columns
   pruned is 0.16% smaller raw but 12.9% larger under gzip — and tiles ship as
   `.gpkg.gz`, so gzip size is what matters. The duplication removal above is
   the change that actually reduces size.
2. **SQL convenience**: cross-LoD queries such as "all roof surfaces of a
   building" are one `WHERE geometry_lod = '2.2' AND semantic_type =
   'RoofSurface'` query with a single `geometry_id` join to the feature layers,
   instead of a `UNION` over per-LoD layers.
3. **GIS practice**: a single mixed-geometry `GEOMETRY` layer is standard
   GeoPackage practice for annotation tables and opens fine in QGIS, where
   `geometry_lod`/`semantic_type` work as layer filters. This mirrors the
   3DCityDB relational schema, which also keeps one semantic-surface relation.

Why the CityObject feature layers *are* split by geometry family and (with
`--gpkg-split-lod`) by LoD, unlike `semantics`:

- Feature layers hold the heavy geometry blobs, so partitioning matters for
  size and for loading only the LoD a user needs; each layer also gets a
  concrete homogeneous geometry type and its own extent, which desktop GIS
  prefers over generic `GEOMETRY` layers (see ADR 012).
- The `semantics` layer is an annotation/join table of small surface records —
  after this change it also carries the full geometry of covered CityObjects,
  but still as per-surface rows, so per-layer homogeneity buys nothing there
  (measured above) while a single table keeps queries and joins simple.

## Reconstructing geometries from the `semantics` layer

For a fully covered geometry (feature row `geom IS NULL`), all primitives are
present as `semantics` rows joined by `geometry_id`. Each row's `geom` is the
full primitive geometry as ISO WKB with exact f64 coordinates — `PointZ` for
points, `LineStringZ` for linestrings, `PolygonZ` with all rings for surfaces —
so the primitive geometry itself always round-trips exactly. What the index
columns add is the *nesting structure*. Reconstruction per source geometry type:

| CityJSON geometry type | Semantics rows | Persisted indices | Reconstruction |
|---|---|---|---|
| `MultiPoint` | one row per point, `geom` = PointZ | `primitive_ix` (equals `point_ix`) | order by `primitive_ix` — lossless |
| `MultiLineString` | one row per linestring, `geom` = LineStringZ with all vertices | `primitive_ix` (equals `linestring_ix`) | order by `primitive_ix` — lossless |
| `MultiSurface`, `CompositeSurface` | one row per surface, `geom` = PolygonZ with all rings | `surface_ix` (equals `primitive_ix`) | order by `surface_ix` — lossless |
| `Solid` | one row per surface, `geom` = PolygonZ | `shell_ix`, `surface_ix` | group by `shell_ix`, order within shell by `surface_ix` — lossless |
| `MultiSolid`, `CompositeSolid` | one row per surface, `geom` = PolygonZ | `solid_ix`, `shell_ix`, `surface_ix` | group by `solid_ix`, then `shell_ix`, order within shell by `surface_ix` — lossless |
| `GeometryInstance` | resolved to the template's effective geometry before export | follows the resolved type's row | lossless for the effective geometry; the instance/template structure is dropped by the GeoPackage mapping by design (ADR 012) |

`point_ix` and `linestring_ix` are intentionally not persisted: for `MultiPoint`
and `MultiLineString` they are always identical to `primitive_ix`, which is
persisted. Empty shells or solids produce no rows and are therefore not
reconstructable, but they carry no geometry either.

This reconstruction only applies to fully covered geometries when
`--gpkg-include-semantics` is enabled — the only rows with `geom = NULL`.
Partially covered or semantics-free geometries keep their full `geom` in the
feature layer and are reconstructed from the feature layer directly, losslessly
for every geometry type.

## Consequences

Good:

- On the issue #154 public benchmark, semantics-enabled output drops by about
  39% raw / 30% gzip, matching the "BuildingPart rows retained, geometry
  omitted" variant, because the geometry blobs are stored once.
- Feature layers remain complete as attribute tables: every CityObject geometry
  still has a row with identity, `geometry_id`, type, and `lod`.
- SQL and GIS consumers get an exact, unambiguous join between feature rows and
  semantic primitive records through `geometry_id`, and can reassemble covered
  geometries losslessly from `semantics` using the persisted primitive indices.

Trade-offs:

- The GeoPackage is no longer a standalone geometry source for covered
  CityObjects: reconstructing their geometry requires assembling the
  `semantics` rows by `geometry_id` and the primitive indices.
  CityObjects without full semantics are unaffected.
- For `GeometryInstance` sources, semantics are read from the resolved
  template geometry, matching how the `semantics` layer is built.
- Schema changes for existing consumers: feature layers have a new
  `geometry_id` column and a nullable `geom` column when semantics are
  exported; the `semantics` table has new `solid_ix`/`shell_ix`/`surface_ix`
  columns.

## Validation Plan

- `cityjson-convert` tests cover: full coverage omits `geom` and persists
  `solid_ix`/`shell_ix`/`surface_ix` with a matching `geometry_id`; `MultiSolid`
  rows carry distinct `solid_ix` values; partial coverage keeps `geom`; no
  semantics export keeps `geom NOT NULL`; a multi-LoD CityObject gets one
  `NULL`-geometry row per LoD layer with distinct `geometry_id` values joining
  to `semantics`.
- `just ci` passes (fmt, clippy pedantic, check, build, workspace tests).
