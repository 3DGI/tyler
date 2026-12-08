# Omit Semantics-Covered Geometry from GeoPackage Feature Layers

## Status

Accepted

## Related

- [Issue #154: Reduce the gpkg size](https://github.com/3DGI/tyler/issues/154)
- [ADR 012](012-define-cityjson-to-geopackage-schema-mapping.md) (superseded, original GeoPackage mapping)
- [ADR 013](013-define-shared-cityjson-tabular-projection-schema.md)
- [ADR 014](014-use-schema-driven-attribute-projection-and-serialization.md)

## Context

With `--gpkg-include-semantics`, the GeoPackage stores every geometry twice:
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

### Semantics layer gains `shell_ix` and `surface_ix`

The `semantics` table persists the source `shell_ix` and `surface_ix` of each
semantic surface as nullable `INTEGER` columns (they are `NULL` for non-solid
geometry). Together with `geometry_id` and `primitive_ix`, this lets consumers
reassemble a `Solid` boundary from its semantic surface rows without parsing
the original CityJSON nesting.

### The `semantics` layer stays a single table

`--gpkg-split-lod` applies only to the CityObject feature layers. The
`semantics` layer is never split by CityObject type, geometry family, or LoD;
`geometry_type` and `geometry_lod` remain filterable columns.

Rationale:

- The issue #154 benchmark shows splitting semantics by
  (CityObject type, geometry family, LoD) does not reduce raw size (0.16%) and
  increases gzip size (12.9%), and tiles ship gzipped.
- A single table is more convenient for SQL analysis: cross-LoD queries such as
  "all roof surfaces of a building" are one `WHERE geometry_lod = '2.2' AND
  semantic_type = 'RoofSurface'` query instead of a `UNION` over per-LoD
  layers, and the join to feature layers is a single `geometry_id` join.
- A single mixed-geometry `GEOMETRY` layer is standard GeoPackage practice for
  annotation tables and opens fine in QGIS; users can filter by `geometry_lod`
  or `semantic_type` in the layer properties. This mirrors the 3DCityDB
  relational schema, which also keeps one semantic-surface relation.

## Consequences

Good:

- On the issue #154 public benchmark, semantics-enabled output drops by about
  39% raw / 30% gzip, matching the "BuildingPart rows retained, geometry
  omitted" variant, because the geometry blobs are stored once.
- Feature layers remain complete as attribute tables: every CityObject geometry
  still has a row with identity, `geometry_id`, type, and `lod`.
- SQL and GIS consumers get an exact, unambiguous join between feature rows and
  semantic surface records through `geometry_id`.

Trade-offs:

- The GeoPackage is no longer a standalone geometry source for covered
  CityObjects: reconstructing their geometry requires assembling the
  `semantics` rows by `geometry_id` (and `shell_ix`/`surface_ix` for solids).
  CityObjects without full semantics are unaffected.
- `point_ix`, `linestring_ix`, and `solid_ix` are still not persisted in the
  `semantics` layer; `MultiPoint`, `MultiLineString`, and `MultiSolid`
  reconstruction from semantics relies on `primitive_ix` alone.
- For `GeometryInstance` sources, semantics are read from the resolved
  template geometry, matching how the `semantics` layer is built.
- Schema changes for existing consumers: feature layers have a new
  `geometry_id` column and a nullable `geom` column when semantics are
  exported; the `semantics` table has new `shell_ix`/`surface_ix` columns.

## Validation Plan

- `cityjson-convert` tests cover: full coverage omits `geom` and persists
  `shell_ix`/`surface_ix` with a matching `geometry_id`; partial coverage keeps
  `geom`; no semantics export keeps `geom NOT NULL`; a multi-LoD CityObject gets
  one `NULL`-geometry row per LoD layer with distinct `geometry_id` values
  joining to `semantics`.
- `just ci` passes (fmt, clippy pedantic, check, build, workspace tests).
