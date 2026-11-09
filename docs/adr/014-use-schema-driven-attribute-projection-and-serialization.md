# Use Schema-Driven Attribute Projection and Serialization

## Status

Proposed; revised to reflect the
[agreed cross-repository review](../schema-driven-attribute-serialization-review.md).

## Supersedes

- [ADR 011](011-define-tyler-v1-public-surface-and-internal-format-pipeline.md)
- [ADR 012](012-define-cityjson-to-geopackage-schema-mapping.md)
- [ADR 013](013-define-shared-cityjson-tabular-projection-schema.md)

## Context

Tyler and `cjconvert` export CityJSON, CityJSONSeq, GeoPackage and GLB, including
GLB content inside Tyler's 3D Tiles. Their writers currently infer attribute
storage. The old `--object-attributes name:type` option also selects and
converts values before serialization.

3dbag-specs now separates an attribute's meaning from its exported form. A
semantic catalogue defines value types, nullability, precision and descriptive
information. Separate CityJSON, GeoPackage and Tiles projections select
attributes and specify storage. This split is easier to review and should be
preserved. It replaces this ADR's earlier proposal for one combined schema.

The [review](../schema-driven-attribute-serialization-review.md) also found that
the existing JSON writer can serialize prepared values without a new
formatting API. Common attribute rules can live in `cityjson-convert` for now;
a separate cityjson-rs crate and Arrow integration are unnecessary for this
feature.

## Decision

### Scope

Add optional specification-based selection, conversion and serialization to
CityJSON, CityJSONSeq, GeoPackage and GLB. Cover CityObject and semantic-surface
attributes. Surface attributes are ordinary attributes for this work, even
though CityJSON stores them under geometry semantics.

TSV exports all input attributes without consulting 3dbag-specs. It needs no
projection or specification-based filtering, rounding or validation. Keep its
existing tables, options and text encoding. OBJ remains geometry only.

Addresses, dataset metadata and other fields outside ordinary attributes are
outside the specification scope. Preserve their existing export behavior.
Writers continue to control fixed IDs, geometry and relationships.

### One manifest, separate definitions

Add a small, versioned manifest referring to one semantic catalogue and the
available format projections. Resolve relative URI references against the
manifest's file path or retrieval URL. Publish the directory as a pinned
release bundle, with a contract version separate from the 3DBAG release.

`--attribute-specification <PATH>` selects the manifest. Library callers may
provide already loaded, validated documents. Fetching and caching stay outside
the shared value rules. Copying only the manifest requires preserving its
original base URL to resolve remote references.

Projection attribute keys refer to that catalogue; per-attribute URLs are not
needed. JSON Schema `$ref` does not automatically link or load these data files.

### Actual names and separate value/storage types

Use the actual input name in semantic definitions and projection references.
Do not silently rename attributes. For example, use `b3_h_dak_50p` throughout,
rather than `b3_h_50p` with an output alias. Normal layout prefixes such as
GeoPackage's `attributes__` remain part of column naming.

Keep semantic `int`, `float`, `bool`, `string`, `date`, `datetime` and `array`
types. Keep storage types in projections. `INTEGER` alone does not say whether
a value is a count or a boolean; `TEXT` alone does not identify a date or array.
Numeric widths belong to the output definition, not the semantic catalogue.

3dbag-specs remains responsible for its product requirements, including Dutch
and English documentation and its allowed product types and LoDs. Tyler's
common processing must also work with other datasets without requiring those
translations or imposing 3DBAG's enumerated choices.

Validate references and compatibility across files, not just individual JSON
documents. Check contract versions, names, unique output names, unique Tiles
selectors, storage compatibility, temporal format syntax, categorical keys
and conflicts with fixed structural fields before modifying output paths.

### Shared code in cityjson-convert

Put specification parsing/checks, field selection, conversion, rounding,
inference and structured diagnostics in a module of `cityjson-convert`.
Tyler and `cjconvert` already depend on it. Reuse existing inference where it
preserves values; do not introduce a generic attribute framework.

Writers retain their format-specific work. Prepare JSON attributes on an owned
or mutable model, then use the existing cityjson-rs writer. GeoPackage keeps
table and column handling; GLB keeps buffer and missing-value encoding.

Do not add `cityjson-attributes` or move these rules into `cityjson-types`.
Keep Arrow separate. Reconsider generalization or extraction when working on
Arrow and its actual needs are known.

### Output structure and selection

Tyler owns selection, hierarchy and LoD transformations, parent inheritance,
the scan before export and tiling. `cityjson-convert` writes prepared models.
Writers derive tables and other output locations from the transformed input
and existing layout rules. Specifications do not create, rename, split or
merge layers, and do not manufacture the historic 3DBAG GeoPackage topology.

| Output | Specification used | Where rules apply |
|---|---|---|
| CityJSON and CityJSONSeq | `cityjson` | CityObject or semantic-surface type |
| GeoPackage | `gpkg` | Generated table matched by its projection entry |
| GLB and Tiles content | Selected entry in `ogc3dtiles` | Entry's attribute list and metadata class |
| TSV | None | Export input attributes using existing writer options |
| OBJ | None | Geometry only |

With a specification, include attributes declared at the produced location.
Omit and warn about undeclared input attributes or attributes declared only
elsewhere. Warn about expected attributes missing from a produced location,
without inventing a field. Do not warn about locations the input never creates
or create semantic output solely because rules mention it. Nested object
properties are not individually selectable in this version.

Remove `--object-attributes name:type` and its replaced APIs. Keep
`--include-parent-attributes` as a transformation before attribute processing.
Without a specification, retain existing writer behavior. Do not add legacy
schema or API wrappers.

### Explicit Tiles and GLB choice

Keep separate Tiles entries because their attribute lists may differ. Both
CLIs select one explicitly:

```text
--attribute-specification <PATH> --attribute-tileset lod22
```

Require the selector when applying the Tiles projection, including standalone
GLB. Match exactly one entry's existing `selector.lod`; unknown or duplicate
matches are configuration errors. Do not infer it from geometry LoDs, order,
filenames or class names. This choice changes attribute rules, not geometry.
Standalone GLB uses the same definition without creating a tileset.

The selected entry supplies the metadata class. It replaces CLI defaults such
as Tyler's `citymodel` and `cjconvert`'s `cityobject`. A conflicting explicit
`--3dtiles-metadata-class` is an error. Without a specification, that option
continues to work. Current 3DBAG entries use class `building`.

### Export preferences and whole-field fallback

A projection expresses preferences rather than a mandatory publication check.
Invalid definitions are fatal before output modification. Incompatible input
values warn and continue.

Resolve complete fields across the selected data before parallel export. If
any non-null value cannot use the requested conversion or storage, keep the
selected field but use its inferred fallback for the whole field. Preserve
original values, including large integers that would lose precision if
converted to float. Every tile using the field must use the same decision.
The scan and writers must see the same selected and inherited values.

Allow explicit scalar conversions: numbers and booleans to text,
case-insensitive `true/false`, `1/0` or `yes/no` strings and finite numeric
values to booleans, numeric strings and booleans to numbers, and finite floats
to integers by truncation toward zero. Check numeric bounds. Arrays require
actual array values and apply item conversion recursively. Never automatically
decode JSON text inside input strings: `[1,2]` is an array, but `"[1,2]"` stays
a string.

Require `nullable: true` or `false`. False produces warnings for absent and
explicit-null values; neither is replaced with invented data. An attribute
absent everywhere at a produced location gets a missing-field warning without
being synthesized. Array items have separate nullability. Preserve unlisted
categorical values and warn.

Round float values in float64 using round-half-to-even, then narrow to the
projected width. At one decimal place, 1.25 becomes 1.2 and 1.75 becomes 1.8.
Precision is a maximum of 0–17 decimal places; do not pad trailing zeroes.
Keep JSON number tokens, allowing standard forms such as `12.0` and `-0.0`.

Dates and datetimes accept strings only. `valueFormat` governs their
serialization and uses Chrono/strftime syntax. Check input strings against it,
including partial
formats such as `%Y`. Preserve invalid strings and warn. Do not guess another
input format or invent missing date/time parts.

### Physical encodings

CityJSON and CityJSONSeq use native arrays and scalar JSON values. Prepare
CityObject and surface attributes through existing mutable APIs before writing.
The JSON writer need not read specifications or expose a formatting API.

Enable serde_json's `float_roundtrip` feature in `cityjson-json`. The review's
20,000-value experiment found no changes from directly writing prepared
floats, but 888 changed during current JSON parsing and rewriting. Accurate
parsing preserved all values, including through cityjson-lib. With the current
shared serde_json version, it also fixes the converter's parsing. Removing
the extra root-document rewrite is a separate optimization.

GeoPackage follows the projection's supported column type. Current 3DBAG rules
use `INTEGER` for integers and 0/1 booleans, `REAL` for floats, and `TEXT` for
strings, temporal values and JSON-encoded arrays. Do not hard-code `DATE`,
`DATETIME`, `BOOLEAN` or `FLOAT` based only on semantic type. Dynamic columns
remain nullable. Integers outside SQLite's signed range require lossless
whole-field JSON text fallback and a warning.

GLB follows the selected entry's widths and boolean encoding, including integer
0/1 where requested. Use native arrays when the format supports the shape and
item values. Unsupported shapes use compact JSON text with
`extras.encoding: "json"`.

For missing GLB values:

1. If none are missing/null, use preferred storage without a `noData` marker.
2. Otherwise, use only a declared marker that the format permits and that
   collides with no real value after conversion, rounding and narrowing.
   Check across the selected dataset. Do not search for another marker.
   `nullEncoding: "empty-string"` means `noData: ""`, safe only without real
   empty strings.
3. Without a safe marker, warn and write the whole field's original values as
   compact JSON text in a `STRING` property. Declare text `null` as `noData`
   and set `extras.encoding: "json"`.
4. Never emit a `default` for missing data or mark a property with `noData`
   required. Keep the same decision across tiles.

The fallback stores missing/null as text `null`, an empty string as text `""`,
the string “null” as text `"null"`, and numbers as their JSON text. Non-null
values cannot collide with the marker. Native boolean storage cannot declare
`noData`, so it also needs this fallback when values are missing.

### Diagnostics and validation

Libraries return structured diagnostics; CLIs present them. Count by format,
location, attribute path and category. Never use actual data values as
unbounded keys. Keep scan state bounded by fields and recursive paths rather
than record count. Merge worker reports, avoid duplicate counting, and print
one sorted summary per run. `--verbose` permits at most 100 detailed
occurrences globally, then one cap notice while counting continues.

For OBJ, validate an explicitly supplied specification, warn once and ignore
it for geometry export. TSV has no specification processing.

The [implementation plan](../plans/schema-driven-attribute-serialization.md)
describes integration and verification. Prefer updating existing tests; new
permanent tests require the approval specified by repository instructions.
Implementation acceptance requires the relevant repositories' checks,
including Tyler's `just ci`.

## Consequences

The split specifications remain reviewable, with one manifest for consumers.
Tyler and `cjconvert` share current attribute rules without adding a crate or
changing Arrow. Output layout remains driven by input and writer options.
TSV remains an export of input attributes independent of 3dbag-specs.

Tyler needs an extra scan for consistent field storage and missing-value
decisions across tiles. Fallback can use a different storage type from the
projection, with warnings, to preserve data. The manifest, specification
corrections and accurate JSON parsing require coordinated changes across the
three repositories. Existing `--object-attributes` commands must migrate.

Arrow sharing, a direct CityJSON root-writing API, and a generic tabular or
PostgreSQL abstraction are outside this decision.
