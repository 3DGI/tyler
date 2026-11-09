# Attribute serialization: cross-repository review

Reviewed 9 November 2026. **Sections 1 and 2 are pinned as agreed decisions.**
Sections 3 and 4's code placement and output coverage are also agreed. No
further design questions have been identified within the reviewed scope.
Section 5 lists checks and remaining work. The Tyler implementation plan and
ADR 014 now reflect the agreed design; the specification and code changes
remain to be implemented.

Scope: Tyler `3a37184`, its locked cityjson-rs dependency `5863a8c`, local
cityjson-rs `a89a1cc`, and all three 3dbag-specs commits from `db05d75` through
`6825570` inclusive. `db05d75` added the semantic catalogue; `67b82fe` added
projection schemas and fixtures; `6825570` completed the projections and Python
API split. The inspected upstream attribute serialization/inference code is
unchanged between Tyler's locked revision and local cityjson-rs HEAD; the
serializer-file difference concerns vertex coordinates.

## Finding

**Keep the semantic/projection split and the separate format files. The first
step exists, but Tyler's original plan needed revision.** The new
specifications primarily describe published products; Tyler's original proposal
assumed one generic serialization specification. File discovery is
straightforward to fix. Attribute names and conflicting serialization rules
need reconciliation.

Sources: [Tyler plan](plans/schema-driven-attribute-serialization.md),
[proposed ADR 014](adr/014-use-schema-driven-attribute-projection-and-serialization.md),
[3dbag-specs contract](../../3dbag-specs/README.md).

## 1. One entry point without merging the files

**Status: pinned.**

Today, attribute names link projections to semantics only by convention. JSON
instances contain no catalogue reference or contract version. Python loaders
know packaged paths, but a Rust consumer or a downloaded projection cannot
discover its semantic catalogue. The wheel already bundles all eight JSON
files, so distribution does not require a new combined specification.

Decision: add one small, versioned **manifest** listing the semantic
document and available projections, using relative URI references. Resolve them
against the manifest's file path or retrieval URL. Publish the directory as one
pinned release bundle; consumers can download it once and work locally. Separate
the contract version from the 3DBAG product release. Keep attribute-map keys as
references into that manifest's single catalogue; per-attribute URLs add no
benefit here.

`--attribute-specification` points to this manifest. A caller that already
loaded the files should pass validated documents to the library. Fetching and
caching belong outside the resolver. A downloaded manifest alone needs its
original base URL; copying only that file is insufficient.

Adding `$id` to the JSON Schemas helps identify **schemas**, but `$ref` does not
automatically link or load these specification **instances**. This distinction
is described in the [JSON Schema reference guide](https://json-schema.org/understanding-json-schema/structuring).

Sources: [resource loading](../../3dbag-specs/src/python/bag3d/specs/resources.py),
[packaging](../../3dbag-specs/pyproject.toml).

## 2. Differences that affect implementation

**Status: pinned.** The agreed rules below are the basis for subsequent work.
The remaining implementation work is listed in section 5.

### Attribute names must match

**Agreed: use the actual attribute name in the input, semantic definition and
projection reference. Tyler must not silently rename attributes.**

The current files are inconsistent with this rule. The
[semantic catalogue](../../3dbag-specs/resources/semantic/attributes.json) calls
one attribute `b3_h_50p`. The
[CityJSON projection](../../3dbag-specs/resources/projections/cityjson.json)
refers to that name, then uses `property: "b3_h_dak_50p"` for the output.
Tyler's [input fixture](../tests/data/cjindex_cityjsonfeature_alias/source.city.jsonl)
already uses `b3_h_dak_50p`.

The specs should use `b3_h_dak_50p` as the definition name and projection key,
without a rename rule. Check the other attributes for the same problem.
GeoPackage's column prefix, such as `attributes__b3_h_dak_50p`, remains part of
the table layout; the referenced attribute is still `b3_h_dak_50p`.

### Value types and storage types are separate

Storage types are serialization details. They do not always tell us what a
value means. GeoPackage `INTEGER` can hold a count or a boolean. `TEXT` can
hold ordinary text, a date or an array written as JSON. The semantic type
distinguishes these cases, regardless of the output format.

A writer could work with storage rules alone, but then each projection would
also need rules explaining which values to accept and how to interpret them.
Keep that information once in the semantic file, including
whether a value is an integer, boolean, date or array. Keep storage choices
such as `INT32` and `FLOAT32` in the projections. For example:

| Kind of value in the semantic file | GeoPackage storage | GLB storage in the Tiles projection |
|---|---|---|
| `int` | `INTEGER` | `INT32` |
| `float` | `REAL` | `FLOAT32` |
| `bool` | `INTEGER`, containing 0 or 1 | `INT8`, containing 0 or 1 |
| `date` or `datetime` | `TEXT` | `STRING` |

The GeoPackage difference is simply who chooses the column type. The old
Tyler plan says “a date gets a `DATE` column.” The current projection says
“store this date in a `TEXT` column.” Follow the projection's
choice of `TEXT`, while using the semantic `date` type and `valueFormat` to
format the value. Likewise, a float stored as `FLOAT32` in GLB can be stored
as `REAL` in GeoPackage. Each output follows its own projection.

Sources: [GeoPackage projection](../../3dbag-specs/resources/projections/gpkg.json),
[Tiles projection](../../3dbag-specs/resources/projections/ogc3dtiles.json).

### Requirements specific to 3DBAG

The current specs require Dutch and English descriptions. A different dataset
should not need those translations just to control its exported attributes.
Some projection schemas also list allowed object types or LoDs; those lists
should not limit what Tyler can export from other datasets.

Check 3DBAG's documentation and dataset requirements in
3dbag-specs. Keep them out of Tyler's shared attribute handling.

Source: [semantic schema](../../3dbag-specs/resources/semantic/attributes.schema.json)
and [projection schemas](../../3dbag-specs/resources/projections/cityjson.schema.json).

### Null values

**Agreed: require `nullable` to be either `true` or `false`. It says whether
the attribute's values may be `null`.**

For example, `nullable: true` allows `[3, null, 5]` across three objects.
With `nullable: false`, the null produces a warning and remains missing data;
Tyler must not replace it with a made-up value. Array items have their own
`nullable` setting, separate from whether the whole array may be null.

The old proposal's `nullable: null` meant “the specification makes no rule.”
That third setting is no longer needed. **Agreed: when `nullable: false`, both
an absent attribute and an explicit null produce warnings.** If the attribute
is absent from every record at a produced location, report the missing field
without creating it, as the existing plan specifies.

### Arrays

**Agreed: write actual arrays when the output format supports them. Otherwise,
write the array as compact JSON text.**

| Output | Array representation |
|---|---|
| CityJSON and CityJSONSeq | Actual JSON arrays, such as `[101,102]`. |
| GLB, including Tiles content | Actual metadata arrays when GLB supports the array's shape and item values. Use JSON text for shapes it cannot represent directly. |
| GeoPackage and TSV | JSON text, such as `[101,102]`, in a text column or cell. |

The current CityJSON and Tiles val3dity projections choose strings. They need
updating to choose arrays: CityJSON `type: "array"`; GLB `shape: "array"` with
the item storage type, rather than `STRING` with `encoding: "json"`.
GeoPackage keeps its JSON text encoding.

**Agreed: no automatic decoding of JSON text inside strings.** Tyler uses
cityjson-rs to deserialize CityJSON input. `[101,102]` becomes an array value;
`"[101,102]"` becomes a string value and stays a string. If the specification
expects an array but the input is a string, preserve the string through the
agreed whole-field fallback and warn. Do not parse it a second time.

Sources: [CityJSON projection](../../3dbag-specs/resources/projections/cityjson.json),
[Tiles projection](../../3dbag-specs/resources/projections/ogc3dtiles.json),
[typed JSON deserialization](../../cityjson-rs/crates/cityjson-json/src/de/attributes.rs),
[GLB metadata array format](https://github.com/CesiumGS/3d-tiles/blob/main/specification/Metadata/README.adoc#metadata-arrays).

### Dates and rounding

| Topic | Finding or agreed rule |
|---|---|
| Dates and times | **Agreed: `valueFormat` controls the written date/time representation, using Chrono/strftime syntax**, such as `%Y-%m-%d`. Replace descriptive patterns such as `YYYY-MM-DD` in the specs. Date/time values are input strings: check them against `valueFormat`, preserve invalid strings and warn. Do not guess a different input format or invent unknown date/time parts. |
| Rounding | **Agreed: round in float64 first, using round-half-to-even, then convert to the output storage type.** For example, at one decimal place, 1.25 becomes 1.2 and 1.75 becomes 1.8. This rule is now explicit in the Tyler implementation plan. |
| JSON number notation | **Agreed: allow standard whole-valued float tokens such as `12.0` and `-0.0`.** Do not pad values to the requested number of decimal places. No custom number-formatting API is needed to remove `.0`. |

Sources: [CityJSON projection](../../3dbag-specs/resources/projections/cityjson.json),
[semantic schema](../../3dbag-specs/resources/semantic/attributes.schema.json),
[Tyler rounding rule](plans/schema-driven-attribute-serialization.md#conversion-and-formatting).

### Missing values in GLB

**Agreed: serialization must not invent attribute values. Missing data must
remain missing, and real values must remain distinguishable from missing data.**

Tyler stores GLB attributes in binary columns. A column of integer bytes has
no JSON `null` entry. The format provides `noData`: a declared marker meaning
“this value is missing.” It has the same meaning as an omitted value, rather
than a replacement measurement. See the
[3D Metadata missing-value rules](https://github.com/CesiumGS/3d-tiles/blob/main/specification/Metadata/README.adoc#metadata-required-properties-no-data-values-and-default-values).

The [current writer](../cityjson-convert/src/gltf_writer.rs) turns
`[3, null, 5]` into integer bytes for `[3, 2147483647, 5]` and declares
`noData: 2147483647`. A reader then treats the middle entry as missing.
However, a genuine input value of `2147483647` would also become missing.
That is the collision problem. Declaring a marker does not make that loss
acceptable.

Strings have a related problem: the writer stores both null and a genuine
empty string as `""`, without a declaration distinguishing them. That loses
information too.

**Agreed encoding:**

1. If a field has no missing/null values, use its preferred storage without
   a `noData` marker.
2. Otherwise, use the projection's declared marker only if the format allows
   it and no real value equals it after conversion and rounding. Check this
   across the selected dataset before writing tiles. Do not search for an
   alternative marker. For `nullEncoding: "empty-string"`, the requested
   marker is `""`; emit `noData: ""` only if no real empty string occurs.
3. If there is no safe declared marker, warn and store the whole field as
   compact JSON text in a GLB `STRING` property. Serialize the original values
   and declare the text `null` as `noData`. Set `extras.encoding: "json"` on
   the output property so the representation is explicit.
4. Never supply a `default` value for missing data. Keep real values even
   when the preferred storage cannot represent them alongside missing data.

The fallback distinguishes these cases:

| Input | Text stored in the GLB string column |
|---|---|
| Missing or null | `null` (declared as missing) |
| Empty string | `""` |
| String containing the word null | `"null"` |
| Integer 2147483647 | `2147483647` |

Only a null serializes to the unquoted JSON text `null`, so the fallback's
missing marker cannot hide a non-null value. No invented measurement is
needed. Apply this fallback consistently across all tiles using the field.
It also covers preferred encodings that cannot express missing values, such
as native GLB booleans. JSON encoding here is an explicit output format rule;
it does not introduce automatic decoding of CityJSON input strings.

Format references: [property types and missing-value rules](https://github.com/CesiumGS/glTF/blob/3d-tiles-next/extensions/2.0/Vendor/EXT_structural_metadata/schema/class.property.schema.json),
[property extras](https://github.com/KhronosGroup/glTF/blob/main/specification/2.0/schema/glTFProperty.schema.json).

### Selecting Tiles and GLB attribute rules

The [Tiles file](../../3dbag-specs/resources/projections/ogc3dtiles.json) has
three entries labelled `lod12`, `lod13` and `lod22`. Each currently lists the
same attributes, storage types and metadata class name, `building`. A metadata
class names a group of attributes inside the GLB. The LoD labels identify
three published tilesets.

**Agreed: keep separate definitions for the tilesets. Their attribute lists
may differ in future, even though they match today. The selected definition
also supplies the metadata class name.**

Use one explicit choice in both Tyler and cjconvert:

```text
--attribute-specification <PATH> --attribute-tileset lod22
```

These CLI changes are not implemented yet. The rules are:

- When using the Tiles projection, require `--attribute-tileset`. Match its
  value to exactly one entry's existing `selector.lod`. Unknown or duplicate
  matches are configuration errors detected before writing output.
- One export uses that entry's attributes and class. Do not guess the entry
  from geometry LoDs or the class name. This choice does not change geometry.
- Standalone GLB uses the same selection, without creating a tileset or
  needing a duplicate attribute list.
- The selected class replaces the CLI default. An explicitly supplied
  `--3dtiles-metadata-class` that conflicts with it is a configuration error.
  Without a specification, the existing class option works as it does today.

With the current specs, selecting `lod22` would write class `building` in
either tool. No separate class option or new identifier field is needed.

Sources: [Tyler option](../src/cli.rs),
[cjconvert option](../cityjson-convert/src/main.rs).

### Projection mismatches warn and continue

**Agreed: a projection expresses export preferences. Data that does not match
those preferences produces warnings, rather than stopping the export.**

Keep the plan's rule: if any value in a selected field cannot be converted,
use the field's inferred representation for the whole field and report the
conflict. This can produce a different storage type from the projection's
preferred type. That is allowed. Invalid specification files remain
configuration errors, as the plan already states.

## 3. Is a new attribute crate necessary?

**Agreed: put the shared attribute code in a module of `cityjson-convert`.
Do not add `cityjson-attributes` for this feature. Sharing with Arrow is
deferred until Arrow work needs it.** The JSON verification findings below
identify the remaining writer work.

### Why the original plan proposed a crate

The original version of
[ADR 014](adr/014-use-schema-driven-attribute-projection-and-serialization.md)
proposed one library for attribute rules used by JSON, Arrow and Tyler's other
writers. A separate crate would let all of them call that code without
depending on Tyler. There is already similar type inference in
[Arrow](../../cityjson-rs/crates/cityjson-arrow/src/convert/projection.rs) and
[the converter](../cityjson-convert/src/tabular.rs).

The original goal included sharing these rules with Arrow. **Agreed scope for
now: keep Arrow's implementation separate.** When working on Arrow, reconsider
whether to generalize or extract the converter's rules. A separate crate is
an option at that time, not a requirement for the current work.

Reading the same specification files and sharing their processing code are
also different goals. The pinned manifest provides access to the files; it
does not prevent two Rust implementations from applying different rules.

### What is shared now

The converter module shares specification-based attribute handling between
Tyler, cjconvert and their CityJSON, GeoPackage and GLB writers. The JSON writer
can serialize the prepared values
without implementing those rules again. This part still delivers shared
behavior across those formats. TSV exports input attributes without using
the specification, as agreed in section 4.

Do not move these rules into `cityjson-types` or design a cross-crate API in
anticipation of that future work. The current module should serve the current
writers; any later extraction can follow Arrow's demonstrated needs.

### What Tyler actually needs

Some common code is necessary to load the specs, select attributes, convert
and check values, apply rounding, and count warnings. Both Tyler and cjconvert
already use `cityjson-convert`, so a module there can serve both tools and
their writers that use the specification. A separate package is not needed
to share code within it.

The scan before export is still necessary for the agreed whole-field fallback.
For example, if a value in one tile cannot use the requested type, every tile
must use the same fallback for that field. Keep those field decisions separate
from the values being written; this does not require a general attribute
framework or another crate.

### A simpler division of work

| Existing component | Work for this feature |
|---|---|
| Tyler | Scan the selected data, collect field decisions, then export tiles using those decisions. |
| A module in `cityjson-convert` | Load and check specs, share value conversion and warning handling, and expose the decisions needed by writers. Reuse the converter's existing inference where appropriate. |
| Converter writers | Apply the selected output's rules. GeoPackage still chooses columns per table; GLB still writes its metadata buffers and missing-value encoding. |
| Existing CityJSON writer | Write a model whose CityObject and semantic attributes have already been selected and converted for CityJSON output. It need not read the specs. |

Tyler already builds an owned model for each tile in
[main.rs](../src/main.rs). CityObject and semantic attributes are
[mutable](../../cityjson-rs/crates/cityjson-types/src/v2_0/cityobject.rs)
[through existing APIs](../../cityjson-rs/crates/cityjson-types/src/v2_0/geometry/semantic.rs).
For JSON output, prepare those attributes on the model for that export, then
call the existing writer. Converter APIs may need to accept an owned or mutable
model. This approach does not inherently require a second copy of the whole
model. Table-specific rules should stay in table writers rather than changing
the model once for every possible output location.

### JSON number verification

A temporary Rust experiment used Tyler's compiled cityjson-rs dependency
`5863a8c` and serde_json `1.0.149`. The inspected attribute serializer is also
unchanged in local cityjson-rs HEAD `a89a1cc`. Values were rounded before being
assigned to the model; the experiment checked serialization, not a production
rounding implementation.

The existing writer preserved the prepared numbers in compact and pretty
CityJSON and in CityJSONSeq, for both CityObject and semantic attributes.
Arrays stayed arrays, strings stayed strings, and signed/unsigned 64-bit
integer limits were written exactly. A further 20,000 prepared float values,
covering precisions 0–17, all retained their exact f64 values when written
directly.

| Prepared value | Current JSON token |
|---|---|
| 1.25 rounded to one decimal place | `1.2` |
| 1.75 rounded to one decimal place | `1.8` |
| 12.34000 rounded to two decimal places | `12.34` |
| 12 rounded to zero decimal places | `12.0` |
| Negative zero | `-0.0` |

The final two examples retain `.0`, which is agreed to be acceptable. The
existing attribute number serializer needs no new formatting API.

### The converter's extra JSON rewrite

Reproducing the [converter's parse-and-write-again step](../cityjson-convert/src/lib.rs)
changed 888 of the same 20,000 floats. For example,
`-122.64963503649635` became `-122.64963503649636`. This used the current
serde_json build, without its optional `float_roundtrip` parsing feature.
The direct writer did not introduce these changes.

A second experiment rebuilt the same cityjson-rs revision with serde_json's
`float_roundtrip` feature enabled. Both the rewrite and the actual
cityjson-lib JSON read/write path preserved all 20,000 values. This fixes the
observed precision issue without a new writer API.

| Operation on the 20,000 values | Values changed with current parsing | With `float_roundtrip` |
|---|---|---|
| serde_json parse and write again | 888 | 0 |
| cityjson-lib read and write again | 888 | 0 |

Recommendation: enable `float_roundtrip` alongside `raw_value` in the
[cityjson-json serde_json dependency](../../cityjson-rs/crates/cityjson-json/Cargo.toml).
This belongs with JSON deserialization and benefits callers beyond Tyler.
With the shared serde_json version in the current dependency graph, the
feature also applies to the converter's JSON parsing. No attribute crate,
Arrow changes or JSON formatting API are needed for these results.

The extra rewrite exists to change a CityJSONFeature root to CityJSON.
Clearing the model's ID was tried and does not change its stored root type.
A direct document-writing API could remove that extra work, but is a separate
improvement rather than a requirement for attribute number correctness.

Evidence: [attribute serializer](../../cityjson-rs/crates/cityjson-json/src/ser/attributes.rs),
[public write operation](../../cityjson-rs/crates/cityjson-json/src/v2_0.rs),
[internal root options](../../cityjson-rs/crates/cityjson-json/src/ser/citymodel.rs),
[model root type](../../cityjson-rs/crates/cityjson-types/src/backend/default/citymodel.rs).

The number-formatting experiment does not require changes to Arrow or core
value types. Future Arrow sharing is outside the current scope.

The remaining correctness work is unchanged: the scan and writers must see
the same inherited values, and fallback must preserve large integers. Moving
inference into a new crate would not itself solve either problem.

## 4. Coverage of current outputs

Verified against [Tyler's format enum](../src/main.rs) and
[cjconvert's format enum](../cityjson-convert/src/main.rs).

| Output | Projection coverage |
|---|---|
| CityJSON | Present for Building, BuildingPart and selected surface types. |
| CityJSONSeq | Can reuse `cityjson`; no separate file needed. |
| GeoPackage | Present for the current 3DBAG layer layout and semantics/hierarchy tables. Other input-driven layers remain outside this product profile. |
| TSV | Does not use 3dbag-specs. Export all input attributes; no projection needed. |
| GLB / Tiles content | Separate Tiles definitions exist. Both outputs use an explicitly selected entry and its class, as agreed in section 2. This selection is not implemented yet. |
| OBJ | Geometry only; no projection needed. |

Arrow, Parquet and CSV are not current Tyler/cjconvert output choices.

**Agreed scope: cover attributes on CityObjects and semantic surfaces.**
Surface attributes, such as roof measurements, are ordinary attributes for
this work and must be covered by 3dbag-specs. Their separate location under
geometry semantics in CityJSON does not exclude them.

Addresses, dataset metadata and other fields outside those attributes are
outside the 3dbag-specs scope for this work. Their existing export behavior
remains. Fixed identity, geometry and relation columns remain writer-owned.
Narrow the plan's phrase “every attribute-bearing output” to this scope and
exclude TSV from specification-based handling.

**Agreed: TSV exports all attributes present in the input without consulting
3dbag-specs.** An attribute need not appear in the semantic catalogue or any
projection to be exported. Do not apply specification-based selection,
rounding, date/time conversion or validation to TSV. Keep the writer's existing
table layout, export options and text encoding, including JSON text for arrays.
Quoting escapes cell contents; it does not declare a data type. No TSV
projection or catalogue dependency is needed.

Sources: [TSV cell writing and escaping](../cityjson-convert/src/tsv_writer.rs),
[CityObject and surface attribute sources](../cityjson-convert/src/tabular.rs).
Product profiles need not enumerate every location a generic Tyler run could
create.

## 5. Checks and remaining work

Existing specs tests: **5 passed**. One-off checks found 66 semantic attributes,
no unknown references or duplicate physical names, and only three unprojected
attributes (`b3_dd_id`, `b3_pand_deel_id`, `labels`), intentionally retained per
the README.

However, the [validator](../../3dbag-specs/src/python/bag3d/specs/validate_json.py)
checks documents individually. Temporary copies with an unknown attribute
reference and a duplicate physical name both passed. Persistent cross-file
validation is needed for references, names, semantic/physical compatibility,
selector uniqueness and reserved structural names. Current passing schemas do
not establish these guarantees.

Sections 1 and 2 are pinned: the manifest and release bundle, attribute names,
value and storage types, 3DBAG-specific requirements, nullability, arrays,
separate tilesets and their selection, date/time formatting, rounding, warnings
and avoiding invented data. The implementation plan and ADR now include these
rules.

Section 4's coverage decisions are settled: TSV exports all input attributes
without using 3dbag-specs. Specification-based handling covers CityObject and
semantic-surface attributes in the other attribute-bearing formats; addresses,
metadata and other fields outside those attributes are excluded.
Section 3's converter module covers Tyler and cjconvert;
sharing with Arrow is explicitly deferred until work on that format.
JSON number verification is complete, and `.0` notation is accepted. The
recommended cityjson-rs change is enabling accurate float parsing, not adding
a new API. The previous questions about array-string decoding, date/time
syntax, absent-attribute warnings and missing GLB values are settled in
section 2.

No further design questions have been identified within this review's scope.
The Tyler plan and ADR have been updated. The remaining work is to implement
the decisions in the specifications and code:

- Update 3dbag-specs: add the manifest and cross-file checks, use actual
  attribute names, and align array and date/time definitions with section 2.
- Enable accurate float parsing in cityjson-rs, then implement the converter
  and Tyler changes. Verify that the scan and writers use the same inherited
  values, fallback preserves large integers, and field decisions hold across
  tiles. These are implementation checks, not reasons to add another crate.

No implementation or permanent tests were added. This review inspected source
and existing fixtures, not a fresh set of published products; Tyler `just ci`
was not run for these documentation-only changes.
