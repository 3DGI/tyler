//! Focused `GeoPackage` writer edge-case coverage.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use cityjson_convert::attributes::AttributeSpecification;
use cityjson_convert::gpkg_writer::{
    GpkgAttributeProjection, GpkgContainerProjection, GpkgProjectedAttribute,
};
use cityjson_convert::{
    convert_to_gpkg, tabulate_tiled_metadata, write_tiled_metadata_gpkg, GpkgExportOptions,
    TileMetadata,
};
use cityjson_lib::{json, CityModel};
use rusqlite::Connection;
use tempfile::TempDir;

fn model(objects: &str, reference_system: Option<&str>) -> CityModel {
    let metadata = reference_system.map_or_else(String::new, |value| {
        format!(r#","metadata":{{"referenceSystem":"{value}"}}"#)
    });
    let document = format!(
        r#"{{"type":"CityJSON","version":"2.0","CityObjects":{{{objects}}},"vertices":[[0,0,0],[1,0,0],[0,1,0],[2,0,0],[3,0,0],[2,1,0]]{metadata}}}"#
    );
    json::from_slice(document.as_bytes()).expect("parse inline CityJSON")
}

fn write(model: &CityModel, directory: &TempDir) -> Connection {
    let output = directory.path().join("output.gpkg");
    convert_to_gpkg(model, &output, &GpkgExportOptions::default()).expect("write GeoPackage");
    Connection::open(output).expect("open GeoPackage")
}

fn column_names(conn: &Connection, table: &str) -> Vec<String> {
    conn.prepare("SELECT name FROM pragma_table_info(?1) ORDER BY cid")
        .expect("prepare column query")
        .query_map([table], |row| row.get(0))
        .expect("query columns")
        .map(|row| row.expect("read column name"))
        .collect()
}

fn projected_specification() -> AttributeSpecification {
    let semantic = serde_json::json!({
        "name": {"type":"string","nullable":true,"semanticType":"name","source":"input","description":{"en":"Name"}},
        "height": {"type":"float","precision":1,"nullable":true,"semanticType":"height","source":"input","description":{"en":"Height"}},
        "count": {"type":"int","nullable":true,"semanticType":"count","source":"input","description":{"en":"Count"}},
        "enabled": {"type":"bool","nullable":true,"semanticType":"enabled","source":"input","description":{"en":"Enabled"}},
        "huge": {"type":"int","nullable":true,"semanticType":"huge","source":"input","description":{"en":"Large integer"}},
        "precise_fallback": {"type":"float","nullable":true,"semanticType":"precise","source":"input","description":{"en":"Lossless mixed number fallback"}},
        "nested": {"type":"string","nullable":true,"semanticType":"nested","source":"input","description":{"en":"Flattened nested fallback"}},
        "nested__a": {"type":"int","nullable":true,"semanticType":"nested-a","source":"input","description":{"en":"Escaped literal root name"}},
        "slope": {"type":"float","precision":1,"nullable":true,"semanticType":"slope","source":"input","description":{"en":"Slope"}},
        "nested_slope": {"type":"float","nullable":true,"semanticType":"nested-slope","source":"input","description":{"en":"Flattened semantic fallback"}}
    });
    let attributes = serde_json::json!({
        "name":{"column":"attribute__name","type":"TEXT"},
        "height":{"column":"attribute__height","type":"REAL"},
        "count":{"column":"attribute__count","type":"INTEGER"},
        "enabled":{"column":"attribute__enabled","type":"INTEGER"},
        "huge":{"column":"attribute__huge","type":"INTEGER"},
        "precise_fallback":{"column":"attribute__precise_fallback","type":"REAL"},
        "nested":{"column":"attribute__nested","type":"TEXT"},
        "nested__a":{"column":"attribute__nested%5F%5Fa","type":"INTEGER"}
    });
    let gpkg = serde_json::json!({
        "format":"gpkg",
        "containers":[
            {"kind":"layer","name":"building_multisurface","selector":{"cityObjectType":"Building","geometryFamily":"MultiSurface","lod":"1"},"attributes":attributes},
            {"kind":"layer","name":"building_multisurface","selector":{"cityObjectType":"Building","geometryFamily":"MultiSurface","lod":"2"},"attributes":attributes},
            {"kind":"semantics","table":"semantics","attributes":{"slope":{"column":"attribute__slope","type":"REAL"},"nested_slope":{"column":"attribute__nested_slope","type":"REAL"}}}
        ]
    });
    let cityjson = serde_json::json!({"format":"cityjson","objects":{}});
    let tiles = serde_json::json!({"format":"ogc3dtiles","tilesets":[{"selector":{"lod":"22"},"class":"citymodel","properties":{}}]});
    AttributeSpecification::from_documents(
        semantic,
        BTreeMap::from([
            ("cityjson".to_string(), cityjson),
            ("gpkg".to_string(), gpkg),
            ("ogc3dtiles".to_string(), tiles),
        ]),
    )
    .expect("validate attribute specification")
}

/// Purpose: retain one layer for `CityObjects` with an identical type, family, and `LoD`.
/// Input: two `Building` `MultiSurfaces` at `LoD` 1.
/// Assertions: the shared layer contains both geometry rows.
#[test]
fn reuses_layer_for_matching_type_family_and_lod() {
    let model = model(
        r#""building-1":{"type":"Building","geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2,0]]]}]},"building-2":{"type":"Building","geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[3,4,5,3]]]}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let conn = write(&model, &directory);
    let rows: i64 = conn
        .query_row("SELECT COUNT(*) FROM building_multisurface", [], |row| {
            row.get(0)
        })
        .expect("count rows");
    assert_eq!(rows, 2);
}

/// Purpose: apply declared output columns only to their matched generated `CityObject` layer.
/// Input: a Building with `name` and a `BuildingPart` without attributes.
/// Assertions: the `Building` layer uses its projected column; the `BuildingPart` layer omits it.
#[test]
fn isolates_schema_by_cityobject_type() {
    let model = model(
        r#""building":{"type":"Building","attributes":{"name":"Library","height":1.25,"count":7.9,"enabled":true,"huge":18446744073709551615,"precise_fallback":9007199254740993,"nested":{"a":1,"b":2},"nested__a":3},"geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2,0]]],"semantics":{"surfaces":[{"type":"RoofSurface","slope":1.75,"nested_slope":{"a":1,"b":2}}],"values":[0]}}]},"building-float":{"type":"Building","attributes":{"precise_fallback":1.5},"geometry":[{"type":"MultiSurface","lod":"2","boundaries":[[[0,2,3,0]]]}]},"part":{"type":"BuildingPart","geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,2,3,0]]]}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let output = directory.path().join("output.gpkg");
    let options = GpkgExportOptions {
        include_semantics: true,
        split_lod: false,
        attribute_specification: Some(std::sync::Arc::new(projected_specification())),
        ..GpkgExportOptions::default()
    };
    let decisions = convert_to_gpkg(&model, &output, &options).expect("write projected GeoPackage");
    let precise_decision = decisions
        .field(
            cityjson_convert::attributes::AttributeFormat::Gpkg,
            "building_multisurface",
            "precise_fallback",
        )
        .expect("whole-field fallback decision");
    assert_eq!(precise_decision.output_storage.as_deref(), Some("TEXT"));
    assert!(precise_decision.json_encoding());
    let conn = Connection::open(output).expect("open GeoPackage");
    let layer_columns = column_names(&conn, "building_multisurface");
    for column in [
        "attribute__name",
        "attribute__height",
        "attribute__count",
        "attribute__enabled",
        "attribute__huge",
        "attribute__precise_fallback",
        "attribute__nested__a",
        "attribute__nested__b",
        "attribute__nested%5F%5Fa",
    ] {
        assert!(layer_columns.contains(&column.to_string()));
    }
    let projected_values: (String, f64, i64, i64, String) = conn
        .query_row(
            r#"SELECT "attribute__name", "attribute__height", "attribute__count", "attribute__enabled", "attribute__huge" FROM building_multisurface"#,
            [],
            |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?, row.get(3)?, row.get(4)?)),
        )
        .expect("read projected CityObject attributes");
    assert_eq!(projected_values.0, "Library");
    assert!((projected_values.1 - 1.2).abs() < 1e-12);
    assert_eq!(projected_values.2, 7);
    assert_eq!(projected_values.3, 1);
    assert_eq!(projected_values.4, "18446744073709551615");
    let precise_fallback: Vec<String> = conn
        .prepare(r#"SELECT "attribute__precise_fallback" FROM building_multisurface ORDER BY id"#)
        .expect("prepare exact fallback query")
        .query_map([], |row| row.get(0))
        .expect("query exact fallback values")
        .collect::<rusqlite::Result<_>>()
        .expect("read exact fallback values");
    assert_eq!(precise_fallback, ["9007199254740993", "1.5"]);
    let semantic_columns = column_names(&conn, "semantics");
    assert!(semantic_columns.contains(&"attribute__nested_slope__a".to_string()));
    assert!(semantic_columns.contains(&"attribute__nested_slope__b".to_string()));
    assert!(
        !column_names(&conn, "buildingpart_multisurface").contains(&"attribute__name".to_string())
    );
    let semantic_slope: f64 = conn
        .query_row(r#"SELECT "attribute__slope" FROM semantics"#, [], |row| {
            row.get(0)
        })
        .expect("read projected semantic attribute");
    assert!((semantic_slope - 1.8).abs() < 1e-12);
    let nested_values: (String, String) = conn
        .query_row(
            r#"SELECT "attribute__nested_slope__a", "attribute__nested_slope__b" FROM semantics"#,
            [],
            |row| Ok((row.get(0)?, row.get(1)?)),
        )
        .expect("read flattened semantic attributes");
    assert_eq!(nested_values, ("1".to_string(), "2".to_string()));
    let literal_nested_root: i64 = conn
        .query_row(
            r#"SELECT "attribute__nested%5F%5Fa" FROM building_multisurface ORDER BY id LIMIT 1"#,
            [],
            |row| row.get(0),
        )
        .expect("read escaped literal root attribute");
    assert_eq!(literal_nested_root, 3);
}

/// Purpose: preserve absent attributes as SQL NULL in a shared layer.
/// Input: two `BuildingParts`, only one with `roofType`.
/// Assertions: the shared column exists and exactly one row is NULL.
#[test]
fn writes_absent_shared_layer_attributes_as_null() {
    let model = model(
        r#""part-1":{"type":"BuildingPart","attributes":{"roofType":"flat"},"geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2,0]]]}]},"part-2":{"type":"BuildingPart","geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,2,3,0]]]}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let conn = write(&model, &directory);
    let nulls: i64 = conn
        .query_row(
            r#"SELECT COUNT(*) FROM buildingpart_multisurface WHERE "attribute__roofType" IS NULL"#,
            [],
            |row| row.get(0),
        )
        .expect("count NULL values");
    assert_eq!(nulls, 1);
}

/// Purpose: disambiguate attribute names that collide under `SQLite` case-insensitive matching.
/// Input: one Building with `eindRegistratie` and `eindregistratie`.
/// Assertions: both values use distinct, deterministic columns.
#[test]
fn disambiguates_case_insensitive_attribute_columns() {
    let model = model(
        r#""building":{"type":"Building","attributes":{"eindRegistratie":"first","eindregistratie":"second"},"geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2,0]]]}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let conn = write(&model, &directory);
    let values: (String, String) = conn.query_row(r#"SELECT "attribute__eindRegistratie", "attribute__eindregistratie__2" FROM building_multisurface"#, [], |row| Ok((row.get(0)?, row.get(1)?))).expect("read collision values");
    assert_eq!(values, ("first".to_string(), "second".to_string()));
}

/// Purpose: reject source metadata that cannot declare an EPSG `GeoPackage` CRS before output changes.
/// Input: otherwise-valid models with missing and non-EPSG reference systems.
/// Assertions: conversion fails, the error identifies the metadata requirement, and a sentinel output is untouched.
#[test]
fn rejects_missing_or_non_epsg_source_crs_before_writing() {
    for reference_system in [None, Some("OGC:CRS84")] {
        let model = model(
            r#""building":{"type":"Building","geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2,0]]]}]}"#,
            reference_system,
        );
        let directory = TempDir::new().expect("create temporary directory");
        let output = directory.path().join("sentinel.gpkg");
        fs::write(&output, b"keep me").expect("write sentinel");
        let error = convert_to_gpkg(&model, &output, &GpkgExportOptions::default())
            .expect_err("reject non-EPSG CRS");
        assert!(error
            .to_string()
            .contains("referenceSystem must contain a parseable EPSG"));
        assert_eq!(
            fs::read(Path::new(&output)).expect("read sentinel"),
            b"keep me"
        );
    }

    let model = model(
        r#""building":{"type":"Building","attributes":{"value":"keep"},"geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2,0]]]}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let output = directory.path().join("sentinel.gpkg");
    fs::write(&output, b"keep me").expect("write sentinel");
    let options = GpkgExportOptions {
        attribute_projection: Some(GpkgAttributeProjection {
            containers: vec![GpkgContainerProjection {
                kind: "layer".to_string(),
                table_name: "building_multisurface".to_string(),
                city_object_type: Some("Building".to_string()),
                geometry_family: Some("MultiSurface".to_string()),
                lod: None,
                attributes: BTreeMap::from([(
                    "value".to_string(),
                    GpkgProjectedAttribute {
                        column: "geom".to_string(),
                        storage: "TEXT".to_string(),
                        json_encoding: false,
                    },
                )]),
            }],
        }),
        ..GpkgExportOptions::default()
    };
    let error = convert_to_gpkg(&model, &output, &options)
        .expect_err("reject structural column collision before writing");
    assert!(error
        .to_string()
        .contains("conflicts with a structural column"));
    assert_eq!(fs::read(&output).expect("read sentinel"), b"keep me");
}

/// Purpose: preserve deterministic tile identity, paths, and spatial extents without metadata fragments.
/// Input: one source metadata model and two in-memory tile descriptors.
/// Assertions: rows follow descriptor order and the spatial metadata registration remains valid.
#[test]
fn writes_tiled_metadata_geopackage_from_memory() {
    let model = model(
        r#""building":{"type":"Building","geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2,0]]]}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let output = directory.path().join("metadata.gpkg");
    let table = tabulate_tiled_metadata(
        &model,
        [
            TileMetadata {
                tile_id: "0/0/0".to_string(),
                content_path: "t/0/0/0.gpkg".to_string(),
                geographical_extent: [0.0, 1.0, 2.0, 3.0, 4.0, 5.0],
            },
            TileMetadata {
                tile_id: "1/2/3".to_string(),
                content_path: "t/1/2/3.gpkg".to_string(),
                geographical_extent: [10.0, 11.0, 12.0, 13.0, 14.0, 15.0],
            },
        ]
        .to_vec(),
    )
    .expect("tabulate tiled metadata");
    write_tiled_metadata_gpkg(&table, &output).expect("write tiled metadata");

    let conn = Connection::open(output).expect("open tiled metadata");
    let rows = conn
        .prepare(
            "SELECT tile_id, content_path, geographical_extent, reference_system \
             FROM metadata ORDER BY id",
        )
        .expect("prepare tiled metadata query")
        .query_map([], |row| {
            Ok((
                row.get::<_, String>(0)?,
                row.get::<_, String>(1)?,
                row.get::<_, Vec<u8>>(2)?,
                row.get::<_, String>(3)?,
            ))
        })
        .expect("query tiled metadata")
        .collect::<rusqlite::Result<Vec<_>>>()
        .expect("read tiled metadata");
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0].0, "0/0/0");
    assert_eq!(rows[0].1, "t/0/0/0.gpkg");
    assert_eq!(rows[1].0, "1/2/3");
    assert_eq!(rows[1].1, "t/1/2/3.gpkg");
    assert!(rows.iter().all(|row| row.2.starts_with(b"GP")));
    assert_ne!(rows[0].2, rows[1].2);
    assert!(rows.iter().all(|row| row.3 == "EPSG:7415"));
    assert_eq!(
        &column_names(&conn, "metadata")[..3],
        ["id", "tile_id", "content_path"]
    );
    let registration: (String, String, i32) = conn
        .query_row(
            "SELECT table_name, column_name, srs_id FROM gpkg_geometry_columns WHERE table_name = 'metadata'",
            [],
            |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?)),
        )
        .expect("read geometry registration");
    assert_eq!(
        registration,
        (
            "metadata".to_string(),
            "geographical_extent".to_string(),
            7415
        )
    );
}

/// Purpose: retain a valid metadata schema when there are no output tiles.
/// Input: one source metadata model and an empty descriptor slice.
/// Assertions: the spatial metadata layer exists with tile columns and no rows.
#[test]
fn writes_empty_tiled_metadata_geopackage() {
    let model = model("", Some("EPSG:7415"));
    let directory = TempDir::new().expect("create temporary directory");
    let output = directory.path().join("metadata.gpkg");

    let table = tabulate_tiled_metadata(&model, Vec::new()).expect("tabulate empty metadata");
    write_tiled_metadata_gpkg(&table, &output).expect("write empty tiled metadata");

    let conn = Connection::open(output).expect("open empty tiled metadata");
    let row_count: i64 = conn
        .query_row("SELECT COUNT(*) FROM metadata", [], |row| row.get(0))
        .expect("count tiled metadata rows");
    assert_eq!(row_count, 0);
    assert_eq!(
        &column_names(&conn, "metadata")[..3],
        ["id", "tile_id", "content_path"]
    );
}
