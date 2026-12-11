//! Focused `GeoPackage` writer edge-case coverage.

use std::fs;
use std::path::Path;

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
    write_with_options(model, directory, &GpkgExportOptions::default())
}

fn write_with_options(
    model: &CityModel,
    directory: &TempDir,
    options: &GpkgExportOptions,
) -> Connection {
    let output = directory.path().join("output.gpkg");
    convert_to_gpkg(model, &output, options).expect("write GeoPackage");
    Connection::open(output).expect("open GeoPackage")
}

fn scalar<T: rusqlite::types::FromSql>(conn: &Connection, sql: &str) -> T {
    conn.query_row(sql, [], |row| row.get(0))
        .expect("run scalar query")
}

/// Row shape read from the `semantics` table in the geometry-omission tests:
/// `geometry_id`, `solid_ix`, `shell_ix`, `surface_ix`, `semantic_type`.
type SemanticsIndexRow = (i64, Option<i64>, Option<i64>, Option<i64>, String);

fn column_names(conn: &Connection, table: &str) -> Vec<String> {
    conn.prepare("SELECT name FROM pragma_table_info(?1) ORDER BY cid")
        .expect("prepare column query")
        .query_map([table], |row| row.get(0))
        .expect("query columns")
        .map(|row| row.expect("read column name"))
        .collect()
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

/// Purpose: prevent projected attributes from one `CityObject` type leaking into another schema.
/// Input: a Building with `name` and a `BuildingPart` without attributes.
/// Assertions: only the Building layer has the projected `name` column.
#[test]
fn isolates_schema_by_cityobject_type() {
    let model = model(
        r#""building":{"type":"Building","attributes":{"name":"Library"},"geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2,0]]]}]},"part":{"type":"BuildingPart","geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,2,3,0]]]}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let conn = write(&model, &directory);
    assert!(column_names(&conn, "building_multisurface").contains(&"attribute__name".to_string()));
    assert!(
        !column_names(&conn, "buildingpart_multisurface").contains(&"attribute__name".to_string())
    );
}

/// Purpose: retain null-only attribute columns and write missing values as SQL NULL.
/// Input: two `BuildingParts`, one with a typed attribute and top-level and nested nulls.
/// Assertions: all three columns exist and contain the expected number of non-null values.
#[test]
fn retains_null_only_attributes_in_shared_layer() {
    let model = model(
        r#""part-1":{"type":"BuildingPart","attributes":{"roofType":"flat","note":null,"quality":{"score":null}},"geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2,0]]]}]},"part-2":{"type":"BuildingPart","geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,2,3,0]]]}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let conn = write(&model, &directory);
    let counts: (i64, i64, i64, i64) = conn
        .query_row(
            "SELECT COUNT(*), COUNT(attribute__roofType), COUNT(attribute__note),
                    COUNT(attribute__quality__score)
             FROM buildingpart_multisurface",
            [],
            |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?, row.get(3)?)),
        )
        .expect("count rows and non-null values in the projected columns");
    assert_eq!(counts, (2, 1, 0, 0));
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
}

/// Purpose: omit the feature `geom` of a fully semantically covered geometry and join it back through `geometry_id`.
/// Input: one `BuildingPart` `Solid` (one shell, two surfaces) whose `semantics` values assign every surface, exported with `include_semantics`.
/// Assertions: the feature row keeps `geometry_id` but has `geom IS NULL` in a nullable `geom` column, and the `semantics` rows carry the same `geometry_id` plus persisted `shell_ix`/`surface_ix`.
#[test]
fn omits_feature_geometry_when_fully_semantically_covered() {
    let model = model(
        r#""part":{"type":"BuildingPart","geometry":[{"type":"Solid","lod":"2.2","boundaries":[[[[0,1,2,0]],[[0,2,3,0]]]],"semantics":{"surfaces":[{"type":"RoofSurface"},{"type":"WallSurface"}],"values":[[0,1]]}}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let conn = write_with_options(
        &model,
        &directory,
        &GpkgExportOptions {
            include_semantics: true,
            ..GpkgExportOptions::default()
        },
    );
    assert!(column_names(&conn, "buildingpart_solid").contains(&"geometry_id".to_string()));
    let geom_notnull: i64 = scalar(
        &conn,
        "SELECT \"notnull\" FROM pragma_table_info('buildingpart_solid') WHERE name = 'geom'",
    );
    assert_eq!(
        geom_notnull, 0,
        "geom must be nullable when semantics are exported"
    );
    let (geometry_id, geom_is_null): (i64, i64) = conn
        .query_row(
            "SELECT geometry_id, geom IS NULL FROM buildingpart_solid",
            [],
            |row| Ok((row.get(0)?, row.get(1)?)),
        )
        .expect("read feature row");
    assert_eq!(geom_is_null, 1, "fully covered geometry must omit geom");
    let semantics: Vec<SemanticsIndexRow> = conn
        .prepare(
            "SELECT geometry_id, solid_ix, shell_ix, surface_ix, semantic_type FROM semantics ORDER BY surface_ix",
        )
        .expect("prepare semantics query")
        .query_map([], |row| {
            Ok((
                row.get(0)?,
                row.get(1)?,
                row.get(2)?,
                row.get(3)?,
                row.get(4)?,
            ))
        })
        .expect("query semantics")
        .map(|row| row.expect("read semantics row"))
        .collect();
    assert_eq!(
        semantics,
        vec![
            (
                geometry_id,
                None,
                Some(0),
                Some(0),
                "RoofSurface".to_string()
            ),
            (
                geometry_id,
                None,
                Some(0),
                Some(1),
                "WallSurface".to_string()
            ),
        ],
        "semantics rows must join to the feature row via geometry_id and persist solid/shell/surface_ix"
    );
}

/// Purpose: persist the solid grouping of `MultiSolid` semantics so multi-solid boundaries can be reassembled without loss.
/// Input: one `BuildingPart` `MultiSolid` with two solids (one shell and one surface each), both surfaces fully assigned, exported with `include_semantics`.
/// Assertions: the feature row omits `geom`, and the two `semantics` rows carry distinct `solid_ix` values (0 and 1) with `shell_ix`/`surface_ix` reset per solid.
#[test]
fn persists_solid_ix_for_multisolid_semantics() {
    let model = model(
        r#""part":{"type":"BuildingPart","geometry":[{"type":"MultiSolid","lod":"2.2","boundaries":[[[[[0,1,2,0]]]],[[[[3,4,5,3]]]]],"semantics":{"surfaces":[{"type":"RoofSurface"},{"type":"WallSurface"}],"values":[[[0]],[[1]]]}}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let conn = write_with_options(
        &model,
        &directory,
        &GpkgExportOptions {
            include_semantics: true,
            ..GpkgExportOptions::default()
        },
    );
    let geom_is_null: i64 = scalar(&conn, "SELECT geom IS NULL FROM buildingpart_multisolid");
    assert_eq!(geom_is_null, 1, "fully covered MultiSolid must omit geom");
    let semantics: Vec<SemanticsIndexRow> = conn
        .prepare(
            "SELECT geometry_id, solid_ix, shell_ix, surface_ix, semantic_type FROM semantics ORDER BY solid_ix",
        )
        .expect("prepare semantics query")
        .query_map([], |row| {
            Ok((row.get(0)?, row.get(1)?, row.get(2)?, row.get(3)?, row.get(4)?))
        })
        .expect("query semantics")
        .map(|row| row.expect("read semantics row"))
        .collect();
    let geometry_id: i64 = scalar(&conn, "SELECT geometry_id FROM buildingpart_multisolid");
    assert_eq!(
        semantics,
        vec![
            (
                geometry_id,
                Some(0),
                Some(0),
                Some(0),
                "RoofSurface".to_string()
            ),
            (
                geometry_id,
                Some(1),
                Some(0),
                Some(0),
                "WallSurface".to_string()
            ),
        ],
        "solid_ix must distinguish the two solids even though shell_ix/surface_ix restart per solid"
    );
}

/// Purpose: keep the feature geometry when only some primitives of a geometry have semantics.
/// Input: one `BuildingPart` `MultiSurface` with two surfaces whose `semantics` values are `[0, null]`, exported with `include_semantics`.
/// Assertions: the feature row keeps a non-NULL `geom`, and `semantics` contains only the one assigned surface.
#[test]
fn keeps_feature_geometry_when_semantics_are_partial() {
    let model = model(
        r#""part":{"type":"BuildingPart","geometry":[{"type":"MultiSurface","lod":"2.2","boundaries":[[[0,1,2,0]],[[3,4,5,3]]],"semantics":{"surfaces":[{"type":"RoofSurface"}],"values":[0,null]}}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let conn = write_with_options(
        &model,
        &directory,
        &GpkgExportOptions {
            include_semantics: true,
            ..GpkgExportOptions::default()
        },
    );
    let geom_is_null: i64 = scalar(&conn, "SELECT geom IS NULL FROM buildingpart_multisurface");
    assert_eq!(geom_is_null, 0, "partially covered geometry must keep geom");
    let semantics_rows: i64 = scalar(&conn, "SELECT COUNT(*) FROM semantics");
    assert_eq!(
        semantics_rows, 1,
        "only the assigned primitive enters semantics"
    );
}

/// Purpose: never omit feature geometry when the `semantics` layer is not part of the output.
/// Input: one fully semantically covered `BuildingPart` `Solid` exported with default options (no `--gpkg-include-semantics`).
/// Assertions: `geom` stays `NOT NULL` and populated, no `semantics` table exists, and the feature row still carries `geometry_id`.
#[test]
fn writes_feature_geometry_when_semantics_are_not_exported() {
    let model = model(
        r#""part":{"type":"BuildingPart","geometry":[{"type":"Solid","lod":"2.2","boundaries":[[[[0,1,2,0]]]],"semantics":{"surfaces":[{"type":"RoofSurface"}],"values":[[0]]}}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let conn = write(&model, &directory);
    let geom_notnull: i64 = scalar(
        &conn,
        "SELECT \"notnull\" FROM pragma_table_info('buildingpart_solid') WHERE name = 'geom'",
    );
    assert_eq!(
        geom_notnull, 1,
        "geom stays NOT NULL without semantics export"
    );
    let geom_is_null: i64 = scalar(&conn, "SELECT geom IS NULL FROM buildingpart_solid");
    assert_eq!(geom_is_null, 0);
    assert!(column_names(&conn, "buildingpart_solid").contains(&"geometry_id".to_string()));
    let semantics_tables: i64 = scalar(
        &conn,
        "SELECT COUNT(*) FROM sqlite_master WHERE type = 'table' AND name = 'semantics'",
    );
    assert_eq!(semantics_tables, 0);
}

/// Purpose: apply the geometry omission per geometry row when one `CityObject` has several semantically covered geometries at different `LoD`s.
/// Input: one `BuildingPart` with two fully covered `Solid` geometries at `LoD` 1.2 and 2.2, exported with `include_semantics` and `split_lod`.
/// Assertions: both `LoD` layers retain their row with `geom IS NULL` and distinct `geometry_id` values, and `semantics` rows join to both through `geometry_id` and `geometry_lod`.
#[test]
fn omits_geometry_per_geometry_for_multi_lod_cityobject() {
    let model = model(
        r#""part":{"type":"BuildingPart","geometry":[{"type":"Solid","lod":"1.2","boundaries":[[[[0,1,2,0]],[[0,2,3,0]]]],"semantics":{"surfaces":[{"type":"RoofSurface"},{"type":"WallSurface"}],"values":[[0,1]]}},{"type":"Solid","lod":"2.2","boundaries":[[[[3,4,5,3]]]],"semantics":{"surfaces":[{"type":"GroundSurface"}],"values":[[0]]}}]}"#,
        Some("EPSG:7415"),
    );
    let directory = TempDir::new().expect("create temporary directory");
    let conn = write_with_options(
        &model,
        &directory,
        &GpkgExportOptions {
            include_semantics: true,
            split_lod: true,
            ..GpkgExportOptions::default()
        },
    );
    let lod12_geometry_id: i64 = scalar(&conn, "SELECT geometry_id FROM buildingpart_solid_lod1_2");
    let lod22_geometry_id: i64 = scalar(&conn, "SELECT geometry_id FROM buildingpart_solid_lod2_2");
    assert_ne!(lod12_geometry_id, lod22_geometry_id);
    for table in ["buildingpart_solid_lod1_2", "buildingpart_solid_lod2_2"] {
        let (rows, with_geom): (i64, i64) = conn
            .query_row(
                &format!("SELECT COUNT(*), COUNT(geom) FROM {table}"),
                [],
                |row| Ok((row.get(0)?, row.get(1)?)),
            )
            .expect("count layer rows");
        assert_eq!(
            (rows, with_geom),
            (1, 0),
            "layer {table} retains its row without geom"
        );
    }
    let semantics_geometry_ids: Vec<i64> = conn
        .prepare("SELECT DISTINCT geometry_id FROM semantics ORDER BY geometry_id")
        .expect("prepare distinct geometry ids")
        .query_map([], |row| row.get(0))
        .expect("query distinct geometry ids")
        .map(|row| row.expect("read geometry id"))
        .collect();
    assert_eq!(
        semantics_geometry_ids,
        vec![
            lod12_geometry_id.min(lod22_geometry_id),
            lod12_geometry_id.max(lod22_geometry_id)
        ]
    );
    let lods: Vec<String> = conn
        .prepare("SELECT DISTINCT geometry_lod FROM semantics ORDER BY geometry_lod")
        .expect("prepare distinct lods")
        .query_map([], |row| row.get(0))
        .expect("query distinct lods")
        .map(|row| row.expect("read lod"))
        .collect();
    assert_eq!(lods, vec!["1.2".to_string(), "2.2".to_string()]);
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
