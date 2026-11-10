use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::time::{SystemTime, UNIX_EPOCH};

use serde_json::Value;

fn unique_test_dir(prefix: &str) -> PathBuf {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("system time")
        .as_nanos();
    let path = std::env::temp_dir().join(format!("tyler-{prefix}-{unique}"));
    fs::create_dir_all(&path).expect("create test dir");
    path
}

fn repo_path(relative: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(relative)
}

fn read_fixture(relative: &str) -> String {
    fs::read_to_string(repo_path(relative)).expect("read fixture")
}

fn write_ndjson_dataset(prefix: &str, metadata: &str, feature_blobs: &[String]) -> PathBuf {
    let dataset = unique_test_dir(prefix);
    let mut contents = String::new();
    contents.push_str(metadata.trim_end());
    contents.push('\n');
    for feature_blob in feature_blobs {
        contents.push_str(feature_blob.trim_end());
        contents.push('\n');
    }
    fs::write(dataset.join("source.city.jsonl"), contents).expect("write ndjson source");
    dataset
}

fn write_attribute_bundle(prefix: &str) -> PathBuf {
    let bundle = unique_test_dir(prefix);
    let semantic = serde_json::json!({
        "as_text": {"type":"string", "semanticType":"name", "source":"test", "nullable":true, "description":{"en":"text"}},
        "as_bool": {"type":"bool", "semanticType":"flag", "source":"test", "nullable":true, "description":{"en":"boolean"}},
        "as_int": {"type":"int", "semanticType":"count", "source":"test", "nullable":true, "description":{"en":"integer"}},
        "as_float": {"type":"float", "semanticType":"measure", "source":"test", "nullable":true, "precision":1, "description":{"en":"float"}},
        "collision": {"type":"float", "semanticType":"measure", "source":"test", "nullable":true, "description":{"en":"f32 marker collision"}}
    });
    let cityjson = serde_json::json!({
        "format":"cityjson",
        "objects":{"Building":{"attributes":{
            "as_text":{"type":"string"}, "as_bool":{"type":"boolean"},
            "as_int":{"type":"number"}, "as_float":{"type":"number"}, "collision":{"type":"number"}
        }}},
        "semanticSurfaces":{}
    });
    let gpkg = serde_json::json!({"format":"gpkg", "containers":[]});
    let tiles = serde_json::json!({
        "format":"ogc3dtiles",
        "tilesets":[{"selector":{"lod":"2.2"},"class":"test_building","properties":{
            "as_text":{"componentType":"STRING"},
            "as_bool":{"componentType":"INT8","encoding":"boolean-integer"},
            "as_int":{"componentType":"INT32"},
            "as_float":{"componentType":"FLOAT32"},
            "collision":{"componentType":"FLOAT32","noData":1.0}
        }}]
    });
    fs::write(
        bundle.join("semantic.json"),
        serde_json::to_vec(&semantic).unwrap(),
    )
    .expect("write semantic catalogue");
    fs::write(
        bundle.join("cityjson.json"),
        serde_json::to_vec(&cityjson).unwrap(),
    )
    .expect("write CityJSON projection");
    fs::write(bundle.join("gpkg.json"), serde_json::to_vec(&gpkg).unwrap())
        .expect("write GeoPackage projection");
    fs::write(
        bundle.join("tiles.json"),
        serde_json::to_vec(&tiles).unwrap(),
    )
    .expect("write Tiles projection");
    let manifest = serde_json::json!({
        "contractVersion":"1.0", "semantic":"semantic.json",
        "projections":{"cityjson":"cityjson.json", "gpkg":"gpkg.json", "ogc3dtiles":"tiles.json"}
    });
    let path = bundle.join("manifest.json");
    fs::write(&path, serde_json::to_vec(&manifest).unwrap()).expect("write attribute manifest");
    path
}

fn write_cityjsonseq_attribute_bundle(prefix: &str) -> PathBuf {
    let bundle = unique_test_dir(prefix);
    let semantic = serde_json::json!({
        "mixed": {"type":"float", "semanticType":"measure", "source":"test", "nullable":true, "description":{"en":"mixed numeric input"}},
        "rounded": {"type":"float", "semanticType":"measure", "source":"test", "nullable":true, "precision":1, "description":{"en":"rounded number"}},
        "large_as_float": {"type":"float", "semanticType":"measure", "source":"test", "nullable":true, "description":{"en":"large integer float conversion"}},
        "exact_float": {"type":"float", "semanticType":"measure", "source":"test", "nullable":true, "description":{"en":"exact integer float conversion"}},
        "category_float": {"type":"float", "semanticType":"category", "source":"test", "nullable":true, "values":{"1.00":{"en":"one"},"2.0":{"en":"two"}}, "description":{"en":"float category"}},
        "category_bool": {"type":"bool", "semanticType":"category", "source":"test", "nullable":true, "values":{"YES":{"en":"yes"},"NO":{"en":"no"}}, "description":{"en":"boolean category"}},
        "array_value": {"type":"array", "semanticType":"collection", "source":"test", "nullable":true, "items":{"type":"int","semanticType":"count","nullable":false,"description":{"en":"array item"}}, "description":{"en":"integer array"}},
        "event_date": {"type":"date", "semanticType":"date", "source":"test", "nullable":true, "valueFormat":"%Y-%m-%d", "description":{"en":"date"}},
        "event_datetime": {"type":"datetime", "semanticType":"date-time", "source":"test", "nullable":true, "valueFormat":"%Y-%m-%dT%H:%M:%S%:z", "description":{"en":"offset datetime"}},
        "required": {"type":"string", "semanticType":"name", "source":"test", "nullable":false, "description":{"en":"required name"}},
        "missing_required": {"type":"string", "semanticType":"name", "source":"test", "nullable":false, "description":{"en":"intentionally absent name"}}
    });
    let attributes = serde_json::json!({
        "mixed":{"type":"number"}, "rounded":{"type":"number"},
        "large_as_float":{"type":"number"}, "exact_float":{"type":"number"},
        "category_float":{"type":"number"}, "category_bool":{"type":"boolean"},
        "array_value":{"type":"array"},
        "event_date":{"type":"string"}, "event_datetime":{"type":"string"}, "required":{"type":"string"},
        "missing_required":{"type":"string"}
    });
    let cityjson = serde_json::json!({
        "format":"cityjson",
        "objects":{"Building":{"attributes":attributes}, "BuildingPart":{"attributes":attributes}},
        "semanticSurfaces":{}
    });
    let gpkg = serde_json::json!({"format":"gpkg", "containers":[]});
    let tiles = serde_json::json!({
        "format":"ogc3dtiles",
        "tilesets":[{"selector":{"lod":"2.2"},"class":"test_building","properties":{}}]
    });
    fs::write(
        bundle.join("semantic.json"),
        serde_json::to_vec(&semantic).unwrap(),
    )
    .expect("write semantic catalogue");
    fs::write(
        bundle.join("cityjson.json"),
        serde_json::to_vec(&cityjson).unwrap(),
    )
    .expect("write CityJSON projection");
    fs::write(bundle.join("gpkg.json"), serde_json::to_vec(&gpkg).unwrap())
        .expect("write GeoPackage projection");
    fs::write(
        bundle.join("tiles.json"),
        serde_json::to_vec(&tiles).unwrap(),
    )
    .expect("write Tiles projection");
    let manifest = serde_json::json!({
        "contractVersion":"1.0", "semantic":"semantic.json",
        "projections":{"cityjson":"cityjson.json", "gpkg":"gpkg.json", "ogc3dtiles":"tiles.json"}
    });
    let path = bundle.join("manifest.json");
    fs::write(&path, serde_json::to_vec(&manifest).unwrap()).expect("write attribute manifest");
    path
}

fn run_tyler(dataset: &Path, output: &Path, args: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_tyler"));
    command.arg(dataset).arg("--output").arg(output);
    for arg in args {
        command.arg(arg);
    }
    let result = command.output().expect("run tyler");

    // Re-emit subprocess stdout/stderr to test process
    // This makes it controlled by cargo test's --show-output / --nocapture
    if !result.stdout.is_empty() {
        println!("{}", String::from_utf8_lossy(&result.stdout));
    }
    if !result.stderr.is_empty() {
        eprintln!("{}", String::from_utf8_lossy(&result.stderr));
    }

    result
}

fn run_tyler_with_rust_log(dataset: &Path, output: &Path, rust_log: &str, args: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_tyler"));
    command.env("RUST_LOG", rust_log);
    command.arg(dataset).arg("--output").arg(output);
    for arg in args {
        command.arg(arg);
    }
    let result = command.output().expect("run tyler");

    // Re-emit subprocess stdout/stderr to test process
    // This makes it controlled by cargo test's --show-output / --nocapture
    if !result.stdout.is_empty() {
        println!("{}", String::from_utf8_lossy(&result.stdout));
    }
    if !result.stderr.is_empty() {
        eprintln!("{}", String::from_utf8_lossy(&result.stderr));
    }

    result
}

fn read_json(path: &Path) -> Value {
    serde_json::from_slice(&fs::read(path).expect("read json file")).expect("parse json file")
}

fn first_content_uri(tile: &Value) -> Option<&str> {
    tile["content"]["uri"].as_str().or_else(|| {
        tile["children"]
            .as_array()
            .and_then(|children| children.iter().find_map(first_content_uri))
    })
}

fn parse_tsv(text: &str) -> Vec<Vec<String>> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .has_headers(false)
        .from_reader(text.as_bytes());
    reader
        .records()
        .map(|record| {
            record
                .expect("parse TSV record")
                .iter()
                .map(ToString::to_string)
                .collect()
        })
        .collect()
}

fn read_json_line_type(line: &str) -> String {
    let value: Value = serde_json::from_str(line).expect("parse json line");
    value["type"]
        .as_str()
        .expect("json line should have a string type")
        .to_string()
}

fn read_glb_json(bytes: &[u8]) -> Value {
    assert!(bytes.len() >= 20, "glb should contain a header");
    assert_eq!(&bytes[0..4], b"glTF");
    assert_eq!(u32::from_le_bytes(bytes[4..8].try_into().unwrap()), 2);

    let declared_length = u32::from_le_bytes(bytes[8..12].try_into().unwrap()) as usize;
    assert_eq!(declared_length, bytes.len());

    let json_length = u32::from_le_bytes(bytes[12..16].try_into().unwrap()) as usize;
    assert_eq!(&bytes[16..20], b"JSON");

    serde_json::from_slice(&bytes[20..20 + json_length]).expect("GLB JSON chunk should parse")
}

fn assert_success(output: &Output, context: &str) {
    assert!(
        output.status.success(),
        "{context} failed: status={:?}\nstdout:\n{}\nstderr:\n{}",
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

fn collect_paths_with_suffix(dir: &Path, suffix: &str, out: &mut Vec<PathBuf>) {
    if let Ok(entries) = fs::read_dir(dir) {
        for entry in entries.flatten() {
            let path = entry.path();
            if path.is_dir() {
                collect_paths_with_suffix(&path, suffix, out);
            } else if path
                .file_name()
                .and_then(|name| name.to_str())
                .is_some_and(|name| name.ends_with(suffix))
            {
                out.push(path);
            }
        }
    }
}

fn assert_gpkg_tile_tables(path: &Path) {
    let tile = rusqlite::Connection::open(path).expect("open tile GeoPackage");
    let tables = tile
        .prepare("SELECT table_name FROM gpkg_contents ORDER BY table_name")
        .expect("prepare tile table query")
        .query_map([], |row| row.get::<_, String>(0))
        .expect("query tile tables")
        .collect::<rusqlite::Result<Vec<_>>>()
        .expect("read tile tables");
    assert!(tables.iter().any(|table| table == "semantics"));
    assert!(tables.iter().any(|table| table == "addresses"));
    assert!(tables.iter().any(|table| table == "cityobject_hierarchy"));
    assert!(tables.iter().any(|table| table == "semantic_hierarchy"));
}

fn suffix_args(label: &str) -> Vec<&str> {
    label
        .strip_prefix('-')
        .map_or_else(Vec::new, |suffix| vec!["--output-suffix", suffix])
}

fn assert_published_files_unchanged(output_dir: &Path, previous: &mut Vec<(PathBuf, Vec<u8>)>) {
    for (path, bytes) in previous.iter() {
        assert_eq!(
            &fs::read(path).expect("previous export still exists"),
            bytes,
            "previous export changed: {}",
            path.display()
        );
    }
    let mut paths = Vec::new();
    collect_paths_with_suffix(output_dir, "", &mut paths);
    *previous = paths
        .into_iter()
        .filter(|path| !path.starts_with(output_dir.join("debug")))
        .map(|path| {
            let bytes = fs::read(&path).expect("read published file");
            (path, bytes)
        })
        .collect();
}

fn assert_full_tile_file_names(root: &Path, paths: &[PathBuf], label: &str) {
    for path in paths {
        let relative = path
            .strip_prefix(root)
            .expect("tile is under tile directory");
        let components = relative
            .components()
            .map(|component| component.as_os_str().to_str().expect("UTF-8 path"))
            .collect::<Vec<_>>();
        assert_eq!(
            components.len(),
            4,
            "unexpected tile path: {}",
            path.display()
        );
        let [level, x, y, file_name] = components.as_slice() else {
            unreachable!("checked tile path component count");
        };
        let prefix = format!("{level}-{x}-");
        let unlabelled = file_name.replace(label, "");
        let file_y = unlabelled
            .strip_prefix(&prefix)
            .and_then(|name| name.split_once('.').map(|(stem, _)| stem))
            .expect("tile filename should include level-x-y");
        assert!(
            !file_y.is_empty() && file_y.chars().all(|digit| digit.is_ascii_digit()),
            "tile filename should contain full numeric tile ID: {}",
            path.display()
        );
        assert_eq!(
            y,
            &file_y,
            "tile files should live in the <level>/<x>/<y> directory: {}",
            path.display()
        );
    }
}

fn assert_tsv_content_paths(output_dir: &Path, rows: &[Vec<String>], label: &str) {
    let tile_id_ix = rows[0]
        .iter()
        .position(|column| column == "tile_id")
        .expect("metadata.tsv should contain tile_id");
    let content_path_ix = rows[0]
        .iter()
        .position(|column| column == "content_path")
        .expect("metadata.tsv should contain content_path");
    for row in rows.iter().skip(1) {
        let mut tile_id = row[tile_id_ix].split('/');
        let level = tile_id.next().expect("tile ID level");
        let x = tile_id.next().expect("tile ID x");
        let y = tile_id.next().expect("tile ID y");
        assert!(tile_id.next().is_none(), "tile_id should be level/x/y");
        assert_eq!(
            row[content_path_ix],
            format!("t/{level}/{x}/{y}/cityobjects{label}.tsv")
        );
        assert!(output_dir.join(&row[content_path_ix]).is_file());
    }
}

fn zero_grid_vertex_counts(path: &Path) {
    let rewritten = fs::read_to_string(path)
        .expect("read grid tsv")
        .lines()
        .enumerate()
        .map(|(index, line)| {
            if index <= 1 || line.trim().is_empty() {
                return line.to_string();
            }
            let mut parts = line.splitn(3, '\t');
            let cell_id = parts.next().expect("cell id");
            let _nr_items = parts.next().expect("nr_items");
            let wkt = parts.next().expect("wkt");
            format!("{cell_id}\t0\t{wkt}")
        })
        .collect::<Vec<_>>()
        .join("\n");
    fs::write(path, format!("{rewritten}\n")).expect("rewrite grid tsv");
}

#[test]
fn debug_dump_data_writes_bincode_and_intermediary_cityjson() {
    let metadata = read_fixture("resources/data/3dbag_x00.city.json");
    let feature = read_fixture("resources/data/3dbag_feature_x71.city.jsonl");
    let dataset = write_ndjson_dataset("debug-dump-data", &metadata, &[feature]);
    let output_dir = unique_test_dir("debug-dump-data-output");

    let output = run_tyler(&dataset, &output_dir, &["--debug-dump-data"]);
    assert_success(&output, "debug dump data run");

    let debug_dir = output_dir.join("debug");
    assert!(debug_dir.join("world.bincode").is_file());
    assert!(debug_dir.join("quadtree.bincode").is_file());
    assert!(debug_dir.join("tiles_results.bincode").is_file());

    let mut cityjson_inputs = Vec::new();
    collect_paths_with_suffix(
        &debug_dir.join("inputs"),
        ".city.jsonl",
        &mut cityjson_inputs,
    );
    assert!(
        !cityjson_inputs.is_empty(),
        "expected intermediary CityJSON dumps under {}",
        debug_dir.join("inputs").display()
    );
}

#[test]
fn format_tsv_writes_tile_tables_and_aggregate_metadata() {
    let metadata = read_fixture("resources/data/3dbag_x00.city.json");
    let feature = read_fixture("resources/data/3dbag_feature_x71.city.jsonl");
    let dataset = write_ndjson_dataset("format-tsv", &metadata, &[feature]);
    let output_dir = unique_test_dir("format-tsv-output");

    let mut previous = Vec::new();
    for label in ["", "-lod2.2", "-LoD_3-v1"] {
        let output = run_tyler(
            &dataset,
            &output_dir,
            &[
                "--format",
                "tsv",
                "--tsv-include-null-rows",
                "--tsv-include-hierarchy",
                "--tsv-include-cityjson-ordinal",
                "--tsv-include-semantics",
            ]
            .into_iter()
            .chain(suffix_args(label))
            .collect::<Vec<_>>(),
        );
        assert_success(&output, "TSV format run");

        let mut cityobject_tables = Vec::new();
        collect_paths_with_suffix(
            &output_dir.join("t"),
            &format!("cityobjects{label}.tsv"),
            &mut cityobject_tables,
        );
        assert!(
            !cityobject_tables.is_empty(),
            "expected CityObject TSV tables under {}",
            output_dir.join("t").display()
        );
        let cityobjects = fs::read_to_string(&cityobject_tables[0]).expect("read cityobjects.tsv");
        let cityobjects_header = cityobjects.lines().next().expect("cityobjects header");
        assert!(cityobjects_header.contains("cityobject_id"));
        assert!(cityobjects_header.contains("cityobject_ix"));
        assert!(!cityobjects_header.contains("parents"));
        assert!(!cityobjects_header.contains("children"));

        let mut cityobject_hierarchy_tables = Vec::new();
        collect_paths_with_suffix(
            &output_dir.join("t"),
            &format!("cityobject_hierarchy{label}.tsv"),
            &mut cityobject_hierarchy_tables,
        );
        assert!(
            !cityobject_hierarchy_tables.is_empty(),
            "expected CityObject hierarchy TSV tables under {}",
            output_dir.join("t").display()
        );
        let cityobject_hierarchy = fs::read_to_string(&cityobject_hierarchy_tables[0])
            .expect("read cityobject_hierarchy.tsv");
        let hierarchy_rows = parse_tsv(&cityobject_hierarchy);
        assert_eq!(hierarchy_rows[0].as_slice(), ["parent_id", "child_id"]);

        let mut semantic_tables = Vec::new();
        collect_paths_with_suffix(
            &output_dir.join("t"),
            &format!("semantics{label}.tsv"),
            &mut semantic_tables,
        );
        assert!(
            !semantic_tables.is_empty(),
            "expected split semantic TSV tables under {}",
            output_dir.join("t").display()
        );

        let aggregate_metadata =
            fs::read_to_string(output_dir.join(format!("metadata{label}.tsv")))
                .expect("read metadata.tsv");
        let metadata_header = aggregate_metadata.lines().next().expect("metadata header");
        assert!(metadata_header.starts_with("tile_id	content_path	geographical_extent	identifier"));
        assert!(metadata_header.contains("geographical_extent"));
        assert!(aggregate_metadata
            .lines()
            .skip(1)
            .any(|line| line.contains("t/")));

        let rows = parse_tsv(&aggregate_metadata);
        assert!(
            rows.len() >= 2,
            "metadata.tsv should contain at least one data row"
        );
        let extent_wkt_ix = rows[0]
            .iter()
            .position(|column| column == "geographical_extent")
            .expect("metadata.tsv should contain geographical_extent");
        assert_tsv_content_paths(&output_dir, &rows, label);
        assert!(
            rows[1][extent_wkt_ix].starts_with("POLYGON(("),
            "geographical_extent should contain polygon WKT"
        );
        assert!(!output_dir.join(".tyler-tsv-metadata").exists());
        assert!(!output_dir
            .join("metadata/cjindex-metadata.city.json")
            .exists());
        assert!(!output_dir.join("tileset.json").exists());
        assert_published_files_unchanged(&output_dir, &mut previous);
    }
}

#[test]
fn format_gpkg_writes_tile_databases_and_aggregate_metadata() {
    let metadata = read_fixture("resources/data/3dbag_x00.city.json");
    let feature = read_fixture("resources/data/3dbag_feature_x71.city.jsonl");
    let dataset = write_ndjson_dataset("format-gpkg", &metadata, &[feature]);
    let output_dir = unique_test_dir("format-gpkg-output");
    let legacy_metadata_dir = output_dir.join(".tyler-gpkg-metadata");
    fs::create_dir_all(&legacy_metadata_dir).expect("create legacy metadata directory");
    fs::write(legacy_metadata_dir.join("fragment.gpkg"), b"stale")
        .expect("write stale metadata fragment");

    let mut previous = Vec::new();
    for label in ["", "-lod2.2", "-LoD_3-v1"] {
        let output = run_tyler(
            &dataset,
            &output_dir,
            &[
                "--format",
                "gpkg",
                "--tiles-dir",
                "tiles",
                "--gpkg-split-lod",
                "--gpkg-include-semantics",
                "--gpkg-include-hierarchy",
                "--gpkg-include-address",
            ]
            .into_iter()
            .chain(suffix_args(label))
            .collect::<Vec<_>>(),
        );
        assert_success(&output, "GeoPackage format run");

        let mut tile_databases = Vec::new();
        collect_paths_with_suffix(
            &output_dir.join("tiles"),
            &format!("{label}.gpkg"),
            &mut tile_databases,
        );
        assert_full_tile_file_names(&output_dir.join("tiles"), &tile_databases, label);
        assert!(
            !tile_databases.is_empty(),
            "expected GeoPackage tiles under {}",
            output_dir.join("tiles").display()
        );
        assert_gpkg_tile_tables(&tile_databases[0]);

        let aggregate_path = output_dir.join(format!("metadata{label}.gpkg"));
        let aggregate = rusqlite::Connection::open(&aggregate_path)
            .expect("open aggregate metadata GeoPackage");
        let rows = aggregate
            .prepare("SELECT tile_id, content_path, geographical_extent FROM metadata ORDER BY id")
            .expect("prepare aggregate query")
            .query_map([], |row| {
                Ok((
                    row.get::<_, String>(0)?,
                    row.get::<_, String>(1)?,
                    row.get::<_, Vec<u8>>(2)?,
                ))
            })
            .expect("query aggregate metadata")
            .collect::<rusqlite::Result<Vec<_>>>()
            .expect("read aggregate metadata");
        assert_ne!(rows, Vec::new());
        assert_eq!(
            rows.len(),
            tile_databases.len(),
            "metadata.gpkg should contain exactly one row per tile GeoPackage"
        );
        for (tile_id, content_path, extent) in rows {
            let mut tile_id_components = tile_id.split('/');
            let level = tile_id_components.next().expect("tile ID level");
            let x = tile_id_components.next().expect("tile ID x");
            let y = tile_id_components.next().expect("tile ID y");
            assert!(
                tile_id_components.next().is_none(),
                "tile_id should be level/x/y"
            );
            assert_eq!(
                content_path,
                format!("tiles/{level}/{x}/{y}/{level}-{x}-{y}{label}.gpkg")
            );
            assert!(output_dir.join(&content_path).is_file());
            assert!(extent.starts_with(b"GP"));
        }
        let geometry_registration: (String, i32) = aggregate
        .query_row(
            "SELECT column_name, srs_id FROM gpkg_geometry_columns WHERE table_name = 'metadata'",
            [],
            |row| Ok((row.get(0)?, row.get(1)?)),
        )
        .expect("read aggregate geometry registration");
        assert_eq!(geometry_registration.0, "geographical_extent");
        assert!(!output_dir.join(".tyler-gpkg-metadata").exists());
        assert!(!output_dir.join("tileset.json").exists());
        assert_published_files_unchanged(&output_dir, &mut previous);
    }
}

/// Issue <https://github.com/3DGI/tyler/issues/137>
#[test]
fn cityjsonfeature_buildingpart_filter_does_not_duplicate_cityobjects() {
    let dataset = unique_test_dir("cityjsonfeature-buildingpart-filter");
    fs::copy(
        repo_path("tests/data/cjindex_cityjsonfeature_alias/source.city.jsonl"),
        dataset.join("source.city.jsonl"),
    )
    .expect("copy CityJSONFeature alias fixture");
    let output_dir = unique_test_dir("cityjsonfeature-buildingpart-filter-output");

    for (format, extension) in [("cityjson", "city.json"), ("obj", "obj")] {
        let output_dir = output_dir.join(format);
        let mut previous = Vec::new();
        for label in ["", "-lod2.2", "-LoD_3-v1"] {
            let output = run_tyler_with_rust_log(
                &dataset,
                &output_dir,
                "debug",
                &[
                    "--format",
                    format,
                    "--color-building-part",
                    "#ff0000",
                    "--object-type",
                    "BuildingPart",
                ]
                .into_iter()
                .chain(suffix_args(label))
                .collect::<Vec<_>>(),
            );
            assert_success(&output, "CityJSON BuildingPart fixture run");

            let stdout = String::from_utf8_lossy(&output.stdout);
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert!(
                !stderr.contains("duplicate CityObject id")
                    && !stdout.contains("duplicate CityObject id"),
                "Tyler should not duplicate CityObjects while filtering the fixture\nstdout:\n{stdout}\nstderr:\n{stderr}"
            );

            let mut cityjson_tiles = Vec::new();
            collect_paths_with_suffix(
                &output_dir.join("t"),
                &format!("{label}.{extension}"),
                &mut cityjson_tiles,
            );
            assert!(
                !cityjson_tiles.is_empty(),
                "expected CityJSON tiles under {}\nstdout:\n{}\nstderr:\n{}",
                output_dir.join("t").display(),
                stdout,
                stderr
            );
            assert_full_tile_file_names(&output_dir.join("t"), &cityjson_tiles, label);
            assert_published_files_unchanged(&output_dir, &mut previous);
        }
    }
    for suffix in ["", "bad/path", "bad name", "lód2"] {
        let invalid_output = output_dir.join("invalid");
        let arg = format!("--output-suffix={suffix}");
        let result = run_tyler(&dataset, &invalid_output, &[&arg]);
        assert!(!result.status.success());
        assert!(
            !invalid_output.exists(),
            "invalid suffix must fail before output creation"
        );
    }
}

fn assert_cityjsonseq_debug_output(dataset: &Path, output_dir: &Path) {
    let mut previous = Vec::new();
    for label in ["", "-lod2.2", "-LoD_3-v1"] {
        let output = run_tyler(
            dataset,
            output_dir,
            &[
                "--format",
                "cityjsonseq",
                "--tiles-dir",
                "tiles",
                "--debug-dump-data",
            ]
            .into_iter()
            .chain(suffix_args(label))
            .collect::<Vec<_>>(),
        );
        assert_success(&output, "CityJSONSeq format run");
        let mut output_streams = Vec::new();
        collect_paths_with_suffix(
            output_dir.join("tiles").as_path(),
            &format!("{label}.city.jsonl"),
            &mut output_streams,
        );
        assert_full_tile_file_names(&output_dir.join("tiles"), &output_streams, label);
        assert!(
            !output_streams.is_empty(),
            "expected CityJSONSeq output streams"
        );
        let mut debug_streams = Vec::new();
        collect_paths_with_suffix(
            &output_dir.join("debug/inputs"),
            ".city.jsonl",
            &mut debug_streams,
        );
        assert!(
            !debug_streams.is_empty(),
            "expected debug CityJSONSeq streams"
        );
        assert_full_tile_file_names(&output_dir.join("debug/inputs"), &debug_streams, "");
        let read_types = |path: &Path| {
            fs::read_to_string(path)
                .expect("read CityJSONSeq stream")
                .lines()
                .filter(|line| !line.trim().is_empty())
                .map(read_json_line_type)
                .collect::<Vec<_>>()
        };
        let output_types = read_types(&output_streams[0]);
        assert_eq!(output_types, read_types(&debug_streams[0]));
        assert_eq!(output_types.first().map(String::as_str), Some("CityJSON"));
        assert!(output_types.iter().any(|kind| kind == "CityJSONFeature"));
        assert!(!output_dir.join("tileset.json").exists());
        assert_published_files_unchanged(output_dir, &mut previous);
    }
}

fn schema_cityjsonseq_dataset(metadata: &str) -> (PathBuf, PathBuf) {
    let synthetic_features = [
        serde_json::json!({
            "type":"CityJSONFeature", "id":"feature-one",
            "CityObjects":{
                "parent-one":{"type":"Building","attributes":{"required":"inherited-one"},"children":["building-one"]},
                "building-one":{"type":"BuildingPart","parents":["parent-one"],"attributes":{
                    "mixed":"12.0", "rounded":1.25, "large_as_float":9_007_199_254_740_993_u64,
                    "exact_float":18_014_398_509_481_984_u64, "category_float":1.0, "category_bool":"YES",
                    "array_value":[1,null,3], "event_date":"2024-02-31"
                },"geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2],[0,2,3]]]}]}
            },
            "vertices":[[0,0,0],[4,0,0],[4,4,0],[0,4,0]]
        }),
        serde_json::json!({
            "type":"CityJSONFeature", "id":"feature-two",
            "CityObjects":{
                "parent-two":{"type":"Building","attributes":{"required":"inherited-two"},"children":["building-two"]},
                "building-two":{"type":"BuildingPart","parents":["parent-two"],"attributes":{
                    "mixed":"not-a-number", "rounded":1.75, "large_as_float":2,
                    "exact_float":3.0, "category_float":2.0, "category_bool":"true",
                    "array_value":"[1,2]", "event_date":"2024-02-29", "required":"child-value"
                },"geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2],[0,2,3]]]}]}
            },
            "vertices":[[1_000_000,0,0],[1_000_004,0,0],[1_000_004,4,0],[1_000_000,4,0]]
        }),
    ]
    .map(|mut feature| {
        let object_id = if feature["CityObjects"].get("building-one").is_some() { "building-one" } else { "building-two" };
        let attributes = feature["CityObjects"][object_id]["attributes"].as_object_mut().expect("BuildingPart attributes");
        for index in 0..101 { attributes.insert(format!("unlisted_{index:03}"), serde_json::json!(index)); }
        if object_id == "building-one" {
            attributes.insert("event_datetime".to_string(), serde_json::json!("2024-01-02T03:04:05+02:30"));
        }
        feature.to_string()
    });
    let dataset = write_ndjson_dataset(
        "cityjsonseq-attribute-fallback",
        metadata,
        &synthetic_features,
    );
    let manifest = write_cityjsonseq_attribute_bundle("cityjsonseq-attribute-fallback-bundle");
    (dataset, manifest)
}

fn read_schema_cityjsonseq_attributes(
    output_dir: &Path,
) -> std::collections::BTreeMap<String, serde_json::Map<String, Value>> {
    let mut streams = Vec::new();
    collect_paths_with_suffix(&output_dir.join("t"), ".city.jsonl", &mut streams);
    assert!(
        !streams.is_empty(),
        "expected schema-driven CityJSONSeq output"
    );
    assert!(
        streams.len() >= 2,
        "widely separated features should produce multiple tiles"
    );
    let mut attributes_by_id = std::collections::BTreeMap::new();
    for stream in streams {
        for line in fs::read_to_string(stream)
            .expect("read schema-driven CityJSONSeq")
            .lines()
            .filter(|line| !line.trim().is_empty())
        {
            let value: Value = serde_json::from_str(line).expect("parse CityJSONSeq item");
            if value["type"] != "CityJSONFeature" {
                continue;
            }
            let Some(objects) = value["CityObjects"].as_object() else {
                continue;
            };
            for (id, object) in objects {
                if let Some(attributes) = object["attributes"].as_object() {
                    attributes_by_id.insert(id.clone(), attributes.clone());
                }
            }
        }
    }
    attributes_by_id
}

fn assert_schema_cityjsonseq_attributes(
    attributes: &std::collections::BTreeMap<String, serde_json::Map<String, Value>>,
) {
    assert_eq!(
        attributes["building-one"]["mixed"], "12.0",
        "invalid data must preserve the field's original values"
    );
    assert_eq!(attributes["building-two"]["mixed"], "not-a-number");
    assert_eq!(attributes["building-one"]["required"], "inherited-one");
    assert_eq!(
        attributes["building-two"]["required"], "child-value",
        "child values take precedence over inheritance"
    );
    assert_eq!(attributes["building-one"]["rounded"], 1.2);
    assert_eq!(attributes["building-two"]["rounded"], 1.8);
    assert_eq!(
        attributes["building-one"]["large_as_float"],
        9_007_199_254_740_993_u64
    );
    assert_eq!(attributes["building-two"]["large_as_float"], 2);
    assert_eq!(
        attributes["building-one"]["exact_float"].as_f64(),
        Some(18_014_398_509_481_984_f64)
    );
    assert_eq!(
        attributes["building-one"]["category_float"].as_f64(),
        Some(1.0)
    );
    assert_eq!(attributes["building-two"]["category_bool"], true);
    assert_eq!(
        attributes["building-one"]["array_value"],
        serde_json::json!([1, null, 3])
    );
    assert_eq!(
        attributes["building-two"]["array_value"], "[1,2]",
        "JSON-looking text is not decoded as an array"
    );
    assert_eq!(attributes["building-one"]["event_date"], "2024-02-31");
    assert_eq!(
        attributes["building-one"]["event_datetime"],
        "2024-01-02T03:04:05+02:30"
    );
}

fn assert_schema_cityjsonseq_diagnostics(output: &Output) {
    let diagnostics = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    for category in ["invalid_temporal", "nullable_absent", "null_item"] {
        assert!(
            diagnostics.contains(category),
            "expected {category} diagnostic, got:\n{diagnostics}"
        );
    }
    assert!(
        !diagnostics.contains("unlisted_category"),
        "normalized categories should match, got:\n{diagnostics}"
    );
}

#[test]
fn format_cityjsonseq_writes_feature_stream_tiles_matching_debug_shape() {
    let metadata = read_fixture("resources/data/3dbag_x00.city.json");
    let feature = read_fixture("resources/data/3dbag_feature_x71.city.jsonl");
    let dataset = write_ndjson_dataset("format-cityjsonseq", &metadata, &[feature]);
    let output_dir = unique_test_dir("format-cityjsonseq-output");
    assert_cityjsonseq_debug_output(&dataset, &output_dir);

    let (schema_dataset, manifest) = schema_cityjsonseq_dataset(&metadata);
    let schema_output = unique_test_dir("cityjsonseq-attribute-fallback-output");
    let output = run_tyler_with_rust_log(
        &schema_dataset,
        &schema_output,
        "warn",
        &[
            "--format",
            "cityjsonseq",
            "--object-type",
            "BuildingPart",
            "--include-parent-attributes",
            "--attribute-specification",
            manifest.to_str().expect("manifest path"),
            "--verbose",
            "--qtree-capacity",
            "1",
        ],
    );
    assert_success(&output, "CityJSONSeq attribute fallback run");
    assert_schema_cityjsonseq_attributes(&read_schema_cityjsonseq_attributes(&schema_output));
    assert_schema_cityjsonseq_diagnostics(&output);
}

#[test]
fn debug_dump_grid_and_grid_features_write_tsv_exports() {
    let metadata = read_fixture("resources/data/3dbag_x00.city.json");
    let feature = read_fixture("resources/data/3dbag_feature_x71.city.jsonl");
    let dataset = write_ndjson_dataset("debug-dump-grid", &metadata, &[feature]);
    let output_dir = unique_test_dir("debug-dump-grid-output");

    let output = run_tyler(
        &dataset,
        &output_dir,
        &[
            "--debug-dump-grid",
            "--debug-dump-grid-features",
            "--qtree-capacity",
            "1",
        ],
    );
    assert_success(&output, "debug dump grid run");

    let debug_dir = output_dir.join("debug");
    assert!(debug_dir.join("grid.tsv").is_file());
    assert!(debug_dir.join("features.tsv").is_file());
    assert!(debug_dir.join("quadtree_level-0.tsv").is_file());
    assert!(debug_dir.join("tileset_level-0.tsv").is_file());
}

#[test]
fn debug_load_grid_uses_loaded_grid_for_quadtree_computation() {
    let metadata = read_fixture("resources/data/3dbag_x00.city.json");
    let feature = read_fixture("resources/data/3dbag_feature_x71.city.jsonl");
    let dataset = write_ndjson_dataset("debug-load-grid", &metadata, &[feature]);

    let seeded_output = unique_test_dir("debug-load-grid-seeded");
    let output = run_tyler(
        &dataset,
        &seeded_output,
        &[
            "--debug-dump-grid",
            "--debug-dump-grid-features",
            "--qtree-capacity",
            "1",
        ],
    );
    assert_success(&output, "seed grid dump run");

    let seeded_tileset = read_json(&seeded_output.join("tileset.json"));
    assert!(
        seeded_tileset["root"]["children"].is_array(),
        "baseline run should split the quadtree"
    );

    let replay_grid_dir = unique_test_dir("debug-load-grid-replay");
    let replay_grid = replay_grid_dir.join("grid.tsv");
    fs::copy(seeded_output.join("debug").join("grid.tsv"), &replay_grid).expect("copy grid");
    fs::copy(
        seeded_output.join("debug").join("features.tsv"),
        replay_grid_dir.join("features.tsv"),
    )
    .expect("copy features");
    zero_grid_vertex_counts(&replay_grid);

    let replay_output = unique_test_dir("debug-load-grid-output");
    let output = run_tyler(
        &dataset,
        &replay_output,
        &[
            "--debug-load-grid",
            replay_grid.to_str().expect("utf8 replay grid path"),
            "--debug-dump-grid",
            "--qtree-capacity",
            "1",
        ],
    );
    assert_success(&output, "debug load grid replay run");

    let replay_tileset = read_json(&replay_output.join("tileset.json"));
    assert!(
        replay_tileset["root"].get("children").is_none(),
        "loaded zero-count grid should collapse the quadtree to the root tile"
    );

    let mut quadtree_levels = Vec::new();
    collect_paths_with_suffix(&replay_output.join("debug"), ".tsv", &mut quadtree_levels);
    let quadtree_level_files = quadtree_levels
        .into_iter()
        .filter(|path| {
            path.file_name()
                .and_then(|name| name.to_str())
                .is_some_and(|name| name.starts_with("quadtree_level-"))
        })
        .collect::<Vec<_>>();
    assert_eq!(
        quadtree_level_files.len(),
        1,
        "expected the loaded grid to produce a single-level quadtree"
    );
}

#[test]
fn debug_3dtiles_tileset_only_skips_glb_conversion() {
    let dataset = unique_test_dir("debug-3dtiles-tileset");
    fs::copy(
        "cityjson-convert/tests/data/multi_feature_types.city.jsonl",
        dataset.join("multi_feature_types.city.jsonl"),
    )
    .unwrap();
    let output_dir = unique_test_dir("debug-tileset-only-output");

    let mut previous = Vec::new();
    for label in ["", "-lod2.2", "-LoD_3-v1"] {
        let output = run_tyler(
            &dataset,
            &output_dir,
            &[
                "--debug-3dtiles-tileset-only",
                "--3dtiles-implicit",
                "--tiles-dir",
                "tiles",
                "--qtree-capacity",
                "1",
            ]
            .into_iter()
            .chain(suffix_args(label))
            .collect::<Vec<_>>(),
        );
        assert_success(&output, "tileset-only run");

        assert!(output_dir.join(format!("tileset{label}.json")).is_file());
        let tileset = read_json(&output_dir.join(format!("tileset{label}.json")));
        assert_eq!(
            first_content_uri(&tileset["root"]),
            Some(format!("tiles/{{level}}/{{x}}/{{y}}/{{level}}-{{x}}-{{y}}{label}.glb").as_str())
        );
        assert!(
            !output_dir.join("tiles").exists(),
            "tileset-only mode should skip GLB tile output"
        );
        for stem in ["tileset", "tileset_unpruned"] {
            let manifest = read_json(&output_dir.join(format!("{stem}{label}.json")));
            let directory = if stem == "tileset" {
                "subtrees"
            } else {
                "subtrees_unpruned"
            };
            let template = manifest["root"]["implicitTiling"]["subtrees"]["uri"]
                .as_str()
                .expect("subtree URI");
            assert_eq!(
                template,
                format!("{directory}/{{level}}/{{x}}/{{y}}{label}.subtree")
            );
            let path = output_dir.join(
                template
                    .replace("{level}", "0")
                    .replace("{x}", "0")
                    .replace("{y}", "0"),
            );
            assert!(fs::read(path)
                .expect("subtree should resolve")
                .starts_with(b"subt"));
        }
        assert_published_files_unchanged(&output_dir, &mut previous);
    }
}

fn assert_tileset_attribute_schema(output_dir: &Path, tileset: &Value, label: &str) {
    let uri = first_content_uri(&tileset["root"]).expect("explicit tileset content URI");
    let glb_path = output_dir.join(uri);
    assert_full_tile_file_names(
        &output_dir.join("t"),
        std::slice::from_ref(&glb_path),
        label,
    );
    assert!(output_dir
        .join(format!("tileset_unpruned{label}.json"))
        .is_file());
    assert_eq!(
        glb_path
            .strip_prefix(output_dir)
            .expect("GLB path under output directory")
            .to_string_lossy()
            .replace('\\', "/"),
        uri
    );
    let bytes = fs::read(glb_path).expect("read glb");
    let glb = read_glb_json(&bytes);
    let properties = glb["extensions"]["EXT_structural_metadata"]["schema"]["classes"]
        ["test_building"]["properties"]
        .as_object()
        .expect("structural metadata schema should exist");
    assert_eq!(properties.len(), 5);
    assert_eq!(properties["as_text"]["type"].as_str(), Some("STRING"));
    assert_eq!(properties["as_bool"]["type"].as_str(), Some("SCALAR"));
    assert_eq!(
        properties["as_bool"]["componentType"].as_str(),
        Some("INT8")
    );
    assert_eq!(
        properties["as_bool"]["extras"]["encoding"],
        "boolean-integer"
    );
    assert_eq!(
        properties["as_int"]["componentType"].as_str(),
        Some("INT32")
    );
    assert_eq!(
        properties["as_float"]["componentType"].as_str(),
        Some("FLOAT32")
    );
    assert_eq!(properties["collision"]["type"].as_str(), Some("STRING"));
    assert_eq!(properties["collision"]["noData"], "null");
    assert_eq!(properties["collision"]["extras"]["encoding"], "json");
    assert!(!properties.contains_key("ignored"));
    assert_boolean_integer_values(&bytes, &glb);
}

fn assert_boolean_integer_values(bytes: &[u8], glb: &Value) {
    let json_chunk_length = usize::try_from(u32::from_le_bytes(
        bytes[12..16].try_into().expect("JSON length"),
    ))
    .expect("JSON chunk length fits usize");
    let bin_chunk_header = 20 + json_chunk_length;
    assert_eq!(&bytes[bin_chunk_header + 4..bin_chunk_header + 8], b"BIN\0");
    let binary = &bytes[bin_chunk_header + 8..];
    let bool_values_view = usize::try_from(
        glb["extensions"]["EXT_structural_metadata"]["propertyTables"][0]["properties"]["as_bool"]
            ["values"]
            .as_u64()
            .expect("boolean-integer buffer view"),
    )
    .expect("buffer view index fits usize");
    let bool_view = &glb["bufferViews"][bool_values_view];
    let bool_offset = usize::try_from(bool_view["byteOffset"].as_u64().unwrap_or(0))
        .expect("buffer offset fits usize");
    let bool_length = usize::try_from(
        bool_view["byteLength"]
            .as_u64()
            .expect("boolean byte length"),
    )
    .expect("buffer length fits usize");
    let end = bool_offset
        .checked_add(bool_length)
        .expect("boolean buffer range does not overflow");
    let mut values = binary
        .get(bool_offset..end)
        .expect("boolean values buffer range")
        .to_vec();
    values.sort_unstable();
    assert_eq!(
        values,
        [0, 1],
        "boolean-integer encoding should emit 0 and 1"
    );
}

fn assert_attribute_specification_preflight(
    dataset: &Path,
    output_dir: &Path,
    manifest: &Path,
    previous: &[(PathBuf, Vec<u8>)],
) {
    let conflict = run_tyler(
        dataset,
        output_dir,
        &[
            "--attribute-specification",
            manifest.to_str().expect("manifest path"),
            "--attribute-tileset",
            "2.2",
            "--3dtiles-metadata-class",
            "citymodel",
            "--output-suffix",
            "class-conflict",
        ],
    );
    assert!(
        !conflict.status.success(),
        "conflicting metadata class must fail"
    );
    assert!(String::from_utf8_lossy(&conflict.stderr).contains("conflict"));
    for (path, bytes) in previous {
        assert_eq!(
            fs::read(path).expect("existing export remains readable"),
            *bytes
        );
    }
    let malformed_manifest = manifest
        .parent()
        .expect("bundle parent")
        .join("bad-manifest.json");
    fs::write(&malformed_manifest, r#"{"contractVersion":"2.0","semantic":"semantic.json","projections":{"cityjson":"cityjson.json","gpkg":"gpkg.json","ogc3dtiles":"tiles.json"}}"#)
        .expect("write malformed manifest");
    let malformed = run_tyler(
        dataset,
        output_dir,
        &[
            "--attribute-specification",
            malformed_manifest.to_str().expect("manifest path"),
            "--attribute-tileset",
            "2.2",
            "--output-suffix",
            "bad-manifest",
        ],
    );
    assert!(
        !malformed.status.success(),
        "unsupported manifest contract must fail"
    );
    assert!(String::from_utf8_lossy(&malformed.stderr).contains("contract version"));
    assert!(!output_dir.join("tileset-bad-manifest.json").exists());
    let legacy = run_tyler(dataset, output_dir, &["--object-attributes", "name:string"]);
    assert!(
        !legacy.status.success(),
        "removed --object-attributes flag must be rejected"
    );
    assert!(String::from_utf8_lossy(&legacy.stderr).contains("unexpected argument"));
}

#[test]
fn manifest_attribute_specification_controls_glb_metadata_schema() {
    let metadata = read_fixture("resources/data/3dbag_x00.city.json");
    let feature = serde_json::json!({
        "type": "CityJSONFeature",
        "id": "attribute-types",
        "transform": {
            "scale": [1.0, 1.0, 1.0],
            "translate": [0.0, 0.0, 0.0]
        },
        "CityObjects": {
            "building": {
                "type": "Building",
                "attributes": {
                    "as_text": 7,
                    "as_bool": "true",
                    "as_int": 9.0,
                    "as_float": 3,
                    "collision": 1.000_000_01,
                    "ignored": "drop-me"
                },
                "geometry": [{
                    "type": "MultiSurface",
                    "lod": "1",
                    "boundaries": [[[0, 1, 2], [0, 2, 3]]]
                }]
            },
            "building-missing-collision": {
                "type":"Building",
                "attributes":{"as_text":"second", "as_bool":false, "as_int":10, "as_float":4},
                "geometry":[{"type":"MultiSurface","lod":"1","boundaries":[[[0,1,2],[0,2,3]]]}]
            }
        },
        "vertices": [
            [0, 0, 0],
            [4, 0, 0],
            [4, 4, 0],
            [0, 4, 0]
        ]
    })
    .to_string();
    let dataset = write_ndjson_dataset("attribute-specification", &metadata, &[feature]);
    let output_dir = unique_test_dir("attribute-specification-output");
    let manifest = write_attribute_bundle("attribute-specification-bundle");

    let mut previous = Vec::new();
    for label in ["", "-lod2.2", "-LoD_3-v1"] {
        let output = run_tyler(
            &dataset,
            &output_dir,
            &[
                "--object-type",
                "Building",
                "--attribute-specification",
                manifest.to_str().expect("manifest path"),
                "--attribute-tileset",
                "2.2",
            ]
            .into_iter()
            .chain(suffix_args(label))
            .collect::<Vec<_>>(),
        );
        assert_success(&output, "object attributes run");

        let tileset = read_json(&output_dir.join(format!("tileset{label}.json")));
        assert_tileset_attribute_schema(&output_dir, &tileset, label);
        assert_published_files_unchanged(&output_dir, &mut previous);
    }
    assert_attribute_specification_preflight(&dataset, &output_dir, &manifest, &previous);
}

#[test]
fn object_type_building_single_tile_tileset_keeps_positive_root_geometric_error() {
    let metadata = read_fixture("resources/data/3dbag_x00.city.json");
    let feature = serde_json::json!({
        "type": "CityJSONFeature",
        "id": "single-building",
        "transform": {
            "scale": [1.0, 1.0, 1.0],
            "translate": [0.0, 0.0, 0.0]
        },
        "CityObjects": {
            "building": {
                "type": "Building",
                "attributes": {
                    "name": "Single building"
                },
                "geometry": [{
                    "type": "MultiSurface",
                    "lod": "1",
                    "boundaries": [[[0, 1, 2], [0, 2, 3]]]
                }]
            }
        },
        "vertices": [
            [0, 0, 0],
            [4, 0, 0],
            [4, 4, 0],
            [0, 4, 0]
        ]
    })
    .to_string();
    let dataset = write_ndjson_dataset("object-type-building-single", &metadata, &[feature]);
    let output_dir = unique_test_dir("object-type-building-single-output");

    let output = run_tyler(&dataset, &output_dir, &["--object-type", "Building"]);
    assert_success(&output, "single building tileset run");

    let tileset = read_json(&output_dir.join("tileset.json"));
    let root = &tileset["root"];
    assert!(root["content"].is_object(), "root tile should keep content");
    assert!(
        root.get("children").is_none(),
        "single-building dataset should produce a single root tile"
    );
    let root_geometric_error = root["geometricError"]
        .as_f64()
        .expect("root geometricError should be numeric");
    assert!(
        root_geometric_error.abs() <= f64::EPSILON,
        "root tile geometricError can remain zero"
    );
    let tileset_geometric_error = tileset["geometricError"]
        .as_f64()
        .expect("tileset geometricError should be numeric");
    assert!(
        tileset_geometric_error > 0.0,
        "tileset geometricError should stay positive for a single-tile tileset"
    );
    assert!(tileset_geometric_error > f64::EPSILON);

    let unpruned_tileset = read_json(&output_dir.join("tileset_unpruned.json"));
    let unpruned_root = &unpruned_tileset["root"];
    assert!(unpruned_root["content"].is_object());
    let unpruned_root_geometric_error = unpruned_root["geometricError"]
        .as_f64()
        .expect("unpruned root geometricError should be numeric");
    assert!(
        unpruned_root_geometric_error.abs() <= f64::EPSILON,
        "unpruned root geometricError can remain zero"
    );
    let unpruned_tileset_geometric_error = unpruned_tileset["geometricError"]
        .as_f64()
        .expect("unpruned tileset geometricError should be numeric");
    assert!(
        unpruned_tileset_geometric_error > 0.0,
        "unpruned tileset geometricError should stay positive"
    );
    assert!(unpruned_tileset_geometric_error > f64::EPSILON);
}
