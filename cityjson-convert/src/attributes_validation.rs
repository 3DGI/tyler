//! Strict parsing and cross-document validation for attribute specifications.

use std::collections::{BTreeMap, HashMap, HashSet};

use anyhow::{bail, ensure, Context, Result};
use chrono::format::{Item, StrftimeItems};
use serde_json::Value;

/// Parse JSON while rejecting duplicate keys at every object depth.
pub(super) fn parse_json(bytes: &[u8]) -> Result<Value> {
    let mut scanner = JsonScanner { bytes, cursor: 0 };
    scanner
        .value(0)
        .context("invalid JSON or duplicate object key")?;
    scanner.whitespace();
    ensure!(
        scanner.cursor == bytes.len(),
        "trailing data after JSON value"
    );
    serde_json::from_slice(bytes).context("invalid JSON")
}

struct JsonScanner<'a> {
    bytes: &'a [u8],
    cursor: usize,
}

impl JsonScanner<'_> {
    fn whitespace(&mut self) {
        while self
            .bytes
            .get(self.cursor)
            .is_some_and(u8::is_ascii_whitespace)
        {
            self.cursor += 1;
        }
    }

    fn value(&mut self, depth: usize) -> Result<()> {
        ensure!(depth <= 128, "JSON nesting exceeds maximum depth 128");
        self.whitespace();
        match self.bytes.get(self.cursor).copied() {
            Some(b'{') => self.object(depth),
            Some(b'[') => self.array(depth),
            Some(b'"') => self.string().map(|_| ()),
            Some(b't') => self.literal(b"true"),
            Some(b'f') => self.literal(b"false"),
            Some(b'n') => self.literal(b"null"),
            Some(b'-' | b'0'..=b'9') => self.number(),
            _ => bail!("expected a JSON value at byte {}", self.cursor),
        }
    }

    fn object(&mut self, depth: usize) -> Result<()> {
        self.cursor += 1;
        self.whitespace();
        let mut keys = HashSet::new();
        if self.consume(b'}') {
            return Ok(());
        }
        loop {
            self.whitespace();
            ensure!(
                self.bytes.get(self.cursor) == Some(&b'"'),
                "expected object key"
            );
            let key = self.string()?;
            ensure!(
                keys.insert(key.clone()),
                "duplicate JSON object key {key:?}"
            );
            self.whitespace();
            ensure!(self.consume(b':'), "expected ':' after object key");
            self.value(depth + 1)?;
            self.whitespace();
            if self.consume(b'}') {
                return Ok(());
            }
            ensure!(self.consume(b','), "expected ',' in object");
        }
    }

    fn array(&mut self, depth: usize) -> Result<()> {
        self.cursor += 1;
        self.whitespace();
        if self.consume(b']') {
            return Ok(());
        }
        loop {
            self.value(depth + 1)?;
            self.whitespace();
            if self.consume(b']') {
                return Ok(());
            }
            ensure!(self.consume(b','), "expected ',' in array");
        }
    }

    fn string(&mut self) -> Result<String> {
        let start = self.cursor;
        self.cursor += 1;
        while let Some(byte) = self.bytes.get(self.cursor).copied() {
            self.cursor += 1;
            match byte {
                b'"' => return Ok(serde_json::from_slice(&self.bytes[start..self.cursor])?),
                b'\\' => {
                    ensure!(self.cursor < self.bytes.len(), "unfinished string escape");
                    self.cursor += 1;
                }
                0..=0x1f => bail!("control byte in JSON string"),
                _ => {}
            }
        }
        bail!("unterminated JSON string")
    }

    fn number(&mut self) -> Result<()> {
        let start = self.cursor;
        while self
            .bytes
            .get(self.cursor)
            .is_some_and(|b| matches!(b, b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9'))
        {
            self.cursor += 1;
        }
        let _: serde_json::Number = serde_json::from_slice(&self.bytes[start..self.cursor])?;
        Ok(())
    }

    fn literal(&mut self, literal: &[u8]) -> Result<()> {
        ensure!(
            self.bytes[self.cursor..].starts_with(literal),
            "invalid JSON literal"
        );
        self.cursor += literal.len();
        Ok(())
    }

    fn consume(&mut self, byte: u8) -> bool {
        if self.bytes.get(self.cursor) == Some(&byte) {
            self.cursor += 1;
            true
        } else {
            false
        }
    }
}

/// Validate the semantic catalogue and all supplied format projections.
/// Projection values are keyed by their manifest format name.
pub(super) fn validate_bundle(
    semantic: &Value,
    projections: &BTreeMap<String, Value>,
) -> Result<()> {
    ensure!(semantic.is_object(), "semantic catalogue must be an object");
    ensure!(
        !projections.is_empty(),
        "at least one projection is required"
    );
    let mut definitions = HashMap::new();
    for (name, definition) in semantic
        .as_object()
        .context("semantic catalogue must be an object")?
    {
        ensure!(
            !name.trim().is_empty(),
            "semantic attribute names must not be empty"
        );
        validate_semantic(name, definition, &mut definitions, true)?;
    }
    for (format, projection) in projections {
        ensure!(
            matches!(format.as_str(), "cityjson" | "gpkg" | "ogc3dtiles"),
            "unsupported projection format {format:?}"
        );
        ensure!(
            projection.get("format").and_then(Value::as_str) == Some(format),
            "projection map key {format:?} does not match its format field"
        );
        match format.as_str() {
            "cityjson" => validate_cityjson(projection, &definitions)?,
            "gpkg" => validate_gpkg(projection, &definitions)?,
            "ogc3dtiles" => validate_tiles(projection, &definitions)?,
            _ => unreachable!(),
        }
    }
    Ok(())
}

#[derive(Clone)]
struct Semantic {
    kind: String,
    items: Option<Box<Semantic>>,
}

fn validate_semantic(
    name: &str,
    value: &Value,
    out: &mut HashMap<String, Semantic>,
    attribute: bool,
) -> Result<Semantic> {
    let obj = object(value, &format!("semantic definition {name}"))?;
    let kind = validate_semantic_fields(name, obj, attribute)?;
    validate_semantic_value_rules(name, obj, kind)?;
    let items = validate_semantic_items(name, obj, kind, out)?;
    validate_semantic_categories(name, obj, kind, value)?;
    let semantic = Semantic {
        kind: kind.to_owned(),
        items,
    };
    if attribute {
        out.insert(name.to_owned(), semantic.clone());
    }
    Ok(semantic)
}

fn validate_semantic_fields<'a>(
    name: &str,
    obj: &'a serde_json::Map<String, Value>,
    attribute: bool,
) -> Result<&'a str> {
    let allowed = if attribute {
        &[
            "type",
            "description",
            "semanticType",
            "source",
            "nullable",
            "unit",
            "precision",
            "scale",
            "valueFormat",
            "values",
            "items",
        ][..]
    } else {
        &[
            "type",
            "description",
            "semanticType",
            "nullable",
            "unit",
            "precision",
            "scale",
            "valueFormat",
            "values",
            "items",
        ][..]
    };
    check_keys(obj, allowed, name)?;
    let kind = required_string(obj, "type", name)?;
    ensure!(
        matches!(
            kind,
            "int" | "float" | "bool" | "string" | "date" | "datetime" | "array"
        ),
        "{name}: unsupported semantic type {kind:?}"
    );
    obj.get("nullable")
        .and_then(Value::as_bool)
        .with_context(|| format!("{name}: `nullable` must be a required boolean"))?;
    ensure!(
        obj.get("semanticType")
            .and_then(Value::as_str)
            .is_some_and(|s| !s.is_empty()),
        "{name}: `semanticType` must be a non-empty string"
    );
    if attribute {
        ensure!(
            obj.get("source")
                .and_then(Value::as_str)
                .is_some_and(|s| !s.is_empty()),
            "{name}: `source` must be a non-empty string"
        );
    }
    validate_text_map(
        obj.get("description").context("description is required")?,
        &format!("{name}.description"),
    )?;
    for field in ["unit", "scale"] {
        if let Some(value) = obj.get(field) {
            validate_text_map(value, &format!("{name}.{field}"))?;
        }
    }
    if let Some(value_format) = obj.get("valueFormat") {
        ensure!(
            value_format.is_string(),
            "{name}: `valueFormat` must be a string when present"
        );
    }
    Ok(kind)
}

fn validate_semantic_value_rules(
    name: &str,
    obj: &serde_json::Map<String, Value>,
    kind: &str,
) -> Result<()> {
    if let Some(precision) = obj.get("precision") {
        ensure!(
            kind == "float",
            "{name}: precision is only valid for float values"
        );
        let precision = precision
            .as_u64()
            .context("precision must be an integer from 0 through 17")?;
        ensure!(
            precision <= 17,
            "{name}: precision must be from 0 through 17"
        );
    }
    if matches!(kind, "date" | "datetime") {
        let format = obj
            .get("valueFormat")
            .and_then(Value::as_str)
            .context("temporal attributes require a string valueFormat")?;
        ensure!(
            !format.is_empty(),
            "{name}: temporal valueFormat must not be empty"
        );
        ensure!(
            !StrftimeItems::new(format).any(|item| matches!(item, Item::Error)),
            "{name}: invalid Chrono/strftime valueFormat {format:?}"
        );
    }
    Ok(())
}

fn validate_semantic_items(
    name: &str,
    obj: &serde_json::Map<String, Value>,
    kind: &str,
    out: &mut HashMap<String, Semantic>,
) -> Result<Option<Box<Semantic>>> {
    if kind != "array" {
        ensure!(
            !obj.contains_key("items"),
            "{name}: non-array semantic definitions cannot have items"
        );
        return Ok(None);
    }
    let item = obj
        .get("items")
        .context("array semantic definitions require items")?;
    Ok(Some(Box::new(validate_semantic(
        &format!("{name}[]"),
        item,
        out,
        false,
    )?)))
}

fn validate_semantic_categories(
    name: &str,
    obj: &serde_json::Map<String, Value>,
    kind: &str,
    definition: &Value,
) -> Result<()> {
    let Some(values) = obj.get("values") else {
        return Ok(());
    };
    ensure!(
        matches!(
            kind,
            "string" | "int" | "float" | "bool" | "date" | "datetime"
        ),
        "{name}: categorical values require a scalar semantic type"
    );
    let values = object(values, &format!("{name}.values"))?;
    let mut parsed = HashSet::new();
    for (key, description) in values {
        validate_text_map(description, &format!("{name}.values.{key}"))?;
        let canonical = crate::attributes::canonical_category_key(key, definition)
            .with_context(|| format!("{name}: invalid categorical key {key:?} for {kind}"))?;
        ensure!(
            parsed.insert(canonical),
            "{name}: duplicate categorical keys after type conversion: {key:?}"
        );
    }
    Ok(())
}

fn validate_cityjson(doc: &Value, definitions: &HashMap<String, Semantic>) -> Result<()> {
    let root = object(doc, "cityjson projection")?;
    check_keys(
        root,
        &["format", "objects", "semanticSurfaces"],
        "cityjson projection",
    )?;
    ensure!(
        root.get("objects").is_some_and(Value::is_object),
        "cityjson projection requires an objects map"
    );
    for section in ["objects", "semanticSurfaces"] {
        if let Some(containers) = root.get(section) {
            validate_cityjson_locations(containers, section, definitions)?;
        }
    }
    Ok(())
}

fn validate_cityjson_locations(
    containers: &Value,
    section: &str,
    definitions: &HashMap<String, Semantic>,
) -> Result<()> {
    for (location, container) in object(containers, section)? {
        check_keys(object(container, location)?, &["attributes"], location)?;
        let map = container
            .get("attributes")
            .with_context(|| format!("{section}.{location} requires attributes map"))?;
        validate_attribute_map(
            map,
            definitions,
            "cityjson",
            &format!("{section}.{location}"),
        )?;
    }
    Ok(())
}

fn validate_gpkg(doc: &Value, definitions: &HashMap<String, Semantic>) -> Result<()> {
    let root = object(doc, "gpkg projection")?;
    check_keys(root, &["format", "containers"], "gpkg projection")?;
    let containers = root
        .get("containers")
        .and_then(Value::as_array)
        .context("gpkg projection requires containers array")?;
    let mut indexes = GpkgIndexes::default();
    for (i, container) in containers.iter().enumerate() {
        validate_gpkg_container(container, i, definitions, &mut indexes)?;
    }
    Ok(())
}

#[derive(Default)]
struct GpkgIndexes {
    container_names: HashSet<String>,
    layer_selectors: HashSet<String>,
    layer_tables: HashMap<String, (String, String)>,
}

fn validate_gpkg_container(
    container: &Value,
    index: usize,
    definitions: &HashMap<String, Semantic>,
    indexes: &mut GpkgIndexes,
) -> Result<()> {
    let c = object(container, "gpkg container")?;
    check_keys(
        c,
        &[
            "kind",
            "name",
            "table",
            "selector",
            "attributes",
            "structuralColumns",
        ],
        "gpkg container",
    )?;
    let kind = required_string(c, "kind", "gpkg container")?;
    ensure!(
        matches!(kind, "layer" | "semantics" | "address" | "hierarchy"),
        "unknown gpkg container kind {kind:?}"
    );
    let name_key = if kind == "layer" { "name" } else { "table" };
    let name = required_string(c, name_key, &format!("gpkg container {index}"))?;
    validate_gpkg_identity(c, kind, name, indexes)?;
    let location = format!("{kind}:{name}");
    let map = c
        .get("attributes")
        .context("gpkg containers require attributes map")?;
    let physical = validate_attribute_map(map, definitions, "gpkg", &location)?;
    validate_gpkg_structural_columns(c, &physical, &location)
}

fn validate_gpkg_identity(
    container: &serde_json::Map<String, Value>,
    kind: &str,
    name: &str,
    indexes: &mut GpkgIndexes,
) -> Result<()> {
    if kind == "layer" {
        validate_gpkg_layer_identity(container, name, indexes)
    } else {
        validate_gpkg_fixed_identity(container, kind, name, indexes)
    }
}

fn validate_gpkg_layer_identity(
    container: &serde_json::Map<String, Value>,
    name: &str,
    indexes: &mut GpkgIndexes,
) -> Result<()> {
    ensure!(
        !container.contains_key("table"),
        "gpkg layer cannot declare `table`"
    );
    let selector = object(
        container
            .get("selector")
            .context("gpkg layer requires selector")?,
        "gpkg layer selector",
    )?;
    check_keys(
        selector,
        &["cityObjectType", "geometryFamily", "lod"],
        "gpkg layer selector",
    )?;
    let city_type = required_string(selector, "cityObjectType", "gpkg layer selector")?;
    let geometry = required_string(selector, "geometryFamily", "gpkg layer selector")?;
    let lod = required_string(selector, "lod", "gpkg layer selector")?;
    let split_name = format!("{city_type}_{geometry}_lod{}", lod.replace('.', "_")).to_lowercase();
    let unsplit_name = format!("{city_type}_{geometry}").to_lowercase();
    ensure!(name == split_name || name == unsplit_name, "GeoPackage layer name {name:?} does not match generated selector names {split_name:?} or {unsplit_name:?}");
    let normalized_name = name.to_ascii_lowercase();
    ensure!(
        !indexes.container_names.contains(&normalized_name),
        "GeoPackage layer name {name:?} conflicts with a non-layer table"
    );
    let identity = (
        city_type.to_ascii_lowercase(),
        geometry.to_ascii_lowercase(),
    );
    if let Some(previous) = indexes.layer_tables.get(&normalized_name) {
        ensure!(
            previous == &identity && name == unsplit_name,
            "duplicate GeoPackage layer/table name {name:?}"
        );
    } else {
        indexes.layer_tables.insert(normalized_name, identity);
    }
    ensure!(
        indexes.layer_selectors.insert(format!(
            "{}|{}|{}",
            city_type.to_lowercase(),
            geometry.to_lowercase(),
            lod.to_lowercase()
        )),
        "duplicate GeoPackage layer selector"
    );
    Ok(())
}

fn validate_gpkg_fixed_identity(
    container: &serde_json::Map<String, Value>,
    kind: &str,
    name: &str,
    indexes: &mut GpkgIndexes,
) -> Result<()> {
    let normalized_name = name.to_ascii_lowercase();
    ensure!(
        !indexes.layer_tables.contains_key(&normalized_name)
            && indexes.container_names.insert(normalized_name),
        "duplicate GeoPackage container/table name {name:?}"
    );
    ensure!(
        !container.contains_key("name") && !container.contains_key("selector"),
        "non-layer GeoPackage containers cannot declare name or selector"
    );
    match kind {
        "semantics" => ensure!(
            name == "semantics",
            "the semantics container must use table `semantics`"
        ),
        "address" => ensure!(
            name == "addresses",
            "the address container must use table `addresses`"
        ),
        "hierarchy" => ensure!(
            matches!(name, "cityobject_hierarchy" | "semantic_hierarchy"),
            "unsupported hierarchy table {name:?}"
        ),
        _ => unreachable!(),
    }
    Ok(())
}

fn validate_gpkg_structural_columns(
    container: &serde_json::Map<String, Value>,
    physical: &HashSet<String>,
    location: &str,
) -> Result<()> {
    let mut structural = HashSet::new();
    let columns: &[Value] = if let Some(columns) = container.get("structuralColumns") {
        columns
            .as_array()
            .context("structuralColumns must be an array when present")?
            .as_slice()
    } else {
        &[]
    };
    for column in columns {
        let column = column
            .as_str()
            .context("structuralColumns entries must be strings")?;
        ensure!(
            structural.insert(column.to_ascii_lowercase()),
            "{location}: duplicate structural column {column:?}"
        );
        ensure!(
            !physical.contains(&column.to_ascii_lowercase()),
            "{location}: attribute column {column:?} conflicts with a structural column"
        );
    }
    Ok(())
}

fn validate_tiles(doc: &Value, definitions: &HashMap<String, Semantic>) -> Result<()> {
    let root = object(doc, "ogc3dtiles projection")?;
    check_keys(root, &["format", "tilesets"], "ogc3dtiles projection")?;
    let tilesets = root
        .get("tilesets")
        .and_then(Value::as_array)
        .context("ogc3dtiles projection requires tilesets array")?;
    let mut selectors = HashSet::new();
    for tileset in tilesets {
        let t = object(tileset, "tileset")?;
        check_keys(t, &["selector", "class", "properties"], "tileset")?;
        let selector = object(
            t.get("selector").context("tileset requires selector")?,
            "tileset selector",
        )?;
        check_keys(selector, &["lod"], "tileset selector")?;
        let lod = required_string(selector, "lod", "tileset selector")?;
        ensure!(
            selectors.insert(lod.to_owned()),
            "duplicate Tiles selector {lod:?}"
        );
        let class = required_string(t, "class", "tileset")?;
        validate_metadata_id(class, "Tiles class")?;
        let properties = t
            .get("properties")
            .context("tileset requires properties map")?;
        validate_attribute_map(
            properties,
            definitions,
            "ogc3dtiles",
            &format!("tileset:{lod}"),
        )?;
    }
    Ok(())
}

/// Validate a projection location and return physical names in writer comparison form.
fn validate_attribute_map(
    map: &Value,
    definitions: &HashMap<String, Semantic>,
    format: &str,
    location: &str,
) -> Result<HashSet<String>> {
    let attrs = object(map, &format!("{location} attributes"))?;
    let mut physical = HashSet::new();
    for (key, entry) in attrs {
        ensure!(!key.trim().is_empty(), "{location}: empty attribute key");
        let semantic = definitions
            .get(key)
            .with_context(|| format!("{location}: unknown semantic attribute {key:?}"))?;
        let entry = object(entry, &format!("{location}.{key}"))?;
        let physical_name = validate_attribute_entry(format, location, key, entry, semantic)?;
        let uniqueness_key = if format == "gpkg" {
            physical_name.to_ascii_lowercase()
        } else {
            physical_name.clone()
        };
        ensure!(
            physical.insert(uniqueness_key),
            "{location}: duplicate physical attribute name {physical_name:?}"
        );
        ensure!(
            !is_reserved(format, &physical_name),
            "{location}.{key}: physical name conflicts with a fixed structural property"
        );
    }
    Ok(physical)
}

fn validate_attribute_entry(
    format: &str,
    location: &str,
    key: &str,
    entry: &serde_json::Map<String, Value>,
    semantic: &Semantic,
) -> Result<String> {
    let allowed = match format {
        "cityjson" => &["property", "type", "encoding"][..],
        "gpkg" => &["column", "type", "encoding"][..],
        "ogc3dtiles" => &[
            "property",
            "componentType",
            "shape",
            "encoding",
            "noData",
            "nullEncoding",
        ][..],
        _ => &[],
    };
    check_keys(entry, allowed, &format!("{location}.{key}"))?;
    match format {
        "cityjson" => validate_cityjson_entry(location, key, entry, semantic),
        "gpkg" => validate_gpkg_entry(location, key, entry, semantic),
        "ogc3dtiles" => validate_tiles_entry(location, key, entry, semantic),
        _ => unreachable!(),
    }
}

fn validate_cityjson_entry(
    location: &str,
    key: &str,
    entry: &serde_json::Map<String, Value>,
    semantic: &Semantic,
) -> Result<String> {
    ensure!(
        entry.get("encoding").is_none(),
        "{location}.{key}: CityJSON values use native JSON encoding"
    );
    let kind = required_string(entry, "type", key)?;
    let expected = match semantic.kind.as_str() {
        "int" | "float" => "number",
        "bool" => "boolean",
        "date" | "datetime" | "string" => "string",
        "array" => "array",
        _ => unreachable!(),
    };
    ensure!(
        kind == expected,
        "{location}.{key}: CityJSON type {kind:?} conflicts with semantic type {}",
        semantic.kind
    );
    validate_unchanged_property(entry, key, location)?;
    Ok(key.to_owned())
}

fn validate_gpkg_entry(
    location: &str,
    key: &str,
    entry: &serde_json::Map<String, Value>,
    semantic: &Semantic,
) -> Result<String> {
    let column = optional_string(entry, "column", key, location)?.unwrap_or(key);
    let layout_column = crate::tabular::attribute_column_name(key);
    ensure!(
        column == key || column == layout_column,
        "{location}.{key}: physical column renaming is not allowed"
    );
    let kind = required_string(entry, "type", key)?;
    let encoding = optional_string(entry, "encoding", key, location)?;
    if let Some(encoding) = encoding {
        ensure!(
            encoding == "json" && semantic.kind == "array",
            "{location}.{key}: `encoding` is only json for arrays"
        );
    }
    let valid = match semantic.kind.as_str() {
        "int" => kind == "INTEGER",
        "float" => matches!(kind, "REAL" | "FLOAT"),
        "bool" => matches!(kind, "INTEGER" | "BOOLEAN"),
        "string" | "date" | "datetime" => matches!(kind, "TEXT" | "DATE" | "DATETIME"),
        "array" => kind == "TEXT" && encoding == Some("json"),
        _ => false,
    };
    ensure!(
        valid,
        "{location}.{key}: GeoPackage storage {kind:?} conflicts with semantic type {}",
        semantic.kind
    );
    Ok(column.to_owned())
}

fn validate_tiles_entry(
    location: &str,
    key: &str,
    entry: &serde_json::Map<String, Value>,
    semantic: &Semantic,
) -> Result<String> {
    validate_metadata_id(key, "Tiles property")?;
    validate_unchanged_property(entry, key, location)?;
    let component = required_string(entry, "componentType", key)?;
    validate_tiles_component_type(component, location, key)?;
    let shape = optional_string(entry, "shape", key, location)?.unwrap_or("scalar");
    ensure!(
        matches!(shape, "scalar" | "array"),
        "{location}.{key}: unsupported Tiles shape {shape:?}"
    );
    let encoding = optional_string(entry, "encoding", key, location)?;
    validate_tiles_encoding(encoding, location, key)?;
    validate_tiles_markers(entry, semantic, component, encoding, location, key)?;
    validate_tiles_storage(semantic, component, shape, encoding, location, key)
}

fn validate_tiles_component_type(component: &str, location: &str, key: &str) -> Result<()> {
    ensure!(
        matches!(
            component,
            "INT8"
                | "INT16"
                | "INT32"
                | "INT64"
                | "UINT8"
                | "UINT16"
                | "UINT32"
                | "UINT64"
                | "FLOAT32"
                | "FLOAT64"
                | "STRING"
                | "BOOLEAN"
        ),
        "{location}.{key}: unsupported Tiles componentType {component:?}"
    );
    Ok(())
}

fn validate_tiles_encoding(encoding: Option<&str>, location: &str, key: &str) -> Result<()> {
    if let Some(encoding) = encoding {
        ensure!(
            encoding == "json" || encoding == "boolean-integer",
            "{location}.{key}: unsupported Tiles encoding {encoding:?}"
        );
    }
    Ok(())
}

fn validate_tiles_markers(
    entry: &serde_json::Map<String, Value>,
    semantic: &Semantic,
    component: &str,
    encoding: Option<&str>,
    location: &str,
    key: &str,
) -> Result<()> {
    if let Some(no_data) = entry.get("noData") {
        ensure!(
            semantic.kind != "array",
            "{location}.{key}: arrays cannot declare noData"
        );
        ensure!(
            entry.get("nullEncoding").is_none(),
            "{location}.{key}: noData and nullEncoding cannot both be specified"
        );
        validate_no_data(no_data, component, encoding, key)?;
    }
    if entry.contains_key("nullEncoding") {
        ensure!(
            matches!(semantic.kind.as_str(), "string" | "date" | "datetime"),
            "{location}.{key}: nullEncoding is only valid for strings"
        );
        ensure!(
            entry.get("nullEncoding").and_then(Value::as_str) == Some("empty-string"),
            "{location}.{key}: unsupported nullEncoding"
        );
    }
    Ok(())
}

fn validate_tiles_storage(
    semantic: &Semantic,
    component: &str,
    shape: &str,
    encoding: Option<&str>,
    location: &str,
    key: &str,
) -> Result<String> {
    let valid = match semantic.kind.as_str() {
        "int" => shape == "scalar" && is_integer_component(component) && encoding.is_none(),
        "float" => {
            shape == "scalar" && matches!(component, "FLOAT32" | "FLOAT64") && encoding.is_none()
        }
        "bool" => shape == "scalar" && component_compatible(&semantic.kind, component, encoding),
        "string" | "date" | "datetime" => {
            component == "STRING" && shape == "scalar" && encoding.is_none()
        }
        "array" => match shape {
            "scalar" => component == "STRING" && encoding == Some("json"),
            "array" => semantic
                .items
                .as_ref()
                .is_some_and(|item| component_compatible(&item.kind, component, encoding)),
            _ => false,
        },
        _ => false,
    };
    ensure!(
        valid,
        "{location}.{key}: Tiles storage {component}/{shape} conflicts with semantic type {}",
        semantic.kind
    );
    Ok(key.to_owned())
}

fn validate_unchanged_property(
    entry: &serde_json::Map<String, Value>,
    key: &str,
    location: &str,
) -> Result<()> {
    if let Some(property) = entry.get("property") {
        ensure!(
            property.as_str() == Some(key),
            "{location}.{key}: property renaming is not allowed"
        );
    }
    Ok(())
}

fn optional_string<'a>(
    entry: &'a serde_json::Map<String, Value>,
    field: &str,
    key: &str,
    location: &str,
) -> Result<Option<&'a str>> {
    entry
        .get(field)
        .map(|value| {
            value.as_str().with_context(|| {
                format!("{location}.{key}: `{field}` must be a string when present")
            })
        })
        .transpose()
}

fn validate_metadata_id(name: &str, kind: &str) -> Result<()> {
    let mut characters = name.chars();
    let Some(first) = characters.next() else {
        bail!("{kind} ID must not be empty");
    };
    ensure!(
        first == '_' || first.is_ascii_alphabetic(),
        "{kind} ID {name:?} must start with an ASCII letter or underscore"
    );
    ensure!(
        characters.all(|character| character == '_' || character.is_ascii_alphanumeric()),
        "{kind} ID {name:?} may contain only ASCII letters, digits, and underscores"
    );
    Ok(())
}

fn component_compatible(semantic_type: &str, component: &str, encoding: Option<&str>) -> bool {
    match semantic_type {
        "int" => is_integer_component(component) && encoding.is_none(),
        "float" => matches!(component, "FLOAT32" | "FLOAT64") && encoding.is_none(),
        "bool" => {
            (component == "BOOLEAN" && encoding.is_none())
                || (is_integer_component(component) && encoding == Some("boolean-integer"))
        }
        "string" | "date" | "datetime" => component == "STRING" && encoding.is_none(),
        _ => false,
    }
}

fn is_integer_component(component: &str) -> bool {
    matches!(
        component,
        "INT8" | "INT16" | "INT32" | "INT64" | "UINT8" | "UINT16" | "UINT32" | "UINT64"
    )
}

fn is_reserved(format: &str, name: &str) -> bool {
    let reserved: &[&str] = match format {
        "cityjson" => &[
            "type", "id", "geometry", "parents", "children", "members", "address",
        ],
        "gpkg" => &[
            "id",
            "cityobject_id",
            "cityobject_type",
            "geometry_type",
            "lod",
            "geom",
            "semantics",
            "cityobject_hierarchy",
            "semantic_hierarchy",
            "addresses",
        ],
        "ogc3dtiles" => &[
            "id",
            "position",
            "normal",
            "feature_id",
            "featureid",
            "metadata",
            "extensions",
        ],
        _ => &[],
    };
    if format == "gpkg" {
        reserved.contains(&name.to_ascii_lowercase().as_str())
    } else {
        reserved.contains(&name)
    }
}

fn validate_no_data(
    value: &Value,
    component: &str,
    encoding: Option<&str>,
    name: &str,
) -> Result<()> {
    if component == "STRING" {
        ensure!(value.is_string(), "{name}: STRING noData must be a string");
        return Ok(());
    }
    if component == "BOOLEAN" {
        ensure!(
            value.is_boolean(),
            "{name}: BOOLEAN noData must be a boolean"
        );
        return Ok(());
    }
    if component.starts_with("FLOAT") {
        let number = value
            .as_f64()
            .context("floating point noData must be a number")?;
        ensure!(number.is_finite(), "{name}: noData must be finite");
        if component == "FLOAT32" {
            const F32_MAX_AS_F64: f64 = 3.402_823_466_385_288_6e38;
            ensure!(
                (-F32_MAX_AS_F64..=F32_MAX_AS_F64).contains(&number),
                "{name}: noData is outside FLOAT32 range"
            );
        }
        return Ok(());
    }
    let signed = component.starts_with("INT");
    let bits = component
        .trim_start_matches(if signed { "INT" } else { "UINT" })
        .parse::<u32>()
        .with_context(|| format!("{name}: invalid component type {component:?}"))?;
    ensure!(
        matches!(bits, 8 | 16 | 32 | 64),
        "{name}: unsupported integer component {component:?}"
    );
    if signed {
        let number = value
            .as_i64()
            .context("integer noData must be an integer")?;
        let min = -(1_i128 << (bits - 1));
        let max = (1_i128 << (bits - 1)) - 1;
        ensure!(
            (min..=max).contains(&i128::from(number)),
            "{name}: noData is outside {component} range"
        );
    } else {
        let number = value
            .as_u64()
            .context("unsigned integer noData must be a nonnegative integer")?;
        let max = (1_u128 << bits) - 1;
        ensure!(
            u128::from(number) <= max,
            "{name}: noData is outside {component} range"
        );
    }
    if encoding == Some("boolean-integer") {
        ensure!(
            is_integer_component(component),
            "{name}: boolean-integer encoding requires integer storage"
        );
    }
    Ok(())
}

fn object<'a>(value: &'a Value, description: &str) -> Result<&'a serde_json::Map<String, Value>> {
    value
        .as_object()
        .with_context(|| format!("{description} must be an object"))
}

fn required_string<'a>(
    map: &'a serde_json::Map<String, Value>,
    key: &str,
    context: &str,
) -> Result<&'a str> {
    let value = map
        .get(key)
        .and_then(Value::as_str)
        .with_context(|| format!("{context}: `{key}` must be a string"))?;
    ensure!(
        !value.trim().is_empty(),
        "{context}: `{key}` must not be empty"
    );
    Ok(value)
}

fn validate_text_map(value: &Value, context: &str) -> Result<()> {
    for (locale, text) in object(value, context)? {
        ensure!(text.is_string(), "{context}.{locale} must be a string");
    }
    Ok(())
}

fn check_keys(map: &serde_json::Map<String, Value>, allowed: &[&str], context: &str) -> Result<()> {
    for key in map.keys() {
        ensure!(
            allowed.contains(&key.as_str()),
            "{context}: unknown field {key:?}"
        );
    }
    Ok(())
}
