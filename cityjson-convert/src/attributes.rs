//! Shared loading and validation for the split attribute specification bundle.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use serde_json::{Map, Value};

const I64_MIN_F64: f64 = -9_223_372_036_854_775_808.0;
const I64_UPPER_EXCLUSIVE: f64 = 9_223_372_036_854_775_808.0;
const U64_UPPER_EXCLUSIVE: f64 = 18_446_744_073_709_551_616.0;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AttributeFormat {
    CityJson,
    Gpkg,
    Tiles,
}

/// Dataset-wide decisions and bounded warning counters collected before export.
#[derive(Clone, Debug, Default)]
pub struct AttributeDecisions {
    convertible: BTreeMap<(String, String), bool>,
    fields: BTreeMap<(String, String, String), AttributeFieldDecision>,
    diagnostics: BTreeMap<(String, String, String, String), u64>,
    details: Vec<AttributeDiagnosticDetail>,
    details_truncated: bool,
}

/// One bounded verbose occurrence retained without its attribute value.
#[derive(Clone, Debug)]
pub struct AttributeDiagnosticDetail {
    pub format: String,
    pub location: String,
    pub path: String,
    pub category: String,
    pub feature_id: String,
}

/// Resolved whole-field state shared across output writers and tile jobs.
#[derive(Clone, Debug, Default)]
pub struct AttributeFieldDecision {
    compatibility: FieldCompatibility,
    coverage: AttributeCoverage,
    lossless_integer_fallback: bool,
    has_inexact_integer_float: bool,
    first_feature_id: Option<String>,
    marker: MissingMarkerState,
    pub inferred_storage: Option<AttributeStorage>,
    pub preferred_storage: Option<String>,
    encoding: FieldEncoding,
    pub output_storage: Option<String>,
}

#[derive(Clone, Debug, Default)]
struct FieldCompatibility {
    compatible: bool,
}

#[derive(Clone, Debug, Default)]
struct AttributeCoverage {
    has_present: bool,
    has_missing: bool,
    nested_missing: bool,
}

struct NestedObservation<'a> {
    specification: &'a AttributeSpecification,
    format: AttributeFormat,
    location: &'a str,
    root_name: &'a str,
    feature_id: &'a str,
}

struct AttributeObservationContext<'a> {
    specification: &'a AttributeSpecification,
    format: AttributeFormat,
    location: &'a str,
    expected: &'a BTreeMap<String, Value>,
    feature_id: &'a str,
}

struct ScanContext<'a> {
    specification: &'a AttributeSpecification,
    format: AttributeFormat,
    declarations: &'a BTreeMap<String, BTreeMap<String, Value>>,
    gpkg_split_lod: bool,
}

#[derive(Clone, Debug, Default)]
struct MissingMarkerState {
    collision: bool,
    safe: bool,
}

#[derive(Clone, Debug, Default)]
struct FieldEncoding {
    json_fallback: bool,
    json_encoding: bool,
}

impl AttributeFieldDecision {
    #[must_use]
    pub fn compatible(&self) -> bool {
        self.compatibility.compatible
    }

    #[must_use]
    pub fn json_encoding(&self) -> bool {
        self.encoding.json_encoding
    }

    #[must_use]
    pub fn json_fallback(&self) -> bool {
        self.encoding.json_fallback
    }

    #[must_use]
    pub fn missing_marker_safe(&self) -> bool {
        self.marker.safe
    }

    #[must_use]
    pub fn has_present(&self) -> bool {
        self.coverage.has_present
    }

    #[must_use]
    pub fn has_missing(&self) -> bool {
        self.coverage.has_missing
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AttributeStorage {
    Boolean,
    Integer,
    Float,
    String,
    Array,
    Mixed,
}

impl AttributeDecisions {
    /// Adds one selected model to the bounded field scan.
    ///
    /// # Errors
    ///
    /// Returns an error when the selected format or geometry is invalid.
    pub fn observe(
        &mut self,
        specification: &AttributeSpecification,
        model: &cityjson_lib::CityModel,
        format: AttributeFormat,
        tileset_lod: Option<&str>,
    ) -> Result<()> {
        self.observe_with_gpkg_options(specification, model, format, tileset_lod, false, true)
    }

    /// Adds one selected model using the writer's `GeoPackage` `LoD` table mode.
    ///
    /// # Errors
    ///
    /// Returns an error when the selector is invalid or geometry processing fails.
    pub fn observe_with_gpkg_options(
        &mut self,
        specification: &AttributeSpecification,
        model: &cityjson_lib::CityModel,
        format: AttributeFormat,
        tileset_lod: Option<&str>,
        gpkg_split_lod: bool,
        gpkg_include_semantics: bool,
    ) -> Result<()> {
        let tiles_mesh = if format == AttributeFormat::Tiles {
            Some(crate::triangle_mesh::build_triangle_mesh(
                model,
                &crate::triangle_mesh::TriangleMeshOptions::default(),
            )?)
        } else {
            None
        };
        let declarations = specification.declarations(format, tileset_lod)?;
        let context = ScanContext {
            specification,
            format,
            declarations: &declarations,
            gpkg_split_lod,
        };
        self.observe_object_attributes(model, &context, tiles_mesh.as_ref());
        if format == AttributeFormat::Tiles {
            self.observe_tile_surface_attributes(model, &context, tiles_mesh.as_ref());
        } else if format == AttributeFormat::CityJson {
            self.observe_cityjson_surface_attributes(model, &context);
        } else if gpkg_include_semantics {
            self.observe_gpkg_surface_attributes(model, &context);
        }
        Ok(())
    }

    fn observe_object_attributes(
        &mut self,
        model: &cityjson_lib::CityModel,
        context: &ScanContext<'_>,
        tiles_mesh: Option<&crate::triangle_mesh::TriangleMesh>,
    ) {
        let produced_ids = tiles_mesh.map(|mesh| {
            mesh.objects
                .iter()
                .map(|object| object.object_id.as_str())
                .collect::<HashSet<_>>()
        });
        for (_, object) in model.cityobjects().iter() {
            let object_type = object.type_cityobject().to_string();
            let feature_id = object.id();
            if produced_ids
                .as_ref()
                .is_some_and(|ids| !ids.contains(object.id()))
            {
                continue;
            }
            if context.format == AttributeFormat::Gpkg {
                for (location, expected) in matching_gpkg_object_locations(
                    context.specification,
                    model,
                    object,
                    context.gpkg_split_lod,
                ) {
                    self.observe_attributes(
                        context.specification,
                        context.format,
                        &location,
                        object.attributes(),
                        &expected,
                        feature_id,
                    );
                }
            } else if let Some(expected) = context
                .declarations
                .get(&object_type)
                .or_else(|| context.declarations.get("*"))
            {
                self.observe_attributes(
                    context.specification,
                    context.format,
                    &object_type,
                    object.attributes(),
                    expected,
                    feature_id,
                );
            } else if let Some(attributes) = object.attributes() {
                for name in attributes.keys() {
                    self.count_occurrence(
                        context.format.key(),
                        &object_type,
                        name,
                        "undeclared",
                        feature_id,
                    );
                }
            }
        }
    }

    fn observe_tile_surface_attributes(
        &mut self,
        model: &cityjson_lib::CityModel,
        context: &ScanContext<'_>,
        tiles_mesh: Option<&crate::triangle_mesh::TriangleMesh>,
    ) {
        let Some(expected) = context
            .declarations
            .get("*")
            .filter(|expected| !expected.is_empty())
        else {
            return;
        };
        for object_mesh in tiles_mesh.into_iter().flat_map(|mesh| &mesh.objects) {
            for semantic_id in &object_mesh.surface_features {
                let Some(surface) = model.get_semantic(*semantic_id) else {
                    continue;
                };
                let location = surface.type_semantic().to_string();
                self.observe_attributes(
                    context.specification,
                    context.format,
                    &location,
                    surface.attributes(),
                    expected,
                    &object_mesh.object_id,
                );
            }
        }
    }

    fn observe_cityjson_surface_attributes(
        &mut self,
        model: &cityjson_lib::CityModel,
        context: &ScanContext<'_>,
    ) {
        for (_, object) in model.cityobjects().iter() {
            let feature_id = object.id();
            for geometry_id in object.geometry().unwrap_or_default() {
                let Some(geometry) = model.get_geometry(*geometry_id) else {
                    continue;
                };
                let Some(semantics) = geometry.semantics() else {
                    continue;
                };
                let mut seen_surfaces = HashSet::new();
                for semantic_id in semantics.surfaces().into_iter().flatten() {
                    if !seen_surfaces.insert(*semantic_id) {
                        continue;
                    }
                    let Some(surface) = model.get_semantic(*semantic_id) else {
                        continue;
                    };
                    let location = surface.type_semantic().to_string();
                    let attrs = surface.attributes();
                    let Some(expected) = context.declarations.get(location.as_str()) else {
                        if let Some(attributes) = attrs {
                            for name in attributes.keys() {
                                self.count_occurrence(
                                    context.format.key(),
                                    &location,
                                    name,
                                    "undeclared",
                                    feature_id,
                                );
                            }
                        }
                        continue;
                    };
                    self.observe_attributes(
                        context.specification,
                        context.format,
                        &location,
                        attrs,
                        expected,
                        feature_id,
                    );
                }
            }
        }
    }

    fn observe_gpkg_surface_attributes(
        &mut self,
        model: &cityjson_lib::CityModel,
        context: &ScanContext<'_>,
    ) {
        for (_, object) in model.cityobjects().iter() {
            let feature_id = object.id();
            for geometry_id in object.geometry().unwrap_or_default() {
                let Some(geometry) = model.get_geometry(*geometry_id) else {
                    continue;
                };
                let Some(semantics) = geometry.semantics() else {
                    continue;
                };
                for semantic_id in semantics.surfaces().into_iter().flatten() {
                    let Some(surface) = model.get_semantic(*semantic_id) else {
                        continue;
                    };
                    if let Some(expected) = context.declarations.get("semantics") {
                        self.observe_attributes(
                            context.specification,
                            context.format,
                            "semantics",
                            surface.attributes(),
                            expected,
                            feature_id,
                        );
                    } else if let Some(attributes) = surface.attributes() {
                        for name in attributes.keys() {
                            self.count_occurrence(
                                context.format.key(),
                                "semantics",
                                name,
                                "undeclared",
                                feature_id,
                            );
                        }
                    }
                }
            }
        }
    }

    /// Returns the sorted aggregate diagnostic counters.
    #[must_use]
    pub fn diagnostics(&self) -> &BTreeMap<(String, String, String, String), u64> {
        &self.diagnostics
    }

    /// Returns at most 100 concrete verbose occurrences from the full scan.
    #[must_use]
    pub fn details(&self) -> &[AttributeDiagnosticDetail] {
        &self.details
    }

    /// Whether verbose occurrences exceeded the global 100-detail cap.
    #[must_use]
    pub fn details_truncated(&self) -> bool {
        self.details_truncated
    }

    /// Returns a whole-field decision for a projection location.
    #[must_use]
    pub fn field(
        &self,
        format: AttributeFormat,
        location: &str,
        name: &str,
    ) -> Option<&AttributeFieldDecision> {
        self.fields.get(&(
            format.key().to_string(),
            location.to_string(),
            name.to_string(),
        ))
    }

    /// Finalizes storage and missing-value choices after the full selected scan.
    ///
    /// # Errors
    ///
    /// Returns an error when a scanned field has no corresponding projection.
    pub fn finalize(
        &mut self,
        specification: &AttributeSpecification,
        format: AttributeFormat,
        tileset_lod: Option<&str>,
    ) -> Result<()> {
        let keys = self
            .fields
            .keys()
            .filter(|(field_format, _, _)| field_format == format.key())
            .cloned()
            .collect::<Vec<_>>();
        for key in keys {
            let Some(mut field) = self.fields.remove(&key) else {
                continue;
            };
            self.finalize_field(specification, format, tileset_lod, &key, &mut field)?;
            self.fields.insert(key, field);
        }
        Ok(())
    }

    fn finalize_field(
        &mut self,
        specification: &AttributeSpecification,
        format: AttributeFormat,
        tileset_lod: Option<&str>,
        key: &(String, String, String),
        field: &mut AttributeFieldDecision,
    ) -> Result<()> {
        let (field_format, location, name) = key;
        if !field.coverage.has_present {
            self.record_field_diagnostic(
                field_format,
                location,
                name,
                "absent_everywhere",
                field.first_feature_id.as_deref(),
            );
        }
        if format == AttributeFormat::Tiles {
            self.finalize_tiles_field(specification, tileset_lod, name, field)?;
        }
        if format == AttributeFormat::Gpkg {
            self.finalize_gpkg_field(field_format, location, name, field);
        }
        if field.encoding.json_fallback {
            field.output_storage = Some(
                if format == AttributeFormat::Gpkg {
                    "TEXT"
                } else {
                    "STRING"
                }
                .to_string(),
            );
            field.encoding.json_encoding = true;
        }
        Ok(())
    }

    fn finalize_tiles_field(
        &mut self,
        specification: &AttributeSpecification,
        tileset_lod: Option<&str>,
        name: &str,
        field: &mut AttributeFieldDecision,
    ) -> Result<()> {
        let projection = specification
            .tiles_properties(tileset_lod.context("Tiles selector required")?)?
            .get(name)
            .context("scanned Tiles property missing from projection")?;
        let component = projection.get("componentType").and_then(Value::as_str);
        let marker = projection.get("noData").cloned().or_else(|| {
            (projection.get("nullEncoding").and_then(Value::as_str) == Some("empty-string"))
                .then(|| Value::String(String::new()))
        });
        field.marker.safe =
            marker.is_some() && !field.marker.collision && component != Some("BOOLEAN");
        if field.coverage.has_missing && !field.marker.safe {
            field.encoding.json_fallback = true;
            self.record_field_diagnostic(
                "ogc3dtiles",
                "*",
                name,
                "unsafe_missing_marker_json_fallback",
                field.first_feature_id.as_deref(),
            );
        }
        if component == Some("BOOLEAN") && field.coverage.has_missing {
            field.encoding.json_fallback = true;
        }
        let unsupported_array = field.coverage.nested_missing
            || (projection.get("shape").and_then(Value::as_str) == Some("array")
                && field.inferred_storage == Some(AttributeStorage::Mixed));
        if unsupported_array {
            field.encoding.json_fallback = true;
        }
        if unsupported_array && (!field.coverage.has_missing || field.marker.safe) {
            self.record_field_diagnostic(
                "ogc3dtiles",
                "*",
                name,
                "unsupported_array_json_fallback",
                field.first_feature_id.as_deref(),
            );
        }
        Ok(())
    }

    fn finalize_gpkg_field(
        &mut self,
        field_format: &str,
        location: &str,
        name: &str,
        field: &mut AttributeFieldDecision,
    ) {
        if !field.compatibility.compatible {
            match field.inferred_storage {
                Some(AttributeStorage::Boolean | AttributeStorage::Integer) => {
                    field.output_storage = Some("INTEGER".to_string());
                }
                Some(AttributeStorage::Float) => field.output_storage = Some("REAL".to_string()),
                Some(AttributeStorage::String) => field.output_storage = Some("TEXT".to_string()),
                Some(AttributeStorage::Array | AttributeStorage::Mixed) | None => {
                    field.output_storage = Some("TEXT".to_string());
                    field.encoding.json_encoding = true;
                }
            }
        }
        if !field.compatibility.compatible
            && field.inferred_storage == Some(AttributeStorage::Float)
            && field.has_inexact_integer_float
        {
            field.lossless_integer_fallback = true;
        }
        if field.lossless_integer_fallback {
            field.output_storage = Some("TEXT".to_string());
            field.encoding.json_encoding = true;
            self.record_field_diagnostic(
                field_format,
                location,
                name,
                "lossless_integer_json_fallback",
                field.first_feature_id.as_deref(),
            );
        }
    }

    fn record_field_diagnostic(
        &mut self,
        format: &str,
        location: &str,
        path: &str,
        category: &str,
        feature_id: Option<&str>,
    ) {
        *self
            .diagnostics
            .entry((
                format.to_string(),
                location.to_string(),
                path.to_string(),
                category.to_string(),
            ))
            .or_default() += 1;
        if self.details.len() < 100 {
            self.details.push(AttributeDiagnosticDetail {
                format: format.to_string(),
                location: location.to_string(),
                path: path.to_string(),
                category: category.to_string(),
                feature_id: feature_id.unwrap_or_default().to_string(),
            });
        } else {
            self.details_truncated = true;
        }
    }

    fn field_entry(
        &mut self,
        format: AttributeFormat,
        location: &str,
        name: &str,
        projection: &Value,
    ) -> &mut AttributeFieldDecision {
        let location = if format == AttributeFormat::Tiles {
            "*"
        } else {
            location
        };
        let preferred_storage = projection
            .get("type")
            .or_else(|| projection.get("componentType"))
            .and_then(Value::as_str)
            .map(str::to_string);
        self.fields
            .entry((
                format.key().to_string(),
                location.to_string(),
                name.to_string(),
            ))
            .or_insert_with(|| AttributeFieldDecision {
                compatibility: FieldCompatibility { compatible: true },
                output_storage: preferred_storage.clone(),
                preferred_storage,
                encoding: FieldEncoding {
                    json_encoding: projection.get("encoding").and_then(Value::as_str)
                        == Some("json"),
                    ..FieldEncoding::default()
                },
                ..AttributeFieldDecision::default()
            })
    }

    fn observe_attributes(
        &mut self,
        specification: &AttributeSpecification,
        format: AttributeFormat,
        location: &str,
        attributes: Option<&cityjson_lib::cityjson_types::v2_0::OwnedAttributes>,
        expected: &BTreeMap<String, Value>,
        feature_id: &str,
    ) {
        let context = AttributeObservationContext {
            specification,
            format,
            location,
            expected,
            feature_id,
        };
        self.observe_attributes_in_context(&context, attributes);
    }

    fn observe_attributes_in_context(
        &mut self,
        context: &AttributeObservationContext<'_>,
        attributes: Option<&cityjson_lib::cityjson_types::v2_0::OwnedAttributes>,
    ) {
        if let Some(attributes) = attributes {
            for (key, value) in attributes.iter() {
                let name = key.as_str();
                let Some(projection) = context.expected.get(name) else {
                    self.count_occurrence(
                        context.format.key(),
                        context.location,
                        name,
                        "undeclared",
                        context.feature_id,
                    );
                    continue;
                };
                self.observe_attribute(context, name, value, projection);
            }
        }
        for (name, projection) in context.expected {
            if attributes
                .and_then(|attributes| attributes.get(name))
                .is_none()
            {
                if context
                    .specification
                    .semantic
                    .get(name)
                    .and_then(|semantic| semantic.get("nullable"))
                    .and_then(Value::as_bool)
                    == Some(false)
                {
                    self.count_occurrence(
                        context.format.key(),
                        context.location,
                        name,
                        "nullable_absent",
                        context.feature_id,
                    );
                }
                let field = self.field_entry(context.format, context.location, name, projection);
                field.coverage.has_missing = true;
                field
                    .first_feature_id
                    .get_or_insert_with(|| context.feature_id.to_string());
            }
        }
    }

    fn observe_attribute(
        &mut self,
        context: &AttributeObservationContext<'_>,
        name: &str,
        value: &cityjson_lib::cityjson_types::v2_0::OwnedAttributeValue,
        projection: &Value,
    ) {
        let field = self.field_entry(context.format, context.location, name, projection);
        field.coverage.has_present = true;
        field
            .first_feature_id
            .get_or_insert_with(|| context.feature_id.to_string());
        if matches!(
            value,
            cityjson_lib::cityjson_types::v2_0::OwnedAttributeValue::Null
        ) {
            self.field_entry(context.format, context.location, name, projection)
                .coverage
                .has_missing = true;
            if context
                .specification
                .semantic
                .get(name)
                .and_then(|definition| definition.get("nullable"))
                .and_then(Value::as_bool)
                == Some(false)
            {
                self.count_occurrence(
                    context.format.key(),
                    context.location,
                    name,
                    "null",
                    context.feature_id,
                );
            }
            return;
        }

        let semantic = context
            .specification
            .semantic
            .get(name)
            .unwrap_or(&Value::Null);
        let original = attribute_to_json(value);
        if let (Some(original), Some(definition)) =
            (original.as_ref(), context.specification.semantic.get(name))
        {
            if definition.get("type").and_then(Value::as_str) == Some("array") {
                let nested = NestedObservation {
                    specification: context.specification,
                    format: context.format,
                    location: context.location,
                    root_name: name,
                    feature_id: context.feature_id,
                };
                self.observe_nested(&nested, name, original, definition, 0);
            }
        }
        let invalid_temporal = is_invalid_temporal(semantic, original.as_ref());
        let converted = original
            .as_ref()
            .and_then(|json| convert_value(json, semantic, projection));
        self.update_attribute_field(
            context,
            name,
            value,
            projection,
            original.as_ref(),
            converted.as_ref(),
        );
        self.record_attribute_diagnostics(
            context,
            name,
            semantic,
            original.as_ref(),
            invalid_temporal,
            converted.is_some(),
        );
    }

    fn update_attribute_field(
        &mut self,
        context: &AttributeObservationContext<'_>,
        name: &str,
        value: &cityjson_lib::cityjson_types::v2_0::OwnedAttributeValue,
        projection: &Value,
        original: Option<&Value>,
        converted: Option<&Value>,
    ) {
        let compatible = converted.is_some();
        let field = self.field_entry(context.format, context.location, name, projection);
        field.compatibility.compatible &= compatible;
        let marker = projection.get("noData").cloned().or_else(|| {
            (projection.get("nullEncoding").and_then(Value::as_str) == Some("empty-string"))
                .then(|| Value::String(String::new()))
        });
        field.marker.collision |= marker
            .as_ref()
            .is_some_and(|marker| encoded_marker_collision(converted, marker, projection));
        field.inferred_storage = merge_storage(
            field.inferred_storage,
            attribute_storage(attribute_to_json(value).as_ref()),
        );
        if context.format == AttributeFormat::Tiles {
            field.encoding.json_fallback |= !compatible;
            field.encoding.json_fallback |= projection.get("shape").and_then(Value::as_str)
                == Some("array")
                && attribute_storage(original) == Some(AttributeStorage::Mixed);
        }
        if context.format == AttributeFormat::Gpkg {
            let storage = projection.get("type").and_then(Value::as_str);
            field.lossless_integer_fallback |= (storage == Some("INTEGER")
                && value_contains_unsigned_over_i64(original))
                || (storage == Some("REAL") && value_contains_inexact_integer_f64(original));
            field.has_inexact_integer_float |= value_contains_inexact_integer_f64(original);
        }
        let decision_location = if context.format == AttributeFormat::Tiles {
            "*"
        } else {
            context.location
        };
        self.convertible
            .entry((decision_location.to_string(), name.to_string()))
            .and_modify(|existing| *existing &= compatible)
            .or_insert(compatible);
    }

    fn record_attribute_diagnostics(
        &mut self,
        context: &AttributeObservationContext<'_>,
        name: &str,
        semantic: &Value,
        original: Option<&Value>,
        invalid_temporal: bool,
        compatible: bool,
    ) {
        if !compatible {
            self.count_occurrence(
                context.format.key(),
                context.location,
                name,
                "conversion_fallback",
                context.feature_id,
            );
        }
        if invalid_temporal {
            self.count_occurrence(
                context.format.key(),
                context.location,
                name,
                "invalid_temporal",
                context.feature_id,
            );
        }
        let category_value = original.and_then(|json| convert_value(json, semantic, &Value::Null));
        if category_value
            .as_ref()
            .is_some_and(|value| !context.specification.category_contains(name, 0, value))
        {
            self.count_occurrence(
                context.format.key(),
                context.location,
                name,
                "unlisted_category",
                context.feature_id,
            );
        }
    }

    fn count(&mut self, format: &str, location: &str, path: &str, category: &str) {
        *self
            .diagnostics
            .entry((
                format.to_string(),
                location.to_string(),
                path.to_string(),
                category.to_string(),
            ))
            .or_default() += 1;
    }

    fn observe_nested(
        &mut self,
        context: &NestedObservation<'_>,
        path: &str,
        value: &Value,
        semantic: &Value,
        depth: usize,
    ) {
        if value.is_null() {
            let field = self.fields.get_mut(&(
                context.format.key().to_string(),
                if context.format == AttributeFormat::Tiles {
                    "*".to_string()
                } else {
                    context.location.to_string()
                },
                context.root_name.to_string(),
            ));
            if let Some(field) = field {
                field.coverage.nested_missing = true;
                field.coverage.has_missing = true;
            }
            if semantic.get("nullable").and_then(Value::as_bool) == Some(false) {
                self.count_occurrence(
                    context.format.key(),
                    context.location,
                    path,
                    "null_item",
                    context.feature_id,
                );
            }
            return;
        }
        if semantic.get("type").and_then(Value::as_str) == Some("array") {
            if let (Some(items), Some(values)) = (semantic.get("items"), value.as_array()) {
                for item in values {
                    self.observe_nested(context, &format!("{path}[]"), item, items, depth + 1);
                }
            }
        } else if matches!(
            semantic.get("type").and_then(Value::as_str),
            Some("date" | "datetime")
        ) && !value
            .as_str()
            .zip(semantic.get("valueFormat").and_then(Value::as_str))
            .is_some_and(|(text, format)| valid_temporal(text, format))
        {
            self.count_occurrence(
                context.format.key(),
                context.location,
                path,
                "invalid_temporal",
                context.feature_id,
            );
        }
        if let Some(converted) = convert_value(value, semantic, &Value::Null) {
            if !context
                .specification
                .category_contains(context.root_name, depth, &converted)
            {
                self.count_occurrence(
                    context.format.key(),
                    context.location,
                    path,
                    "unlisted_category",
                    context.feature_id,
                );
            }
        }
    }

    fn count_occurrence(
        &mut self,
        format: &str,
        location: &str,
        path: &str,
        category: &str,
        feature_id: &str,
    ) {
        self.count(format, location, path, category);
        if self.details.len() < 100 {
            self.details.push(AttributeDiagnosticDetail {
                format: format.to_string(),
                location: location.to_string(),
                path: path.to_string(),
                category: category.to_string(),
                feature_id: feature_id.to_string(),
            });
        } else {
            self.details_truncated = true;
        }
    }
}

impl AttributeFormat {
    fn key(self) -> &'static str {
        match self {
            Self::CityJson => "cityjson",
            Self::Gpkg => "gpkg",
            Self::Tiles => "ogc3dtiles",
        }
    }
}

/// A loaded, cross-file-validated attribute specification bundle.
#[derive(Clone, Debug)]
pub struct AttributeSpecification {
    semantic: Value,
    projections: BTreeMap<String, Value>,
    categories: BTreeMap<(String, usize), BTreeSet<String>>,
}

impl AttributeSpecification {
    /// Loads a manifest and all documents it references, validating their links.
    ///
    /// # Errors
    ///
    /// Returns an error if a referenced document cannot be read or validated.
    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let bytes = fs::read(path)
            .with_context(|| format!("read attribute manifest {}", path.display()))?;
        let manifest: Value =
            super::attributes_validation::parse_json(&bytes).context("parse attribute manifest")?;
        let manifest_object = manifest
            .as_object()
            .context("attribute manifest must be an object")?;
        if manifest_object
            .keys()
            .any(|key| !["contractVersion", "semantic", "projections"].contains(&key.as_str()))
        {
            bail!("attribute manifest contains unsupported fields");
        }
        let contract = manifest.get("contractVersion").and_then(Value::as_str);
        if contract != Some("1.0") {
            bail!("unsupported attribute specification contract version {contract:?}");
        }
        let parent = path.parent().unwrap_or_else(|| Path::new("."));
        let semantic_path = reference_path(parent, &manifest, "semantic")?;
        let semantic: Value = read_json(&semantic_path)?;
        let references = manifest
            .get("projections")
            .and_then(Value::as_object)
            .context("manifest projections must be an object")?;
        if references.len() != 3
            || ["cityjson", "gpkg", "ogc3dtiles"]
                .iter()
                .any(|key| !references.contains_key(*key))
        {
            bail!(
                "manifest projections must reference cityjson, gpkg, and ogc3dtiles exactly once"
            );
        }
        let mut projections = BTreeMap::new();
        for key in ["cityjson", "gpkg", "ogc3dtiles"] {
            let reference = references
                .get(key)
                .and_then(Value::as_str)
                .with_context(|| format!("manifest is missing projection {key:?}"))?;
            let projection_path = resolve_reference(parent, reference)?;
            projections.insert(key.to_string(), read_json(&projection_path)?);
        }
        Self::from_documents(semantic, projections)
    }

    /// Builds a validated specification from already resolved documents.
    ///
    /// # Errors
    ///
    /// Returns an error if the documents do not satisfy the specification contract.
    pub fn from_documents(semantic: Value, projections: BTreeMap<String, Value>) -> Result<Self> {
        if projections.len() != 3
            || ["cityjson", "gpkg", "ogc3dtiles"]
                .iter()
                .any(|key| !projections.contains_key(*key))
        {
            bail!("resolved projections must contain cityjson, gpkg, and ogc3dtiles exactly once");
        }
        super::attributes_validation::validate_bundle(&semantic, &projections)?;
        let categories = parse_categories(&semantic)?;
        Ok(Self {
            semantic,
            projections,
            categories,
        })
    }

    /// Returns the metadata class selected by an exact Tiles `LoD` selector.
    ///
    /// # Errors
    ///
    /// Returns an error if the selector is absent or ambiguous.
    pub fn tiles_class(&self, lod: &str) -> Result<&str> {
        let tilesets = self.projections["ogc3dtiles"]
            .get("tilesets")
            .and_then(Value::as_array)
            .context("Tiles projection must contain tilesets")?;
        let matching = tilesets
            .iter()
            .filter(|entry| entry.pointer("/selector/lod").and_then(Value::as_str) == Some(lod))
            .collect::<Vec<_>>();
        match matching.as_slice() {
            [entry] => entry
                .get("class")
                .and_then(Value::as_str)
                .context("selected Tiles entry has no class"),
            [] => bail!("Tiles projection has no entry with selector.lod {lod:?}"),
            _ => bail!("Tiles projection has multiple entries with selector.lod {lod:?}"),
        }
    }

    /// Returns the properties for one exact Tiles selector.
    ///
    /// # Errors
    ///
    /// Returns an error if the selector is absent or ambiguous.
    pub fn tiles_properties(&self, lod: &str) -> Result<&Map<String, Value>> {
        let tilesets = self.projections["ogc3dtiles"]
            .get("tilesets")
            .and_then(Value::as_array)
            .context("Tiles projection must contain tilesets")?;
        let matching = tilesets
            .iter()
            .filter(|entry| entry.pointer("/selector/lod").and_then(Value::as_str) == Some(lod))
            .collect::<Vec<_>>();
        match matching.as_slice() {
            [entry] => entry
                .get("properties")
                .and_then(Value::as_object)
                .context("selected Tiles entry has no properties"),
            [] => bail!("Tiles projection has no entry with selector.lod {lod:?}"),
            _ => bail!("Tiles projection has multiple entries with selector.lod {lod:?}"),
        }
    }

    /// Returns the GPKG projection containers for writer-side matching.
    #[must_use]
    pub fn gpkg_containers(&self) -> &[Value] {
        self.projections["gpkg"]
            .get("containers")
            .and_then(Value::as_array)
            .map_or(&[], Vec::as_slice)
    }

    /// Converts manifest GPKG entries to the writer's table-specific projection.
    #[must_use]
    pub fn gpkg_projection(&self) -> crate::gpkg_writer::GpkgAttributeProjection {
        let containers = self
            .gpkg_containers()
            .iter()
            .map(|container| {
                let selector = &container["selector"];
                let attributes = container
                    .get("attributes")
                    .and_then(Value::as_object)
                    .map_or_default(|attributes| {
                        attributes
                            .iter()
                            .filter_map(|(name, value)| {
                                Some((
                                    name.clone(),
                                    crate::gpkg_writer::GpkgProjectedAttribute {
                                        column: value.get("column")?.as_str()?.to_string(),
                                        storage: value.get("type")?.as_str()?.to_string(),
                                        json_encoding: value
                                            .get("encoding")
                                            .and_then(Value::as_str)
                                            == Some("json"),
                                    },
                                ))
                            })
                            .collect()
                    });
                crate::gpkg_writer::GpkgContainerProjection {
                    kind: container
                        .get("kind")
                        .and_then(Value::as_str)
                        .unwrap_or("layer")
                        .to_string(),
                    table_name: container
                        .get("name")
                        .or_else(|| container.get("table"))
                        .and_then(Value::as_str)
                        .unwrap_or_default()
                        .to_string(),
                    city_object_type: selector
                        .get("cityObjectType")
                        .and_then(Value::as_str)
                        .map(str::to_string),
                    geometry_family: selector
                        .get("geometryFamily")
                        .and_then(Value::as_str)
                        .map(str::to_string),
                    lod: selector
                        .get("lod")
                        .and_then(Value::as_str)
                        .map(str::to_string),
                    attributes,
                }
            })
            .collect();
        crate::gpkg_writer::GpkgAttributeProjection { containers }
    }

    /// Returns one semantic definition by input attribute name.
    #[must_use]
    pub fn semantic_definition(&self, name: &str) -> Option<&Value> {
        self.semantic.get(name)
    }

    /// Converts one value using the semantic definition and projection storage rule.
    #[must_use]
    pub fn convert_attribute_value(
        &self,
        name: &str,
        value: &Value,
        projection: &Value,
    ) -> Option<Value> {
        convert_value(value, self.semantic.get(name)?, projection)
    }

    fn category_contains(&self, root_name: &str, depth: usize, value: &Value) -> bool {
        let Some(catalogue) = self.categories.get(&(root_name.to_string(), depth)) else {
            return true;
        };
        let Some(definition) = semantic_definition_at_path(&self.semantic, root_name, depth) else {
            return true;
        };
        canonical_category_value(value, definition).is_some_and(|value| catalogue.contains(&value))
    }

    fn declarations(
        &self,
        format: AttributeFormat,
        tileset_lod: Option<&str>,
    ) -> Result<BTreeMap<String, BTreeMap<String, Value>>> {
        let projection = &self.projections[format.key()];
        let mut declarations = BTreeMap::new();
        match format {
            AttributeFormat::CityJson => collect_object_declarations(projection, &mut declarations),
            AttributeFormat::Gpkg => {
                if let Some(containers) = projection.get("containers").and_then(Value::as_array) {
                    for container in containers {
                        if let Some(attrs) = container.get("attributes").and_then(Value::as_object)
                        {
                            let name = container
                                .get("name")
                                .or_else(|| container.get("table"))
                                .and_then(Value::as_str)
                                .unwrap_or("container");
                            declarations
                                .insert(name.to_string(), attrs.clone().into_iter().collect());
                        }
                    }
                }
            }
            AttributeFormat::Tiles => {
                let lod =
                    tileset_lod.context("Tiles projection requires an explicit selector.lod")?;
                let tilesets = projection
                    .get("tilesets")
                    .and_then(Value::as_array)
                    .context("Tiles projection must contain tilesets")?;
                let matching = tilesets
                    .iter()
                    .filter(|entry| {
                        entry.pointer("/selector/lod").and_then(Value::as_str) == Some(lod)
                    })
                    .collect::<Vec<_>>();
                let [entry] = matching.as_slice() else {
                    bail!(
                        "Tiles projection must contain exactly one entry with selector.lod {lod:?}"
                    )
                };
                if let Some(attrs) = entry.get("properties").and_then(Value::as_object) {
                    declarations.insert("*".to_string(), attrs.clone().into_iter().collect());
                }
            }
        }
        Ok(declarations)
    }

    /// Filters and converts `CityObject` attributes for an output projection.
    ///
    /// # Errors
    ///
    /// Returns an error if selector validation or dataset scanning fails.
    pub fn prepare_cityobjects(
        &self,
        model: &mut cityjson_lib::CityModel,
        format: AttributeFormat,
        tileset_lod: Option<&str>,
        decisions: Option<&AttributeDecisions>,
    ) -> Result<()> {
        if format == AttributeFormat::Gpkg {
            return Ok(());
        }
        let local_decisions;
        let decisions = if let Some(decisions) = decisions {
            Some(decisions)
        } else {
            local_decisions = {
                let mut decisions = AttributeDecisions::default();
                decisions.observe(self, model, format, tileset_lod)?;
                decisions.finalize(self, format, tileset_lod)?;
                decisions
            };
            Some(&local_decisions)
        };
        let declarations_by_type = self.declarations(format, tileset_lod)?;
        let ids = model.cityobjects().ids().collect::<Vec<_>>();
        let mut semantic_ids = Vec::new();
        for id in ids {
            let (object_type, geometry_ids) = {
                let Some(object) = model.cityobjects().get(id) else {
                    continue;
                };
                (
                    object.type_cityobject().to_string(),
                    object.geometry().unwrap_or_default().to_vec(),
                )
            };
            if let Some(object) = model.cityobjects_mut().get_mut(id) {
                if object.attributes().is_some() {
                    let declared = declarations_by_type
                        .get(&object_type)
                        .or_else(|| declarations_by_type.get("*"));
                    prepare_attribute_map(
                        object.attributes_mut(),
                        declared,
                        &self.semantic,
                        decisions,
                        format,
                        &object_type,
                    );
                }
            }
            for geometry_id in geometry_ids {
                let Some(geometry) = model.get_geometry(geometry_id) else {
                    continue;
                };
                let Some(semantics) = geometry.semantics() else {
                    continue;
                };
                for semantic_id in semantics.surfaces().into_iter().flatten() {
                    if let Some(surface) = model.get_semantic(*semantic_id) {
                        semantic_ids.push((*semantic_id, surface.type_semantic().to_string()));
                    }
                }
            }
        }
        for (semantic_id, location) in semantic_ids {
            if model
                .get_semantic(semantic_id)
                .and_then(|surface| surface.attributes())
                .is_some()
            {
                let declared = declarations_by_type
                    .get(&location)
                    .or_else(|| declarations_by_type.get("*"));
                if let Some(surface) = model.get_semantic_mut(semantic_id) {
                    prepare_attribute_map(
                        surface.attributes_mut(),
                        declared,
                        &self.semantic,
                        decisions,
                        format,
                        &location,
                    );
                }
            }
        }
        Ok(())
    }
}

fn collect_object_declarations(
    projection: &Value,
    output: &mut BTreeMap<String, BTreeMap<String, Value>>,
) {
    if let Some(objects) = projection.get("objects").and_then(Value::as_object) {
        for (object_type, object) in objects {
            if let Some(attrs) = object.get("attributes").and_then(Value::as_object) {
                output.insert(object_type.clone(), attrs.clone().into_iter().collect());
            }
        }
    }
    if let Some(surfaces) = projection
        .get("semanticSurfaces")
        .and_then(Value::as_object)
    {
        for (surface_type, surface) in surfaces {
            if let Some(attrs) = surface.get("attributes").and_then(Value::as_object) {
                output.insert(surface_type.clone(), attrs.clone().into_iter().collect());
            }
        }
    }
}

fn matching_gpkg_object_locations(
    specification: &AttributeSpecification,
    model: &cityjson_lib::CityModel,
    object: &cityjson_lib::cityjson_types::v2_0::CityObject<
        cityjson_lib::cityjson_types::prelude::OwnedStringStorage,
    >,
    split_lod: bool,
) -> Vec<(String, BTreeMap<String, Value>)> {
    let object_type = object.type_cityobject().to_string();
    let containers = specification.gpkg_containers();
    let mut matches = BTreeMap::<String, BTreeMap<String, Value>>::new();
    let geometry_ids = object.geometry().unwrap_or_default();
    if geometry_ids.is_empty() {
        matches.insert(sanitize_location(&object_type), BTreeMap::new());
    }
    for geometry_id in geometry_ids {
        let Some(geometry) = model.get_geometry(*geometry_id) else {
            continue;
        };
        if geometry.boundaries().is_none() {
            continue;
        }
        let family = geometry.type_geometry().to_string();
        let lod = geometry.lod().map(ToString::to_string);
        let table_base = format!(
            "{}_{}",
            sanitize_location(&object_type),
            sanitize_location(&family)
        );
        let expected_table = if split_lod {
            format!(
                "{table_base}_lod{}",
                sanitize_location(lod.as_deref().unwrap_or("none"))
            )
        } else {
            table_base
        };
        let entry = matches.entry(expected_table.clone()).or_default();
        for container in containers {
            if container.get("kind").and_then(Value::as_str) != Some("layer") {
                continue;
            }
            let selector = &container["selector"];
            if selector
                .get("cityObjectType")
                .and_then(Value::as_str)
                .is_some_and(|selected| selected != object_type)
                || selector
                    .get("geometryFamily")
                    .and_then(Value::as_str)
                    .is_some_and(|selected| selected != family)
                || (split_lod
                    && selector
                        .get("lod")
                        .and_then(Value::as_str)
                        .is_some_and(|selected| Some(selected) != lod.as_deref()))
            {
                continue;
            }
            let Some(name) = container
                .get("name")
                .or_else(|| container.get("table"))
                .and_then(Value::as_str)
            else {
                continue;
            };
            if name != expected_table {
                continue;
            }
            if let Some(attributes) = container.get("attributes").and_then(Value::as_object) {
                for (name, declaration) in attributes {
                    entry
                        .entry(name.clone())
                        .or_insert_with(|| declaration.clone());
                }
            }
        }
    }
    matches.into_iter().collect()
}

fn sanitize_location(value: &str) -> String {
    let mut output = String::new();
    let mut previous_underscore = false;
    for character in value.chars() {
        let mapped = if character.is_ascii_alphanumeric() {
            character.to_ascii_lowercase()
        } else {
            '_'
        };
        if mapped == '_' {
            if !previous_underscore {
                output.push(mapped);
            }
            previous_underscore = true;
        } else {
            output.push(mapped);
            previous_underscore = false;
        }
    }
    output.trim_matches('_').to_string()
}

fn prepare_attribute_map(
    attributes: &mut cityjson_lib::cityjson_types::v2_0::OwnedAttributes,
    declared: Option<&BTreeMap<String, Value>>,
    semantic: &Value,
    decisions: Option<&AttributeDecisions>,
    format: AttributeFormat,
    location: &str,
) {
    let keys = attributes
        .keys()
        .map(ToString::to_string)
        .collect::<Vec<_>>();
    for name in keys {
        let Some(projection) = declared.and_then(|declared| declared.get(&name)) else {
            attributes.remove(&name);
            continue;
        };
        let Some(definition) = semantic.get(&name) else {
            continue;
        };
        if let Some(value) = attributes.remove(&name) {
            if matches!(
                value,
                cityjson_lib::cityjson_types::v2_0::OwnedAttributeValue::Null
            ) {
                attributes.insert(name, value);
                continue;
            }
            let decision_location = if format == AttributeFormat::Tiles {
                "*"
            } else {
                location
            };
            if decisions.and_then(|d| {
                d.convertible
                    .get(&(decision_location.to_string(), name.clone()))
            }) == Some(&false)
            {
                attributes.insert(name, value);
                continue;
            }
            let converted = attribute_to_json(&value)
                .and_then(|json| convert_value(&json, definition, projection))
                .and_then(json_to_attribute);
            attributes.insert(name, converted.unwrap_or(value));
        }
    }
}

fn attribute_to_json(
    value: &cityjson_lib::cityjson_types::v2_0::OwnedAttributeValue,
) -> Option<Value> {
    use cityjson_lib::cityjson_types::v2_0::OwnedAttributeValue as Attribute;
    match value {
        Attribute::Null => Some(Value::Null),
        Attribute::Bool(value) => Some(Value::Bool(*value)),
        Attribute::Unsigned(value) => Some(Value::from(*value)),
        Attribute::Integer(value) => Some(Value::from(*value)),
        Attribute::Float(value) => serde_json::Number::from_f64(*value).map(Value::Number),
        Attribute::String(value) => Some(Value::String(value.clone())),
        Attribute::Vec(values) => values
            .iter()
            .map(attribute_to_json)
            .collect::<Option<Vec<_>>>()
            .map(Value::Array),
        Attribute::Map(values) => values
            .iter()
            .map(|(key, value)| Some((key.clone(), attribute_to_json(value)?)))
            .collect::<Option<Map<_, _>>>()
            .map(Value::Object),
        _ => None,
    }
}

fn json_to_attribute(
    value: Value,
) -> Option<cityjson_lib::cityjson_types::v2_0::OwnedAttributeValue> {
    use cityjson_lib::cityjson_types::v2_0::OwnedAttributeValue as Attribute;
    match value {
        Value::Null => Some(Attribute::Null),
        Value::Bool(value) => Some(Attribute::Bool(value)),
        Value::Number(value) => value
            .as_i64()
            .map(Attribute::Integer)
            .or_else(|| value.as_u64().map(Attribute::Unsigned))
            .or_else(|| value.as_f64().map(Attribute::Float)),
        Value::String(value) => Some(Attribute::String(value)),
        Value::Array(values) => values
            .into_iter()
            .map(json_to_attribute)
            .collect::<Option<Vec<_>>>()
            .map(Attribute::Vec),
        Value::Object(values) => values
            .into_iter()
            .map(|(key, value)| Some((key, json_to_attribute(value)?)))
            .collect::<Option<std::collections::HashMap<_, _>>>()
            .map(Attribute::Map),
    }
}

fn attribute_storage(value: Option<&Value>) -> Option<AttributeStorage> {
    match value? {
        Value::Bool(_) => Some(AttributeStorage::Boolean),
        Value::Number(number) if number.is_i64() || number.is_u64() => {
            Some(AttributeStorage::Integer)
        }
        Value::Number(_) => Some(AttributeStorage::Float),
        Value::String(_) => Some(AttributeStorage::String),
        Value::Array(values) if values.iter().any(Value::is_array) => Some(AttributeStorage::Mixed),
        Value::Array(_) => Some(AttributeStorage::Array),
        Value::Object(_) => Some(AttributeStorage::Mixed),
        Value::Null => None,
    }
}

fn merge_storage(
    existing: Option<AttributeStorage>,
    next: Option<AttributeStorage>,
) -> Option<AttributeStorage> {
    match (existing, next) {
        (None, value) | (value, None) => value,
        (Some(left), Some(right)) if left == right => Some(left),
        (Some(AttributeStorage::Integer), Some(AttributeStorage::Float))
        | (Some(AttributeStorage::Float), Some(AttributeStorage::Integer)) => {
            Some(AttributeStorage::Float)
        }
        _ => Some(AttributeStorage::Mixed),
    }
}

pub(crate) fn convert_temporal(value: &str, format: &str) -> Option<String> {
    let items = chrono::format::StrftimeItems::new(format);
    if items
        .clone()
        .any(|item| matches!(item, chrono::format::Item::Error))
    {
        return None;
    }
    let mut parsed = chrono::format::Parsed::new();
    if chrono::format::parse(&mut parsed, value, items).is_err() {
        return None;
    }
    let date = parsed.to_naive_date();
    let time = parsed.to_naive_time();
    if date
        .as_ref()
        .err()
        .is_some_and(|error| error.kind() != chrono::format::ParseErrorKind::NotEnough)
        || time
            .as_ref()
            .err()
            .is_some_and(|error| error.kind() != chrono::format::ParseErrorKind::NotEnough)
    {
        return None;
    }
    if let Ok(datetime) = parsed.to_naive_datetime_with_offset(parsed.offset.unwrap_or(0)) {
        let formatted = if let Some(offset) = parsed.offset {
            use chrono::TimeZone;
            let timezone = chrono::FixedOffset::east_opt(offset)?;
            let zoned = timezone.from_local_datetime(&datetime).single()?;
            safe_temporal_format(
                zoned.format_with_items(chrono::format::StrftimeItems::new(format)),
            )
        } else {
            safe_temporal_format(
                datetime.format_with_items(chrono::format::StrftimeItems::new(format)),
            )
        };
        return formatted;
    }
    if parsed.offset.is_some() {
        return Some(value.to_string());
    }
    let has_date_fields = parsed.year.is_some()
        || parsed.isoyear.is_some()
        || parsed.month.is_some()
        || parsed.day.is_some()
        || parsed.ordinal.is_some();
    let has_time_fields = parsed.hour_div_12.is_some()
        || parsed.hour_mod_12.is_some()
        || parsed.minute.is_some()
        || parsed.second.is_some()
        || parsed.nanosecond.is_some();
    if !has_time_fields {
        if let Ok(date) = date {
            return safe_temporal_format(
                date.format_with_items(chrono::format::StrftimeItems::new(format)),
            );
        }
    }
    if !has_date_fields {
        if let Ok(time) = time {
            return safe_temporal_format(
                time.format_with_items(chrono::format::StrftimeItems::new(format)),
            );
        }
    }
    Some(value.to_string())
}

fn safe_temporal_format(value: impl std::fmt::Display) -> Option<String> {
    use std::fmt::Write;
    let mut output = String::new();
    write!(&mut output, "{value}").ok()?;
    Some(output)
}

fn valid_temporal(value: &str, format: &str) -> bool {
    convert_temporal(value, format).is_some()
}

pub(crate) fn canonical_category_key(key: &str, definition: &Value) -> Result<String> {
    let kind = definition
        .get("type")
        .and_then(Value::as_str)
        .context("semantic definition requires a type")?;
    match kind {
        "string" => Ok(format!("s:{key}")),
        "bool" => match key.trim().to_ascii_lowercase().as_str() {
            "true" | "1" | "yes" => Ok("b:true".into()),
            "false" | "0" | "no" => Ok("b:false".into()),
            _ => bail!("invalid boolean category key {key:?}"),
        },
        "int" => key
            .parse::<i64>()
            .map(|value| format!("i:{value}"))
            .or_else(|_| key.parse::<u64>().map(|value| format!("i:{value}")))
            .context("invalid integer category key"),
        "float" => {
            let value = key.parse::<f64>().context("invalid float category key")?;
            if !value.is_finite() {
                bail!("float category key must be finite");
            }
            Ok(format!(
                "f:{:016x}",
                if value == 0.0 {
                    0.0f64.to_bits()
                } else {
                    value.to_bits()
                }
            ))
        }
        "date" | "datetime" => {
            let format = definition
                .get("valueFormat")
                .and_then(Value::as_str)
                .context("temporal categories require valueFormat")?;
            let normalized =
                convert_temporal(key, format).context("invalid temporal category value")?;
            Ok(format!("t:{normalized}"))
        }
        _ => bail!("categories are unsupported for {kind}"),
    }
}

fn canonical_category_value(value: &Value, definition: &Value) -> Option<String> {
    let kind = definition.get("type").and_then(Value::as_str)?;
    match kind {
        "string" => value.as_str().map(|value| format!("s:{value}")),
        "bool" => value.as_bool().map(|value| format!("b:{value}")),
        "int" => value
            .as_i64()
            .map(|value| format!("i:{value}"))
            .or_else(|| value.as_u64().map(|value| format!("i:{value}"))),
        "float" => value
            .as_f64()
            .filter(|value| value.is_finite())
            .map(|value| {
                format!(
                    "f:{:016x}",
                    if value == 0.0 {
                        0.0f64.to_bits()
                    } else {
                        value.to_bits()
                    }
                )
            }),
        "date" | "datetime" => value.as_str().map(|value| format!("t:{value}")),
        _ => None,
    }
}

fn parse_categories(semantic: &Value) -> Result<BTreeMap<(String, usize), BTreeSet<String>>> {
    fn visit(
        root_name: &str,
        depth: usize,
        definition: &Value,
        output: &mut BTreeMap<(String, usize), BTreeSet<String>>,
    ) -> Result<()> {
        let kind = definition
            .get("type")
            .and_then(Value::as_str)
            .context("semantic definition requires a type")?;
        if let Some(values) = definition.get("values") {
            let values = values
                .as_object()
                .context("categorical values must be an object")?;
            let mut parsed = BTreeSet::new();
            for key in values.keys() {
                parsed.insert(canonical_category_key(key, definition)?);
            }
            output.insert((root_name.to_string(), depth), parsed);
        }
        if kind == "array" {
            visit(
                root_name,
                depth + 1,
                definition
                    .get("items")
                    .context("array definition requires items")?,
                output,
            )?;
        }
        Ok(())
    }
    let mut output = BTreeMap::new();
    for (name, definition) in semantic
        .as_object()
        .context("semantic catalogue must be an object")?
    {
        visit(name, 0, definition, &mut output)?;
    }
    Ok(output)
}

fn semantic_definition_at_path<'a>(
    semantic: &'a Value,
    root_name: &str,
    depth: usize,
) -> Option<&'a Value> {
    let mut definition = semantic.get(root_name)?;
    for _ in 0..depth {
        definition = definition.get("items")?;
    }
    Some(definition)
}

fn value_contains_unsigned_over_i64(value: Option<&Value>) -> bool {
    match value {
        Some(Value::Number(number)) => number.as_u64().is_some_and(|value| value > i64::MAX as u64),
        Some(Value::Array(values)) => values
            .iter()
            .any(|value| value_contains_unsigned_over_i64(Some(value))),
        Some(Value::Object(values)) => values
            .values()
            .any(|value| value_contains_unsigned_over_i64(Some(value))),
        _ => false,
    }
}

fn value_contains_inexact_integer_f64(value: Option<&Value>) -> bool {
    match value {
        Some(Value::Number(number)) => {
            number
                .as_i64()
                .is_some_and(|value| !i64_is_exact_f64(value))
                || number
                    .as_u64()
                    .is_some_and(|value| !u64_is_exact_f64(value))
        }
        Some(Value::Array(values)) => values
            .iter()
            .any(|value| value_contains_inexact_integer_f64(Some(value))),
        Some(Value::Object(values)) => values
            .values()
            .any(|value| value_contains_inexact_integer_f64(Some(value))),
        _ => false,
    }
}

fn encoded_marker_collision(value: Option<&Value>, marker: &Value, projection: &Value) -> bool {
    let Some(value) = value else { return false };
    let component = projection
        .get("componentType")
        .or_else(|| projection.get("type"))
        .and_then(Value::as_str)
        .unwrap_or_default();
    let encoding = projection.get("encoding").and_then(Value::as_str);
    encoded_storage_value(value, component, encoding)
        == encoded_storage_value(marker, component, encoding)
}

fn encoded_storage_value(value: &Value, component: &str, encoding: Option<&str>) -> Option<Value> {
    if encoding == Some("boolean-integer") {
        return value
            .as_bool()
            .map(|value| Value::from(i64::from(value)))
            .or_else(|| value.as_i64().map(Value::from))
            .or_else(|| value.as_u64().map(Value::from));
    }
    if component == "BOOLEAN" {
        return value.as_bool().map(Value::Bool);
    }
    if component == "STRING" {
        return value.as_str().map(|value| Value::String(value.to_string()));
    }
    if component.starts_with("FLOAT") {
        let number = value.as_f64()?;
        let number = if component == "FLOAT32" {
            narrow_float32(number)?
        } else {
            number
        };
        return serde_json::Number::from_f64(number).map(Value::Number);
    }
    if component.starts_with("INT") || component == "INTEGER" {
        return value.as_i64().map(Value::from);
    }
    if component.starts_with("UINT") {
        return value.as_u64().map(Value::from);
    }
    Some(value.clone())
}

fn convert_value(value: &Value, semantic: &Value, projection: &Value) -> Option<Value> {
    let kind = semantic.get("type").and_then(Value::as_str)?;
    match kind {
        "string" => match value {
            Value::String(text) => Some(Value::String(text.clone())),
            Value::Bool(boolean) => Some(Value::String(boolean.to_string())),
            Value::Number(number) => Some(Value::String(number.to_string())),
            _ => None,
        },
        "date" | "datetime" => match value {
            Value::String(text) => {
                let format = semantic.get("valueFormat").and_then(Value::as_str)?;
                convert_temporal(text, format).map(Value::String)
            }
            _ => None,
        },
        "bool" => match value {
            Value::Bool(boolean) => Some(Value::Bool(*boolean)),
            Value::Number(number) => number
                .as_f64()
                .filter(|number| number.is_finite())
                .map(|number| Value::Bool(number != 0.0)),
            Value::String(text) => match text.trim().to_ascii_lowercase().as_str() {
                "true" | "1" | "yes" => Some(Value::Bool(true)),
                "false" | "0" | "no" => Some(Value::Bool(false)),
                _ => None,
            },
            _ => None,
        },
        "int" => match value {
            Value::Bool(boolean) => Some(Value::from(i64::from(*boolean))),
            Value::Number(number) => {
                let integer = number
                    .as_i64()
                    .map(Value::from)
                    .or_else(|| number.as_u64().map(Value::from))
                    .or_else(|| number.as_f64().and_then(float_to_integer))?;
                if !integer_in_range(&integer, projection) {
                    return None;
                }
                Some(integer)
            }
            Value::String(text) => text
                .parse::<i64>()
                .ok()
                .map(Value::from)
                .or_else(|| text.parse::<u64>().ok().map(Value::from))
                .or_else(|| text.parse::<f64>().ok().and_then(float_to_integer))
                .filter(|integer| integer_in_range(integer, projection)),
            _ => None,
        },
        "float" => convert_float(value, semantic, projection),
        "array" => {
            let items = semantic.get("items")?;
            value
                .as_array()?
                .iter()
                .map(|item| {
                    if item.is_null() {
                        return (items.get("nullable").and_then(Value::as_bool) == Some(true))
                            .then_some(Value::Null);
                    }
                    convert_value(item, items, projection)
                })
                .collect::<Option<Vec<_>>>()
                .map(Value::Array)
        }
        _ => None,
    }
}

fn is_invalid_temporal(semantic: &Value, value: Option<&Value>) -> bool {
    matches!(
        semantic.get("type").and_then(Value::as_str),
        Some("date" | "datetime")
    ) && value.is_none_or(|value| {
        value
            .as_str()
            .zip(semantic.get("valueFormat").and_then(Value::as_str))
            .is_none_or(|(value, format)| !valid_temporal(value, format))
    })
}

fn convert_float(value: &Value, semantic: &Value, projection: &Value) -> Option<Value> {
    let (number, source_integer) = match value {
        Value::Number(number) => {
            if number
                .as_i64()
                .is_some_and(|integer| !i64_is_exact_f64(integer))
                || number
                    .as_u64()
                    .is_some_and(|integer| !u64_is_exact_f64(integer))
            {
                return None;
            }
            (
                number.as_f64()?,
                number.as_i64().is_some() || number.as_u64().is_some(),
            )
        }
        Value::Bool(boolean) => (f64::from(u8::from(*boolean)), false),
        Value::String(text) => {
            let parsed_i64 = text.parse::<i64>().ok();
            let parsed_u64 = text.parse::<u64>().ok();
            if parsed_i64.is_some_and(|integer| !i64_is_exact_f64(integer))
                || parsed_u64.is_some_and(|integer| !u64_is_exact_f64(integer))
            {
                return None;
            }
            (
                text.parse::<f64>().ok()?,
                parsed_i64.is_some() || parsed_u64.is_some(),
            )
        }
        _ => return None,
    };
    if !number.is_finite() {
        return None;
    }
    let rounded = if let Some(precision) = semantic.get("precision").and_then(Value::as_u64) {
        let factor = 10_f64.powi(i32::try_from(precision.min(17)).ok()?);
        if number.abs() > f64::MAX / factor {
            number
        } else {
            (number * factor).round_ties_even() / factor
        }
    } else {
        number
    };
    let component = projection
        .get("type")
        .or_else(|| projection.get("componentType"))
        .and_then(Value::as_str);
    let narrowed = if component == Some("FLOAT32") {
        narrow_float32(rounded)?
    } else {
        rounded
    };
    if !narrowed.is_finite() || (source_integer && narrowed.to_bits() != number.to_bits()) {
        return None;
    }
    serde_json::Number::from_f64(narrowed).map(Value::Number)
}

fn narrow_float32(number: f64) -> Option<f64> {
    num_traits::ToPrimitive::to_f32(&number).map(f64::from)
}

fn float_to_integer(number: f64) -> Option<Value> {
    if !number.is_finite() {
        return None;
    }
    let number = number.trunc();
    if (I64_MIN_F64..I64_UPPER_EXCLUSIVE).contains(&number) {
        format!("{number:.0}").parse::<i64>().ok().map(Value::from)
    } else if (I64_UPPER_EXCLUSIVE..U64_UPPER_EXCLUSIVE).contains(&number) {
        format!("{number:.0}").parse::<u64>().ok().map(Value::from)
    } else {
        None
    }
}

fn i64_is_exact_f64(value: i64) -> bool {
    u64_is_exact_f64(value.unsigned_abs())
}

fn u64_is_exact_f64(value: u64) -> bool {
    let significant_bits = value.bit_width();
    significant_bits <= 53 || value.trailing_zeros() >= significant_bits - 53
}

fn integer_in_range(value: &Value, projection: &Value) -> bool {
    let storage = projection
        .get("type")
        .or_else(|| projection.get("componentType"))
        .and_then(Value::as_str);
    let range = match storage {
        Some("INTEGER" | "INT64") => (i128::from(i64::MIN), i128::from(i64::MAX)),
        Some("INT32") => (i128::from(i32::MIN), i128::from(i32::MAX)),
        Some("INT16") => (i128::from(i16::MIN), i128::from(i16::MAX)),
        Some("INT8") => (i128::from(i8::MIN), i128::from(i8::MAX)),
        Some("UINT64") => (0, i128::from(u64::MAX)),
        Some("UINT32") => (0, i128::from(u32::MAX)),
        Some("UINT16") => (0, i128::from(u16::MAX)),
        Some("UINT8") => (0, i128::from(u8::MAX)),
        _ => return true,
    };
    value
        .as_i64()
        .map(i128::from)
        .or_else(|| value.as_u64().map(i128::from))
        .is_some_and(|value| value >= range.0 && value <= range.1)
}

fn reference_path(parent: &Path, manifest: &Value, key: &str) -> Result<PathBuf> {
    let reference = manifest
        .get(key)
        .and_then(Value::as_str)
        .with_context(|| format!("manifest is missing {key:?} reference"))?;
    resolve_reference(parent, reference)
}

fn resolve_reference(parent: &Path, reference: &str) -> Result<PathBuf> {
    if reference.contains("://")
        || reference.starts_with('/')
        || reference.contains('?')
        || reference.contains('#')
    {
        bail!("specification reference must be a relative file URI path: {reference:?}");
    }
    let decoded = decode_uri_path(reference)?;
    if decoded.is_absolute() {
        bail!("specification reference must be relative: {reference:?}");
    }
    Ok(parent.join(decoded))
}

fn decode_uri_path(reference: &str) -> Result<PathBuf> {
    let bytes = reference.as_bytes();
    let mut decoded = Vec::with_capacity(bytes.len());
    let mut index = 0;
    while index < bytes.len() {
        if bytes[index] == b'%' {
            let digits = bytes
                .get(index + 1..index + 3)
                .context("invalid percent escape in specification reference")?;
            let hex = std::str::from_utf8(digits)
                .context("invalid percent escape in specification reference")?;
            decoded.push(
                u8::from_str_radix(hex, 16)
                    .context("invalid percent escape in specification reference")?,
            );
            index += 3;
        } else {
            decoded.push(bytes[index]);
            index += 1;
        }
    }
    Ok(PathBuf::from(
        String::from_utf8(decoded).context("specification reference is not valid UTF-8")?,
    ))
}

fn read_json(path: &Path) -> Result<Value> {
    let bytes = fs::read(path)
        .with_context(|| format!("read specification document {}", path.display()))?;
    super::attributes_validation::parse_json(&bytes)
        .with_context(|| format!("parse specification document {}", path.display()))
}
