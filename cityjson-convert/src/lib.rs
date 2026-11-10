pub mod attributes;
mod attributes_validation;
pub mod gltf_writer;
pub mod gpkg_writer;
pub mod obj_writer;
pub mod tabular;
#[path = "triangle-mesh.rs"]
mod triangle_mesh;
pub mod tsv_writer;

pub use gpkg_writer::{
    convert_to_gpkg, write_metadata_gpkg, write_tiled_metadata_gpkg, GpkgExportOptions,
};
pub use tabular::{
    semantic_primitive_geometry, tabulate_addresses, tabulate_cityobject_hierarchy,
    tabulate_cityobjects, tabulate_model_metadata, tabulate_semantic_assignments,
    tabulate_semantic_hierarchy, tabulate_semantic_primitives, tabulate_semantics,
    tabulate_tiled_metadata, AddressRow, AddressRowRef, AddressTable, CityObjectHierarchyTable,
    CityObjectRow, CityObjectTable, ColumnOrigin, ColumnSchema, HierarchyRow, IdList, LogicalType,
    MetadataRow, MetadataRowRef, MetadataTable, PrimitiveType, SemanticAssignmentRow,
    SemanticAssignmentTable, SemanticHierarchyRow, SemanticHierarchyTable,
    SemanticPrimitiveGeometry, SemanticPrimitiveRow, SemanticPrimitiveRowRef,
    SemanticPrimitiveTable, SemanticRow, SemanticRowRef, SemanticTable, TableSchema, TileMetadata,
    TiledMetadataTable, Value,
};
pub use tsv_writer::{
    convert_to_tsv, write_addresses_tsv, write_cityobject_hierarchy_tsv, write_cityobjects_tsv,
    write_metadata_tsv, write_semantic_hierarchy_tsv, write_semantics_tsv,
    write_tiled_metadata_tsv, TsvExportOptions, TsvWriteOptions,
};

use std::collections::BTreeMap;
use std::fs;
use std::fs::File;
use std::io::Write;
use std::path::Path;
use std::sync::Arc;

use anyhow::Result;
use cityjson_lib::CityModel;

#[derive(Clone, Debug, Default)]
pub struct JsonExportOptions {
    pub writer: cityjson_lib::json::WriteOptions,
    pub attribute_specification: Option<Arc<attributes::AttributeSpecification>>,
    pub attribute_decisions: Option<Arc<attributes::AttributeDecisions>>,
}

/// Builds a filename with an optional label before its complete extension.
/// `extension` excludes the leading dot, for example `city.json`.
#[must_use]
pub fn output_filename(stem: &str, extension: &str, suffix: Option<&str>) -> String {
    match suffix {
        Some(suffix) => format!("{stem}-{suffix}.{extension}"),
        None => format!("{stem}.{extension}"),
    }
}

#[derive(Clone, Debug)]
pub struct CityJsonSeqExportOptions {
    pub scale: [f64; 3],
    pub attribute_specification: Option<Arc<attributes::AttributeSpecification>>,
    pub attribute_decisions: Option<Arc<attributes::AttributeDecisions>>,
}

impl Default for CityJsonSeqExportOptions {
    fn default() -> Self {
        Self {
            scale: [0.001, 0.001, 0.001],
            attribute_specification: None,
            attribute_decisions: None,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub enum GeometryPlacement {
    #[default]
    SourceCoordinates,
    EcefRelative {
        source_crs: String,
        origin: [f64; 3],
    },
    Enu {
        source_crs: String,
        ecef_origin: [f64; 3],
        east: [f64; 3],
        north: [f64; 3],
        up: [f64; 3],
    },
}

#[derive(Clone, Debug)]
pub struct GeographicClipRegion {
    pub source_crs: String,
    pub west: f64,
    pub south: f64,
    pub east: f64,
    pub north: f64,
}

#[derive(Clone, Debug)]
#[allow(clippy::struct_excessive_bools)]
pub struct ExportOptions {
    pub native_glb_color: String,
    pub metadata_class_name: String,
    pub feature_type_colors: BTreeMap<String, String>,
    pub geometry_placement: GeometryPlacement,
    pub clip_bbox: Option<[f64; 6]>,
    pub clip_geographic_region: Option<GeographicClipRegion>,
    pub smooth_normals: bool,
    pub quantize_geometry: bool,
    pub meshopt_compression: bool,
    pub attribute_specification: Option<Arc<attributes::AttributeSpecification>>,
    pub attribute_decisions: Option<Arc<attributes::AttributeDecisions>>,
    pub attribute_tileset: Option<String>,
}

impl Default for ExportOptions {
    fn default() -> Self {
        Self {
            native_glb_color: "#FFC0CB".to_string(),
            metadata_class_name: "cityobject".to_string(),
            feature_type_colors: BTreeMap::new(),
            geometry_placement: GeometryPlacement::default(),
            clip_bbox: None,
            clip_geographic_region: None,
            smooth_normals: false,
            quantize_geometry: true,
            meshopt_compression: true,
            attribute_specification: None,
            attribute_decisions: None,
            attribute_tileset: None,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct ObjExportOptions {
    pub clip_bbox: Option<[f64; 6]>,
}

/// Converts a `CityJSON` model to a GLB file.
///
/// # Errors
///
/// Returns an error when the output directory cannot be created or GLB writing
/// fails.
pub fn convert_to_glb<P: AsRef<Path>>(
    model: &CityModel,
    output: P,
    options: &ExportOptions,
) -> Result<attributes::AttributeDecisions> {
    let mut resolved_options = options.clone();
    if let Some(specification) = &resolved_options.attribute_specification {
        let lod = resolved_options
            .attribute_tileset
            .as_deref()
            .ok_or_else(|| {
                anyhow::anyhow!(
                    "Tiles specification requires an explicit --attribute-tileset selector"
                )
            })?;
        resolved_options.metadata_class_name = specification.tiles_class(lod)?.to_string();
        gltf_writer::validate_metadata_property_names(specification, lod)?;
        if resolved_options.attribute_decisions.is_none() {
            let mut decisions = attributes::AttributeDecisions::default();
            decisions.observe(
                specification,
                model,
                attributes::AttributeFormat::Tiles,
                Some(lod),
            )?;
            decisions.finalize(specification, attributes::AttributeFormat::Tiles, Some(lod))?;
            resolved_options.attribute_decisions = Some(Arc::new(decisions));
        }
    } else if resolved_options.attribute_tileset.is_some() {
        anyhow::bail!("Tiles selector requires an attribute specification");
    }
    let output = output.as_ref();
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent)?;
    }
    gltf_writer::write_city_model_glb(model, output, &resolved_options)?;
    Ok(resolved_options
        .attribute_decisions
        .as_deref()
        .cloned()
        .unwrap_or_default())
}

/// Converts a `CityJSON` model to a Wavefront OBJ file.
///
/// # Errors
///
/// Returns an error when the output directory cannot be created or OBJ writing
/// fails.
pub fn convert_to_obj<P: AsRef<Path>>(
    model: &CityModel,
    output: P,
    options: &ObjExportOptions,
) -> Result<()> {
    let output = output.as_ref();
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent)?;
    }
    obj_writer::write_city_model_obj(model, output, options)
}

/// Converts a `CityJSON` model to a `CityJSON` file.
///
/// # Errors
///
/// Returns an error when the output directory cannot be created or `CityJSON`
/// writing fails.
pub fn convert_to_cityjson<P: AsRef<Path>>(
    model: &mut CityModel,
    output: P,
    options: &JsonExportOptions,
) -> Result<attributes::AttributeDecisions> {
    let mut resolved_decisions = options.attribute_decisions.as_deref().cloned();
    if let Some(specification) = &options.attribute_specification {
        if resolved_decisions.is_none() {
            let mut decisions = attributes::AttributeDecisions::default();
            decisions.observe(
                specification,
                model,
                attributes::AttributeFormat::CityJson,
                None,
            )?;
            decisions.finalize(specification, attributes::AttributeFormat::CityJson, None)?;
            resolved_decisions = Some(decisions);
        }
        specification.prepare_cityobjects(
            model,
            attributes::AttributeFormat::CityJson,
            None,
            resolved_decisions.as_ref(),
        )?;
    }
    let output = output.as_ref();
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent)?;
    }
    let mut file = File::create(output)?;
    let mut buffer = Vec::new();
    cityjson_lib::json::to_writer_with_options(&mut buffer, model, options.writer)?;
    let mut root: serde_json::Value = serde_json::from_slice(&buffer)?;
    if root.get("type").and_then(serde_json::Value::as_str) == Some("CityJSONFeature") {
        if let Some(root) = root.as_object_mut() {
            root.insert(
                "type".to_string(),
                serde_json::Value::String("CityJSON".to_string()),
            );
            root.insert(
                "version".to_string(),
                serde_json::Value::String("2.0".to_string()),
            );
            root.remove("id");
        }
    }
    if options.writer.pretty {
        serde_json::to_writer_pretty(&mut file, &root)?;
    } else {
        serde_json::to_writer(&mut file, &root)?;
    }
    file.write_all(b"\n")?;
    Ok(resolved_decisions.unwrap_or_default())
}

/// Converts feature models to a `CityJSONSeq` file.
///
/// # Errors
///
/// Returns an error when the output directory cannot be created or `CityJSONSeq`
/// writing fails.
pub fn convert_to_cityjsonseq<P: AsRef<Path>>(
    base_root: &CityModel,
    feature_models: &mut [CityModel],
    output: P,
    options: &CityJsonSeqExportOptions,
) -> Result<attributes::AttributeDecisions> {
    let decisions = prepare_cityjsonseq_models(feature_models, options)?;
    let output = output.as_ref();
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent)?;
    }
    let mut file = File::create(output)?;
    write_cityjsonseq_prepared(&mut file, base_root, feature_models, options)?;
    Ok(decisions.unwrap_or_default())
}

/// Writes feature models to a `CityJSONSeq` writer.
///
/// # Errors
///
/// Returns an error when `CityJSONSeq` writing fails.
pub fn write_cityjsonseq<W: Write>(
    writer: &mut W,
    base_root: &CityModel,
    feature_models: &mut [CityModel],
    options: &CityJsonSeqExportOptions,
) -> Result<attributes::AttributeDecisions> {
    let decisions = prepare_cityjsonseq_models(feature_models, options)?;
    write_cityjsonseq_prepared(writer, base_root, feature_models, options)?;
    Ok(decisions.unwrap_or_default())
}

fn prepare_cityjsonseq_models(
    feature_models: &mut [CityModel],
    options: &CityJsonSeqExportOptions,
) -> Result<Option<attributes::AttributeDecisions>> {
    if let Some(specification) = &options.attribute_specification {
        let decisions = if let Some(decisions) = options.attribute_decisions.as_deref() {
            decisions.clone()
        } else {
            let mut decisions = attributes::AttributeDecisions::default();
            for model in feature_models.iter() {
                decisions.observe(
                    specification,
                    model,
                    attributes::AttributeFormat::CityJson,
                    None,
                )?;
            }
            decisions.finalize(specification, attributes::AttributeFormat::CityJson, None)?;
            decisions
        };
        for model in feature_models.iter_mut() {
            specification.prepare_cityobjects(
                model,
                attributes::AttributeFormat::CityJson,
                None,
                Some(&decisions),
            )?;
        }
        Ok(Some(decisions))
    } else {
        Ok(None)
    }
}

fn write_cityjsonseq_prepared<W: Write>(
    writer: &mut W,
    base_root: &CityModel,
    feature_models: &[CityModel],
    options: &CityJsonSeqExportOptions,
) -> Result<()> {
    cityjson_lib::json::write_cityjsonseq_auto_transform_refs(
        writer,
        base_root,
        feature_models.iter(),
        options.scale,
    )?;
    Ok(())
}
