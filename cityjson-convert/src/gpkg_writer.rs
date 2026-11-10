use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{bail, ensure, Context, Result};
use cityjson_lib::cityjson_types::v2_0::boundary::Boundary;
use cityjson_lib::cityjson_types::v2_0::{GeometryType, VertexIndex};
use cityjson_lib::CityModel;
use rusqlite::types::Value as SqlValue;
use rusqlite::{params, params_from_iter, Connection, Transaction};

use crate::{
    tabular::{
        geometry_ref_to_wkb, semantic_primitive_geometry, tabulate_cityobject_type_schema,
        value_to_json,
    },
    tabulate_addresses, tabulate_cityobject_hierarchy, tabulate_cityobjects,
    tabulate_model_metadata, tabulate_semantic_hierarchy, tabulate_semantic_primitives,
    AddressTable, CityObjectHierarchyTable, CityObjectRow, LogicalType, MetadataTable,
    SemanticHierarchyTable, SemanticPrimitiveTable, TableSchema, TiledMetadataTable, Value,
};

const GPKG_APPLICATION_ID: i32 = 0x4750_4b47;
const GPKG_USER_VERSION: i32 = 10300;
const GPB_MAGIC: &[u8; 2] = b"GP";
const GPKG_GEOM_COLUMN_NAME: &str = "geom";
const GPKG_CRS_WKT_EXTENSION_URI: &str = "https://www.geopackage.org/spec/#extension_crs_wkt";
const SQLITE_LAST_CHANGE_SQL: &str = "SELECT strftime('%Y-%m-%dT%H:%M:%fZ', 'now')";

#[derive(Clone, Debug, Default)]
#[allow(clippy::struct_excessive_bools)]
pub struct GpkgExportOptions {
    pub include_semantics: bool,
    pub include_address: bool,
    pub include_hierarchy: bool,
    pub include_metadata: bool,
    pub split_lod: bool,
    /// Optional projection entries matched against generated table locations.
    pub attribute_projection: Option<GpkgAttributeProjection>,
    /// Validated semantic and `GeoPackage` projection documents.
    pub attribute_specification: Option<Arc<crate::attributes::AttributeSpecification>>,
    /// Dataset-wide field decisions collected before tile export.
    pub attribute_decisions: Option<Arc<crate::attributes::AttributeDecisions>>,
}

/// `GeoPackage` attribute projection entries resolved from a validated manifest.
#[derive(Clone, Debug, Default)]
pub struct GpkgAttributeProjection {
    /// Projection containers. Only entries matching a generated table are used.
    pub containers: Vec<GpkgContainerProjection>,
}

/// One projection entry for a generated `GeoPackage` table.
#[derive(Clone, Debug)]
pub struct GpkgContainerProjection {
    /// Projection container kind (`layer` or `semantics`).
    pub kind: String,
    /// Container table name.
    pub table_name: String,
    /// Selected `CityObject` type, when specified.
    pub city_object_type: Option<String>,
    /// Selected geometry family, when specified.
    pub geometry_family: Option<String>,
    /// Selected `LoD`, when specified.
    pub lod: Option<String>,
    /// Projected columns keyed by actual input attribute name.
    pub attributes: BTreeMap<String, GpkgProjectedAttribute>,
}

/// Physical storage mapping for one `GeoPackage` `CityObject` attribute.
#[derive(Clone, Debug)]
pub struct GpkgProjectedAttribute {
    /// Physical `GeoPackage` column name.
    pub column: String,
    /// Supported `SQLite` storage declaration (`INTEGER`, `REAL`, or `TEXT`).
    pub storage: String,
    /// Whether the projection requests JSON text encoding.
    pub json_encoding: bool,
}

#[derive(Debug)]
struct FeatureLayerState<'model> {
    insert_sql: String,
    schema: TableSchema<'model>,
    extent: Option<[f64; 6]>,
}

type FeatureLayerKey = (String, String, Option<String>);

/// Converts a `CityJSON` model to a `GeoPackage` file.
///
/// # Errors
///
/// Returns an error when the output directory cannot be created, metadata or
/// geometry cannot be resolved, or the `GeoPackage` cannot be written.
pub fn convert_to_gpkg<P: AsRef<Path>>(
    model: &CityModel,
    output: P,
    options: &GpkgExportOptions,
) -> Result<crate::attributes::AttributeDecisions> {
    let output = output.as_ref();
    let attributes = resolve_gpkg_attributes(model, options)?;
    let attribute_decisions = &attributes.decisions;
    let resolved_srs = resolve_srs(model)?;
    let cityobjects = tabulate_cityobjects(model)?;
    let cityobject_rows = cityobjects.rows().collect::<Vec<_>>();
    let cityobject_type_schemas = cityobject_type_schemas(model, &cityobject_rows)?;
    validate_projected_layer_schemas(options, &attributes, &cityobject_type_schemas)?;
    let auxiliary = prepare_auxiliary_tables(model, options)?;
    write_gpkg_file(GpkgOutputInput {
        model,
        output,
        options,
        attributes: &attributes,
        resolved_srs: &resolved_srs,
        cityobject_rows: &cityobject_rows,
        cityobject_type_schemas: &cityobject_type_schemas,
        auxiliary,
    })?;
    Ok(attribute_decisions.as_ref().clone())
}

struct GpkgOutputInput<'a, 'rows, 'model> {
    model: &'model CityModel,
    output: &'a Path,
    options: &'a GpkgExportOptions,
    attributes: &'a ResolvedGpkgAttributes,
    resolved_srs: &'a ResolvedSrs,
    cityobject_rows: &'rows [CityObjectRow<'rows, 'model>],
    cityobject_type_schemas: &'a BTreeMap<String, TableSchema<'model>>,
    auxiliary: AuxiliaryTables<'model>,
}

fn write_gpkg_file(input: GpkgOutputInput<'_, '_, '_>) -> Result<()> {
    let GpkgOutputInput {
        model,
        output,
        options,
        attributes,
        resolved_srs,
        cityobject_rows,
        cityobject_type_schemas,
        auxiliary,
    } = input;
    let attribute_decisions = &attributes.decisions;
    let attribute_projection = &attributes.projection;
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent)?;
    }

    if output.exists() {
        fs::remove_file(output)
            .with_context(|| format!("remove existing output {}", output.display()))?;
    }

    let mut conn = Connection::open(output)
        .with_context(|| format!("open GeoPackage {}", output.display()))?;
    conn.execute_batch(&format!(
        "PRAGMA application_id = {GPKG_APPLICATION_ID};\nPRAGMA user_version = {GPKG_USER_VERSION};\nPRAGMA foreign_keys = ON;\nPRAGMA journal_mode = OFF;\nPRAGMA synchronous = OFF;"
    ))?;
    let tx = conn.transaction()?;
    let last_change: String = tx.query_row(SQLITE_LAST_CHANGE_SQL, [], |row| row.get(0))?;

    create_core_tables(&tx)?;
    insert_standard_spatial_ref_systems(&tx, resolved_srs)?;

    let mut used_table_names = HashSet::new();
    let mut feature_layer_names = BTreeMap::new();
    let mut feature_layers: BTreeMap<String, FeatureLayerState<'_>> = BTreeMap::new();

    export_feature_layers(
        &FeatureLayerExport {
            tx: &tx,
            model,
            cityobject_rows,
            cityobject_type_schemas,
            srs_id: resolved_srs.srs_id,
            last_change: &last_change,
            split_lod: options.split_lod,
            attribute_projection: attribute_projection.clone(),
            attribute_specification: options.attribute_specification.clone(),
            attribute_decisions: Some(attribute_decisions.clone()),
        },
        &mut used_table_names,
        &mut feature_layer_names,
        &mut feature_layers,
    )?;

    let metadata_table = write_auxiliary_tables(
        &tx,
        auxiliary,
        model,
        attributes,
        resolved_srs,
        &last_change,
        &mut feature_layers,
    )?;

    update_feature_layer_extents(&tx, &feature_layers)?;
    tx.commit()?;

    if let Some(metadata_table) = metadata_table {
        write_metadata_sidecar_gpkg(output, model, &metadata_table, resolved_srs, &last_change)?;
    }

    Ok(())
}

fn write_auxiliary_tables<'model>(
    tx: &Transaction<'_>,
    auxiliary: AuxiliaryTables<'model>,
    model: &'model CityModel,
    attributes: &ResolvedGpkgAttributes,
    resolved_srs: &ResolvedSrs,
    last_change: &str,
    feature_layers: &mut BTreeMap<String, FeatureLayerState<'model>>,
) -> Result<Option<MetadataTable<'model>>> {
    if let Some((cityobject_hierarchy, semantic_hierarchy)) = auxiliary.hierarchy {
        create_cityobject_hierarchy_table(tx, last_change)?;
        insert_cityobject_hierarchy(tx, &cityobject_hierarchy)?;
        create_semantic_hierarchy_table(tx, last_change)?;
        insert_semantic_hierarchy(tx, &semantic_hierarchy)?;
    }

    if let Some(semantics_table) = auxiliary.semantics {
        let (semantic_schema, semantic_indices) = projected_semantic_schema(
            semantics_table.schema(),
            attributes.projection.as_ref(),
            Some(attributes.decisions.as_ref()),
        );
        create_semantics_table(tx, &semantic_schema, resolved_srs.srs_id, last_change)?;
        let extent = insert_semantics_rows(
            tx,
            &SemanticRowsInsert {
                semantics: &semantics_table,
                schema: &semantic_schema,
                indices: &semantic_indices,
                attributes: attributes.value_context(model),
                srs_id: resolved_srs.srs_id,
            },
        )?;
        feature_layers.insert(
            "semantics".to_string(),
            FeatureLayerState {
                insert_sql: String::new(),
                schema: TableSchema::default(),
                extent,
            },
        );
    }

    if let Some(address_table) = auxiliary.addresses {
        create_address_table(tx, &address_table, resolved_srs.srs_id, last_change)?;
        let extent = insert_address_rows(tx, &address_table, resolved_srs.srs_id)?;
        feature_layers.insert(
            "addresses".to_string(),
            FeatureLayerState {
                insert_sql: String::new(),
                schema: TableSchema::default(),
                extent,
            },
        );
    }
    Ok(auxiliary.metadata)
}

struct ResolvedGpkgAttributes {
    projection: Option<GpkgAttributeProjection>,
    specification: Option<Arc<crate::attributes::AttributeSpecification>>,
    decisions: Arc<crate::attributes::AttributeDecisions>,
}

impl ResolvedGpkgAttributes {
    fn value_context<'a>(&'a self, model: &'a CityModel) -> AttributeValueContext<'a> {
        AttributeValueContext {
            model,
            projection: self.projection.as_ref(),
            specification: self.specification.as_deref(),
            decisions: Some(self.decisions.as_ref()),
        }
    }
}

fn resolve_gpkg_attributes(
    model: &CityModel,
    options: &GpkgExportOptions,
) -> Result<ResolvedGpkgAttributes> {
    let decisions = match (
        &options.attribute_specification,
        &options.attribute_decisions,
    ) {
        (_, Some(decisions)) => decisions.clone(),
        (Some(specification), None) => {
            let mut decisions = crate::attributes::AttributeDecisions::default();
            decisions.observe_with_gpkg_options(
                specification,
                model,
                crate::attributes::AttributeFormat::Gpkg,
                None,
                options.split_lod,
                options.include_semantics,
            )?;
            decisions.finalize(
                specification,
                crate::attributes::AttributeFormat::Gpkg,
                None,
            )?;
            Arc::new(decisions)
        }
        (None, None) => Arc::new(crate::attributes::AttributeDecisions::default()),
    };
    let projection = options.attribute_projection.clone().or_else(|| {
        options
            .attribute_specification
            .as_ref()
            .map(|specification| specification.gpkg_projection())
    });
    validate_gpkg_projection(projection.as_ref(), Some(decisions.as_ref()))?;
    Ok(ResolvedGpkgAttributes {
        projection,
        specification: options.attribute_specification.clone(),
        decisions,
    })
}

fn validate_projected_layer_schemas(
    options: &GpkgExportOptions,
    attributes: &ResolvedGpkgAttributes,
    cityobject_type_schemas: &BTreeMap<String, TableSchema<'_>>,
) -> Result<()> {
    if let Some(projection) = attributes.projection.as_ref() {
        for container in projection
            .containers
            .iter()
            .filter(|container| container.kind == "layer")
        {
            let (Some(cityobject_type), Some(geometry_family)) = (
                container.city_object_type.as_deref(),
                container.geometry_family.as_deref(),
            ) else {
                continue;
            };
            let Some(inferred) = cityobject_type_schemas.get(cityobject_type) else {
                continue;
            };
            project_feature_schema(
                inferred,
                Some(projection),
                &container.table_name,
                cityobject_type,
                geometry_family,
                options
                    .split_lod
                    .then_some(container.lod.as_deref())
                    .flatten(),
                Some(attributes.decisions.as_ref()),
            )?;
        }
    }
    Ok(())
}

struct AuxiliaryTables<'model> {
    metadata: Option<MetadataTable<'model>>,
    hierarchy: Option<(CityObjectHierarchyTable<'model>, SemanticHierarchyTable)>,
    semantics: Option<SemanticPrimitiveTable<'model>>,
    addresses: Option<AddressTable<'model>>,
}

fn prepare_auxiliary_tables<'model>(
    model: &'model CityModel,
    options: &GpkgExportOptions,
) -> Result<AuxiliaryTables<'model>> {
    let metadata = if options.include_metadata {
        Some(tabulate_model_metadata(model)?)
    } else {
        None
    };
    let hierarchy = if options.include_hierarchy {
        Some((
            tabulate_cityobject_hierarchy(model)?,
            tabulate_semantic_hierarchy(model),
        ))
    } else {
        None
    };
    let semantics = if options.include_semantics {
        Some(tabulate_semantic_primitives(model)?)
    } else {
        None
    };
    let addresses = if options.include_address {
        Some(tabulate_addresses(model)?)
    } else {
        None
    };

    Ok(AuxiliaryTables {
        metadata,
        hierarchy,
        semantics,
        addresses,
    })
}

fn validate_gpkg_projection(
    projection: Option<&GpkgAttributeProjection>,
    decisions: Option<&crate::attributes::AttributeDecisions>,
) -> Result<()> {
    let Some(projection) = projection else {
        return Ok(());
    };
    for container in &projection.containers {
        let structural_columns: &[&str] = match container.kind.as_str() {
            "layer" => &[
                "id",
                "cityobject_id",
                "cityobject_type",
                "geometry_type",
                "lod",
                GPKG_GEOM_COLUMN_NAME,
            ],
            "semantics" => &[
                "id",
                "cityobject_id",
                "geometry_id",
                "semantic_id",
                "primitive_ix",
                "geometry_type",
                "geometry_lod",
                "semantic_type",
                GPKG_GEOM_COLUMN_NAME,
            ],
            _ => &[],
        };
        let mut columns = HashSet::new();
        for (input_name, attribute) in &container.attributes {
            let decision = decisions.and_then(|decisions| {
                decisions.field(
                    crate::attributes::AttributeFormat::Gpkg,
                    &container.table_name,
                    input_name,
                )
            });
            let storage = decision
                .and_then(|decision| decision.output_storage.as_deref())
                .unwrap_or(&attribute.storage);
            if !matches!(storage, "INTEGER" | "REAL" | "TEXT") {
                bail!(
                    "unsupported GeoPackage storage {storage:?} for {}.{}",
                    container.table_name,
                    input_name
                );
            }
            let folded = attribute.column.to_ascii_lowercase();
            if structural_columns
                .iter()
                .any(|column| folded.eq_ignore_ascii_case(column))
            {
                bail!(
                    "GeoPackage attribute column {:?} conflicts with a structural column in table {:?}",
                    attribute.column,
                    container.table_name
                );
            }
            if !columns.insert(folded) {
                bail!(
                    "duplicate case-insensitive GeoPackage column in table {:?}",
                    container.table_name
                );
            }
        }
    }
    Ok(())
}

struct FeatureLayerExport<'tx, 'conn, 'model, 'rows> {
    tx: &'tx Transaction<'conn>,
    model: &'model CityModel,
    cityobject_rows: &'rows [CityObjectRow<'rows, 'model>],
    cityobject_type_schemas: &'rows BTreeMap<String, TableSchema<'model>>,
    srs_id: i32,
    last_change: &'tx str,
    split_lod: bool,
    attribute_projection: Option<GpkgAttributeProjection>,
    attribute_specification: Option<Arc<crate::attributes::AttributeSpecification>>,
    attribute_decisions: Option<Arc<crate::attributes::AttributeDecisions>>,
}

fn cityobject_type_schemas<'model>(
    model: &'model CityModel,
    rows: &[CityObjectRow<'_, 'model>],
) -> Result<BTreeMap<String, TableSchema<'model>>> {
    let mut schemas = BTreeMap::new();
    for row in rows {
        let cityobject_type = row.cityobject_type_name().to_string();
        match schemas.entry(cityobject_type) {
            Entry::Occupied(_) => {}
            Entry::Vacant(entry) => {
                let schema = tabulate_cityobject_type_schema(model, entry.key())?;
                entry.insert(schema);
            }
        }
    }
    Ok(schemas)
}

fn export_feature_layers<'model>(
    export: &FeatureLayerExport<'_, '_, 'model, '_>,
    used_table_names: &mut HashSet<String>,
    feature_layer_names: &mut BTreeMap<FeatureLayerKey, String>,
    feature_layers: &mut BTreeMap<String, FeatureLayerState<'model>>,
) -> Result<()> {
    for (cityobject_ix, (_, cityobject)) in export.model.cityobjects().iter().enumerate() {
        let row = &export.cityobject_rows[cityobject_ix];

        let cityobject_type = row.cityobject_type_name().to_string();
        let Some(geometry_handles) = cityobject.geometry().filter(|handles| !handles.is_empty())
        else {
            export_geometryless_cityobject(
                export,
                used_table_names,
                feature_layer_names,
                feature_layers,
                row,
                &cityobject_type,
            )?;
            continue;
        };

        for geometry_handle in geometry_handles.iter().copied() {
            let geometry = export.model.resolve_geometry(geometry_handle)?;
            let Some(boundary) = geometry.boundaries() else {
                continue;
            };

            let geometry_type = *geometry.type_geometry();
            let encoded =
                encode_geometry_blob(export.model, geometry_type, boundary, export.srs_id)?;
            let geometry_family = geometry_type.to_string();
            let lod = if export.split_lod {
                Some(
                    geometry
                        .lod()
                        .map_or_else(|| "none".to_string(), ToString::to_string),
                )
            } else {
                None
            };
            let layer_key = (
                cityobject_type.clone(),
                geometry_family.clone(),
                lod.clone(),
            );
            let inferred_schema = export
                .cityobject_type_schemas
                .get(&cityobject_type)
                .context("missing inferred schema for CityObject type")?;
            let layer_table_name = feature_layer_names
                .entry(layer_key)
                .or_insert_with(|| {
                    let base =
                        layer_table_name_base(&cityobject_type, &geometry_family, lod.as_deref());
                    unique_identifier(base, used_table_names)
                })
                .clone();
            let state = match feature_layers.entry(layer_table_name.clone()) {
                Entry::Occupied(entry) => entry.into_mut(),
                Entry::Vacant(entry) => {
                    let table_name = entry.key().clone();
                    let schema = project_feature_schema(
                        inferred_schema,
                        export.attribute_projection.as_ref(),
                        &table_name,
                        &cityobject_type,
                        &geometry_family,
                        lod.as_deref(),
                        export.attribute_decisions.as_deref(),
                    )?;
                    create_feature_table(
                        export.tx,
                        &table_name,
                        &schema,
                        export.srs_id,
                        geometry_type,
                        export.last_change,
                    )?;
                    entry.insert(FeatureLayerState {
                        insert_sql: feature_insert_sql(&table_name, &schema),
                        schema,
                        extent: None,
                    })
                }
            };
            state.extent = union_bbox(state.extent, encoded.envelope);
            insert_feature_row(
                export.tx,
                &state.insert_sql,
                FeatureRowInsert {
                    model: export.model,
                    row,
                    geometry_type,
                    lod: geometry.lod().map(ToString::to_string),
                    geom_blob: encoded.blob,
                    schema: &state.schema,
                    inferred_schema,
                    table_name: &layer_table_name,
                    projection: export.attribute_projection.as_ref(),
                    specification: export.attribute_specification.as_deref(),
                    decisions: export.attribute_decisions.as_deref(),
                },
            )?;
        }
    }
    Ok(())
}

fn export_geometryless_cityobject<'model>(
    export: &FeatureLayerExport<'_, '_, 'model, '_>,
    used_table_names: &mut HashSet<String>,
    feature_layer_names: &mut BTreeMap<FeatureLayerKey, String>,
    feature_layers: &mut BTreeMap<String, FeatureLayerState<'model>>,
    row: &CityObjectRow<'_, 'model>,
    cityobject_type: &str,
) -> Result<()> {
    let layer_key = (cityobject_type.to_string(), String::new(), None);
    let table_name = feature_layer_names
        .entry(layer_key)
        .or_insert_with(|| {
            unique_identifier(sanitize_identifier(cityobject_type), used_table_names)
        })
        .clone();
    let inferred_schema = export
        .cityobject_type_schemas
        .get(cityobject_type)
        .context("missing inferred schema for geometryless CityObject type")?;
    let state = match feature_layers.entry(table_name.clone()) {
        Entry::Occupied(entry) => entry.into_mut(),
        Entry::Vacant(entry) => {
            let table_name = entry.key().clone();
            let schema = project_feature_schema(
                inferred_schema,
                export.attribute_projection.as_ref(),
                &table_name,
                cityobject_type,
                "",
                None,
                export.attribute_decisions.as_deref(),
            )?;
            create_geometryless_cityobject_table(
                export.tx,
                &table_name,
                &schema,
                export.last_change,
            )?;
            entry.insert(FeatureLayerState {
                insert_sql: geometryless_cityobject_insert_sql(&table_name, &schema),
                schema,
                extent: None,
            })
        }
    };
    insert_geometryless_cityobject_row(
        export.tx,
        &GeometrylessRowInsert {
            insert_sql: &state.insert_sql,
            model: export.model,
            row,
            schema: &state.schema,
            inferred_schema,
            table_name: &table_name,
            attributes: AttributeValueContext {
                model: export.model,
                projection: export.attribute_projection.as_ref(),
                specification: export.attribute_specification.as_deref(),
                decisions: export.attribute_decisions.as_deref(),
            },
        },
    )
}

fn project_feature_schema<'model>(
    inferred: &TableSchema<'model>,
    projection: Option<&GpkgAttributeProjection>,
    table_name: &str,
    cityobject_type: &str,
    geometry_family: &str,
    lod: Option<&str>,
    decisions: Option<&crate::attributes::AttributeDecisions>,
) -> Result<TableSchema<'model>> {
    let Some(projection) = projection else {
        return Ok(inferred.clone());
    };
    let containers = projection
        .containers
        .iter()
        .filter(|container| {
            container.kind == "layer"
                && container.table_name == table_name
                && container
                    .city_object_type
                    .as_deref()
                    .is_none_or(|value| value == cityobject_type)
                && container
                    .geometry_family
                    .as_deref()
                    .is_none_or(|value| value == geometry_family)
                && (lod.is_none()
                    || container
                        .lod
                        .as_deref()
                        .is_none_or(|value| Some(value) == lod))
        })
        .collect::<Vec<_>>();
    if containers.is_empty() {
        return Ok(TableSchema {
            columns: inferred
                .columns
                .iter()
                .filter(|column| column.origin != crate::ColumnOrigin::Attributes)
                .cloned()
                .collect(),
        });
    }
    let mut columns = Vec::new();
    for column in &inferred.columns {
        if column.origin != crate::ColumnOrigin::Attributes {
            columns.push(column.clone());
            continue;
        }
        let Some(name) = column.path.first().copied() else {
            continue;
        };
        let Some(projected) = containers
            .iter()
            .find_map(|container| container.attributes.get(name))
        else {
            continue;
        };
        let decision = decisions.and_then(|decisions| {
            decisions.field(crate::attributes::AttributeFormat::Gpkg, table_name, name)
        });
        let storage = decision
            .and_then(|decision| decision.output_storage.as_deref())
            .unwrap_or(&projected.storage);
        let json_encoding = decision.map_or(
            projected.json_encoding,
            crate::attributes::AttributeFieldDecision::json_encoding,
        );
        let mut projected_column = column.clone();
        projected_column.name = column.projected_name_with_root(&projected.column);
        projected_column.logical_type = logical_type_for_storage(storage, json_encoding)
            .ok_or_else(|| {
                anyhow::anyhow!("unsupported GeoPackage storage {storage:?} for {name:?}")
            })?;
        // Attribute columns stay nullable even when the semantic catalogue is stricter.
        projected_column.nullable = true;
        columns.push(projected_column);
    }
    let mut unique_names = HashSet::new();
    for column in &columns {
        ensure!(
            unique_names.insert(column.name.to_ascii_lowercase()),
            "projected GeoPackage table {table_name:?} contains duplicate column {:?}",
            column.name
        );
    }
    Ok(TableSchema { columns })
}

fn projected_semantic_schema<'model>(
    inferred: &TableSchema<'model>,
    projection: Option<&GpkgAttributeProjection>,
    decisions: Option<&crate::attributes::AttributeDecisions>,
) -> (TableSchema<'model>, Vec<usize>) {
    let Some(projection) = projection else {
        return (inferred.clone(), (0..inferred.columns.len()).collect());
    };
    let mut projected = Vec::new();
    let mut indices = Vec::new();
    let mut included = HashSet::new();
    for container in projection
        .containers
        .iter()
        .filter(|container| container.kind == "semantics" && container.table_name == "semantics")
    {
        for (source_name, attribute) in &container.attributes {
            if !included.insert(source_name.as_str()) {
                continue;
            }
            let sources = inferred
                .columns
                .iter()
                .enumerate()
                .filter(|(_, column)| {
                    column.origin == crate::ColumnOrigin::SemanticAttributes
                        && column.path.first().is_some_and(|name| *name == source_name)
                })
                .collect::<Vec<_>>();
            if sources.is_empty() {
                continue;
            }
            let decision = decisions.and_then(|decisions| {
                decisions.field(
                    crate::attributes::AttributeFormat::Gpkg,
                    "semantics",
                    source_name,
                )
            });
            let storage = decision
                .and_then(|decision| decision.output_storage.as_deref())
                .unwrap_or(&attribute.storage);
            let json_encoding = decision.map_or(
                attribute.json_encoding,
                crate::attributes::AttributeFieldDecision::json_encoding,
            );
            let Some(logical_type) = logical_type_for_storage(storage, json_encoding) else {
                continue;
            };
            for (index, source) in sources {
                let mut column = source.clone();
                column.name = source.projected_name_with_root(&attribute.column);
                column.logical_type = logical_type.clone();
                column.nullable = true;
                projected.push(column);
                indices.push(index);
            }
        }
    }
    (TableSchema { columns: projected }, indices)
}

fn logical_type_for_storage<'model>(
    storage: &str,
    json_encoding: bool,
) -> Option<LogicalType<'model>> {
    match storage {
        "INTEGER" => Some(LogicalType::Int64),
        "REAL" => Some(LogicalType::Float64),
        "TEXT" if json_encoding => Some(LogicalType::Json),
        "TEXT" => Some(LogicalType::Utf8),
        _ => None,
    }
}

#[derive(Clone, Debug)]
struct ResolvedSrs {
    srs_id: i32,
    label: String,
    definition: String,
}

fn resolve_srs(model: &CityModel) -> Result<ResolvedSrs> {
    if let Some(metadata) = model.metadata() {
        if let Some(reference_system) = metadata.reference_system() {
            let reference_system = reference_system.to_string();
            if let Some(srs_id) = parse_epsg_srs_id(&reference_system) {
                return resolved_epsg_srs(srs_id, reference_system);
            }
        }
    }

    bail!(
        "CityJSON metadata referenceSystem must contain a parseable EPSG identifier; assign CRS upstream"
    )
}

fn resolved_epsg_srs(srs_id: i32, label: String) -> Result<ResolvedSrs> {
    let definition = epsg_wkt_definition(srs_id)
        .with_context(|| format!("resolve EPSG:{srs_id} WKT definition for GeoPackage SRS"))?;
    Ok(ResolvedSrs {
        srs_id,
        label,
        definition,
    })
}

#[cfg(any(feature = "proj-system", feature = "proj-bundled"))]
fn epsg_wkt_definition(srs_id: i32) -> Result<String> {
    use std::ffi::{CStr, CString};

    use proj_sys::{
        proj_as_wkt, proj_context_create, proj_context_destroy, proj_create_from_database,
        proj_destroy, PJ_CATEGORY_PJ_CATEGORY_CRS, PJ_WKT_TYPE_PJ_WKT2_2019,
    };

    let auth_name = CString::new("EPSG")?;
    let code = CString::new(srs_id.to_string())?;
    let ctx = unsafe { proj_context_create() };
    if ctx.is_null() {
        bail!("PROJ could not create a context");
    }

    let object = unsafe {
        proj_create_from_database(
            ctx,
            auth_name.as_ptr(),
            code.as_ptr(),
            PJ_CATEGORY_PJ_CATEGORY_CRS,
            0,
            std::ptr::null(),
        )
    };
    if object.is_null() {
        unsafe { proj_context_destroy(ctx) };
        bail!("EPSG:{srs_id} was not found in the PROJ database");
    }

    let wkt = unsafe { proj_as_wkt(ctx, object, PJ_WKT_TYPE_PJ_WKT2_2019, std::ptr::null()) };
    let result = if wkt.is_null() {
        Err(anyhow::anyhow!(
            "PROJ could not export EPSG:{srs_id} as WKT2"
        ))
    } else {
        Ok(unsafe { CStr::from_ptr(wkt) }.to_str()?.to_string())
    };

    unsafe {
        proj_destroy(object);
        proj_context_destroy(ctx);
    }
    result
}

#[cfg(not(any(feature = "proj-system", feature = "proj-bundled")))]
fn epsg_wkt_definition(srs_id: i32) -> Result<String> {
    if srs_id == 4326 {
        Ok("GEOGCS[\"WGS 84\",DATUM[\"World Geodetic System 1984\",SPHEROID[\"WGS 84\",6378137,298.257223563]],PRIMEM[\"Greenwich\",0],UNIT[\"degree\",0.0174532925199433]]".to_string())
    } else {
        bail!("GeoPackage SRS WKT export for EPSG:{srs_id} requires the proj-system or proj-bundled feature")
    }
}

fn parse_epsg_srs_id(value: &str) -> Option<i32> {
    if !value.to_ascii_uppercase().contains("EPSG") {
        return None;
    }

    let mut last_numeric = None;
    let mut current = String::new();
    for ch in value.chars() {
        if ch.is_ascii_digit() {
            current.push(ch);
        } else if !current.is_empty() {
            last_numeric = Some(std::mem::take(&mut current));
        }
    }
    if !current.is_empty() {
        last_numeric = Some(current);
    }

    last_numeric?.parse().ok()
}

fn create_core_tables(tx: &Transaction<'_>) -> Result<()> {
    tx.execute_batch(
        "CREATE TABLE gpkg_spatial_ref_sys (
            srs_name TEXT NOT NULL,
            srs_id INTEGER NOT NULL PRIMARY KEY,
            organization TEXT NOT NULL,
            organization_coordsys_id INTEGER NOT NULL,
            definition TEXT NOT NULL,
            description TEXT NOT NULL,
            definition_12_063 TEXT NOT NULL
        );
        CREATE TABLE gpkg_contents (
            table_name TEXT NOT NULL PRIMARY KEY,
            data_type TEXT NOT NULL,
            identifier TEXT UNIQUE,
            description TEXT DEFAULT '',
            last_change TEXT NOT NULL,
            min_x DOUBLE,
            min_y DOUBLE,
            max_x DOUBLE,
            max_y DOUBLE,
            srs_id INTEGER
        );
        CREATE TABLE gpkg_geometry_columns (
            table_name TEXT NOT NULL,
            column_name TEXT NOT NULL,
            geometry_type_name TEXT NOT NULL,
            srs_id INTEGER NOT NULL,
            z TINYINT NOT NULL,
            m TINYINT NOT NULL,
            PRIMARY KEY (table_name, column_name)
        );",
    )?;
    tx.execute(
        "CREATE TABLE IF NOT EXISTS gpkg_extensions (
            table_name TEXT,
            column_name TEXT,
            extension_name TEXT NOT NULL,
            definition TEXT NOT NULL,
            scope TEXT NOT NULL,
            PRIMARY KEY (table_name, column_name, extension_name)
        )",
        [],
    )?;
    tx.execute(
        "INSERT INTO gpkg_extensions (
            table_name, column_name, extension_name, definition, scope
         ) VALUES ('gpkg_spatial_ref_sys', 'definition_12_063', 'gpkg_crs_wkt', ?1, 'read-write')",
        params![GPKG_CRS_WKT_EXTENSION_URI],
    )?;
    Ok(())
}

fn insert_standard_spatial_ref_systems(tx: &Transaction<'_>, custom: &ResolvedSrs) -> Result<()> {
    let wgs84_definition = epsg_wkt_definition(4326).context("resolve EPSG:4326 WKT definition")?;
    for (srs_name, srs_id, organization, organization_coordsys_id, definition, description) in [
        (
            "Undefined Cartesian",
            -1,
            "NONE",
            -1,
            "undefined".to_string(),
            "undefined cartesian coordinate reference system",
        ),
        (
            "Undefined Geographic",
            0,
            "NONE",
            0,
            "undefined".to_string(),
            "undefined geographic coordinate reference system",
        ),
        (
            "WGS 84",
            4326,
            "EPSG",
            4326,
            wgs84_definition,
            "WGS 84 geodetic coordinate reference system",
        ),
        (
            custom.label.as_str(),
            custom.srs_id,
            "EPSG",
            custom.srs_id,
            custom.definition.clone(),
            custom.label.as_str(),
        ),
    ] {
        tx.execute(
            "INSERT OR IGNORE INTO gpkg_spatial_ref_sys (
                srs_name, srs_id, organization, organization_coordsys_id,
                definition, description, definition_12_063
             ) VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7)",
            params![
                srs_name,
                srs_id,
                organization,
                organization_coordsys_id,
                definition,
                description,
                definition,
            ],
        )?;
    }
    Ok(())
}

fn create_feature_table(
    tx: &Transaction<'_>,
    table_name: &str,
    schema: &TableSchema<'_>,
    srs_id: i32,
    geometry_type: GeometryType,
    last_change: &str,
) -> Result<()> {
    let geometry_type_name = gpkg_geometry_type_name(geometry_type);
    let mut columns = vec![
        "id INTEGER PRIMARY KEY".to_string(),
        "cityobject_id TEXT NOT NULL".to_string(),
        "cityobject_type TEXT NOT NULL".to_string(),
        "geometry_type TEXT NOT NULL".to_string(),
        "lod TEXT".to_string(),
        format!(
            "{} {} NOT NULL",
            quote_ident(GPKG_GEOM_COLUMN_NAME),
            geometry_type_name
        ),
    ];
    columns.extend(schema.columns.iter().map(|column| {
        format!(
            "{} {}",
            quote_ident(&column.name),
            sqlite_type_decl(&column.logical_type)
        )
    }));

    tx.execute_batch(&format!(
        "CREATE TABLE {} ({});",
        quote_ident(table_name),
        columns.join(", ")
    ))?;
    tx.execute(
        "INSERT INTO gpkg_contents (
            table_name, data_type, identifier, description, last_change, srs_id
         ) VALUES (?1, 'features', ?2, ?3, ?4, ?5)",
        params![table_name, table_name, table_name, last_change, srs_id],
    )?;
    tx.execute(
        "INSERT INTO gpkg_geometry_columns (
            table_name, column_name, geometry_type_name, srs_id, z, m
         ) VALUES (?1, ?2, ?3, ?4, 1, 0)",
        params![
            table_name,
            GPKG_GEOM_COLUMN_NAME,
            geometry_type_name,
            srs_id
        ],
    )?;
    Ok(())
}

fn create_geometryless_cityobject_table(
    tx: &Transaction<'_>,
    table_name: &str,
    schema: &TableSchema<'_>,
    last_change: &str,
) -> Result<()> {
    let mut columns = vec![
        "id INTEGER PRIMARY KEY".to_string(),
        "cityobject_id TEXT NOT NULL".to_string(),
        "cityobject_type TEXT NOT NULL".to_string(),
    ];
    columns.extend(schema.columns.iter().map(|column| {
        format!(
            "{} {}",
            quote_ident(&column.name),
            sqlite_type_decl(&column.logical_type)
        )
    }));

    tx.execute_batch(&format!(
        "CREATE TABLE {} ({});",
        quote_ident(table_name),
        columns.join(", ")
    ))?;
    register_attribute_table(tx, table_name, table_name, last_change)
}

fn create_address_table(
    tx: &Transaction<'_>,
    addresses: &AddressTable<'_>,
    srs_id: i32,
    last_change: &str,
) -> Result<()> {
    let mut columns = vec![
        "id INTEGER PRIMARY KEY".to_string(),
        "cityobject_id TEXT NOT NULL".to_string(),
        "cityobject_type TEXT NOT NULL".to_string(),
    ];
    columns.extend(addresses.schema().columns.iter().map(|column| {
        format!(
            "{} {}",
            quote_ident(&column.name),
            sqlite_type_decl(&column.logical_type)
        )
    }));
    columns.push(format!("{} MULTIPOINT", quote_ident(GPKG_GEOM_COLUMN_NAME)));

    tx.execute_batch(&format!("CREATE TABLE addresses ({});", columns.join(", ")))?;
    tx.execute(
        "INSERT INTO gpkg_contents (
            table_name, data_type, identifier, description, last_change, srs_id
         ) VALUES ('addresses', 'features', 'addresses', 'addresses', ?1, ?2)",
        params![last_change, srs_id],
    )?;
    tx.execute(
        "INSERT INTO gpkg_geometry_columns (
            table_name, column_name, geometry_type_name, srs_id, z, m
         ) VALUES ('addresses', ?1, 'MULTIPOINT', ?2, 1, 0)",
        params![GPKG_GEOM_COLUMN_NAME, srs_id],
    )?;
    Ok(())
}

fn address_insert_sql(schema: &crate::TableSchema<'_>) -> String {
    let mut columns = vec![quote_ident("cityobject_id"), quote_ident("cityobject_type")];
    columns.extend(
        schema
            .columns
            .iter()
            .map(|column| quote_ident(&column.name)),
    );
    columns.push(quote_ident(GPKG_GEOM_COLUMN_NAME));
    let placeholders = (0..columns.len())
        .map(|_| "?".to_string())
        .collect::<Vec<_>>()
        .join(", ");
    format!(
        "INSERT INTO addresses ({}) VALUES ({})",
        columns.join(", "),
        placeholders
    )
}

fn insert_address_rows(
    tx: &Transaction<'_>,
    addresses: &AddressTable<'_>,
    srs_id: i32,
) -> Result<Option<[f64; 6]>> {
    let insert_sql = address_insert_sql(addresses.schema());
    let mut statement = tx.prepare(&insert_sql)?;
    let mut extent = None;
    for row in addresses.rows() {
        let fixed = row.fixed();
        let encoded = encode_address_location_blob(addresses.model(), fixed.location()?, srs_id)?;
        extent = union_bbox(
            extent,
            encoded.as_ref().and_then(|encoded| encoded.envelope),
        );
        let mut params = vec![
            SqlValue::Text(fixed.cityobject_id.to_string()),
            SqlValue::Text(fixed.cityobject_type_name().to_string()),
        ];
        params.extend(
            row.values()
                .map(|value| sqlite_value_from_tabular_value(addresses.model(), value?))
                .collect::<Result<Vec<_>>>()?,
        );
        params.push(encoded.map_or(SqlValue::Null, |encoded| SqlValue::Blob(encoded.blob)));
        statement.execute(params_from_iter(params))?;
    }
    Ok(extent)
}

fn feature_insert_sql(table_name: &str, schema: &crate::TableSchema<'_>) -> String {
    let mut columns = vec![
        quote_ident("cityobject_id"),
        quote_ident("cityobject_type"),
        quote_ident("geometry_type"),
        quote_ident("lod"),
        quote_ident(GPKG_GEOM_COLUMN_NAME),
    ];
    columns.extend(
        schema
            .columns
            .iter()
            .map(|column| quote_ident(&column.name)),
    );

    let placeholders = (0..columns.len())
        .map(|_| "?".to_string())
        .collect::<Vec<_>>()
        .join(", ");

    format!(
        "INSERT INTO {} ({}) VALUES ({})",
        quote_ident(table_name),
        columns.join(", "),
        placeholders
    )
}

fn geometryless_cityobject_insert_sql(table_name: &str, schema: &crate::TableSchema<'_>) -> String {
    let mut columns = vec![quote_ident("cityobject_id"), quote_ident("cityobject_type")];
    columns.extend(
        schema
            .columns
            .iter()
            .map(|column| quote_ident(&column.name)),
    );

    let placeholders = (0..columns.len())
        .map(|_| "?".to_string())
        .collect::<Vec<_>>()
        .join(", ");

    format!(
        "INSERT INTO {} ({}) VALUES ({})",
        quote_ident(table_name),
        columns.join(", "),
        placeholders
    )
}

struct FeatureRowInsert<'row, 'model> {
    model: &'model CityModel,
    row: &'row CityObjectRow<'row, 'model>,
    geometry_type: GeometryType,
    lod: Option<String>,
    geom_blob: Vec<u8>,
    schema: &'row TableSchema<'model>,
    inferred_schema: &'row TableSchema<'model>,
    table_name: &'row str,
    projection: Option<&'row GpkgAttributeProjection>,
    specification: Option<&'row crate::attributes::AttributeSpecification>,
    decisions: Option<&'row crate::attributes::AttributeDecisions>,
}

struct AttributeValueContext<'a> {
    model: &'a CityModel,
    projection: Option<&'a GpkgAttributeProjection>,
    specification: Option<&'a crate::attributes::AttributeSpecification>,
    decisions: Option<&'a crate::attributes::AttributeDecisions>,
}

struct AttributeField<'a> {
    kind: &'a str,
    location: &'a str,
    input_name: &'a str,
    source_value: Option<&'a cityjson_lib::cityjson_types::v2_0::OwnedAttributeValue>,
}

fn insert_feature_row(
    tx: &Transaction<'_>,
    insert_sql: &str,
    feature: FeatureRowInsert<'_, '_>,
) -> Result<()> {
    let mut params = vec![
        SqlValue::Text(feature.row.cityobject_id.to_string()),
        SqlValue::Text(feature.row.cityobject_type_name().to_string()),
        SqlValue::Text(feature.geometry_type.to_string()),
        feature.lod.map_or(SqlValue::Null, SqlValue::Text),
        SqlValue::Blob(feature.geom_blob),
    ];
    params.extend(
        feature
            .schema
            .columns
            .iter()
            .map(|column| {
                let source_column = feature
                    .inferred_schema
                    .columns
                    .iter()
                    .find(|source| source.origin == column.origin && source.path == column.path)
                    .context("projected attribute has no inferred source column")?;
                let value = feature.row.value_for_schema_column(source_column)?;
                if column.origin == crate::ColumnOrigin::Attributes {
                    let name = column
                        .path
                        .first()
                        .copied()
                        .context("attribute column has no source name")?;
                    sqlite_value_for_attribute(
                        value,
                        &AttributeValueContext {
                            model: feature.model,
                            projection: feature.projection,
                            specification: feature.specification,
                            decisions: feature.decisions,
                        },
                        &AttributeField {
                            kind: "layer",
                            location: feature.table_name,
                            input_name: name,
                            source_value: feature.row.source_attribute_path(&column.path),
                        },
                    )
                } else {
                    sqlite_value_from_tabular_value(feature.model, value)
                }
            })
            .collect::<Result<Vec<_>>>()?,
    );
    let mut statement = tx.prepare_cached(insert_sql)?;
    statement.execute(params_from_iter(params))?;
    Ok(())
}

struct GeometrylessRowInsert<'a, 'row, 'model> {
    insert_sql: &'a str,
    model: &'model CityModel,
    row: &'row CityObjectRow<'row, 'model>,
    schema: &'a TableSchema<'model>,
    inferred_schema: &'a TableSchema<'model>,
    table_name: &'a str,
    attributes: AttributeValueContext<'a>,
}

fn insert_geometryless_cityobject_row(
    tx: &Transaction<'_>,
    insert: &GeometrylessRowInsert<'_, '_, '_>,
) -> Result<()> {
    let mut params = vec![
        SqlValue::Text(insert.row.cityobject_id.to_string()),
        SqlValue::Text(insert.row.cityobject_type_name().to_string()),
    ];
    params.extend(
        insert
            .schema
            .columns
            .iter()
            .map(|column| {
                let source_column = insert
                    .inferred_schema
                    .columns
                    .iter()
                    .find(|source| source.origin == column.origin && source.path == column.path)
                    .context("projected attribute has no inferred source column")?;
                let value = insert.row.value_for_schema_column(source_column)?;
                if column.origin == crate::ColumnOrigin::Attributes {
                    let name = column
                        .path
                        .first()
                        .copied()
                        .context("attribute column has no source name")?;
                    sqlite_value_for_attribute(
                        value,
                        &insert.attributes,
                        &AttributeField {
                            kind: "layer",
                            location: insert.table_name,
                            input_name: name,
                            source_value: insert.row.source_attribute_path(&column.path),
                        },
                    )
                } else {
                    sqlite_value_from_tabular_value(insert.model, value)
                }
            })
            .collect::<Result<Vec<_>>>()?,
    );
    let mut statement = tx.prepare_cached(insert.insert_sql)?;
    statement.execute(params_from_iter(params))?;
    Ok(())
}

fn register_attribute_table(
    tx: &Transaction<'_>,
    table_name: &str,
    description: &str,
    last_change: &str,
) -> Result<()> {
    tx.execute(
        "INSERT INTO gpkg_contents (
            table_name, data_type, identifier, description, last_change
         ) VALUES (?1, 'attributes', ?2, ?3, ?4)",
        params![table_name, table_name, description, last_change],
    )?;
    Ok(())
}

fn create_cityobject_hierarchy_table(tx: &Transaction<'_>, last_change: &str) -> Result<()> {
    tx.execute_batch(
        "CREATE TABLE cityobject_hierarchy (
            parent_id TEXT NOT NULL,
            child_id TEXT NOT NULL,
            PRIMARY KEY (parent_id, child_id)
        );",
    )?;
    register_attribute_table(
        tx,
        "cityobject_hierarchy",
        "cityobject_hierarchy",
        last_change,
    )
}

fn insert_cityobject_hierarchy(
    tx: &Transaction<'_>,
    hierarchy: &CityObjectHierarchyTable<'_>,
) -> Result<()> {
    let mut statement = tx.prepare(
        "INSERT OR IGNORE INTO cityobject_hierarchy (parent_id, child_id) VALUES (?1, ?2)",
    )?;
    for row in hierarchy.rows() {
        statement.execute(params![row.parent_id, row.child_id])?;
    }
    Ok(())
}

fn create_semantic_hierarchy_table(tx: &Transaction<'_>, last_change: &str) -> Result<()> {
    tx.execute_batch(
        "CREATE TABLE semantic_hierarchy (
            parent_id INTEGER NOT NULL,
            child_id INTEGER NOT NULL,
            PRIMARY KEY (parent_id, child_id)
        );",
    )?;
    register_attribute_table(tx, "semantic_hierarchy", "semantic_hierarchy", last_change)
}

fn insert_semantic_hierarchy(
    tx: &Transaction<'_>,
    hierarchy: &SemanticHierarchyTable,
) -> Result<()> {
    let mut statement = tx.prepare(
        "INSERT OR IGNORE INTO semantic_hierarchy (parent_id, child_id) VALUES (?1, ?2)",
    )?;
    for row in hierarchy.rows() {
        statement.execute(params![
            sqlite_integer(row.parent_id, "parent_id")?,
            sqlite_integer(row.child_id, "child_id")?,
        ])?;
    }
    Ok(())
}

fn create_semantics_table(
    tx: &Transaction<'_>,
    schema: &TableSchema<'_>,
    srs_id: i32,
    last_change: &str,
) -> Result<()> {
    let mut columns = vec![
        "id INTEGER PRIMARY KEY".to_string(),
        "cityobject_id TEXT NOT NULL".to_string(),
        "geometry_id INTEGER NOT NULL".to_string(),
        "semantic_id INTEGER NOT NULL".to_string(),
        "primitive_ix INTEGER NOT NULL".to_string(),
        "geometry_type TEXT NOT NULL".to_string(),
        "geometry_lod TEXT".to_string(),
        "semantic_type TEXT NOT NULL".to_string(),
        format!("{} GEOMETRY NOT NULL", quote_ident(GPKG_GEOM_COLUMN_NAME)),
    ];
    columns.extend(schema.columns.iter().map(|column| {
        format!(
            "{} {}",
            quote_ident(&column.name),
            sqlite_type_decl(&column.logical_type)
        )
    }));
    tx.execute_batch(&format!("CREATE TABLE semantics ({});", columns.join(", ")))?;
    tx.execute(
        "INSERT INTO gpkg_contents (
            table_name, data_type, identifier, description, last_change, srs_id
         ) VALUES ('semantics', 'features', 'semantics', 'semantics', ?1, ?2)",
        params![last_change, srs_id],
    )?;
    tx.execute(
        "INSERT INTO gpkg_geometry_columns (
            table_name, column_name, geometry_type_name, srs_id, z, m
         ) VALUES ('semantics', ?1, 'GEOMETRY', ?2, 1, 0)",
        params![GPKG_GEOM_COLUMN_NAME, srs_id],
    )?;
    Ok(())
}

struct SemanticRowsInsert<'a, 'model> {
    semantics: &'a SemanticPrimitiveTable<'model>,
    schema: &'a TableSchema<'model>,
    indices: &'a [usize],
    attributes: AttributeValueContext<'a>,
    srs_id: i32,
}

fn insert_semantics_rows(
    tx: &Transaction<'_>,
    insert: &SemanticRowsInsert<'_, '_>,
) -> Result<Option<[f64; 6]>> {
    let insert_sql = semantic_insert_sql(insert.schema);
    let mut statement = tx.prepare(&insert_sql)?;
    let mut extent = None;
    for row in insert.semantics.rows() {
        let fixed = row.fixed();
        let Some(semantic_id) = fixed.semantic_id else {
            continue;
        };
        let semantic_type = fixed
            .semantic_type_name()
            .map_or_else(String::new, |semantic_type| semantic_type.to_string());
        let encoded = semantic_primitive_geometry(insert.semantics.model(), fixed)?;
        extent = union_bbox(extent, encoded.bbox);
        let mut params = vec![
            SqlValue::Text(fixed.cityobject_id.to_string()),
            SqlValue::Integer(sqlite_integer(fixed.geometry_id, "geometry_id")?),
            SqlValue::Integer(sqlite_integer(semantic_id, "semantic_id")?),
            SqlValue::Integer(sqlite_integer(fixed.primitive_ix, "primitive_ix")?),
            SqlValue::Text(fixed.geometry_type.to_string()),
            fixed
                .geometry_lod
                .clone()
                .map_or(SqlValue::Null, SqlValue::Text),
            SqlValue::Text(semantic_type),
            SqlValue::Blob(wrap_geopackage_binary(
                &encoded.wkb,
                encoded.bbox,
                false,
                insert.srs_id,
            )),
        ];
        params.extend(
            insert
                .indices
                .iter()
                .enumerate()
                .map(|(projected_index, index)| {
                    let value = row
                        .value(*index)
                        .context("semantic attribute index is outside inferred schema")??;
                    let column = insert
                        .schema
                        .columns
                        .get(projected_index)
                        .context("semantic projection column is outside projected schema")?;
                    let name = column
                        .path
                        .first()
                        .copied()
                        .context("semantic attribute column has no source name")?;
                    sqlite_value_for_attribute(
                        value,
                        &insert.attributes,
                        &AttributeField {
                            kind: "semantics",
                            location: "semantics",
                            input_name: name,
                            source_value: row.source_attribute_path(&column.path),
                        },
                    )
                })
                .collect::<Result<Vec<_>>>()?,
        );
        statement.execute(params_from_iter(params))?;
    }
    Ok(extent)
}

fn semantic_insert_sql(schema: &crate::TableSchema<'_>) -> String {
    let mut columns = vec![
        quote_ident("cityobject_id"),
        quote_ident("geometry_id"),
        quote_ident("semantic_id"),
        quote_ident("primitive_ix"),
        quote_ident("geometry_type"),
        quote_ident("geometry_lod"),
        quote_ident("semantic_type"),
        quote_ident(GPKG_GEOM_COLUMN_NAME),
    ];
    columns.extend(
        schema
            .columns
            .iter()
            .map(|column| quote_ident(&column.name)),
    );
    let placeholders = (0..columns.len())
        .map(|_| "?".to_string())
        .collect::<Vec<_>>()
        .join(", ");
    format!(
        "INSERT INTO semantics ({}) VALUES ({})",
        columns.join(", "),
        placeholders
    )
}

fn sqlite_integer(value: u64, column: &str) -> Result<i64> {
    i64::try_from(value)
        .with_context(|| format!("{column} value {value} does not fit in SQLite INTEGER"))
}

fn projected_attribute<'a>(
    projection: Option<&'a GpkgAttributeProjection>,
    kind: &str,
    table_name: &str,
    input_name: &str,
) -> Option<&'a GpkgProjectedAttribute> {
    projection?
        .containers
        .iter()
        .filter(|container| container.kind == kind && container.table_name == table_name)
        .find_map(|container| container.attributes.get(input_name))
}

fn sqlite_value_for_attribute(
    value: Value<'_, '_>,
    context: &AttributeValueContext<'_>,
    field: &AttributeField<'_>,
) -> Result<SqlValue> {
    if matches!(value, Value::Null) {
        return Ok(SqlValue::Null);
    }
    let decision = context.decisions.and_then(|decisions| {
        decisions.field(
            crate::attributes::AttributeFormat::Gpkg,
            field.location,
            field.input_name,
        )
    });
    let compatible = decision.is_none_or(crate::attributes::AttributeFieldDecision::compatible);
    let json_encoding = decision.map_or_else(
        || {
            projected_attribute(
                context.projection,
                field.kind,
                field.location,
                field.input_name,
            )
            .is_some_and(|attribute| attribute.json_encoding)
        },
        crate::attributes::AttributeFieldDecision::json_encoding,
    );
    let preserve_source = !compatible || json_encoding;
    let original = if preserve_source {
        field
            .source_value
            .map(|source| crate::tabular::attribute_value_to_json(context.model, source))
            .transpose()?
            .unwrap_or(value_to_json(context.model, value)?)
    } else {
        value_to_json(context.model, value)?
    };
    let converted = if compatible {
        match (
            context.specification,
            projected_attribute(
                context.projection,
                field.kind,
                field.location,
                field.input_name,
            ),
        ) {
            (Some(specification), Some(projected)) => {
                let mut projection = serde_json::Map::new();
                projection.insert(
                    "type".to_string(),
                    serde_json::Value::String(projected.storage.clone()),
                );
                let projection = serde_json::Value::Object(projection);
                specification
                    .convert_attribute_value(field.input_name, &original, &projection)
                    .with_context(|| {
                        format!(
                            "convert GPKG attribute {}.{}",
                            field.location, field.input_name
                        )
                    })?
            }
            _ => original.clone(),
        }
    } else {
        original.clone()
    };
    if json_encoding {
        return Ok(SqlValue::Text(serde_json::to_string(&converted)?));
    }
    let storage = decision
        .and_then(|decision| decision.output_storage.as_deref())
        .or_else(|| {
            projected_attribute(
                context.projection,
                field.kind,
                field.location,
                field.input_name,
            )
            .map(|attribute| attribute.storage.as_str())
        })
        .unwrap_or("TEXT");
    sqlite_value_from_json(converted, storage)
}

fn sqlite_value_from_json(value: serde_json::Value, storage: &str) -> Result<SqlValue> {
    Ok(match storage {
        "INTEGER" => match value {
            serde_json::Value::Bool(value) => SqlValue::Integer(i64::from(value)),
            serde_json::Value::Number(value) => {
                if let Some(value) = value.as_i64() {
                    SqlValue::Integer(value)
                } else if let Some(value) = value.as_u64() {
                    SqlValue::Integer(
                        i64::try_from(value)
                            .context("unsigned attribute exceeds SQLite INTEGER")?,
                    )
                } else {
                    bail!("converted attribute is not an integer for INTEGER storage")
                }
            }
            _ => bail!("converted attribute is not an integer for INTEGER storage"),
        },
        "REAL" => match value.as_f64() {
            Some(value) if value.is_finite() => SqlValue::Real(value),
            _ => bail!("converted attribute is not a finite number for REAL storage"),
        },
        "TEXT" => match value {
            serde_json::Value::String(value) => SqlValue::Text(value),
            other => SqlValue::Text(serde_json::to_string(&other)?),
        },
        other => bail!("unsupported GeoPackage attribute storage {other:?}"),
    })
}

/// Writes the projected metadata for one `CityJSON` model to a `GeoPackage`.
///
/// # Errors
///
/// Returns an error when metadata or the spatial reference system cannot be
/// resolved, or when the output `GeoPackage` cannot be written.
pub fn write_metadata_gpkg<P: AsRef<Path>>(model: &CityModel, output: P) -> Result<()> {
    let output = output.as_ref();
    let metadata = tabulate_model_metadata(model)?;
    let resolved_srs = resolve_srs(model)?;
    let last_change = current_timestamp()?;
    write_metadata_gpkg_impl(output, model, &metadata, &resolved_srs, &last_change)
}

/// Writes one aggregate metadata `GeoPackage` from a shared tabular projection.
///
/// The spatial `metadata` layer contains one row per tile, prefixed with its
/// `tile_id`, relative `content_path`, and `geographical_extent`.
///
/// # Errors
///
/// Returns an error when metadata or the spatial reference system cannot be
/// resolved, or when the output `GeoPackage` cannot be written.
pub fn write_tiled_metadata_gpkg<P: AsRef<Path>>(
    table: &TiledMetadataTable<'_>,
    output: P,
) -> Result<()> {
    let output = output.as_ref();
    let metadata = table.metadata();
    let model = metadata.model();
    let resolved_srs = resolve_srs(model)?;
    let last_change = current_timestamp()?;
    write_tiled_metadata_gpkg_impl(output, table, &resolved_srs, &last_change)
}

fn write_metadata_sidecar_gpkg(
    output: &Path,
    model: &CityModel,
    metadata: &MetadataTable<'_>,
    resolved_srs: &ResolvedSrs,
    last_change: &str,
) -> Result<()> {
    let metadata_output = metadata_output_path(output);
    write_metadata_gpkg_impl(&metadata_output, model, metadata, resolved_srs, last_change)
}

fn write_metadata_gpkg_impl(
    metadata_output: &Path,
    model: &CityModel,
    metadata: &MetadataTable<'_>,
    resolved_srs: &ResolvedSrs,
    last_change: &str,
) -> Result<()> {
    if let Some(parent) = metadata_output.parent() {
        fs::create_dir_all(parent)?;
    }
    if metadata_output.exists() {
        fs::remove_file(metadata_output).with_context(|| {
            format!(
                "remove existing metadata GeoPackage {}",
                metadata_output.display()
            )
        })?;
    }

    let mut conn = Connection::open(metadata_output)
        .with_context(|| format!("open metadata GeoPackage {}", metadata_output.display()))?;
    conn.execute_batch(&format!(
        "PRAGMA application_id = {GPKG_APPLICATION_ID};
PRAGMA user_version = {GPKG_USER_VERSION};
PRAGMA foreign_keys = ON;
PRAGMA journal_mode = OFF;
PRAGMA synchronous = OFF;"
    ))?;
    let tx = conn.transaction()?;
    create_core_tables(&tx)?;
    insert_standard_spatial_ref_systems(&tx, resolved_srs)?;
    create_metadata_table(&tx, metadata, resolved_srs.srs_id, last_change)?;
    insert_metadata_rows(&tx, metadata, model, resolved_srs.srs_id)?;
    tx.commit()?;
    Ok(())
}

fn write_tiled_metadata_gpkg_impl(
    metadata_output: &Path,
    table: &TiledMetadataTable<'_>,
    resolved_srs: &ResolvedSrs,
    last_change: &str,
) -> Result<()> {
    if let Some(parent) = metadata_output.parent() {
        fs::create_dir_all(parent)?;
    }
    if metadata_output.exists() {
        fs::remove_file(metadata_output).with_context(|| {
            format!(
                "remove existing metadata GeoPackage {}",
                metadata_output.display()
            )
        })?;
    }

    let mut conn = Connection::open(metadata_output)
        .with_context(|| format!("open metadata GeoPackage {}", metadata_output.display()))?;
    conn.execute_batch(&format!(
        "PRAGMA application_id = {GPKG_APPLICATION_ID};
PRAGMA user_version = {GPKG_USER_VERSION};
PRAGMA foreign_keys = ON;
PRAGMA journal_mode = OFF;
PRAGMA synchronous = OFF;"
    ))?;
    let tx = conn.transaction()?;
    create_core_tables(&tx)?;
    insert_standard_spatial_ref_systems(&tx, resolved_srs)?;
    create_tiled_metadata_table(&tx, table.metadata(), resolved_srs.srs_id, last_change)?;
    insert_tiled_metadata_rows(&tx, table, resolved_srs.srs_id)?;
    tx.commit()?;
    Ok(())
}

fn current_timestamp() -> Result<String> {
    let conn = Connection::open_in_memory()?;
    Ok(conn.query_row(SQLITE_LAST_CHANGE_SQL, [], |row| row.get(0))?)
}

fn metadata_output_path(output: &Path) -> PathBuf {
    let stem = output
        .file_stem()
        .and_then(|stem| stem.to_str())
        .unwrap_or("metadata");
    output.with_file_name(format!("{stem}_metadata.gpkg"))
}

fn create_metadata_table(
    tx: &Transaction<'_>,
    metadata: &MetadataTable<'_>,
    srs_id: i32,
    last_change: &str,
) -> Result<()> {
    create_metadata_table_impl(tx, metadata, srs_id, last_change, false)
}

fn create_tiled_metadata_table(
    tx: &Transaction<'_>,
    metadata: &MetadataTable<'_>,
    srs_id: i32,
    last_change: &str,
) -> Result<()> {
    create_metadata_table_impl(tx, metadata, srs_id, last_change, true)
}

fn create_metadata_table_impl(
    tx: &Transaction<'_>,
    metadata: &MetadataTable<'_>,
    srs_id: i32,
    last_change: &str,
    tiled: bool,
) -> Result<()> {
    let mut columns = vec!["id INTEGER PRIMARY KEY".to_string()];
    if tiled {
        columns.extend([
            "tile_id TEXT NOT NULL".to_string(),
            "content_path TEXT NOT NULL".to_string(),
        ]);
    }
    let extent_column = if tiled {
        "geographical_extent"
    } else {
        "geographical_extent_wkb"
    };
    columns.extend([
        "identifier TEXT".to_string(),
        "reference_date TEXT".to_string(),
        "reference_system TEXT".to_string(),
        "title TEXT".to_string(),
        format!("{extent_column} POLYGON"),
        "contact_name TEXT".to_string(),
        "contact_email_address TEXT".to_string(),
        "contact_role TEXT".to_string(),
        "contact_website TEXT".to_string(),
        "contact_type TEXT".to_string(),
        "contact_phone TEXT".to_string(),
        "contact_organization TEXT".to_string(),
    ]);
    columns.extend(metadata.schema().columns.iter().map(|column| {
        format!(
            "{} {}",
            quote_ident(&column.name),
            sqlite_type_decl(&column.logical_type)
        )
    }));
    tx.execute_batch(&format!("CREATE TABLE metadata ({});", columns.join(", ")))?;
    tx.execute(
        "INSERT INTO gpkg_contents (
            table_name, data_type, identifier, description, last_change, srs_id
         ) VALUES ('metadata', 'features', 'metadata', 'metadata', ?1, ?2)",
        params![last_change, srs_id],
    )?;
    tx.execute(
        &format!(
            "INSERT INTO gpkg_geometry_columns (
            table_name, column_name, geometry_type_name, srs_id, z, m
         ) VALUES ('metadata', '{extent_column}', 'POLYGON', ?1, 1, 0)"
        ),
        params![srs_id],
    )?;
    Ok(())
}

fn insert_metadata_rows(
    tx: &Transaction<'_>,
    metadata: &MetadataTable<'_>,
    model: &CityModel,
    srs_id: i32,
) -> Result<()> {
    let insert_sql = metadata_insert_sql(metadata.schema(), false);
    let mut statement = tx.prepare(&insert_sql)?;
    for row in metadata.rows() {
        let fixed = row.fixed();
        let mut params = metadata_fixed_sql_values(fixed, srs_id);
        params.extend(
            row.values()
                .map(|value| sqlite_value_from_tabular_value(model, value?))
                .collect::<Result<Vec<_>>>()?,
        );
        statement.execute(params_from_iter(params))?;
    }
    Ok(())
}

fn insert_tiled_metadata_rows(
    tx: &Transaction<'_>,
    table: &TiledMetadataTable<'_>,
    srs_id: i32,
) -> Result<()> {
    let metadata = table.metadata();
    let model = metadata.model();
    let insert_sql = metadata_insert_sql(metadata.schema(), true);
    let mut statement = tx.prepare(&insert_sql)?;
    let row = metadata
        .rows()
        .next()
        .expect("metadata projection always contains one row");
    let dynamic_values = row
        .values()
        .map(|value| sqlite_value_from_tabular_value(model, value?))
        .collect::<Result<Vec<_>>>()?;
    for tile in table.tiles() {
        let mut params = vec![
            SqlValue::Text(tile.tile_id.clone()),
            SqlValue::Text(tile.content_path.clone()),
        ];
        params.extend(metadata_fixed_sql_values_with_extent(
            row.fixed(),
            srs_id,
            Some(tile.geographical_extent),
        ));
        params.extend(dynamic_values.iter().cloned());
        statement.execute(params_from_iter(params))?;
    }
    Ok(())
}

fn metadata_insert_sql(schema: &crate::TableSchema<'_>, tiled: bool) -> String {
    let mut columns = Vec::new();
    if tiled {
        columns.extend([quote_ident("tile_id"), quote_ident("content_path")]);
    }
    columns.extend(
        [
            "identifier",
            "reference_date",
            "reference_system",
            "title",
            if tiled {
                "geographical_extent"
            } else {
                "geographical_extent_wkb"
            },
            "contact_name",
            "contact_email_address",
            "contact_role",
            "contact_website",
            "contact_type",
            "contact_phone",
            "contact_organization",
        ]
        .into_iter()
        .map(quote_ident),
    );
    columns.extend(
        schema
            .columns
            .iter()
            .map(|column| quote_ident(&column.name)),
    );
    let placeholders = (0..columns.len())
        .map(|_| "?".to_string())
        .collect::<Vec<_>>()
        .join(", ");
    format!(
        "INSERT INTO metadata ({}) VALUES ({})",
        columns.join(", "),
        placeholders
    )
}

fn metadata_fixed_sql_values(row: &crate::MetadataRow<'_>, srs_id: i32) -> Vec<SqlValue> {
    metadata_fixed_sql_values_with_extent(row, srs_id, row.geographical_extent)
}

fn metadata_fixed_sql_values_with_extent(
    row: &crate::MetadataRow<'_>,
    srs_id: i32,
    geographical_extent: Option<[f64; 6]>,
) -> Vec<SqlValue> {
    vec![
        option_sql_text(row.identifier.as_deref()),
        option_sql_text(row.reference_date.as_deref()),
        option_sql_text(row.reference_system.as_deref()),
        option_sql_text(row.title.as_deref()),
        geographical_extent.map_or(SqlValue::Null, |bbox| {
            let wkb = bbox_wkb_2d(bbox);
            SqlValue::Blob(wrap_geopackage_binary(&wkb, None, false, srs_id))
        }),
        option_sql_text(row.contact_name.as_deref()),
        option_sql_text(row.contact_email_address.as_deref()),
        option_sql_text(row.contact_role.as_deref()),
        option_sql_text(row.contact_website.as_deref()),
        option_sql_text(row.contact_type.as_deref()),
        option_sql_text(row.contact_phone.as_deref()),
        option_sql_text(row.contact_organization.as_deref()),
    ]
}

fn bbox_wkb_2d([min_x, min_y, _, max_x, max_y, _]: [f64; 6]) -> Vec<u8> {
    let coordinates = [
        [min_x, min_y],
        [max_x, min_y],
        [max_x, max_y],
        [min_x, max_y],
        [min_x, min_y],
    ];
    let mut wkb = Vec::with_capacity(1 + 4 + 4 + 4 + coordinates.len() * 16);
    wkb.push(1);
    wkb.extend_from_slice(&3_u32.to_le_bytes());
    wkb.extend_from_slice(&1_u32.to_le_bytes());
    wkb.extend_from_slice(&5_u32.to_le_bytes());
    for [x, y] in coordinates {
        wkb.extend_from_slice(&x.to_le_bytes());
        wkb.extend_from_slice(&y.to_le_bytes());
    }
    wkb
}

fn option_sql_text(value: Option<&str>) -> SqlValue {
    value.map_or(SqlValue::Null, |value| SqlValue::Text(value.to_string()))
}

fn update_feature_layer_extents(
    tx: &Transaction<'_>,
    feature_layers: &BTreeMap<String, FeatureLayerState<'_>>,
) -> Result<()> {
    for (table_name, layer) in feature_layers {
        if let Some([min_x, min_y, _, max_x, max_y, _]) = layer.extent {
            tx.execute(
                "UPDATE gpkg_contents SET min_x = ?1, min_y = ?2, max_x = ?3, max_y = ?4 WHERE table_name = ?5",
                params![min_x, min_y, max_x, max_y, table_name],
            )?;
        }
    }
    Ok(())
}

fn encode_address_geometry_blob(
    model: &CityModel,
    geometry_handle: cityjson_lib::cityjson_types::resources::handles::GeometryHandle,
    srs_id: i32,
) -> Result<EncodedGeometry> {
    let geometry = model
        .resolve_geometry(geometry_handle)
        .with_context(|| format!("resolve address.location geometry handle {geometry_handle:?}"))?;
    if !matches!(geometry.type_geometry(), GeometryType::MultiPoint) {
        bail!(
            "address.location geometry handle {geometry_handle:?} must resolve to MultiPoint, found {}",
            geometry.type_geometry()
        );
    }
    let Some(boundary) = geometry.boundaries() else {
        bail!("address.location geometry handle {geometry_handle:?} resolves to a geometry without boundaries");
    };
    encode_geometry_blob(model, *geometry.type_geometry(), boundary, srs_id)
}

fn encode_address_location_blob(
    model: &CityModel,
    value: Value<'_, '_>,
    srs_id: i32,
) -> Result<Option<EncodedGeometry>> {
    match value {
        Value::Null => Ok(None),
        Value::GeometryRef(handle) => {
            Ok(Some(encode_address_geometry_blob(model, handle, srs_id)?))
        }
        other => bail!("address.location must be a geometry reference, found {other:?}"),
    }
}

fn encode_geometry_blob(
    model: &CityModel,
    geometry_type: GeometryType,
    boundary: &Boundary<u32>,
    srs_id: i32,
) -> Result<EncodedGeometry> {
    if matches!(geometry_type, GeometryType::GeometryInstance) {
        bail!("GeometryInstance should have been resolved before GeoPackage export");
    }

    let payload = boundary
        .to_wkb(model.vertices())
        .with_context(|| format!("encode {geometry_type} boundary as WKB"))?;
    let envelope = calculate_envelope(model, boundary)?;

    Ok(EncodedGeometry {
        blob: wrap_geopackage_binary(&payload, envelope, envelope.is_none(), srs_id),
        envelope,
    })
}

#[derive(Debug)]
struct EncodedGeometry {
    blob: Vec<u8>,
    envelope: Option<[f64; 6]>,
}

fn calculate_envelope(model: &CityModel, boundary: &Boundary<u32>) -> Result<Option<[f64; 6]>> {
    let mut envelope = None;
    for vertex_index in boundary.vertices() {
        update_envelope(&mut envelope, vertex_coordinates(model, *vertex_index)?);
    }
    Ok(envelope)
}

fn vertex_coordinates(model: &CityModel, vertex_index: VertexIndex<u32>) -> Result<[f64; 3]> {
    let vertex = model
        .get_vertex(vertex_index)
        .with_context(|| format!("missing vertex {vertex_index}"))?;
    Ok(vertex.to_array())
}

fn update_envelope(envelope: &mut Option<[f64; 6]>, coordinate: [f64; 3]) {
    match envelope {
        Some(existing) => {
            existing[0] = existing[0].min(coordinate[0]);
            existing[1] = existing[1].min(coordinate[1]);
            existing[2] = existing[2].min(coordinate[2]);
            existing[3] = existing[3].max(coordinate[0]);
            existing[4] = existing[4].max(coordinate[1]);
            existing[5] = existing[5].max(coordinate[2]);
        }
        None => {
            *envelope = Some([
                coordinate[0],
                coordinate[1],
                coordinate[2],
                coordinate[0],
                coordinate[1],
                coordinate[2],
            ]);
        }
    }
}
fn wrap_geopackage_binary(
    payload: &[u8],
    envelope: Option<[f64; 6]>,
    empty: bool,
    srs_id: i32,
) -> Vec<u8> {
    let mut out = Vec::with_capacity(8 + envelope.map_or(0, |_| 48) + payload.len());
    out.extend_from_slice(GPB_MAGIC);
    out.push(0);

    let mut flags = 0b0000_0001;
    if empty {
        flags |= 0b0001_0000;
    }
    if envelope.is_some() {
        flags |= 0b0000_0100;
    }
    out.push(flags);
    out.extend_from_slice(&srs_id.to_le_bytes());
    if let Some([min_x, min_y, min_z, max_x, max_y, max_z]) = envelope {
        for value in [min_x, max_x, min_y, max_y, min_z, max_z] {
            out.extend_from_slice(&value.to_le_bytes());
        }
    }
    out.extend_from_slice(payload);
    out
}

fn gpkg_geometry_type_name(geometry_type: GeometryType) -> &'static str {
    match geometry_type {
        GeometryType::MultiPoint => "MULTIPOINT",
        GeometryType::MultiLineString => "MULTILINESTRING",
        GeometryType::GeometryInstance => "GEOMETRYCOLLECTION",
        _ => "MULTIPOLYGON",
    }
}

fn layer_table_name_base(
    cityobject_type: &str,
    geometry_family: &str,
    lod: Option<impl ToString>,
) -> String {
    let base = format!(
        "{}_{}",
        sanitize_identifier(cityobject_type),
        sanitize_identifier(geometry_family)
    );
    lod.map_or(base.clone(), |lod| {
        format!("{base}_lod{}", sanitize_lod_fragment(&lod.to_string()))
    })
}

fn sanitize_lod_fragment(value: &str) -> String {
    let mut sanitized = String::with_capacity(value.len());
    let mut previous_was_underscore = false;
    for ch in value.chars() {
        let mapped = if ch.is_ascii_alphanumeric() {
            ch.to_ascii_lowercase()
        } else {
            char::from(95)
        };
        if mapped == char::from(95) {
            if previous_was_underscore {
                continue;
            }
            previous_was_underscore = true;
        } else {
            previous_was_underscore = false;
        }
        sanitized.push(mapped);
    }
    sanitized.trim_matches(char::from(95)).to_string()
}

fn unique_identifier(base: String, used_names: &mut HashSet<String>) -> String {
    if used_names.insert(base.clone()) {
        return base;
    }

    let mut index = 2usize;
    loop {
        let candidate = format!("{base}_{index}");
        if used_names.insert(candidate.clone()) {
            return candidate;
        }
        index += 1;
    }
}

fn sanitize_identifier(value: &str) -> String {
    let mut sanitized = String::with_capacity(value.len());
    let mut previous_was_underscore = false;
    for ch in value.chars() {
        let mapped = if ch.is_ascii_alphanumeric() {
            ch.to_ascii_lowercase()
        } else {
            '_'
        };
        if mapped == '_' {
            if previous_was_underscore {
                continue;
            }
            previous_was_underscore = true;
        } else {
            previous_was_underscore = false;
        }
        sanitized.push(mapped);
    }
    let trimmed = sanitized.trim_matches('_').to_string();
    if trimmed.is_empty() {
        "layer".to_string()
    } else if trimmed.chars().next().is_some_and(|ch| ch.is_ascii_digit()) {
        format!("layer_{trimmed}")
    } else {
        trimmed
    }
}

fn quote_ident(value: &str) -> String {
    format!("\"{}\"", value.replace('"', "\"\""))
}

fn sqlite_type_decl(logical_type: &LogicalType<'_>) -> &'static str {
    match logical_type {
        LogicalType::Boolean | LogicalType::UInt64 | LogicalType::Int64 => "INTEGER",
        LogicalType::GeometryRef => "BLOB",
        LogicalType::Float64 => "REAL",
        LogicalType::Utf8
        | LogicalType::Json
        | LogicalType::Null
        | LogicalType::List { .. }
        | LogicalType::Struct(_) => "TEXT",
    }
}

fn sqlite_value_from_tabular_value(model: &CityModel, value: Value<'_, '_>) -> Result<SqlValue> {
    Ok(match value {
        Value::Null => SqlValue::Null,
        Value::Boolean(value) => SqlValue::Integer(i64::from(value)),
        Value::UInt64(value) => match i64::try_from(value) {
            Ok(value) => SqlValue::Integer(value),
            Err(_) => SqlValue::Text(value.to_string()),
        },
        Value::Int64(value) => SqlValue::Integer(value),
        Value::Float64(value) => SqlValue::Real(value),
        Value::Utf8(value) => SqlValue::Text(value.to_string()),
        Value::GeometryRef(value) => SqlValue::Blob(geometry_ref_to_wkb(model, value)?),
        Value::List(values) => {
            let json = value_to_json(model, Value::List(values))?;
            SqlValue::Text(serde_json::to_string(&json)?)
        }
        Value::Struct(values) => {
            let json = value_to_json(model, Value::Struct(values))?;
            SqlValue::Text(serde_json::to_string(&json)?)
        }
        Value::Json(value) => SqlValue::Text(serde_json::to_string(&value_to_json(
            model,
            Value::Json(value),
        )?)?),
    })
}

fn union_bbox(existing: Option<[f64; 6]>, new_bbox: Option<[f64; 6]>) -> Option<[f64; 6]> {
    let new_bbox = new_bbox?;
    match existing {
        Some(mut current) => {
            current[0] = current[0].min(new_bbox[0]);
            current[1] = current[1].min(new_bbox[1]);
            current[2] = current[2].min(new_bbox[2]);
            current[3] = current[3].max(new_bbox[3]);
            current[4] = current[4].max(new_bbox[4]);
            current[5] = current[5].max(new_bbox[5]);
            Some(current)
        }
        None => Some(new_bbox),
    }
}

#[cfg(test)]
mod tests {
    use super::{
        parse_epsg_srs_id, sanitize_identifier, sqlite_type_decl, union_bbox,
        wrap_geopackage_binary,
    };
    use crate::tabular::{LogicalType, StructSchema};

    #[test]
    fn parses_epsg_codes_from_source_metadata() {
        assert_eq!(parse_epsg_srs_id("EPSG:7415"), Some(7415));
        assert_eq!(
            parse_epsg_srs_id("https://www.opengis.net/def/crs/EPSG/0/7415"),
            Some(7415)
        );
        assert_eq!(parse_epsg_srs_id("OGC:CRS84"), None);
    }

    #[test]
    fn sanitizes_layer_identifiers() {
        assert_eq!(sanitize_identifier("Building Part"), "building_part");
        assert_eq!(sanitize_identifier("+NoiseBuilding"), "noisebuilding");
        assert_eq!(sanitize_identifier("123abc"), "layer_123abc");
        assert_eq!(sanitize_identifier("---"), "layer");
    }

    #[test]
    fn maps_every_logical_type_to_a_sqlite_declaration() {
        let list = LogicalType::List {
            item_nullable: false,
            item: Box::new(LogicalType::Utf8),
        };
        let structure = LogicalType::Struct(StructSchema::default());
        for (logical_type, expected) in [
            (LogicalType::Null, "TEXT"),
            (LogicalType::Boolean, "INTEGER"),
            (LogicalType::UInt64, "INTEGER"),
            (LogicalType::Int64, "INTEGER"),
            (LogicalType::Float64, "REAL"),
            (LogicalType::Utf8, "TEXT"),
            (LogicalType::Json, "TEXT"),
            (LogicalType::GeometryRef, "BLOB"),
            (list, "TEXT"),
            (structure, "TEXT"),
        ] {
            assert_eq!(sqlite_type_decl(&logical_type), expected);
        }
    }

    #[test]
    fn wraps_geopackage_binary_with_and_without_envelope() {
        let with_envelope = wrap_geopackage_binary(
            &[1, 2, 3],
            Some([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]),
            false,
            7415,
        );
        assert_eq!(&with_envelope[0..2], b"GP");
        assert_eq!(with_envelope[2], 0);
        assert_eq!(with_envelope[3], 0b0000_0101);
        assert_eq!(
            i32::from_le_bytes(with_envelope[4..8].try_into().unwrap()),
            7415
        );
        assert_eq!(
            f64::from_le_bytes(with_envelope[8..16].try_into().unwrap()).to_bits(),
            1.0_f64.to_bits()
        );
        assert_eq!(
            f64::from_le_bytes(with_envelope[48..56].try_into().unwrap()).to_bits(),
            6.0_f64.to_bits()
        );
        assert_eq!(&with_envelope[56..], &[1, 2, 3]);

        let without_envelope = wrap_geopackage_binary(&[4, 5], None, true, 4326);
        assert_eq!(without_envelope[3], 0b0001_0001);
        assert_eq!(
            i32::from_le_bytes(without_envelope[4..8].try_into().unwrap()),
            4326
        );
        assert_eq!(&without_envelope[8..], &[4, 5]);
    }

    #[test]
    fn unions_feature_layer_extents() {
        assert_eq!(union_bbox(None, None), None);
        assert_eq!(
            union_bbox(
                Some([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]),
                Some([-1.0, 3.0, 2.0, 8.0, 4.0, 9.0])
            ),
            Some([-1.0, 2.0, 2.0, 8.0, 5.0, 9.0])
        );
    }
}
