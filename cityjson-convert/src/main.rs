use std::collections::BTreeMap;
use std::io::Cursor;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context};
use cityjson_convert::{
    convert_to_cityjson, convert_to_cityjsonseq, convert_to_glb, convert_to_obj, convert_to_tsv,
    CityJsonSeqExportOptions, ExportOptions, GeometryPlacement, GpkgExportOptions,
    JsonExportOptions, ObjExportOptions, TsvExportOptions,
};
use cityjson_lib::json;
use clap::{Args, Parser, ValueEnum};
use log::{info, warn};

const CJINDEX_PAGE_SIZE: usize = 65_536;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, ValueEnum)]
#[clap(rename_all = "lower")]
enum OutputFormat {
    #[default]
    Glb,
    Obj,
    Cityjson,
    Cityjsonseq,
    Tsv,
    Gpkg,
}

#[derive(Parser, Debug)]
#[command(author, version, about)]
struct Cli {
    /// Input `CityJSON` file, `CityJSONSeq`/`CityJSONFeature` stream, or dataset directory.
    input: PathBuf,
    /// Path to the output file.
    #[arg(short, long)]
    output: PathBuf,
    /// Output format.
    #[arg(long, value_enum, default_value_t)]
    format: OutputFormat,
    /// GLB mesh and appearance options.
    #[command(flatten)]
    glb: GlbCliOptions,
    /// Attribute specification manifest to use for `CityJSON`, `GeoPackage`, or GLB attributes.
    #[arg(long = "attribute-specification")]
    attribute_specification: Option<PathBuf>,
    /// Select the exact Tiles projection entry by selector.lod.
    #[arg(long = "attribute-tileset")]
    attribute_tileset: Option<String>,
    /// Print up to 100 individual attribute diagnostics.
    #[arg(long)]
    verbose: bool,
    // GeoPackage options.
    #[command(flatten)]
    gpkg: GpkgCliOptions,
    /// TSV row-shape options.
    #[command(flatten)]
    tsv_rows: TsvRowCliOptions,
    /// TSV metadata and semantics options.
    #[command(flatten)]
    tsv_files: TsvFileCliOptions,
}

#[derive(Args, Debug, Default)]
struct GlbCliOptions {
    /// Default PBR base color for the generated GLB.
    #[arg(long = "native-glb-color", default_value = "#FFC0CB")]
    native_glb_color: String,
    /// Disable geometry quantization in the generated GLB.
    #[arg(long = "no-quantization", default_value_t = false)]
    no_quantization: bool,
    /// Share vertices and average incident face normals.
    #[arg(long = "smooth-normals", default_value_t = false)]
    smooth_normals: bool,
    /// Disable `EXT_meshopt_compression` in the generated GLB.
    #[arg(long = "no-meshopt-compression", default_value_t = false)]
    no_meshopt_compression: bool,
    /// Metadata class name for `EXT_structural_metadata`.
    #[arg(long = "3dtiles-metadata-class")]
    metadata_class_name: Option<String>,
}

#[derive(Args, Debug, Default)]
struct TsvRowCliOptions {
    /// Include rows whose dynamic TSV attributes are all null.
    #[arg(long = "tsv-include-null-rows", default_value_t = false)]
    tsv_include_null_rows: bool,
    /// Include parent/child hierarchy columns in TSV outputs.
    #[arg(long = "tsv-include-hierarchy", default_value_t = false)]
    tsv_include_hierarchy: bool,
    /// Include the source `CityJSON` ordinal column in TSV outputs.
    #[arg(long = "tsv-include-cityjson-ordinal", default_value_t = false)]
    tsv_include_cityjson_ordinal: bool,
}

#[derive(Args, Debug, Default)]
struct TsvFileCliOptions {
    /// Write a separate TSV metadata file.
    #[arg(long = "tsv-include-metadata", default_value_t = false)]
    tsv_include_metadata: bool,
    /// Write a separate TSV semantics file joined from primitive assignments.
    #[arg(long = "tsv-include-semantics", default_value_t = false)]
    tsv_include_semantics: bool,
    /// Write `CityObject` extra.address values to addresses.tsv.
    #[arg(long = "tsv-include-address", default_value_t = false)]
    tsv_include_address: bool,
}

#[derive(Args, Debug, Default)]
struct GpkgCliOptions {
    #[command(flatten)]
    semantics: GpkgSemanticCliOptions,
    #[command(flatten)]
    address: GpkgAddressCliOptions,
    #[command(flatten)]
    metadata: GpkgMetadataCliOptions,
    /// Split feature layers by `CityObject` type, geometry family, and `CityJSON` `LoD`.
    #[arg(long = "gpkg-split-lod", default_value_t = false)]
    split_lod: bool,
}

#[derive(Args, Debug, Default)]
struct GpkgSemanticCliOptions {
    /// Add a `semantics` feature layer containing semantic primitive rows.
    #[arg(long = "gpkg-include-semantics", default_value_t = false)]
    include_semantics: bool,
    /// Add the non-spatial `cityobject_hierarchy` and `semantic_hierarchy` tables.
    #[arg(long = "gpkg-include-hierarchy", default_value_t = false)]
    include_hierarchy: bool,
}

#[derive(Args, Debug, Default)]
struct GpkgAddressCliOptions {
    /// Add an `addresses` feature layer from `CityObject.extra.address` values.
    #[arg(long = "gpkg-include-address", default_value_t = false)]
    include_address: bool,
}

#[derive(Args, Debug, Default)]
struct GpkgMetadataCliOptions {
    /// Export source `CityJSON` metadata through the `GeoPackage` metadata extension.
    #[arg(long = "gpkg-include-metadata", default_value_t = false)]
    include_source: bool,
}

fn main() -> anyhow::Result<()> {
    env_logger::init();
    let cli = Cli::parse();
    let specification = cli
        .attribute_specification
        .as_ref()
        .map(cityjson_convert::attributes::AttributeSpecification::load)
        .transpose()?;
    if cli.attribute_tileset.is_some()
        && (specification.is_none() || cli.format != OutputFormat::Glb)
    {
        bail!("--attribute-tileset requires --attribute-specification with GLB output");
    }
    let selected_tiles_class = match (cli.format, specification.as_ref()) {
        (OutputFormat::Glb, Some(specification)) => {
            let lod = cli.attribute_tileset.as_deref().context(
                "--attribute-tileset is required with --attribute-specification for GLB",
            )?;
            let class_name = specification.tiles_class(lod)?;
            if cli
                .glb
                .metadata_class_name
                .as_deref()
                .is_some_and(|class| class != class_name)
            {
                bail!("--3dtiles-metadata-class conflicts with the selected Tiles projection class {class_name:?}");
            }
            Some(class_name.to_string())
        }
        _ => None,
    };
    if cli.format == OutputFormat::Tsv && specification.is_some() {
        bail!("--attribute-specification is not supported with TSV output");
    }
    if cli.format == OutputFormat::Obj && specification.is_some() {
        log::warn!(
            "--attribute-specification is ignored for OBJ output, which exports geometry only"
        );
    }

    match cli.format {
        OutputFormat::Glb => write_glb(&cli, specification.as_ref(), selected_tiles_class)?,
        OutputFormat::Obj => write_obj(&cli)?,
        OutputFormat::Cityjson => write_cityjson(&cli, specification.as_ref())?,
        OutputFormat::Cityjsonseq => write_cityjsonseq(&cli, specification.as_ref())?,
        OutputFormat::Gpkg => write_gpkg(&cli, specification.as_ref())?,
        OutputFormat::Tsv => write_tsv(&cli)?,
    }
    Ok(())
}

fn write_glb(
    cli: &Cli,
    specification: Option<&cityjson_convert::attributes::AttributeSpecification>,
    selected_tiles_class: Option<String>,
) -> anyhow::Result<()> {
    let model = read_model(&cli.input)?;
    let decisions = if let Some(specification) = specification {
        let mut decisions = cityjson_convert::attributes::AttributeDecisions::default();
        decisions.observe(
            specification,
            &model,
            cityjson_convert::attributes::AttributeFormat::Tiles,
            cli.attribute_tileset.as_deref(),
        )?;
        decisions.finalize(
            specification,
            cityjson_convert::attributes::AttributeFormat::Tiles,
            cli.attribute_tileset.as_deref(),
        )?;
        Some(std::sync::Arc::new(decisions))
    } else {
        None
    };
    let mut options = ExportOptions {
        native_glb_color: cli.glb.native_glb_color.clone(),
        metadata_class_name: cli
            .glb
            .metadata_class_name
            .clone()
            .unwrap_or_else(|| "cityobject".to_string()),
        feature_type_colors: BTreeMap::default(),
        geometry_placement: GeometryPlacement::SourceCoordinates,
        clip_bbox: None,
        clip_geographic_region: None,
        smooth_normals: cli.glb.smooth_normals,
        quantize_geometry: !cli.glb.no_quantization,
        meshopt_compression: !cli.glb.no_meshopt_compression,
        attribute_specification: specification.map(|spec| std::sync::Arc::new(spec.clone())),
        attribute_decisions: decisions,
        attribute_tileset: cli.attribute_tileset.clone(),
    };
    if let Some(class_name) = selected_tiles_class {
        options.metadata_class_name = class_name;
    }
    info!("Converting to GLB");
    let diagnostics = convert_to_glb(&model, &cli.output, &options)?;
    report_attribute_diagnostics(&diagnostics, cli.verbose);
    info!("GLB written to {}", cli.output.display());
    Ok(())
}

fn write_obj(cli: &Cli) -> anyhow::Result<()> {
    let model = read_model(&cli.input)?;
    info!("Converting to OBJ");
    convert_to_obj(&model, &cli.output, &ObjExportOptions::default())?;
    info!("OBJ written to {}", cli.output.display());
    Ok(())
}

fn write_cityjson(
    cli: &Cli,
    specification: Option<&cityjson_convert::attributes::AttributeSpecification>,
) -> anyhow::Result<()> {
    let mut model = read_model(&cli.input)?;
    let decisions = specification
        .map(|specification| {
            let mut decisions = cityjson_convert::attributes::AttributeDecisions::default();
            decisions.observe(
                specification,
                &model,
                cityjson_convert::attributes::AttributeFormat::CityJson,
                None,
            )?;
            decisions.finalize(
                specification,
                cityjson_convert::attributes::AttributeFormat::CityJson,
                None,
            )?;
            Ok::<_, anyhow::Error>(std::sync::Arc::new(decisions))
        })
        .transpose()?;
    info!("Converting to CityJSON");
    let diagnostics = convert_to_cityjson(
        &mut model,
        &cli.output,
        &JsonExportOptions {
            attribute_specification: specification.map(|spec| std::sync::Arc::new(spec.clone())),
            attribute_decisions: decisions,
            ..JsonExportOptions::default()
        },
    )?;
    report_attribute_diagnostics(&diagnostics, cli.verbose);
    info!("CityJSON written to {}", cli.output.display());
    Ok(())
}

fn write_cityjsonseq(
    cli: &Cli,
    specification: Option<&cityjson_convert::attributes::AttributeSpecification>,
) -> anyhow::Result<()> {
    let (base_root, mut feature_models) = read_cityjsonseq_or_feature_stream(&cli.input)?;
    if feature_models.is_empty() {
        bail!("--format cityjsonseq requires CityJSONSeq or CityJSONFeature-stream input; single CityJSON decomposition is not implemented");
    }
    let decisions = specification
        .map(|specification| {
            let mut decisions = cityjson_convert::attributes::AttributeDecisions::default();
            for model in &feature_models {
                decisions.observe(
                    specification,
                    model,
                    cityjson_convert::attributes::AttributeFormat::CityJson,
                    None,
                )?;
            }
            decisions.finalize(
                specification,
                cityjson_convert::attributes::AttributeFormat::CityJson,
                None,
            )?;
            Ok::<_, anyhow::Error>(std::sync::Arc::new(decisions))
        })
        .transpose()?;
    info!("Converting to CityJSONSeq");
    let diagnostics = convert_to_cityjsonseq(
        &base_root,
        &mut feature_models,
        &cli.output,
        &CityJsonSeqExportOptions {
            attribute_specification: specification.map(|spec| std::sync::Arc::new(spec.clone())),
            attribute_decisions: decisions,
            ..CityJsonSeqExportOptions::default()
        },
    )?;
    report_attribute_diagnostics(&diagnostics, cli.verbose);
    info!("CityJSONSeq written to {}", cli.output.display());
    Ok(())
}

fn write_gpkg(
    cli: &Cli,
    specification: Option<&cityjson_convert::attributes::AttributeSpecification>,
) -> anyhow::Result<()> {
    let model = read_model(&cli.input)?;
    let decisions = specification
        .map(|specification| {
            let mut decisions = cityjson_convert::attributes::AttributeDecisions::default();
            decisions.observe_with_gpkg_options(
                specification,
                &model,
                cityjson_convert::attributes::AttributeFormat::Gpkg,
                None,
                cli.gpkg.split_lod,
                cli.gpkg.semantics.include_semantics,
            )?;
            decisions.finalize(
                specification,
                cityjson_convert::attributes::AttributeFormat::Gpkg,
                None,
            )?;
            Ok::<_, anyhow::Error>(std::sync::Arc::new(decisions))
        })
        .transpose()?;
    let options = GpkgExportOptions {
        include_semantics: cli.gpkg.semantics.include_semantics,
        include_address: cli.gpkg.address.include_address,
        include_hierarchy: cli.gpkg.semantics.include_hierarchy,
        include_metadata: cli.gpkg.metadata.include_source,
        split_lod: cli.gpkg.split_lod,
        attribute_projection: specification
            .map(cityjson_convert::attributes::AttributeSpecification::gpkg_projection),
        attribute_specification: specification.map(|spec| std::sync::Arc::new(spec.clone())),
        attribute_decisions: decisions,
    };
    info!("Converting to GeoPackage");
    let diagnostics = cityjson_convert::convert_to_gpkg(&model, &cli.output, &options)?;
    report_attribute_diagnostics(&diagnostics, cli.verbose);
    info!("GeoPackage written to {}", cli.output.display());
    Ok(())
}

fn write_tsv(cli: &Cli) -> anyhow::Result<()> {
    let model = json::from_file(&cli.input)?;
    let options = TsvExportOptions {
        output_suffix: None,
        include_null_rows: cli.tsv_rows.tsv_include_null_rows,
        include_hierarchy: cli.tsv_rows.tsv_include_hierarchy,
        include_cityjson_ordinal: cli.tsv_rows.tsv_include_cityjson_ordinal,
        include_metadata: cli.tsv_files.tsv_include_metadata,
        include_semantics: cli.tsv_files.tsv_include_semantics,
        include_address: cli.tsv_files.tsv_include_address,
    };
    info!("Converting to TSV");
    convert_to_tsv(&model, &cli.output, &options)?;
    info!("TSV files written to {}", cli.output.display());
    Ok(())
}

fn report_attribute_diagnostics(
    decisions: &cityjson_convert::attributes::AttributeDecisions,
    verbose: bool,
) {
    for ((format, location, path, category), count) in decisions.diagnostics() {
        warn!("attribute {category}: {format}/{location}/{path} ({count})");
    }
    if verbose {
        for detail in decisions.details() {
            warn!(
                "attribute diagnostic: {} {} {} {} feature={}",
                detail.format, detail.location, detail.path, detail.category, detail.feature_id
            );
        }
        if decisions.details_truncated() {
            warn!("attribute diagnostic detail limit reached (100)");
        }
    }
}

fn read_model(input: &Path) -> anyhow::Result<cityjson_lib::CityModel> {
    if !input.is_dir() {
        return json::from_file(input).map_err(Into::into);
    }

    let (_, feature_models) = read_indexed_dataset(input)?;
    cityjson_lib::ops::merge(feature_models).map_err(Into::into)
}

fn read_cityjsonseq_or_feature_stream(
    input: &Path,
) -> anyhow::Result<(cityjson_lib::CityModel, Vec<cityjson_lib::CityModel>)> {
    if input.is_dir() {
        return read_indexed_dataset(input);
    }

    let bytes = std::fs::read(input).with_context(|| format!("read {}", input.display()))?;
    let mut stream = serde_json::Deserializer::from_slice(&bytes).into_iter::<serde_json::Value>();
    let Some(first) = stream.next().transpose()? else {
        bail!("input stream is empty");
    };
    let first_bytes = serde_json::to_vec(&first)?;
    match json::probe(&first_bytes)?.kind() {
        cityjson_lib::json::RootKind::CityJSON => {
            if stream.next().is_none() {
                bail!(
                    "--format cityjsonseq requires CityJSONSeq or CityJSONFeature-stream input; single CityJSON decomposition is not implemented"
                );
            }
            let base_root = json::from_slice(&first_bytes)?;
            let feature_models =
                json::read_cityjsonseq(Cursor::new(bytes))?.collect::<Result<Vec<_>, _>>()?;
            Ok((base_root, feature_models))
        }
        cityjson_lib::json::RootKind::CityJSONFeature => {
            let mut feature_models = vec![json::from_feature_slice(&first_bytes)?];
            for item in stream {
                let item = item?;
                let item_bytes = serde_json::to_vec(&item)?;
                feature_models.push(json::from_feature_slice(&item_bytes)?);
            }
            let base_root = feature_models
                .first()
                .cloned()
                .ok_or_else(|| anyhow::anyhow!("input stream is empty"))?;
            Ok((base_root, feature_models))
        }
    }
}

fn read_indexed_dataset(
    input: &Path,
) -> anyhow::Result<(cityjson_lib::CityModel, Vec<cityjson_lib::CityModel>)> {
    let resolved = cityjson_index::resolve_dataset(input, None)
        .with_context(|| format!("resolve dataset {}", input.display()))?;
    let inspection = resolved.inspect()?;
    let mut city_index =
        cityjson_index::CityIndex::open(resolved.storage_layout(), &resolved.index_path)?;
    if !inspection.index.exists || inspection.index.fresh != Some(true) {
        info!(
            "Rebuilding cjindex sidecar at {}",
            resolved.index_path.display()
        );
        city_index.reindex()?;
    }

    let metadata = city_index.metadata()?;
    let base_document = metadata
        .first()
        .ok_or_else(|| anyhow::anyhow!("dataset does not contain any source metadata"))?;
    let base_root = json::from_slice(&serde_json::to_vec(base_document.as_ref())?)?;
    let mut feature_models = Vec::new();
    let mut after_record_id = None;
    loop {
        let page =
            city_index.package_ref_page_after_record_id(after_record_id, CJINDEX_PAGE_SIZE)?;
        if page.is_empty() {
            break;
        }
        after_record_id = page.last().map(|package| package.record_id);
        feature_models.extend(
            city_index
                .read_packages(&page)?
                .into_iter()
                .map(|package| package.model),
        );
    }
    if feature_models.is_empty() {
        bail!("dataset does not contain any features");
    }

    Ok((base_root, feature_models))
}
