// Copyright 2023 Balázs Dukai, Ravi Peters
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//    http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
use std::path::{Path, PathBuf};

use clap::Parser;
use log::info;

#[derive(Parser, Debug)]
#[command(author, version, about)]
pub struct Cli {
    /// Input dataset root. Must be a cjindex-compatible dataset in NDJSON,
    /// CityJSON, or feature-files layout.
    #[arg(value_parser = existing_canonical_path)]
    pub input: PathBuf,
    /// Directory for the output.
    #[arg(short, long)]
    pub output: PathBuf,
    /// Label appended to published filenames. Use ASCII letters, digits, '.', '_', or '-'.
    #[arg(long, value_parser = output_suffix)]
    pub output_suffix: Option<String>,
    /// Name of the directory under the output root where tile contents are written.
    /// Use ASCII letters, digits, hyphens, underscores, periods, or tildes.
    #[arg(long, default_value = "t", value_parser = directory_name)]
    pub tiles_dir: String,
    /// Output format.
    #[arg(long, value_enum, default_value_t)]
    pub format: crate::OutputFormatKind,
    /// The CityObject type to include
    /// (https://www.cityjson.org/specs/2.0.1/#city-objects).
    /// You can specify it multiple times.
    #[arg(long, value_enum)]
    pub object_type: Option<Vec<crate::parser::CityObjectType>>,
    /// The CityObject attribute name and value type to include as feature attribute when the
    /// output is 3D Tiles. Format: <attribute_name>:<attribute_type>,<attribute_name>:<attribute_type>
    /// eg: 'name1:string,name2:bool'.
    /// Possible value types are, 'bool', 'int', 'float', 'string'.
    #[arg(long, value_delimiter = ',')]
    pub object_attributes: Option<Vec<String>>,
    /// The metadata class to assign to the property table when the output is
    /// 3D Tiles (https://github.com/CesiumGS/glTF/tree/3d-tiles-next/extensions/2.0/Vendor/EXT_structural_metadata#class).
    #[arg(long = "3dtiles-metadata-class", default_value = "citymodel")]
    pub cesium3dtiles_metadata_class: String,
    /// Create implicit tiling when the output format is 3D Tiles (https://docs.ogc.org/cs/22-025r4/22-025r4.html#toc31).
    /// By default, explicit tiling is created for the 3D Tiles output.
    #[arg(long = "3dtiles-implicit")]
    pub cesium3dtiles_implicit: bool,
    /// Generate and write the Tileset only, without exporting the glTF tiles, when the output format is 3D Tiles (https://docs.ogc.org/cs/22-025r4/22-025r4.html#toc31).
    #[arg(long = "debug-3dtiles-tileset-only")]
    pub debug_cesium3dtiles_tileset_only: bool,
    /// Use the tile boundingVolume as the content boundingVolume, instead of calculating the content boundingVolume from the data.
    #[arg(long = "3dtiles-content-bv-from-tile")]
    pub cesium3dtiles_content_bv_from_tile: bool,
    /// Clip tile content geometry to the tile bounding box before writing the GLB.
    #[arg(long = "3dtiles-content-clip-to-tile-bounds")]
    pub cesium3dtiles_content_clip_to_tile_bounds: bool,
    /// Add the boundingVolume of the content for the the tiles that have content.
    #[arg(long = "3dtiles-content-add-bv")]
    pub cesium3dtiles_content_add_bv: bool,
    /// Largest internal-tile footprint that receives simplified GLB content,
    /// in metres of real-world horizontal distance. Non-empty leaves always
    /// receive full-detail content, even when their footprint is wider.
    #[arg(long = "3dtiles-max-content-width", default_value = "4000")]
    pub cesium3dtiles_max_content_width: f64,
    /// Maximum geometric error in metres at the coarsest internal content
    /// level. The allowance halves at each deeper content level. Leaves remain
    /// full detail and do not use this setting.
    #[arg(long = "3dtiles-max-geometric-error", default_value = "5")]
    pub cesium3dtiles_max_geometric_error: f64,
    /// Finite, non-negative multiplier for size-based traversal and tileset
    /// entry errors. Applies to explicit and implicit tiling. Zero disables
    /// the size contribution and can prevent the viewer from reaching content.
    #[arg(long = "3dtiles-geometric-error-factor", default_value = "0.024", value_parser = geometric_error_factor)]
    pub cesium3dtiles_geometric_error_factor: f64,
    /// Set the 2D cell size for the grid that is used for constructing the quadtree.
    /// In input units (eg. meters). Note that the cell size will be adjusted so that it is
    /// possible to construct a tightly fit square, containing 4^n cells. The final cell size will
    /// larger than this value.
    #[arg(long, default_value = "250")]
    pub grid_cellsize: Option<u32>,
    /// Load grid.tsv debug output and use it for quadtree construction. If a sibling
    /// features.tsv exists, it is also loaded.
    #[arg(long = "debug-load-grid", value_parser = existing_canonical_path)]
    pub debug_load_grid: Option<PathBuf>,
    /// Bound the minimum grid and 3D Tiles metadata height in input CRS units
    /// (eg. meters), retaining source geometry. Useful for extremely small Z outliers.
    #[arg(long)]
    pub grid_minz: Option<i32>,
    /// Bound the maximum grid and 3D Tiles metadata height in input CRS units
    /// (eg. meters), retaining source geometry. Useful for extremely large Z outliers.
    #[arg(long)]
    pub grid_maxz: Option<i32>,
    /// Export the grid into .tsv files in the debug output directory.
    #[arg(long = "debug-dump-grid")]
    pub debug_dump_grid: bool,
    /// Export the grid, and also the feature centroids into .tsv files in the working
    /// directory. Used for debugging.
    #[arg(long = "debug-dump-grid-features")]
    pub debug_dump_grid_features: bool,
    /// Load instances from this directory.
    /// In debug mode, tyler writes the generated world, quadtree etc. instances to .bincode files, which later can be used for debugging.
    /// When this argument is specified, tyler will load the instances from the .bincode files that are available in the directory.
    #[arg(long, value_parser = existing_canonical_path)]
    pub debug_load_data: Option<PathBuf>,
    /// The maximum number of vertices in a leaf of the quadtree.
    #[arg(long, default_value = "42000")]
    pub qtree_capacity: Option<usize>,
    /// Dump debug data for the current run, including `.bincode` snapshots and
    /// per-tile intermediary CityJSONFeature streams.
    #[arg(long = "debug-dump-data")]
    pub debug_dump_data: bool,
    /// Copy inherited parent attributes onto geometry-bearing CityObjects before GLB conversion.
    /// This is useful for 3DBAG/roofer-style parent-child models where attributes live on the parent.
    #[arg(long)]
    pub include_parent_attributes: bool,
    /// Compute smooth vertex normals.
    #[arg(long)]
    pub smooth_normals: bool,
    /// Include CityObjects without dynamic TSV attribute values when the output format is TSV.
    #[arg(long)]
    pub tsv_include_null_rows: bool,
    /// Include parent and child CityObject identifiers when the output format is TSV.
    #[arg(long)]
    pub tsv_include_hierarchy: bool,
    /// Include the source CityJSON CityObject ordinal when the output format is TSV.
    #[arg(long)]
    pub tsv_include_cityjson_ordinal: bool,
    /// Include semantic primitive assignments in semantics.tsv when the output format is TSV.
    #[arg(long)]
    pub tsv_include_semantics: bool,
    /// Include CityObject extra.address values in addresses.tsv when the output format is TSV.
    #[arg(long)]
    pub tsv_include_address: bool,
    /// Split feature layers by LoD when the output format is GeoPackage.
    #[arg(long = "gpkg-split-lod")]
    pub gpkg_split_lod: bool,
    /// Include semantic primitive assignments when the output format is GeoPackage.
    #[arg(long = "gpkg-include-semantics")]
    pub gpkg_include_semantics: bool,
    /// Include parent and child relationships when the output format is GeoPackage.
    #[arg(long = "gpkg-include-hierarchy")]
    pub gpkg_include_hierarchy: bool,
    /// Include CityObject addresses when the output format is GeoPackage.
    #[arg(long = "gpkg-include-address")]
    pub gpkg_include_address: bool,
    /// LoD to use in output for Building features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_building: Option<Vec<String>>,
    /// LoD to use in output for building_part features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_building_part: Option<Vec<String>>,
    /// LoD to use in output for building_installation features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_building_installation: Option<Vec<String>>,
    /// LoD to use in output for tin_relief features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_tin_relief: Option<Vec<String>>,
    /// LoD to use in output for road features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_road: Option<Vec<String>>,
    /// LoD to use in output for railway features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_railway: Option<Vec<String>>,
    /// LoD to use in output for transport_square features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_transport_square: Option<Vec<String>>,
    /// LoD to use in output for water_body features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_water_body: Option<Vec<String>>,
    /// LoD to use in output for plant_cover features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_plant_cover: Option<Vec<String>>,
    /// LoD to use in output for solitary_vegetation_object features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_solitary_vegetation_object: Option<Vec<String>>,
    /// LoD to use in output for land_use features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_land_use: Option<Vec<String>>,
    /// LoD to use in output for city_furniture features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_city_furniture: Option<Vec<String>>,
    /// LoD to use in output for bridge features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_bridge: Option<Vec<String>>,
    /// LoD to use in output for bridge_part features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_bridge_part: Option<Vec<String>>,
    /// LoD to use in output for bridge_installation features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_bridge_installation: Option<Vec<String>>,
    /// LoD to use in output for bridge_construction_element features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_bridge_construction_element: Option<Vec<String>>,
    /// LoD to use in output for tunnel features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_tunnel: Option<Vec<String>>,
    /// LoD to use in output for tunnel_part features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_tunnel_part: Option<Vec<String>>,
    /// LoD to use in output for tunnel_installation features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_tunnel_installation: Option<Vec<String>>,
    /// LoD to use in output for lod_generic_city_object features. Repeat this flag to select multiple LoDs.
    #[arg(long)]
    pub lod_generic_city_object: Option<Vec<String>>,
    /// Color for Building features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_building: Option<String>,
    /// Color for BuildingPart features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_building_part: Option<String>,
    /// Color for BuildingInstallation features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_building_installation: Option<String>,
    /// Color for TINRelief features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_tin_relief: Option<String>,
    /// Color for Road features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_road: Option<String>,
    /// Color for Railway features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_railway: Option<String>,
    /// Color for TransportSquare features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_transport_square: Option<String>,
    /// Color for WaterBody features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_water_body: Option<String>,
    /// Color for PlantCover features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_plant_cover: Option<String>,
    /// Color for SolitaryVegetationObject features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_solitary_vegetation_object: Option<String>,
    /// Color for LandUse features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_land_use: Option<String>,
    /// Color for CityFurniture features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_city_furniture: Option<String>,
    /// Color for Bridge features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_bridge: Option<String>,
    /// Color for BridgePart features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_bridge_part: Option<String>,
    /// Color for BridgeInstallation features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_bridge_installation: Option<String>,
    /// Color for BridgeConstructionElement features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_bridge_construction_element: Option<String>,
    /// Color for Tunnel features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_tunnel: Option<String>,
    /// Color for TunnelPart features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_tunnel_part: Option<String>,
    /// Color for TunnelInstallation features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_tunnel_installation: Option<String>,
    /// Color for GenericCityObject features specified as a hex rgb-color value, eg. #FF0000 is red.
    #[arg(long, value_parser = hex_color)]
    pub color_generic_city_object: Option<String>,
    // The number of levels to export as content from the quadtree.
    // Counted from the leaves.
    // #[arg(long, default_value = "0")]
    // pub qtree_export_levels: Option<u16>,
    // /// The criteria to check for the quadtree leaf capacity.
    // #[arg(long, value_enum, default_value = "vertices")]
    // pub qtree_criteria: Option<crate::spatial_structs::QuadTreeCriteria>,
    // /// Path to the python interpreter (>=3.8) to use for generating CityJSON tiles.
    // /// The interpreter must have a recent cjio (https://github.com/cityjson/cjio)
    // /// installed.
    // #[arg(long, value_parser = existing_path)]
    // pub exe_python: Option<PathBuf>,
}

#[derive(Clone, Copy)]
struct NoEffectInfoRule {
    flag: &'static str,
    n_a_formats: &'static [crate::OutputFormatKind],
    is_present: fn(&Cli) -> bool,
}

const NO_EFFECT_INFO_RULES: &[NoEffectInfoRule] = &[
    NoEffectInfoRule {
        flag: "--grid-minz",
        n_a_formats: &[
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
            crate::OutputFormatKind::Tsv,
            crate::OutputFormatKind::Gpkg,
        ],
        is_present: cli_has_grid_minz,
    },
    NoEffectInfoRule {
        flag: "--grid-maxz",
        n_a_formats: &[
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
            crate::OutputFormatKind::Tsv,
            crate::OutputFormatKind::Gpkg,
        ],
        is_present: cli_has_grid_maxz,
    },
    NoEffectInfoRule {
        flag: "--3dtiles-implicit",
        n_a_formats: &[
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
            crate::OutputFormatKind::Tsv,
            crate::OutputFormatKind::Gpkg,
        ],
        is_present: cli_has_3dtiles_implicit,
    },
    NoEffectInfoRule {
        flag: "--3dtiles-content-clip-to-tile-bounds",
        n_a_formats: &[
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
            crate::OutputFormatKind::Tsv,
            crate::OutputFormatKind::Gpkg,
        ],
        is_present: cli_has_3dtiles_content_clip_to_tile_bounds,
    },
    NoEffectInfoRule {
        flag: "--tsv-include-null-rows",
        n_a_formats: &[
            crate::OutputFormatKind::Cesium3dTiles,
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
        ],
        is_present: cli_has_tsv_include_null_rows,
    },
    NoEffectInfoRule {
        flag: "--tsv-include-hierarchy",
        n_a_formats: &[
            crate::OutputFormatKind::Cesium3dTiles,
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
        ],
        is_present: cli_has_tsv_include_hierarchy,
    },
    NoEffectInfoRule {
        flag: "--tsv-include-cityjson-ordinal",
        n_a_formats: &[
            crate::OutputFormatKind::Cesium3dTiles,
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
        ],
        is_present: cli_has_tsv_include_cityjson_ordinal,
    },
    NoEffectInfoRule {
        flag: "--tsv-include-semantics",
        n_a_formats: &[
            crate::OutputFormatKind::Cesium3dTiles,
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
        ],
        is_present: cli_has_tsv_include_semantics,
    },
    NoEffectInfoRule {
        flag: "--tsv-include-address",
        n_a_formats: &[
            crate::OutputFormatKind::Cesium3dTiles,
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
        ],
        is_present: cli_has_tsv_include_address,
    },
    NoEffectInfoRule {
        flag: "--gpkg-split-lod",
        n_a_formats: &[
            crate::OutputFormatKind::Cesium3dTiles,
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
            crate::OutputFormatKind::Tsv,
        ],
        is_present: cli_has_gpkg_split_lod,
    },
    NoEffectInfoRule {
        flag: "--gpkg-include-semantics",
        n_a_formats: &[
            crate::OutputFormatKind::Cesium3dTiles,
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
            crate::OutputFormatKind::Tsv,
        ],
        is_present: cli_has_gpkg_include_semantics,
    },
    NoEffectInfoRule {
        flag: "--gpkg-include-hierarchy",
        n_a_formats: &[
            crate::OutputFormatKind::Cesium3dTiles,
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
            crate::OutputFormatKind::Tsv,
        ],
        is_present: cli_has_gpkg_include_hierarchy,
    },
    NoEffectInfoRule {
        flag: "--gpkg-include-address",
        n_a_formats: &[
            crate::OutputFormatKind::Cesium3dTiles,
            crate::OutputFormatKind::Obj,
            crate::OutputFormatKind::Cityjson,
            crate::OutputFormatKind::Cityjsonseq,
            crate::OutputFormatKind::Tsv,
        ],
        is_present: cli_has_gpkg_include_address,
    },
];

impl Cli {
    pub fn output_paths(&self) -> crate::output::OutputPaths<'_> {
        crate::output::OutputPaths {
            tiles_dir: &self.tiles_dir,
            suffix: self.output_suffix.as_deref(),
        }
    }

    /// Central gate for rejecting CLI option combinations that are incompatible
    /// with one or more selected output formats.
    ///
    /// This validation must run after clap parsing but before output directory
    /// creation, input inspection, indexing, grid construction, or tile
    /// processing. It intentionally accepts a format slice so future
    /// multi-format CLI support can validate every selected format with the
    /// same mechanism.
    ///
    /// The gate may start as a no-op until format-specific rules are added.
    #[allow(clippy::unused_self)]
    pub fn validate_parameter_combinations(
        &self,
        formats: &[crate::OutputFormatKind],
    ) -> Result<(), String> {
        for message in self.no_effect_info_messages(formats) {
            info!("{message}");
        }
        Ok(())
    }

    fn no_effect_info_messages(&self, formats: &[crate::OutputFormatKind]) -> Vec<String> {
        let selected_formats = unique_output_formats(formats);
        let selected_format_names = selected_formats
            .iter()
            .map(|format| output_format_name(*format))
            .collect::<Vec<_>>()
            .join(", ");

        NO_EFFECT_INFO_RULES
            .iter()
            .filter(|rule| {
                (rule.is_present)(self)
                    && selected_formats
                        .iter()
                        .all(|format| rule.n_a_formats.contains(format))
            })
            .map(|rule| {
                format!(
                    "{} has no effect for selected output formats: {}",
                    rule.flag, selected_format_names
                )
            })
            .collect()
    }
}

fn cli_has_grid_minz(cli: &Cli) -> bool {
    cli.grid_minz.is_some()
}

fn cli_has_grid_maxz(cli: &Cli) -> bool {
    cli.grid_maxz.is_some()
}

fn cli_has_3dtiles_implicit(cli: &Cli) -> bool {
    cli.cesium3dtiles_implicit
}

fn cli_has_3dtiles_content_clip_to_tile_bounds(cli: &Cli) -> bool {
    cli.cesium3dtiles_content_clip_to_tile_bounds
}

fn cli_has_tsv_include_null_rows(cli: &Cli) -> bool {
    cli.tsv_include_null_rows
}

fn cli_has_tsv_include_hierarchy(cli: &Cli) -> bool {
    cli.tsv_include_hierarchy
}

fn cli_has_tsv_include_cityjson_ordinal(cli: &Cli) -> bool {
    cli.tsv_include_cityjson_ordinal
}

fn cli_has_tsv_include_semantics(cli: &Cli) -> bool {
    cli.tsv_include_semantics
}

fn cli_has_tsv_include_address(cli: &Cli) -> bool {
    cli.tsv_include_address
}

fn cli_has_gpkg_split_lod(cli: &Cli) -> bool {
    cli.gpkg_split_lod
}

fn cli_has_gpkg_include_semantics(cli: &Cli) -> bool {
    cli.gpkg_include_semantics
}

fn cli_has_gpkg_include_hierarchy(cli: &Cli) -> bool {
    cli.gpkg_include_hierarchy
}

fn cli_has_gpkg_include_address(cli: &Cli) -> bool {
    cli.gpkg_include_address
}

fn unique_output_formats(formats: &[crate::OutputFormatKind]) -> Vec<crate::OutputFormatKind> {
    let mut unique_formats = Vec::new();
    for &format in formats {
        if !unique_formats.contains(&format) {
            unique_formats.push(format);
        }
    }
    unique_formats.sort_unstable_by_key(|format| output_format_name(*format));
    unique_formats
}

fn output_format_name(format: crate::OutputFormatKind) -> &'static str {
    match format {
        crate::OutputFormatKind::Cesium3dTiles => "3dtiles",
        crate::OutputFormatKind::Obj => "obj",
        crate::OutputFormatKind::Cityjson => "cityjson",
        crate::OutputFormatKind::Cityjsonseq => "cityjsonseq",
        crate::OutputFormatKind::Tsv => "tsv",
        crate::OutputFormatKind::Gpkg => "gpkg",
    }
}

fn existing_canonical_path(s: &str) -> Result<PathBuf, String> {
    if let Ok(c) = Path::new(s).canonicalize() {
        if c.exists() {
            Ok(c)
        } else {
            Err(format!("path {:?} does not exist", c))
        }
    } else {
        Err(format!("could not resolve the path {:?}", s))
    }
}

fn output_suffix(s: &str) -> Result<String, String> {
    if s.is_empty()
        || !s
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'.' | b'_' | b'-'))
    {
        return Err("output suffix must be nonempty and contain only ASCII letters, digits, '.', '_', or '-'".to_string());
    }
    Ok(s.to_string())
}

fn directory_name(s: &str) -> Result<String, String> {
    if !s
        .bytes()
        .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'-' | b'_' | b'.' | b'~'))
    {
        return Err(
            "must contain only ASCII letters, digits, hyphens, underscores, periods, or tildes"
                .to_owned(),
        );
    }
    let mut components = Path::new(s).components();
    match (components.next(), components.next()) {
        (Some(std::path::Component::Normal(_)), None) => Ok(s.to_owned()),
        _ => Err("must be a single directory name".to_owned()),
    }
}

/// Checks is `s` constains a 6 digit hexadecimal value preceded by a '#', eg. #FF0000
fn hex_color(s: &str) -> Result<String, String> {
    if s.len() != 7 || !s.starts_with('#') {
        return Err(String::from(
            "Input must be a 6-digit hexadecimal value preceded by a '#'",
        ));
    }
    let hex_digits = &s[1..];
    if !hex_digits.chars().all(|c| c.is_ascii_hexdigit()) {
        return Err(String::from(
            "Input must be a 6-digit hexadecimal value preceded by a '#'",
        ));
    }
    Ok(String::from(s))
}

fn geometric_error_factor(value: &str) -> Result<f64, String> {
    let requirement = "--3dtiles-geometric-error-factor must be a finite, non-negative number";
    let factor = value.parse::<f64>().map_err(|_| requirement.to_owned())?;
    if !factor.is_finite() || factor < 0.0 {
        return Err(requirement.to_owned());
    }
    Ok(factor)
}

#[cfg(test)]
mod tests {
    use super::Cli;
    use crate::OutputFormatKind;
    use clap::{CommandFactory, Parser};
    use std::fs;
    use std::path::{Path, PathBuf};
    use std::time::{SystemTime, UNIX_EPOCH};

    fn resource_path(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("resources")
            .join("data")
            .join(name)
    }

    fn unique_test_dir(prefix: &str) -> PathBuf {
        let unique = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("system time")
            .as_nanos();
        let path = std::env::temp_dir().join(format!("tyler-{prefix}-{unique}"));
        fs::create_dir_all(&path).expect("create test dir");
        path
    }

    fn legacy_dataset_dir() -> PathBuf {
        let dataset_dir = unique_test_dir("cli-legacy");
        let features_dir = dataset_dir.join("features");
        fs::create_dir_all(&features_dir).expect("create features dir");
        fs::copy(
            resource_path("3dbag_x00.city.json"),
            dataset_dir.join("metadata.city.json"),
        )
        .expect("copy metadata");
        fs::copy(
            resource_path("3dbag_feature_x71.city.jsonl"),
            features_dir.join("sample.city.jsonl"),
        )
        .expect("copy feature");
        dataset_dir
    }

    fn required_args(input_dir: &Path) -> Vec<String> {
        vec![
            "tyler".to_string(),
            input_dir.display().to_string(),
            "-o".to_string(),
            env!("CARGO_MANIFEST_DIR").to_string(),
        ]
    }

    fn dataset_args() -> Vec<String> {
        vec![
            "tyler".to_string(),
            concat!(env!("CARGO_MANIFEST_DIR"), "/resources/data").to_string(),
            "-o".to_string(),
            env!("CARGO_MANIFEST_DIR").to_string(),
        ]
    }

    #[test]
    fn verify_cli() {
        Cli::command().debug_assert()
    }

    /// CLI arguments review item 7: the CityJSON v2.0 `--object-type` parser
    /// still accepts repeated occurrences and stores all requested types.
    #[test]
    fn verify_object_types() {
        let dataset_dir = legacy_dataset_dir();
        let types: Vec<String> = vec![
            "--object-type".to_string(),
            "Building".to_string(),
            "--object-type".to_string(),
            "PlantCover".to_string(),
        ];
        let mut args = required_args(&dataset_dir);
        args.extend(types);
        let cli = Cli::try_parse_from(args).unwrap();
        let otypes = &cli.object_type.unwrap();
        assert!(otypes.contains(&crate::parser::CityObjectType::Building));
        assert!(otypes.contains(&crate::parser::CityObjectType::PlantCover));
    }

    /// CLI arguments review item 10: `--include-parent-attributes` remains the
    /// supported flag after removing `--bag3d-attributes-per-part`.
    #[test]
    fn verify_include_parent_attributes_flag() {
        let dataset_dir = legacy_dataset_dir();
        let mut args = required_args(&dataset_dir);
        args.push("--include-parent-attributes".to_string());
        let cli = Cli::try_parse_from(args).unwrap();
        assert!(cli.include_parent_attributes);
    }

    /// CLI argument parsing exposes the content width and maximum
    /// simplification error in metres.
    #[test]
    fn verify_3dtiles_content_settings() {
        let dataset_dir = legacy_dataset_dir();
        let defaults = Cli::try_parse_from(required_args(&dataset_dir)).unwrap();
        assert!((defaults.cesium3dtiles_max_content_width - 4_000.0).abs() < f64::EPSILON);
        assert!((defaults.cesium3dtiles_max_geometric_error - 5.0).abs() < f64::EPSILON);
        assert!((defaults.cesium3dtiles_geometric_error_factor - 0.024).abs() < f64::EPSILON);
        for value in ["0", "0.012", "0.048"] {
            let mut factor_args = required_args(&dataset_dir);
            factor_args.push(format!("--3dtiles-geometric-error-factor={value}"));
            let cli = Cli::try_parse_from(factor_args).unwrap();
            assert!(
                (cli.cesium3dtiles_geometric_error_factor - value.parse::<f64>().unwrap()).abs()
                    < f64::EPSILON
            );
        }
        for value in ["-0.1", "NaN", "inf", "-inf", "1e309"] {
            let mut factor_args = required_args(&dataset_dir);
            factor_args.push(format!("--3dtiles-geometric-error-factor={value}"));
            let error = Cli::try_parse_from(factor_args).unwrap_err().to_string();
            assert!(error.contains("--3dtiles-geometric-error-factor"));
            assert!(error.contains("finite, non-negative number"));
        }

        let mut args = required_args(&dataset_dir);
        args.extend([
            "--3dtiles-max-content-width".to_string(),
            "1200".to_string(),
            "--3dtiles-max-geometric-error".to_string(),
            "2.5".to_string(),
        ]);
        let cli = Cli::try_parse_from(args).unwrap();
        assert!((cli.cesium3dtiles_max_content_width - 1200.0).abs() < f64::EPSILON);
        assert!((cli.cesium3dtiles_max_geometric_error - 2.5).abs() < f64::EPSILON);
    }

    /// CLI arguments review item 8: `--object-attributes` now accepts a
    /// comma-separated `name:type` mapping list and splits it into entries.
    #[test]
    fn verify_object_attributes_csv_mapping() {
        let dataset_dir = legacy_dataset_dir();
        let mut args = required_args(&dataset_dir);
        args.extend([
            "--object-attributes".to_string(),
            "name:string,levels:int,occupied:bool".to_string(),
        ]);
        let cli = Cli::try_parse_from(args).unwrap();
        assert_eq!(
            cli.object_attributes,
            Some(vec![
                "name:string".to_string(),
                "levels:int".to_string(),
                "occupied:bool".to_string()
            ])
        );
    }

    #[test]
    fn verify_single_input_arg_for_dataset_root() {
        let cli = Cli::try_parse_from(dataset_args()).unwrap();
        assert_eq!(
            cli.input,
            PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                .join("resources")
                .join("data")
                .canonicalize()
                .unwrap()
        );
    }

    #[test]
    fn validation_accepts_default_format() {
        let cli = Cli::try_parse_from(dataset_args()).unwrap();

        assert_eq!(cli.tiles_dir, "t");
        assert!(cli.output_suffix.is_none());
        assert!(cli.validate_parameter_combinations(&[cli.format]).is_ok());
    }

    #[test]
    fn validation_accepts_explicit_non_default_format() {
        let mut args = dataset_args();
        args.extend([
            "--format".to_string(),
            "cityjson".to_string(),
            "--tiles-dir".to_string(),
            "tiles".to_string(),
        ]);
        let cli = Cli::try_parse_from(args).unwrap();

        assert_eq!(cli.tiles_dir, "tiles");
        assert!(cli.validate_parameter_combinations(&[cli.format]).is_ok());

        for suffix in ["lod2.2", "LoD_3-v1", ".", "..", "-label"] {
            let mut args = dataset_args();
            args.push(format!("--output-suffix={suffix}"));
            assert_eq!(
                Cli::try_parse_from(args).unwrap().output_suffix.as_deref(),
                Some(suffix)
            );
        }
        for suffix in [
            "", "a/b", "a\\b", "a b", "a~b", "a%b", "a?b", "a#b", "{level}", "lód2",
        ] {
            let mut args = dataset_args();
            args.push(format!("--output-suffix={suffix}"));
            assert!(
                Cli::try_parse_from(args).is_err(),
                "accepted suffix {suffix:?}"
            );
        }

        for name in ["tiles", "Tiles-1_2.3~"] {
            let mut args = dataset_args();
            args.extend(["--tiles-dir".to_string(), name.to_string()]);
            assert_eq!(Cli::try_parse_from(args).unwrap().tiles_dir, name);
        }
        for name in [
            "",
            ".",
            "..",
            "../tiles",
            "tiles/",
            "tiles#1",
            "tiles?1",
            "tiles%20",
            "tiles 1",
            "tiles\\1",
            "tiles{level}",
            "tílés",
        ] {
            let mut args = dataset_args();
            args.extend(["--tiles-dir".to_string(), name.to_string()]);
            assert!(Cli::try_parse_from(args).is_err(), "accepted {name:?}");
        }
    }

    #[test]
    fn validation_accepts_cityjsonseq_format() {
        let mut args = dataset_args();
        args.extend(["--format".to_string(), "cityjsonseq".to_string()]);
        let cli = Cli::try_parse_from(args).unwrap();

        assert_eq!(cli.format, OutputFormatKind::Cityjsonseq);
        assert!(cli.validate_parameter_combinations(&[cli.format]).is_ok());
    }

    #[test]
    fn validation_accepts_obj_format() {
        let mut args = dataset_args();
        args.extend(["--format".to_string(), "obj".to_string()]);
        let cli = Cli::try_parse_from(args).unwrap();

        assert_eq!(cli.format, OutputFormatKind::Obj);
        assert!(cli.validate_parameter_combinations(&[cli.format]).is_ok());
    }

    #[test]
    fn validation_accepts_tsv_format_and_flags() {
        let mut args = dataset_args();
        args.extend([
            "--format".to_string(),
            "tsv".to_string(),
            "--tsv-include-null-rows".to_string(),
            "--tsv-include-hierarchy".to_string(),
            "--tsv-include-cityjson-ordinal".to_string(),
            "--tsv-include-semantics".to_string(),
            "--tsv-include-address".to_string(),
        ]);
        let cli = Cli::try_parse_from(args).unwrap();

        assert_eq!(cli.format, OutputFormatKind::Tsv);
        assert!(cli.tsv_include_null_rows);
        assert!(cli.tsv_include_hierarchy);
        assert!(cli.tsv_include_cityjson_ordinal);
        assert!(cli.tsv_include_semantics);
        assert!(cli.tsv_include_address);
        assert!(cli.validate_parameter_combinations(&[cli.format]).is_ok());
    }

    #[test]
    fn validation_rejects_tsv_include_metadata_flag() {
        let mut args = dataset_args();
        args.extend([
            "--format".to_string(),
            "tsv".to_string(),
            "--tsv-include-metadata".to_string(),
        ]);

        assert!(Cli::try_parse_from(args).is_err());
    }

    #[test]
    fn validation_accepts_multiple_formats_directly() {
        let cli = Cli::try_parse_from(dataset_args()).unwrap();

        assert!(cli
            .validate_parameter_combinations(&[
                OutputFormatKind::Cesium3dTiles,
                OutputFormatKind::Cityjson,
                OutputFormatKind::Cityjsonseq,
                OutputFormatKind::Tsv,
            ])
            .is_ok());
    }

    #[test]
    fn n_a_flag_emits_one_info_message_for_selected_formats() {
        let mut cli = Cli::try_parse_from(dataset_args()).unwrap();
        cli.grid_minz = Some(-10);

        assert_eq!(
            cli.no_effect_info_messages(&[
                OutputFormatKind::Cityjson,
                OutputFormatKind::Cityjsonseq,
                OutputFormatKind::Tsv,
            ]),
            vec![
                "--grid-minz has no effect for selected output formats: cityjson, cityjsonseq, tsv"
                    .to_string(),
            ]
        );
    }

    #[test]
    fn supported_format_suppresses_no_op_info_message() {
        let mut cli = Cli::try_parse_from(dataset_args()).unwrap();
        cli.grid_minz = Some(-10);

        assert!(cli
            .no_effect_info_messages(
                &[OutputFormatKind::Cesium3dTiles, OutputFormatKind::Cityjson,]
            )
            .is_empty());
    }

    #[test]
    fn default_single_format_path_still_behaves_correctly() {
        let mut cli = Cli::try_parse_from(dataset_args()).unwrap();
        cli.grid_minz = Some(-10);

        assert!(cli
            .no_effect_info_messages(&[OutputFormatKind::Cesium3dTiles])
            .is_empty());
        assert!(cli.validate_parameter_combinations(&[cli.format]).is_ok());
    }

    #[test]
    fn obj_reports_3dtiles_only_flags_as_no_effect() {
        let mut cli = Cli::try_parse_from(dataset_args()).unwrap();
        cli.cesium3dtiles_implicit = true;
        cli.cesium3dtiles_content_clip_to_tile_bounds = true;

        assert_eq!(
            cli.no_effect_info_messages(&[OutputFormatKind::Obj]),
            vec![
                "--3dtiles-implicit has no effect for selected output formats: obj".to_string(),
                "--3dtiles-content-clip-to-tile-bounds has no effect for selected output formats: obj"
                    .to_string(),
            ]
        );
    }

    #[test]
    fn tsv_reports_3dtiles_only_flags_as_no_effect() {
        let mut cli = Cli::try_parse_from(dataset_args()).unwrap();
        cli.cesium3dtiles_implicit = true;
        cli.cesium3dtiles_content_clip_to_tile_bounds = true;

        assert_eq!(
            cli.no_effect_info_messages(&[OutputFormatKind::Tsv]),
            vec![
                "--3dtiles-implicit has no effect for selected output formats: tsv".to_string(),
                "--3dtiles-content-clip-to-tile-bounds has no effect for selected output formats: tsv"
                    .to_string(),
            ]
        );
    }

    #[test]
    fn non_tsv_reports_tsv_flags_as_no_effect() {
        let mut cli = Cli::try_parse_from(dataset_args()).unwrap();
        cli.tsv_include_null_rows = true;
        cli.tsv_include_hierarchy = true;
        cli.tsv_include_cityjson_ordinal = true;
        cli.tsv_include_semantics = true;
        cli.tsv_include_address = true;

        assert_eq!(
            cli.no_effect_info_messages(&[OutputFormatKind::Cityjson]),
            vec![
                "--tsv-include-null-rows has no effect for selected output formats: cityjson"
                    .to_string(),
                "--tsv-include-hierarchy has no effect for selected output formats: cityjson"
                    .to_string(),
                "--tsv-include-cityjson-ordinal has no effect for selected output formats: cityjson"
                    .to_string(),
                "--tsv-include-semantics has no effect for selected output formats: cityjson"
                    .to_string(),
                "--tsv-include-address has no effect for selected output formats: cityjson"
                    .to_string(),
            ]
        );
    }

    #[test]
    fn reject_legacy_input_flags() {
        let dataset_dir = legacy_dataset_dir();
        let args = vec![
            "tyler".to_string(),
            "--metadata".to_string(),
            dataset_dir.join("metadata.city.json").display().to_string(),
            "--features".to_string(),
            dataset_dir.join("features").display().to_string(),
            "-o".to_string(),
            env!("CARGO_MANIFEST_DIR").to_string(),
        ];
        assert!(Cli::try_parse_from(args).is_err());
    }
    #[test]
    fn validation_accepts_gpkg_format_and_flags() {
        let mut args = dataset_args();
        args.extend([
            "--format".to_string(),
            "gpkg".to_string(),
            "--gpkg-split-lod".to_string(),
            "--gpkg-include-semantics".to_string(),
            "--gpkg-include-hierarchy".to_string(),
            "--gpkg-include-address".to_string(),
        ]);
        let cli = Cli::try_parse_from(args).unwrap();

        assert_eq!(cli.format, OutputFormatKind::Gpkg);
        assert!(cli.gpkg_split_lod);
        assert!(cli.gpkg_include_semantics);
        assert!(cli.gpkg_include_hierarchy);
        assert!(cli.gpkg_include_address);
        assert!(cli.validate_parameter_combinations(&[cli.format]).is_ok());
    }

    #[test]
    fn validation_rejects_gpkg_include_metadata_flag() {
        let mut args = dataset_args();
        args.extend([
            "--format".to_string(),
            "gpkg".to_string(),
            "--gpkg-include-metadata".to_string(),
        ]);

        assert!(Cli::try_parse_from(args).is_err());
    }

    #[test]
    fn non_gpkg_reports_gpkg_flags_as_no_effect() {
        let mut cli = Cli::try_parse_from(dataset_args()).unwrap();
        cli.gpkg_split_lod = true;
        cli.gpkg_include_semantics = true;
        cli.gpkg_include_hierarchy = true;
        cli.gpkg_include_address = true;

        assert_eq!(
            cli.no_effect_info_messages(&[OutputFormatKind::Cityjson]),
            vec![
                "--gpkg-split-lod has no effect for selected output formats: cityjson".to_string(),
                "--gpkg-include-semantics has no effect for selected output formats: cityjson"
                    .to_string(),
                "--gpkg-include-hierarchy has no effect for selected output formats: cityjson"
                    .to_string(),
                "--gpkg-include-address has no effect for selected output formats: cityjson"
                    .to_string(),
            ]
        );
    }
}
