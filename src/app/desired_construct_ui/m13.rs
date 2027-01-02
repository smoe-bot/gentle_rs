//! Offline M13 reference view. Only embedded inputs; no draft mutations.
use super::*;
use gentle_render::desired_construct_cartoon::{
    DESIRED_CONSTRUCT_CARTOON_FEATURE_TRACK_SCHEMA, DesiredConstructCartoonFeatureTrack,
    DesiredConstructCartoonOrientation, DesiredConstructCartoonTrackFeature,
    render_desired_construct_cartoon_svg_with_feature_track,
};
use serde::Deserialize;

#[derive(Deserialize)]
struct M13ModuleFixture {
    schema: String,
    reference_accession: String,
    reference_path: String,
    genbank_sha256: String,
    sequence_sha256: String,
    normalized_sequence_sha256: String,
    topology: String,
    sequence_length_bp: usize,
    rotation_start_1based: usize,
    modules: Vec<M13Module>,
    features: Vec<M13Feature>,
    nonclaims: Vec<String>,
}

#[derive(Deserialize)]
struct M13Module {
    id: String,
    label: String,
    feature_kind: String,
    ranges_1based_inclusive: Vec<[usize; 2]>,
    summary: String,
}

#[derive(Deserialize)]
struct M13Feature {
    id: String,
    label: String,
    feature_kind: String,
    parent_module_id: String,
    start_offset_bp: usize,
    length_bp: usize,
    orientation: String,
    ranges_1based_inclusive: Vec<[usize; 2]>,
}

fn m13_fixture() -> Result<M13ModuleFixture, String> {
    serde_json::from_str(include_str!(
        "../../../test_files/fixtures/m13/NC_003287.2.module_model.json"
    ))
    .map_err(|e| e.to_string())
}

pub(super) fn projection()
-> Result<(DesiredConstructTarget, DesiredConstructCartoonFeatureTrack), String> {
    let fixture = m13_fixture()?;
    let bytes = include_bytes!("../../../test_files/fixtures/m13/NC_003287.2.gb");
    if fixture.schema != "gentle.desired_construct_reference_module_fixture.v1"
        || fixture.reference_accession != "NC_003287.2"
        || fixture.reference_path != "test_files/fixtures/m13/NC_003287.2.gb"
        || fixture.topology != "circular"
        || fixture.rotation_start_1based != 5501
        || crate::digest_utils::sha256_hex_bytes(bytes) != fixture.genbank_sha256
    {
        return Err("M13 reference identity mismatch".into());
    }
    let record = gb_io::reader::SeqReader::new(&bytes[..])
        .next()
        .ok_or("Missing M13 record")?
        .map_err(|e| e.to_string())?;
    let reference = crate::dna_sequence::DNAsequence::from_genbank_seq(record);
    let sequence = reference.get_forward_string();
    if reference.accession() != Some("NC_003287")
        || reference.version() != Some("NC_003287.2")
        || !reference.is_circular()
        || reference.len() != fixture.sequence_length_bp
        || crate::digest_utils::sha256_hex_str(&sequence) != fixture.sequence_sha256
        || crate::digest_utils::sha256_hex_str(&sequence.to_ascii_uppercase())
            != fixture.normalized_sequence_sha256
    {
        return Err("M13 reference sequence mismatch".into());
    }
    if fixture.modules.is_empty()
        || fixture
            .modules
            .iter()
            .flat_map(|m| &m.ranges_1based_inclusive)
            .chain(
                fixture
                    .features
                    .iter()
                    .flat_map(|f| &f.ranges_1based_inclusive),
            )
            .any(|&[start, end]| start == 0 || end < start || end > sequence.len())
    {
        return Err("Invalid M13 reference interval".into());
    }
    let components = fixture
        .modules
        .into_iter()
        .map(|module| {
            let mut exact = String::new();
            for [start, end] in &module.ranges_1based_inclusive {
                exact.push_str(&sequence[start - 1..*end]);
            }
            DesiredComponent {
                id: module.id,
                label: module.label,
                feature_kind: module.feature_kind,
                orientation: ComponentOrientation::Forward,
                knowledge: ComponentKnowledge::ExactSequence { sequence: exact },
                authority: ChoiceAuthority::ExactUserChoice,
                provenance: vec![
                    format!("GenBank:{}", fixture.reference_accession),
                    module.summary,
                ],
                nonclaims: vec![
                    "Module boundaries summarize overlapping reference annotations.".into(),
                ],
            }
        })
        .collect::<Vec<_>>();
    let junctions = components
        .iter()
        .enumerate()
        .map(|(index, component)| {
            let right = &components[(index + 1) % components.len()];
            JunctionConstraint {
                id: format!("junction:{}:{}", component.id, right.id),
                left_component_id: component.id.clone(),
                right_component_id: right.id.clone(),
                authority: ChoiceAuthority::ExactUserChoice,
                ..Default::default()
            }
        })
        .collect();
    let target = DesiredConstructTarget {
        id: "reference.m13.nc_003287_2.modules".into(),
        title: "M13 reference module and gene projection".into(),
        components,
        junctions,
        provenance: vec![
            format!("GenBank:{}", fixture.reference_accession),
            format!("sequence_sha256:{}", fixture.sequence_sha256),
        ],
        nonclaims: fixture.nonclaims,
        ..Default::default()
    };
    let annotated_genes = reference
        .features()
        .iter()
        .filter(|feature| feature.kind == "gene")
        .map(|feature| {
            (
                feature
                    .qualifier_values("gene")
                    .next()
                    .unwrap_or_default()
                    .to_string(),
                feature.location.to_gb_format(),
            )
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    let features = fixture
        .features
        .into_iter()
        .map(|feature| {
            let expected_location = if feature.ranges_1based_inclusive.len() == 1 {
                let [start, end] = feature.ranges_1based_inclusive[0];
                format!("{start}..{end}")
            } else {
                format!(
                    "join({})",
                    feature
                        .ranges_1based_inclusive
                        .iter()
                        .map(|[start, end]| format!("{start}..{end}"))
                        .collect::<Vec<_>>()
                        .join(",")
                )
            };
            if annotated_genes.get(&feature.label) != Some(&expected_location)
                || feature
                    .ranges_1based_inclusive
                    .iter()
                    .map(|[a, b]| b - a + 1)
                    .sum::<usize>()
                    != feature.length_bp
            {
                return Err(format!("M13 annotation mismatch: {}", feature.label));
            }
            Ok(DesiredConstructCartoonTrackFeature {
                id: feature.id,
                label: feature.label,
                feature_kind: feature.feature_kind,
                parent_segment_id: feature.parent_module_id,
                start_offset_bp: feature.start_offset_bp,
                length_bp: feature.length_bp,
                orientation: match feature.orientation.as_str() {
                    "forward" => DesiredConstructCartoonOrientation::Forward,
                    "reverse" => DesiredConstructCartoonOrientation::Reverse,
                    value => return Err(format!("unsupported M13 feature orientation {value}")),
                },
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    let track = DesiredConstructCartoonFeatureTrack {
        schema: DESIRED_CONSTRUCT_CARTOON_FEATURE_TRACK_SCHEMA.into(),
        id: "m13.annotated_genes".into(),
        label: "Annotated M13 genes".into(),
        features,
    };
    Ok((target, track))
}

pub(super) fn svg() -> Result<String, String> {
    let (target, track) = projection()?;
    let spec = crate::desired_construct_cartoon::desired_construct_cartoon_spec(&target);
    Ok(render_desired_construct_cartoon_svg_with_feature_track(
        &spec, &track,
    ))
}

fn export(path: &std::path::Path, svg: &str) -> std::io::Result<()> {
    use std::io::Write;
    let mut tmp =
        tempfile::NamedTempFile::new_in(path.parent().unwrap_or(std::path::Path::new(".")))?;
    writeln!(tmp, "{svg}")?;
    tmp.persist_noclobber(path)?;
    Ok(())
}

pub(super) fn panel(ui: &mut egui::Ui, status: &mut String) {
    ui.collapsing("M13 reference cartoon", |ui| {
        ui.label("NC_003287.2 · 6,407 bases · read-only example, independent of your draft");
        ui.label("Arrows: annotated genes. Outer bands: four curated groups. Overlapping genes share DNA, not extra length.");
        static IMAGE: std::sync::OnceLock<Result<String,String>> = std::sync::OnceLock::new();
        match IMAGE.get_or_init(svg) {
            Err(message) => { ui.label(message.as_str()); }
            Ok(image) => {
                super::super::molecular_navigation_ui::show_molecular_diagram(ui, "m13_reference_example", image, 520.0);
                if ui.button("Export M13 SVG…").clicked()
                    && let Some(path) = rfd::FileDialog::new().add_filter("SVG", &["svg"]).set_file_name("M13.svg").save_file() {
                    *status = match export(&path,image) {
                        Ok(()) => format!("Saved {}",path.display()),
                        Err(e) => format!("Cannot save M13 SVG: {e}"),
                    };
                }
                if !status.is_empty() { ui.label(status.as_str()); }
            }
        }
    });
}

#[test]
fn m13_export_matches_snapshot_without_overwriting_existing_files() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("M13.svg");
    export(&path, &svg().unwrap()).unwrap();
    assert!(export(&path, "replacement").is_err());
    assert_eq!(
        std::fs::read_to_string(path).unwrap(),
        include_str!(
            "../../../test_files/fixtures/m13/NC_003287.2.module_model.schematic_default_v1.svg"
        )
    );
}
