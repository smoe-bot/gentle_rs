//! Template-preserving metabion single-DNA-oligo order-form projection.
//!
//! The exporter fills a caller-supplied official workbook locally. It does not
//! download a template, contact metabion, submit an order, or persist commercial
//! account data. The input and output hashes keep the handoff auditable.

use crate::engine::OligoOrderForm;
use serde::Serialize;
use std::{
    collections::BTreeMap,
    fs,
    io::{Read, Write},
    path::{Path, PathBuf},
};
use zip::{CompressionMethod, ZipArchive, ZipWriter, write::SimpleFileOptions};

const WORKSHEET_PATH: &str = "xl/worksheets/sheet1.xml";
const WORKBOOK_PATH: &str = "xl/workbook.xml";
const SHARED_STRINGS_PATH: &str = "xl/sharedStrings.xml";
const MAX_DATA_ROWS: usize = 126;
const EXPECTED_HEADERS: [&str; 16] = [
    "Type",
    "Sequence name",
    "Purification",
    "Synthesis scale",
    "Special Quantity Amount",
    "Special Quantity Unit",
    "Special Yield Type",
    "Shipping Condition",
    "5' Modification",
    "Sequence",
    "3' Modification",
    "internal modification",
    "Full PTO",
    "Cartridge Purification",
    "Quality check Maldi",
    "Comment",
];

#[derive(Clone, Debug, Serialize)]
pub struct MetabionOrderWorkbookManifest {
    pub schema: String,
    pub provider: String,
    pub service_kind: String,
    pub template_path: String,
    pub template_sha256: String,
    pub output_path: String,
    pub output_sha256: String,
    pub line_count: usize,
    pub worksheet: String,
    pub populated_range: String,
    pub shipping_condition: String,
    pub submitted: bool,
}

fn xml_escape(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&apos;")
}

fn xml_unescape(value: &str) -> String {
    value
        .replace("&apos;", "'")
        .replace("&quot;", "\"")
        .replace("&gt;", ">")
        .replace("&lt;", "<")
        .replace("&amp;", "&")
}

fn canonical_scale(value: &str) -> Result<&'static str, String> {
    match value.trim().to_ascii_lowercase().as_str() {
        "smallest scale" | "smallest standard scale" => Ok("smallest scale"),
        other => Err(format!(
            "Unsupported metabion synthesis scale '{other}'; use an exact option from the supplied template"
        )),
    }
}

fn canonical_purification(value: &str) -> Result<&'static str, String> {
    match value.trim().to_ascii_lowercase().as_str() {
        "desalted" => Ok("Desalted"),
        "hplc" => Ok("HPLC"),
        other => Err(format!(
            "Unsupported metabion purification '{other}'; use an exact option from the supplied template"
        )),
    }
}

fn canonical_shipping(value: &str) -> Result<&'static str, String> {
    match value.trim().to_ascii_lowercase().as_str() {
        "diss. 100 µm" | "dissolved 100 µm" | "diss. 100 um" | "dissolved 100 um" => {
            Ok("diss. 100 µM")
        }
        "dry" => Ok("dry"),
        other => Err(format!(
            "Unsupported metabion shipping condition '{other}'; use an exact option from the supplied template"
        )),
    }
}

fn cell_column(cell_ref: &str) -> Option<char> {
    let column = cell_ref.chars().next()?;
    column.is_ascii_uppercase().then_some(column)
}

fn attribute_value<'a>(tag: &'a str, attribute: &str) -> Option<&'a str> {
    let needle = format!(" {attribute}=\"");
    let start = tag.find(&needle)? + needle.len();
    let end = tag[start..].find('"')? + start;
    Some(&tag[start..end])
}

fn cell_fragments(row_inner: &str) -> Result<BTreeMap<char, String>, String> {
    let mut cells = BTreeMap::new();
    let mut offset = 0usize;
    while let Some(relative_start) = row_inner[offset..].find("<c ") {
        let start = offset + relative_start;
        let tag_end = row_inner[start..]
            .find('>')
            .map(|value| start + value)
            .ok_or_else(|| "Malformed XLSX worksheet cell start tag".to_string())?;
        let start_tag = &row_inner[start..=tag_end];
        let end = if start_tag.ends_with("/>") {
            tag_end + 1
        } else {
            row_inner[tag_end + 1..]
                .find("</c>")
                .map(|value| tag_end + 1 + value + 4)
                .ok_or_else(|| "Malformed XLSX worksheet cell body".to_string())?
        };
        let cell_ref = attribute_value(start_tag, "r")
            .ok_or_else(|| "XLSX worksheet cell is missing its reference".to_string())?;
        let column = cell_column(cell_ref)
            .ok_or_else(|| format!("Unsupported XLSX cell reference '{cell_ref}'"))?;
        cells.insert(column, row_inner[start..end].to_string());
        offset = end;
    }
    Ok(cells)
}

fn inline_cell(column: char, row: usize, value: &str, previous: Option<&str>) -> String {
    let style = previous
        .and_then(|cell| cell.find('>').map(|end| &cell[..=end]))
        .and_then(|tag| attribute_value(tag, "s"))
        .unwrap_or("12");
    format!(
        "<c r=\"{column}{row}\" s=\"{style}\" t=\"inlineStr\"><is><t>{}</t></is></c>",
        xml_escape(value)
    )
}

fn replace_row_values(
    worksheet: &mut String,
    row_number: usize,
    values: &BTreeMap<char, String>,
) -> Result<(), String> {
    let row_needle = format!("<row r=\"{row_number}\"");
    let row_start = worksheet
        .find(&row_needle)
        .ok_or_else(|| format!("metabion template is missing worksheet row {row_number}"))?;
    let row_tag_end = worksheet[row_start..]
        .find('>')
        .map(|value| row_start + value)
        .ok_or_else(|| format!("Malformed worksheet row {row_number}"))?;
    let row_end = worksheet[row_tag_end + 1..]
        .find("</row>")
        .map(|value| row_tag_end + 1 + value)
        .ok_or_else(|| format!("Malformed worksheet row {row_number}"))?;
    let mut cells = cell_fragments(&worksheet[row_tag_end + 1..row_end])?;
    for (column, value) in values {
        let previous = cells.get(column).map(String::as_str);
        cells.insert(*column, inline_cell(*column, row_number, value, previous));
    }
    let replacement = cells.into_values().collect::<String>();
    worksheet.replace_range(row_tag_end + 1..row_end, &replacement);
    Ok(())
}

fn shared_strings(xml: &str) -> Vec<String> {
    let mut values = Vec::new();
    let mut rest = xml;
    while let Some(si_start) = rest.find("<si>") {
        rest = &rest[si_start + 4..];
        let Some(si_end) = rest.find("</si>") else {
            break;
        };
        let item = &rest[..si_end];
        let mut value = String::new();
        let mut item_rest = item;
        while let Some(t_start) = item_rest.find("<t") {
            let Some(tag_end) = item_rest[t_start..].find('>') else {
                break;
            };
            let content_start = t_start + tag_end + 1;
            let Some(t_end) = item_rest[content_start..].find("</t>") else {
                break;
            };
            value.push_str(&xml_unescape(
                &item_rest[content_start..content_start + t_end],
            ));
            item_rest = &item_rest[content_start + t_end + 4..];
        }
        values.push(value);
        rest = &rest[si_end + 5..];
    }
    values
}

fn validate_template(workbook: &str, worksheet: &str, shared: &str) -> Result<(), String> {
    if !workbook.contains("<sheet name=\"Oligos\"") {
        return Err("Workbook does not contain the required 'Oligos' sheet".to_string());
    }
    if !worksheet.contains("<dimension ref=\"A1:P127\"") {
        return Err("Unsupported metabion Oligos worksheet extent (expected A1:P127)".to_string());
    }
    let strings = shared_strings(shared);
    let row_start = worksheet
        .find("<row r=\"1\"")
        .ok_or_else(|| "metabion Oligos sheet is missing its header row".to_string())?;
    let tag_end = worksheet[row_start..]
        .find('>')
        .map(|value| row_start + value)
        .ok_or_else(|| "Malformed metabion Oligos header row".to_string())?;
    let row_end = worksheet[tag_end + 1..]
        .find("</row>")
        .map(|value| tag_end + 1 + value)
        .ok_or_else(|| "Malformed metabion Oligos header row".to_string())?;
    let cells = cell_fragments(&worksheet[tag_end + 1..row_end])?;
    for (idx, expected) in EXPECTED_HEADERS.iter().enumerate() {
        let column = char::from_u32('A' as u32 + idx as u32).expect("A-P columns");
        let cell = cells
            .get(&column)
            .ok_or_else(|| format!("metabion header is missing column {column}"))?;
        let value_start = cell
            .find("<v>")
            .ok_or_else(|| format!("metabion header {column} is not a shared string"))?
            + 3;
        let value_end = cell[value_start..]
            .find("</v>")
            .map(|value| value_start + value)
            .ok_or_else(|| format!("Malformed metabion header {column}"))?;
        let string_index = cell[value_start..value_end]
            .parse::<usize>()
            .map_err(|error| format!("Invalid shared-string index in header {column}: {error}"))?;
        let actual = strings
            .get(string_index)
            .ok_or_else(|| format!("Shared-string index {string_index} is out of bounds"))?;
        if actual != expected {
            return Err(format!(
                "Unsupported metabion header in column {column}: expected '{expected}', found '{actual}'"
            ));
        }
    }
    Ok(())
}

fn workbook_rows(
    form: &OligoOrderForm,
    shipping_condition: &str,
) -> Result<Vec<BTreeMap<char, String>>, String> {
    if form.line_items.is_empty() {
        return Err("Cannot export an empty oligo order form".to_string());
    }
    if form.line_items.len() > MAX_DATA_ROWS {
        return Err(format!(
            "metabion template holds at most {MAX_DATA_ROWS} oligos, but the form has {}",
            form.line_items.len()
        ));
    }
    let shipping = canonical_shipping(shipping_condition)?;
    form.line_items
        .iter()
        .map(|line| {
            if !line.modifications.is_empty() {
                return Err(format!(
                    "Oligo '{}' has modifications; this first template-backed exporter accepts unmodified DNA only",
                    line.name
                ));
            }
            let sequence = line.sequence_5_to_3.trim().to_ascii_uppercase();
            if sequence.is_empty()
                || !sequence
                    .bytes()
                    .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
            {
                return Err(format!(
                    "Oligo '{}' must contain a non-empty unmodified A/C/G/T DNA sequence",
                    line.name
                ));
            }
            let mut row = BTreeMap::new();
            row.insert('A', "DNA".to_string());
            row.insert('B', line.name.trim().to_string());
            row.insert('C', canonical_purification(&line.purification)?.to_string());
            row.insert('D', canonical_scale(&line.scale)?.to_string());
            row.insert('H', shipping.to_string());
            row.insert('J', sequence);
            if let Some(notes) = line.notes.as_deref().map(str::trim).filter(|v| !v.is_empty()) {
                row.insert('P', notes.to_string());
            }
            Ok(row)
        })
        .collect()
}

fn sha256_file(path: &Path) -> Result<String, String> {
    fs::read(path)
        .map(|bytes| crate::digest_utils::sha256_prefixed_bytes(&bytes))
        .map_err(|error| format!("Could not hash '{}': {error}", path.display()))
}

pub fn write_metabion_single_dna_oligo_workbook(
    form: &OligoOrderForm,
    template_path: impl AsRef<Path>,
    output_path: impl AsRef<Path>,
    shipping_condition: &str,
) -> Result<MetabionOrderWorkbookManifest, String> {
    let template_path = template_path.as_ref();
    let output_path = output_path.as_ref();
    let rows = workbook_rows(form, shipping_condition)?;
    let template_file = fs::File::open(template_path).map_err(|error| {
        format!(
            "Could not open metabion XLSX template '{}': {error}",
            template_path.display()
        )
    })?;
    let mut input = ZipArchive::new(template_file).map_err(|error| {
        format!(
            "Could not read metabion XLSX template '{}': {error}",
            template_path.display()
        )
    })?;
    let mut entries = Vec::<(String, Vec<u8>, CompressionMethod, bool)>::new();
    for index in 0..input.len() {
        let mut entry = input
            .by_index(index)
            .map_err(|error| format!("Could not read XLSX member {index}: {error}"))?;
        let name = entry.name().to_string();
        if name.contains("..") || name.starts_with('/') || name.starts_with('\\') {
            return Err(format!("Unsafe XLSX member path '{name}'"));
        }
        let mut bytes = Vec::new();
        entry
            .read_to_end(&mut bytes)
            .map_err(|error| format!("Could not read XLSX member '{name}': {error}"))?;
        entries.push((name, bytes, entry.compression(), entry.is_dir()));
    }
    let member = |name: &str| -> Result<String, String> {
        entries
            .iter()
            .find(|(entry_name, _, _, _)| entry_name == name)
            .map(|(_, bytes, _, _)| String::from_utf8_lossy(bytes).to_string())
            .ok_or_else(|| format!("metabion XLSX template is missing '{name}'"))
    };
    let workbook = member(WORKBOOK_PATH)?;
    let shared = member(SHARED_STRINGS_PATH)?;
    let mut worksheet = member(WORKSHEET_PATH)?;
    validate_template(&workbook, &worksheet, &shared)?;
    for (index, row) in rows.iter().enumerate() {
        replace_row_values(&mut worksheet, index + 2, row)?;
    }
    if let Some(parent) = output_path.parent() {
        fs::create_dir_all(parent).map_err(|error| {
            format!(
                "Could not create output directory '{}': {error}",
                parent.display()
            )
        })?;
    }
    let staged_path = PathBuf::from(format!("{}.tmp", output_path.display()));
    let output_file = fs::File::create(&staged_path).map_err(|error| {
        format!(
            "Could not create staged XLSX '{}': {error}",
            staged_path.display()
        )
    })?;
    let mut output = ZipWriter::new(output_file);
    for (name, bytes, compression, is_dir) in entries {
        let options = SimpleFileOptions::default().compression_method(compression);
        if is_dir {
            output
                .add_directory(name, options)
                .map_err(|error| format!("Could not copy XLSX directory: {error}"))?;
            continue;
        }
        output
            .start_file(&name, options)
            .map_err(|error| format!("Could not write XLSX member '{name}': {error}"))?;
        if name == WORKSHEET_PATH {
            output
                .write_all(worksheet.as_bytes())
                .map_err(|error| format!("Could not write populated worksheet: {error}"))?;
        } else {
            output
                .write_all(&bytes)
                .map_err(|error| format!("Could not copy XLSX member '{name}': {error}"))?;
        }
    }
    output
        .finish()
        .map_err(|error| format!("Could not finalize metabion XLSX: {error}"))?;
    fs::rename(&staged_path, output_path).map_err(|error| {
        format!(
            "Could not move staged XLSX '{}' to '{}': {error}",
            staged_path.display(),
            output_path.display()
        )
    })?;
    let shipping = canonical_shipping(shipping_condition)?.to_string();
    Ok(MetabionOrderWorkbookManifest {
        schema: "gentle.metabion_single_dna_oligo_order_xlsx.v1".to_string(),
        provider: "metabion".to_string(),
        service_kind: "dna_oligo_single_tube".to_string(),
        template_path: template_path.to_string_lossy().to_string(),
        template_sha256: sha256_file(template_path)?,
        output_path: output_path.to_string_lossy().to_string(),
        output_sha256: sha256_file(output_path)?,
        line_count: rows.len(),
        worksheet: "Oligos".to_string(),
        populated_range: format!("A2:P{}", rows.len() + 1),
        shipping_condition: shipping,
        submitted: false,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::{OligoOrderLineItem, OligoOrderLineProvenance};
    use std::io::Cursor;
    use tempfile::tempdir;

    fn synthetic_template(path: &Path) {
        let workbook = r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?><workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheets><sheet name="Oligos" sheetId="1"/></sheets></workbook>"#;
        let shared = format!(
            "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?><sst>{}</sst>",
            EXPECTED_HEADERS
                .iter()
                .map(|value| format!("<si><t>{}</t></si>", xml_escape(value)))
                .collect::<String>()
        );
        let header_cells = (0..16)
            .map(|index| {
                let column = char::from_u32('A' as u32 + index).expect("A-P");
                format!("<c r=\"{column}1\" t=\"s\"><v>{index}</v></c>")
            })
            .collect::<String>();
        let data_rows = (2..=127)
            .map(|row| {
                format!(
                    "<row r=\"{row}\" spans=\"1:16\"><c r=\"B{row}\" s=\"12\"/><c r=\"C{row}\" s=\"12\"/><c r=\"J{row}\" s=\"12\"/><c r=\"P{row}\" s=\"12\"/></row>"
                )
            })
            .collect::<String>();
        let worksheet = format!(
            "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?><worksheet xmlns=\"http://schemas.openxmlformats.org/spreadsheetml/2006/main\"><dimension ref=\"A1:P127\"/><sheetData><row r=\"1\">{header_cells}</row>{data_rows}</sheetData></worksheet>"
        );
        let file = fs::File::create(path).expect("create template");
        let mut zip = ZipWriter::new(file);
        let options = SimpleFileOptions::default().compression_method(CompressionMethod::Deflated);
        for (name, text) in [
            (WORKBOOK_PATH, workbook.to_string()),
            (SHARED_STRINGS_PATH, shared),
            (WORKSHEET_PATH, worksheet),
        ] {
            zip.start_file(name, options).expect("start member");
            zip.write_all(text.as_bytes()).expect("write member");
        }
        zip.finish().expect("finish template");
    }

    fn order_form(modifications: Vec<String>) -> OligoOrderForm {
        OligoOrderForm {
            form_id: "patz1_order".to_string(),
            line_items: vec![OligoOrderLineItem {
                line_id: "oligo_1".to_string(),
                line_no: 1,
                name: "PATZ1_N1_201_F".to_string(),
                role: "forward".to_string(),
                sequence_5_to_3: "cctcacaagtgtcaggtgtgg".to_string(),
                length_nt: 21,
                modifications,
                scale: "smallest standard scale".to_string(),
                purification: "desalted".to_string(),
                notes: Some("Used in N1".to_string()),
                provenance: OligoOrderLineProvenance::default(),
            }],
            ..OligoOrderForm::default()
        }
    }

    #[test]
    fn fills_template_without_rebuilding_unrelated_members() {
        let root = tempdir().expect("tempdir");
        let template = root.path().join("template.xlsx");
        let output = root.path().join("order.xlsx");
        synthetic_template(&template);
        let manifest = write_metabion_single_dna_oligo_workbook(
            &order_form(vec![]),
            &template,
            &output,
            "dissolved 100 uM",
        )
        .expect("populate workbook");
        assert_eq!(manifest.line_count, 1);
        assert_eq!(manifest.populated_range, "A2:P2");
        assert_eq!(manifest.shipping_condition, "diss. 100 µM");
        assert!(!manifest.submitted);

        let bytes = fs::read(&output).expect("read order");
        let mut archive = ZipArchive::new(Cursor::new(bytes)).expect("open order");
        let mut sheet = String::new();
        archive
            .by_name(WORKSHEET_PATH)
            .expect("worksheet")
            .read_to_string(&mut sheet)
            .expect("read worksheet");
        for expected in [
            "<c r=\"A2\" s=\"12\" t=\"inlineStr\"><is><t>DNA</t></is></c>",
            "<c r=\"B2\" s=\"12\" t=\"inlineStr\"><is><t>PATZ1_N1_201_F</t></is></c>",
            "<c r=\"C2\" s=\"12\" t=\"inlineStr\"><is><t>Desalted</t></is></c>",
            "<c r=\"D2\" s=\"12\" t=\"inlineStr\"><is><t>smallest scale</t></is></c>",
            "<c r=\"H2\" s=\"12\" t=\"inlineStr\"><is><t>diss. 100 µM</t></is></c>",
            "<c r=\"J2\" s=\"12\" t=\"inlineStr\"><is><t>CCTCACAAGTGTCAGGTGTGG</t></is></c>",
            "<c r=\"P2\" s=\"12\" t=\"inlineStr\"><is><t>Used in N1</t></is></c>",
        ] {
            assert!(sheet.contains(expected), "missing {expected}");
        }
        let mut copied_workbook = String::new();
        archive
            .by_name(WORKBOOK_PATH)
            .expect("workbook")
            .read_to_string(&mut copied_workbook)
            .expect("read workbook");
        assert!(copied_workbook.contains("sheet name=\"Oligos\""));
    }

    #[test]
    fn refuses_modified_oligos_until_modification_mapping_is_implemented() {
        let root = tempdir().expect("tempdir");
        let template = root.path().join("template.xlsx");
        synthetic_template(&template);
        let error = write_metabion_single_dna_oligo_workbook(
            &order_form(vec!["5FAM".to_string()]),
            &template,
            root.path().join("order.xlsx"),
            "dry",
        )
        .expect_err("modified oligo must be rejected");
        assert!(error.contains("unmodified DNA only"));
    }
}
