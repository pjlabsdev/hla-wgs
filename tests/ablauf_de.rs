//! The function figure in two languages (rule of the PJ Labs tools: English is the base language,
//! German the second): docs/ablauf.html in English and docs/ablauf.de.html in German. Both pages
//! show the same schema drawing (only the words differ)
//! and have the same sections, numbers, names in `<code>` and table rows; they link to each other,
//! and the English page has no German text left.

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

fn read(name: &str) -> String {
    std::fs::read_to_string(format!("{ROOT}/docs/{name}")).unwrap_or_else(|_| panic!("docs/{name} missing"))
}

/// the text between `start` and the next `end`
fn block<'a>(p: &'a str, start: &str, end: &str) -> &'a str {
    let a = p.find(start).unwrap_or_else(|| panic!("{start} not found"));
    let b = a + p[a..].find(end).unwrap();
    &p[a..b]
}

/// all values of an attribute, in page order
fn attrs(p: &str, key: &str) -> Vec<String> {
    let k = format!(" {key}=\"");
    p.match_indices(&k).map(|(i, _)| {
        let r = &p[i + k.len()..];
        r[..r.find('"').unwrap()].to_string()
    }).collect()
}

/// every `data-v` source with the number shown
fn numbers(p: &str) -> Vec<(String, String)> {
    p.match_indices("data-v=\"").map(|(i, _)| {
        let r = &p[i + 8..];
        (r[..r.find('"').unwrap()].to_string(), r[r.find('>').unwrap() + 1..r.find('<').unwrap()].to_string())
    }).collect()
}

fn codes(p: &str) -> std::collections::BTreeSet<String> {
    p.match_indices("<code>").map(|(i, _)| {
        let r = &p[i + 6..];
        r[..r.find("</code>").unwrap()].to_string()
    }).collect()
}

/// every SVG shape tag and every text tag (position and style, without its words), in page order
fn shapes(p: &str) -> Vec<String> {
    let mut v = vec![];
    for kind in ["<rect ", "<line ", "<polyline ", "<path ", "<marker ", "<text "] {
        for (i, _) in p.match_indices(kind) {
            v.push(p[i..i + p[i..].find('>').unwrap()].to_string());
        }
    }
    v
}

#[test]
fn german_page_matches_english_page() {
    let (en, de) = (read("ablauf.html"), read("ablauf.de.html"));
    assert!(de.contains("<html lang=\"de\">") && en.contains("<html lang=\"en\">"));
    assert!(de.contains("href=\"ablauf.html\"") && en.contains("href=\"ablauf.de.html\""), "the pages must link to each other");
    // the same drawing: every shape and every text position, only the words differ
    assert_eq!(shapes(&de), shapes(&en), "the schema drawings differ");
    assert!(shapes(&en).len() >= 60, "schema not found");
    assert_eq!(attrs(&de, "id"), attrs(&en, "id"), "sections differ");
    assert_eq!(numbers(&de), numbers(&en), "numbers with a source differ");
    assert_eq!(codes(&de), codes(&en), "names in <code> differ");
    assert_eq!(de.matches("<tr>").count(), en.matches("<tr>").count(), "table rows differ");
}

#[test]
fn english_page_has_no_german_text() {
    let en = read("ablauf.html");
    let text = en.to_lowercase();
    for w in [" und ", " der ", " die ", " das ", " nicht ", " wird ", " eine ", " mit ", " für ", " über ", " oder ", " ist "] {
        assert!(!text.contains(w), "German word '{}' on the English page", w.trim());
    }
}
