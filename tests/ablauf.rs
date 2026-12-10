//! The function figure docs/ablauf.html (rule of the PJ Labs tools, as tests/ablauf.rs in kir-wgs and
//! lpa-wgs): every arrow starts and ends at the edge of a box, no arrow runs through another box, no
//! two arrows lie on top of each other, and every box but the inputs has an arrow in. One shared
//! distribution line is allowed: a line without arrow head that leaves a box edge and from which
//! arrows branch (the outputs of the typing step); an arrow may start on such a line. The page draws
//! its schema with fixed coordinates, so the test reads the boxes (`<rect>`) and arrows (`<line>` or
//! `<polyline>` with an arrow head) from the SVG itself.

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

/// distance an arrow end may keep from a box edge: the arrow head (marker refX 9 of 10, width 7)
/// ends at most 2 px before the line end
const GAP: f64 = 3.0;

#[derive(Debug, Clone, Copy)]
struct R {
    x: f64,
    y: f64,
    w: f64,
    h: f64,
}

fn attr(tag: &str, k: &str) -> Option<String> {
    let p = format!(" {k}=\"");
    let a = tag.find(&p)? + p.len();
    let b = a + tag[a..].find('"')?;
    Some(tag[a..b].to_string())
}

fn num(tag: &str, k: &str) -> f64 {
    attr(tag, k).unwrap_or_else(|| panic!("{k} missing in {tag}")).parse().unwrap()
}

/// the elements of one kind (`<rect `, `<line `, `<polyline `) inside the schema SVG
fn tags<'a>(svg: &'a str, kind: &str) -> Vec<&'a str> {
    let mut v = vec![];
    let mut s = svg;
    while let Some(i) = s.find(kind) {
        let e = i + s[i..].find('>').unwrap();
        v.push(&s[i..=e]);
        s = &s[e..];
    }
    v
}

fn schema() -> String {
    let p = std::fs::read_to_string(format!("{ROOT}/docs/ablauf.html")).unwrap();
    let a = p.find("<svg class=\"schema\"").expect("schema SVG");
    let b = a + p[a..].find("</svg>").unwrap();
    p[a..b].to_string()
}

fn boxes(svg: &str) -> Vec<R> {
    tags(svg, "<rect ").iter().filter(|t| attr(t, "rx").is_some()).map(|t| R { x: num(t, "x"), y: num(t, "y"), w: num(t, "width"), h: num(t, "height") }).collect()
}

/// arrows as point lists (start, bends, end)
fn arrows(svg: &str) -> Vec<Vec<(f64, f64)>> {
    let mut v = vec![];
    for t in tags(svg, "<line ") {
        if t.contains("marker-end") || t.contains("marker-start") {
            v.push(vec![(num(t, "x1"), num(t, "y1")), (num(t, "x2"), num(t, "y2"))]);
        }
    }
    for t in tags(svg, "<polyline ") {
        if t.contains("marker-end") || t.contains("marker-start") {
            let pts = attr(t, "points").unwrap();
            v.push(
                pts.split_whitespace()
                    .map(|p| {
                        let (x, y) = p.split_once(',').unwrap();
                        (x.parse().unwrap(), y.parse().unwrap())
                    })
                    .collect(),
            );
        }
    }
    v
}

/// straight lines without arrow head (connectors), lane separators left out
fn connectors(svg: &str) -> Vec<((f64, f64), (f64, f64))> {
    let mut v = vec![];
    for t in tags(svg, "<line ") {
        if !t.contains("marker-") && !t.contains("stroke-opacity=\".25\"") {
            v.push(((num(t, "x1"), num(t, "y1")), (num(t, "x2"), num(t, "y2"))));
        }
    }
    for t in tags(svg, "<polyline ") {
        if !t.contains("marker-") {
            let p: Vec<(f64, f64)> = attr(t, "points").unwrap().split_whitespace().map(|p| {
                let (x, y) = p.split_once(',').unwrap();
                (x.parse().unwrap(), y.parse().unwrap())
            }).collect();
            v.extend(p.windows(2).map(|w| (w[0], w[1])));
        }
    }
    // only axis-parallel connectors (the drawn detail figures use slanted lines)
    v.retain(|(a, b)| a.0 == b.0 || a.1 == b.1);
    v
}

fn on_segment(p: (f64, f64), s: &((f64, f64), (f64, f64))) -> bool {
    let (a, b) = *s;
    let inx = p.0 >= a.0.min(b.0) - 0.5 && p.0 <= a.0.max(b.0) + 0.5;
    let iny = p.1 >= a.1.min(b.1) - 0.5 && p.1 <= a.1.max(b.1) + 0.5;
    inx && iny && ((a.0 == b.0 && (p.0 - a.0).abs() < 0.5) || (a.1 == b.1 && (p.1 - a.1).abs() < 0.5))
}

/// connectors that lead back to a box edge, directly or through other such connectors; for each the
/// box it comes from
fn anchored(svg: &str, bs: &[R]) -> Vec<(((f64, f64), (f64, f64)), usize)> {
    let cs = connectors(svg);
    let mut out: Vec<(((f64, f64), (f64, f64)), usize)> = vec![];
    loop {
        let before = out.len();
        for c in &cs {
            if out.iter().any(|(o, _)| o == c) {
                continue;
            }
            let from = at_edge(c.0, bs).or_else(|| at_edge(c.1, bs)).or_else(|| out.iter().find(|(o, _)| on_segment(c.0, o) || on_segment(c.1, o) || on_segment(o.0, c) || on_segment(o.1, c)).map(|(_, b)| *b));
            if let Some(b) = from {
                out.push((*c, b));
            }
        }
        if out.len() == before {
            return out;
        }
    }
}

/// the box whose edge the point touches (inside the gap, outside or on the box)
fn at_edge(p: (f64, f64), bs: &[R]) -> Option<usize> {
    bs.iter().position(|b| {
        let inx = p.0 >= b.x - GAP && p.0 <= b.x + b.w + GAP;
        let iny = p.1 >= b.y - GAP && p.1 <= b.y + b.h + GAP;
        let strictly_in = p.0 > b.x + GAP && p.0 < b.x + b.w - GAP && p.1 > b.y + GAP && p.1 < b.y + b.h - GAP;
        inx && iny && !strictly_in
    })
}

/// an axis-parallel segment runs through the inside of a box (touching or ending at an edge is not)
fn crosses(a: (f64, f64), c: (f64, f64), b: &R) -> bool {
    let (x1, x2) = (a.0.min(c.0), a.0.max(c.0));
    let (y1, y2) = (a.1.min(c.1), a.1.max(c.1));
    x2 > b.x + 1.0 && x1 < b.x + b.w - 1.0 && y2 > b.y + 1.0 && y1 < b.y + b.h - 1.0
}

#[test]
fn every_arrow_runs_from_box_to_box() {
    let svg = schema();
    let bs = boxes(&svg);
    let ar = arrows(&svg);
    let anc = anchored(&svg, &bs);
    assert!(bs.len() >= 15 && ar.len() >= 15, "schema not found: {} boxes, {} arrows", bs.len(), ar.len());
    let mut into = vec![false; bs.len()];
    for a in &ar {
        let (s, e) = (a[0], *a.last().unwrap());
        let from = at_edge(s, &bs).or_else(|| anc.iter().find(|(c, _)| on_segment(s, c)).map(|(_, b)| *b)).unwrap_or_else(|| panic!("arrow {a:?} does not start at a box or a line from a box"));
        let to = at_edge(e, &bs).unwrap_or_else(|| panic!("arrow {a:?} does not end at a box"));
        assert_ne!(from, to, "arrow {a:?} starts and ends at the same box");
        into[to] = true;
        for w in a.windows(2) {
            assert!(w[0].0 == w[1].0 || w[0].1 == w[1].1, "arrow {a:?}: segment not straight");
            for (i, b) in bs.iter().enumerate() {
                if i != from && i != to {
                    assert!(!crosses(w[0], w[1], b), "arrow {a:?} runs through box {b:?}");
                }
            }
        }
    }
    // boxes without an arrow in are the inputs: the start file, the input files and the data that
    // the setup reads (frequencies, WMDA files, mask); each sits at the left edge of its lane or
    // in the setup lane
    for (i, b) in bs.iter().enumerate() {
        if !into[i] {
            assert!(b.x <= 215.0 || b.x == 450.0, "box {b:?} has no arrow in and is not an input");
        }
    }
}

#[test]
fn no_two_arrows_overlap() {
    let svg = schema();
    let segs: Vec<((f64, f64), (f64, f64))> = arrows(&svg).iter().flat_map(|a| a.windows(2).map(|w| (w[0], w[1])).collect::<Vec<_>>()).collect();
    for (i, a) in segs.iter().enumerate() {
        for b in &segs[i + 1..] {
            let same_x = a.0 .0 == a.1 .0 && b.0 .0 == b.1 .0 && a.0 .0 == b.0 .0;
            let same_y = a.0 .1 == a.1 .1 && b.0 .1 == b.1 .1 && a.0 .1 == b.0 .1;
            let ov = |p: f64, q: f64, r: f64, s: f64| p.min(q).max(r.min(s)) < p.max(q).min(r.max(s));
            if same_x {
                assert!(!ov(a.0 .1, a.1 .1, b.0 .1, b.1 .1), "arrows overlap: {a:?} {b:?}");
            }
            if same_y {
                assert!(!ov(a.0 .0, a.1 .0, b.0 .0, b.1 .0), "arrows overlap: {a:?} {b:?}");
            }
        }
    }
}
