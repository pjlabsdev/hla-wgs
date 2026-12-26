//! `PREFIX.html`: the result as one self-contained page for reading and printing. It shows the
//! same values as `PREFIX.json` and is built from it; language by `HLA_WGS_LANG` (de/en) or `LANG`.
use serde_json::Value;

pub const DOI: &str = "10.5281/zenodo.24367469";
pub const ARTICLE: &str = "https://pjlabs.dev/forschung/hla-wgs";
pub const SOURCE: &str = "https://github.com/pjlabsdev/hla-wgs";
pub const ORCID: &str = "0009-0001-3351-1179";

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

fn german() -> bool {
    let v = std::env::var("HLA_WGS_LANG").or_else(|_| std::env::var("LC_ALL")).or_else(|_| std::env::var("LANG")).unwrap_or_default();
    v.to_ascii_lowercase().starts_with("de")
}

/// calendar date (UTC) from seconds since 1970
pub fn date(secs: u64) -> (i64, u32, u32) {
    let z = (secs / 86_400) as i64 + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = (doy - (153 * mp + 2) / 5 + 1) as u32;
    let m = (if mp < 10 { mp + 3 } else { mp - 9 }) as u32;
    (yoe + era * 400 + i64::from(m <= 2), m, d)
}

const CSS: &str = "
:root{--bg:#FAF9F5;--surface:#FFFFFF;--fg:#141413;--mut:#3F3E38;--soft-fg:#6E6C63;--line:#D8D5C7;--hair:rgba(216,213,199,.78);--acc:#a88600;--acc-t:#7A5A16;--ok:#248A3D;--okdot:#34C759;--warn:#8a6e00;--soft:#F2F0E8;--f1:#C2410C;--f2:#9A7400;--f3:#4D7C0F;--f4:#0E7490;--shadow:0 1px 2px rgba(20,20,19,.04),0 10px 28px rgba(20,20,19,.055);--r:14px;--ease:cubic-bezier(.22,.61,.36,1)}
@media (prefers-color-scheme:dark){:root{--bg:#1B1A19;--surface:#201F1E;--fg:#ECEBE6;--mut:#BCB9B0;--soft-fg:#A8A59C;--line:#383736;--hair:#383736;--acc-t:#D4AE5C;--ok:#30D158;--okdot:#30D158;--warn:#E38B69;--soft:#262524;--f1:#FB8A5C;--f2:#E3B341;--f3:#9BCB5A;--f4:#4FC3D9;--shadow:0 1px 2px rgba(0,0,0,.28),0 12px 30px rgba(0,0,0,.3)}}
@font-face{font-family:'IBM Plex Mono';font-weight:400;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F400) format('woff2')}
@font-face{font-family:'IBM Plex Mono';font-weight:500;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F500) format('woff2')}
*{box-sizing:border-box}
html{-webkit-text-size-adjust:100%}
body{margin:0;background:var(--bg);color:var(--fg);font:400 14px/1.6 'IBM Plex Mono',ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;-webkit-font-smoothing:antialiased}
.bar{position:sticky;top:0;z-index:5;background:color-mix(in srgb,var(--bg) 82%,transparent);-webkit-backdrop-filter:saturate(180%) blur(18px);backdrop-filter:saturate(180%) blur(18px);border-bottom:1px solid var(--hair)}
.bar-in{max-width:1000px;margin:0 auto;padding:12px 24px;display:flex;align-items:center;justify-content:space-between;gap:16px}
.brand{font-weight:500;letter-spacing:.02em;font-size:13px}.brand i{font-style:normal;color:var(--acc-t)}
.seg{display:inline-flex;background:var(--soft);border:1px solid var(--hair);border-radius:999px;padding:3px;gap:2px}
.seg button,.seg label{font:inherit;font-size:12px;font-weight:500;background:none;border:0;border-radius:999px;color:var(--soft-fg);padding:5px 14px;cursor:pointer;transition:background 140ms var(--ease),color 140ms var(--ease)}
.seg button:hover,.seg label:hover{color:var(--fg)}
body:has(#L-de:checked) nav.lang label[for=L-de],body:has(#L-en:checked) nav.lang label[for=L-en],body:has(#T-r:checked) nav.tabs label[for=T-r],body:has(#T-d:checked) nav.tabs label[for=T-d]{background:var(--surface);color:var(--fg);box-shadow:0 1px 2px rgba(20,20,19,.12)}
main{max-width:1000px;margin:0 auto;padding:40px 24px 64px}
input.sw{position:absolute;opacity:0;width:1px;height:1px;pointer-events:none}body:has(#L-de:checked) main.l-en,body:has(#L-en:checked) main.l-de{display:none}body:has(input.sw:focus-visible) .seg{outline:2px solid var(--acc);outline-offset:2px}
.eyebrow{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin-bottom:8px}
h1{font-size:30px;line-height:1.2;font-weight:500;margin:0;letter-spacing:-.01em}
h2{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--soft-fg);margin:40px 0 12px}
.sub{color:var(--soft-fg);margin-top:8px;font-size:13px}
nav.tabs{margin:28px 0 4px}
.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin-top:28px}
.card{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);padding:18px 18px 16px;box-shadow:var(--shadow)}
.card b{display:block;font-size:26px;line-height:1.15;font-weight:500;letter-spacing:-.01em}
.card span{display:block;margin-top:6px;color:var(--soft-fg);font-size:12px;line-height:1.4}
.panel{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:6px 20px;overflow-x:auto}
table{width:100%;border-collapse:collapse}
th{font-weight:500;text-align:left;color:var(--soft-fg);font-size:11px;letter-spacing:.06em;text-transform:uppercase;border-bottom:1px solid var(--line);padding:12px 12px 10px 0}
td{border-bottom:1px solid var(--hair);padding:11px 12px 11px 0;vertical-align:top}
tr:last-child td{border-bottom:0}
td.g{font-weight:500;white-space:nowrap}
.call{font-weight:500;white-space:nowrap}
.full{display:block;color:var(--soft-fg);font-size:12px}
.d{white-space:nowrap;line-height:1.6}
table.tf th:nth-child(4),table.tf td:nth-child(4){width:96px}
.f{display:inline-block;width:8px;height:8px;border-radius:50%;border:1px solid var(--line);margin-right:4px}
.f.on{background:var(--okdot);border-color:var(--okdot)}
.note{color:var(--soft-fg);font-size:12px;line-height:1.55}
.warn{color:var(--warn)}
.pos{color:var(--warn);font-weight:500}
.cls td{background:none;color:var(--acc-t);font-size:11px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;padding:20px 0 8px;border-bottom:1px solid var(--line)}
a{color:var(--acc-t);text-decoration:none}a:hover{text-decoration:underline}
details{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);margin:0 0 10px;padding:0 20px;box-shadow:0 1px 2px rgba(20,20,19,.04);transition:box-shadow 220ms var(--ease)}
details[open]{box-shadow:var(--shadow);padding-bottom:12px}
summary{cursor:pointer;list-style:none;padding:14px 0;display:flex;align-items:baseline;gap:12px}summary::-webkit-details-marker{display:none}
summary:after{content:'';margin-left:auto;width:7px;height:7px;border-right:1.5px solid var(--soft-fg);border-bottom:1.5px solid var(--soft-fg);transform:rotate(-45deg);transition:transform 220ms var(--ease);align-self:center}
details[open] summary:after{transform:rotate(45deg)}
summary b{font-weight:500;min-width:4.5em}
.kv{color:var(--mut);font-size:12px;margin:10px 0}
.kv b{color:var(--fg);font-weight:500}
.dt{font-size:12px;margin:6px 0 12px;background:var(--bg);border-radius:10px}
.dt th{padding:9px 12px 7px}.dt td{padding:7px 12px}.dt td:last-child{min-width:16em}
.reason{font-size:12px;color:var(--mut);border-left:2px solid var(--acc);padding:2px 0 2px 10px;margin:4px 0 14px}
.ok{color:var(--ok)}
.nm{white-space:nowrap;font-weight:500;letter-spacing:.01em}.nm .gn{color:var(--soft-fg);font-weight:400}
.fd{-webkit-print-color-adjust:exact;print-color-adjust:exact}
.fd.k1{color:var(--f1)}.fd.k2{color:var(--f2)}.fd.k3{color:var(--f3)}.fd.k4{color:var(--f4)}
.fd.off{color:var(--soft-fg);font-weight:400}
.c{color:var(--soft-fg)}
svg.fdia{-webkit-print-color-adjust:exact;print-color-adjust:exact;display:block;max-width:100%;height:auto;margin:6px 0 10px;overflow:visible}
svg.fdia .fn{font:500 18px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--fg)}svg.fdia .fg{fill:var(--soft-fg);font-weight:400}
svg.fdia .fs{fill:var(--soft-fg)}svg.fdia .off{fill:var(--soft-fg);font-weight:400}
svg.fdia .br,svg.fdia .ln{fill:none;stroke-width:1.6;stroke-linejoin:round;stroke-linecap:round}
svg.fdia .k1{stroke:var(--f1);fill:var(--f1)}svg.fdia .k2{stroke:var(--f2);fill:var(--f2)}svg.fdia .k3{stroke:var(--f3);fill:var(--f3)}svg.fdia .k4{stroke:var(--f4);fill:var(--f4)}
svg.fdia tspan.fk1{fill:var(--f1)}svg.fdia tspan.fk2{fill:var(--f2)}svg.fdia tspan.fk3{fill:var(--f3)}svg.fdia tspan.fk4{fill:var(--f4)}svg.fdia tspan.off{fill:var(--soft-fg)}
svg.fdia .br.off,svg.fdia .ln.off{stroke:var(--line);stroke-dasharray:3 3}svg.fdia circle.off{fill:var(--line);stroke:none}svg.fdia circle{stroke:none}
svg.fdia .br,svg.fdia .ln{fill:none!important}
svg.dep{display:block;max-width:100%;height:auto;margin:6px 0 4px;overflow:visible;-webkit-print-color-adjust:exact;print-color-adjust:exact}
svg.dep text{font:400 11px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--soft-fg)}svg.dep .gl{fill:var(--fg);font-weight:500}svg.dep .axt{letter-spacing:.06em}
svg.dep .grid{stroke:var(--line);stroke-width:1}svg.dep .axl{stroke:var(--soft-fg);stroke-width:1}
svg.dep .bx .wh{stroke-width:1.4}svg.dep .bx .bb{stroke-width:1.4}svg.dep .bx .md{stroke:var(--fg);stroke-width:2}
svg.dep .s1 .wh,svg.dep .s1 .bb{stroke:var(--acc-t)}svg.dep .s1 .bb{fill:color-mix(in srgb,var(--acc-t) 26%,var(--surface))}
svg.dep .s2 .wh,svg.dep .s2 .bb{stroke:var(--soft-fg)}svg.dep .s2 .bb{fill:color-mix(in srgb,var(--soft-fg) 22%,var(--surface))}
.dk{display:flex;flex-wrap:wrap;gap:6px 18px;font-size:12px;color:var(--mut);margin:2px 0 8px}.dk i{display:inline-block;width:14px;height:10px;border:1.4px solid;border-radius:2px;margin-right:6px;vertical-align:-1px}.dk i.s1{border-color:var(--acc-t);background:color-mix(in srgb,var(--acc-t) 26%,var(--surface))}.dk i.s2{border-color:var(--soft-fg);background:color-mix(in srgb,var(--soft-fg) 22%,var(--surface))}
svg.fdia .lb{font:400 12px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--mut)}svg.fdia .lb.off{fill:var(--soft-fg)}
.legend{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:16px 20px 6px;margin:0 0 14px;overflow-x:auto}.legend .note{margin:2px 0 10px}h4.ah{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin:18px 0 2px;padding-top:12px;border-top:1px solid var(--hair)}details h4.ah:first-of-type{border-top:0;padding-top:0}.legend h3{font-size:12px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg);margin:0 0 6px}
.alert{margin:22px 0 0;padding:12px 16px;border-radius:var(--r);background:color-mix(in srgb,var(--acc) 12%,var(--surface));border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);font-size:12px;line-height:1.55}.alert.soft{background:var(--surface);border-color:var(--hair)}
@media print{.bar,nav.tabs{display:none}summary:after{display:none}}
body:has(#T-r:checked) section.tab-d,body:has(#T-d:checked) section.tab-r{display:none}
.ruo{font-size:11px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--acc-t);border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);border-radius:999px;display:inline-block;padding:3px 12px;margin:0 0 22px}
.head{display:grid;grid-template-columns:repeat(4,1fr);gap:0;margin-top:22px;background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);overflow:hidden}
.head div{padding:12px 16px;border-right:1px solid var(--hair);border-bottom:1px solid var(--hair);min-width:0}.head div:nth-child(4n){border-right:0}.head div:nth-last-child(-n+4){border-bottom:0}
.head span{display:block;font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg)}.head b{display:block;font-weight:500;font-size:13px;margin-top:3px;overflow-wrap:anywhere}.head b span.nw{display:inline-block;max-width:100%;box-sizing:border-box;padding-left:2ch;text-indent:-2ch;font-size:inherit;letter-spacing:normal;text-transform:none;color:inherit;margin:0}
table.clin td{padding-top:12px;padding-bottom:12px}table.clin td:nth-child(2),table.clin td:nth-child(3){width:40%}table.clin .call{font-size:15px}
.rw{font-size:11px;color:var(--soft-fg);margin-left:2px}
.gl{display:flex;align-items:center;gap:14px;padding:14px 20px}.gl code{flex:1;font:400 12px/1.6 'IBM Plex Mono',ui-monospace,monospace;overflow-wrap:anywhere;color:var(--mut)}
.copy{font:inherit;font-size:12px;font-weight:500;background:var(--soft);border:1px solid var(--hair);border-radius:999px;padding:5px 14px;color:var(--fg);cursor:pointer}
details.more{margin-top:14px}details.more table{margin-bottom:6px}
.prose{padding:8px 20px}.prose p{margin:10px 0;color:var(--mut);font-size:13px;line-height:1.65}
@page{size:A4;margin:16mm 14mm 18mm;@bottom-right{content:counter(page) ' / ' counter(pages);font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}@bottom-left{content:'hla-wgs · RUO';font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}}
@media print{.copy{display:none}.head{grid-template-columns:repeat(4,1fr)}}
@media (max-width:720px){table.clin .call{white-space:normal;font-size:13px}table.clin td:nth-child(2),table.clin td:nth-child(3){width:auto}#tt{max-width:calc(100vw - 16px)}.head{grid-template-columns:repeat(2,1fr)}.head div:nth-child(4n){border-right:1px solid var(--hair)}.head div:nth-child(2n){border-right:0}.head div:nth-last-child(-n+4){border-bottom:1px solid var(--hair)}.head div:nth-last-child(-n+2){border-bottom:0}}
.tip{cursor:help;text-decoration:underline dotted color-mix(in srgb,var(--soft-fg) 70%,transparent);text-underline-offset:3px;text-decoration-thickness:1px;outline:none}.tip:focus-visible{outline:2px solid var(--acc);outline-offset:2px;border-radius:3px}
#tt{position:fixed;z-index:50;max-width:min(420px,calc(100vw - 24px));background:var(--fg);color:var(--bg);font:400 11.5px/1.55 'IBM Plex Mono',ui-monospace,monospace;letter-spacing:0;text-transform:none;white-space:pre-line;padding:10px 12px;border-radius:10px;box-shadow:0 8px 28px rgba(20,20,19,.22);pointer-events:none;opacity:0;transform:translateY(2px);transition:opacity 120ms var(--ease),transform 120ms var(--ease)}#tt.on{opacity:1;transform:none}
@media print{#tt{display:none}.tip{text-decoration:none}}
footer{margin-top:48px;border-top:1px solid var(--line);padding-top:18px;color:var(--soft-fg);font-size:12px}
footer p{margin:6px 0}
.cite{color:var(--fg)}
@media (max-width:720px){.cards{grid-template-columns:repeat(2,1fr)}.hide{display:none}h1{font-size:24px}.panel,details{padding-left:14px;padding-right:14px}}
@media print{:root{--bg:#fff;--surface:#fff;--shadow:none}main{padding:0;max-width:none}a{color:inherit}tr,summary,.kv{break-inside:avoid}h4{break-after:avoid}body{font-size:11px}.card,.panel,details{box-shadow:none}}
";

// IBM Plex Mono (SIL Open Font License 1.1, src/fonts/OFL.txt), embedded so the page needs no network
const FONT400: &[u8] = include_bytes!("fonts/plex-mono-400.woff2");
const FONT500: &[u8] = include_bytes!("fonts/plex-mono-500.woff2");

fn b64(d: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(d.len() / 3 * 4 + 4);
    for c in d.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            o.push(if i <= c.len() { A[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    o
}

/// an allele name with each field marked: supported fields as colour chips by field number, the rest
/// grey; the gene prefix plain
fn name_html(full: &str, res: u64) -> String {
    let (gene, rest) = full.split_once('*').unwrap_or(("", full));
    let mut o = format!("<span class=\"nm\"><span class=\"gn\">{}*</span>", esc(gene));
    for (i, f) in rest.split(':').enumerate() {
        if i > 0 {
            o.push_str(&format!("<span class=\"c{}\">:</span>", if (i as u64) < res { "" } else { " off" }));
        }
        let k = i + 1;
        o.push_str(&format!("<span class=\"fd k{k}{}\">{}</span>", if (k as u64) <= res { "" } else { " off" }, esc(f)));
    }
    o.push_str("</span>");
    o
}

/// what each field of an allele name stands for, drawn on an example name
fn legend(t: &dyn Fn(&'static str, &'static str) -> &'static str, example: &(String, u64, Value), thr: &dyn Fn(&str) -> f64) -> String {
    let labels: Vec<String> = (1..=4u64).map(|k| {
        if k <= example.1 {
            format!("{} · {}", field_meaning(t, &example.0, k as usize), t("✓ gesichert", "✓ supported"))
        } else if k == example.1 + 1 {
            format!("{} · {}: {}", field_meaning(t, &example.0, k as usize), t("? nicht gesichert", "? not supported"), short_reason(&example.2, t, thr))
        } else {
            format!("{} · {}", field_meaning(t, &example.0, k as usize), t("? nicht gesichert", "? not supported"))
        }
    }).collect();
    format!("<div class=\"legend\"><h3>{}</h3>{}<p class=\"note\">{}</p></div>\n", t("So liest man einen Allelnamen", "How to read an allele name"), field_diagram(&example.0, example.1, &labels), t(
        "Beispiel aus dieser Probe. ✓ gesichert: die Reads belegen das Feld. ? nicht gesichert: das Feld gehört zum nächstliegenden Datenbank-Allel, die Reads können es nicht prüfen; der Grund steht dabei. In der Tabelle sind gesicherte Felder farbig, nicht gesicherte grau.",
        "Example from this sample. ✓ supported: the reads prove the field. ? not supported: the field belongs to the nearest database allele and the reads cannot check it; the reason is given. In the table supported fields are coloured, unsupported ones grey."))
}

/// does the third field of this allele stand for a change outside the exons (MICA, MICB, HFE)?
fn noncoding3(allele: &str) -> bool {
    crate::output::noncoding_field3(allele.split('*').next().unwrap_or(""))
}

/// threshold of a field for this allele: the fourth field 01 has its own (JSON "4_01") when the run used it.
/// For JSON files of 1.1 runs before that key existed, the run-wide rule is inferred when the page is made.
fn eff_thr(a: &Value, k: &str, thr: &dyn Fn(&str) -> f64) -> f64 {
    // MICA, MICB: field 3 has the threshold of a four-field call (JSON "3_noncoding", absent before)
    if k == "3" && noncoding3(a["allele"].as_str().unwrap_or("")) && thr("3_noncoding") > 0.0 { return thr("3_noncoding"); }
    let f4_01 = a["allele"].as_str().and_then(|x| x.split('*').nth(1)).and_then(|x| x.split(':').nth(3)).map_or(false, |x| x == "01");
    if k != "4" || !f4_01 { return thr(k); }
    if thr("4_01") > 0.0 { thr("4_01") } else { thr("4") }
}

/// the reason why a field is not supported, in a few words (the full text is in the details)

fn short_reason(a: &Value, t: &dyn Fn(&'static str, &'static str) -> &'static str, thr: &dyn Fn(&str) -> f64) -> &'static str {
    let r = a["resolution"].as_u64().unwrap_or(0);
    let next = (r + 1).max(2).to_string();
    if a["gene_cap"].as_bool().unwrap_or(false) {
        return t("bei diesem Gen in der Validierung nicht verlässlich genug", "not reliable enough for this gene in validation");
    }
    if a["margin"][next.as_str()].as_f64().map(|m| m < eff_thr(a, &next, thr)).unwrap_or(false) {
        return t("Reads unterscheiden nicht klar vom nächsten Allel", "reads do not clearly tell it from the next allele");
    }
    if a["phase_open"] == true {
        return t("anderes Allelpaar mit denselben Exon-Basen möglich", "another allele pair with the same exon bases is possible");
    }
    let sites = a["new_sites"].as_array().cloned().unwrap_or_default();
    if !sites.is_empty() && sites.iter().all(|x| x["change"].as_str().unwrap_or("").starts_with("blind")) {
        return t("Strecke ohne eindeutig zuordenbare Reads", "stretch without uniquely placed reads");
    }
    if sites.iter().any(|x| x["exon"].as_bool().unwrap_or(false)) {
        return t("abweichende Stelle im Exon", "differing site in an exon");
    }
    if !sites.is_empty() {
        return t("abweichende Stelle außerhalb der Exons", "differing site outside the exons");
    }
    t("Datenlage reicht nicht", "not enough evidence")
}

fn field_meaning(t: &dyn Fn(&'static str, &'static str) -> &'static str, allele: &str, k: usize) -> &'static str {
    match k {
        3 if noncoding3(allele) => t("Feld 3 · bei diesem Gen Änderung außerhalb der Exons", "Field 3 · in this gene a change outside the exons"),
        1 => t("Feld 1 · Allelgruppe, etwa das Antigen", "Field 1 · allele group, about the antigen"),
        2 => t("Feld 2 · Protein: andere Aminosäuren", "Field 2 · protein: other amino acids"),
        3 => t("Feld 3 · stille Änderung in den Exons", "Field 3 · silent change in the exons"),
        _ => t("Feld 4 · Änderung außerhalb der Exons", "Field 4 · change outside the exons"),
    }
}

/// an allele name drawn with a bracket under each field and a line to its label, as in the
/// nomenclature figure; `labels[k]` is the text for field k+1, fields beyond `res` are drawn grey
fn field_diagram(full: &str, res: u64, labels: &[String]) -> String {
    let (gene, rest) = full.split_once('*').unwrap_or(("", full));
    let fields: Vec<&str> = rest.split(':').collect();
    let nf = fields.len().min(4);
    let cw = 10.8; // IBM Plex Mono at 18 px
    let lw = 7.2; // at 12 px
    let x0 = 4.0;
    let mut spans = vec![];
    let mut pos = gene.chars().count() + 1;
    for (i, f) in fields.iter().enumerate().take(nf) {
        if i > 0 {
            pos += 1;
        }
        let n = f.chars().count();
        spans.push((x0 + pos as f64 * cw, x0 + (pos + n) as f64 * cw));
        pos += n;
    }
    let name_end = x0 + full.chars().count() as f64 * cw;
    let lx = name_end + 34.0;
    let row = 24.0;
    let top = 50.0;
    let maxl = labels.iter().take(nf).map(|l| l.chars().count()).max().unwrap_or(0) as f64;
    let w = lx + maxl * lw + 8.0;
    let h = top + (nf as f64 - 1.0) * row + 14.0;
    let mut o = format!("<svg class=\"fdia\" viewBox=\"0 0 {w:.0} {h:.0}\" width=\"{w:.0}\" role=\"img\" aria-label=\"{}\">", esc(full));
    o.push_str(&format!("<text x=\"{x0}\" y=\"20\" class=\"fn\"><tspan class=\"fg\">{}*</tspan>", esc(gene)));
    for (i, f) in fields.iter().enumerate() {
        if i > 0 {
            o.push_str(&format!("<tspan class=\"fs{}\">:</tspan>", if (i as u64) < res { "" } else { " off" }));
        }
        o.push_str(&format!("<tspan class=\"fk{}{}\">{}</tspan>", (i + 1).min(4), if ((i + 1) as u64) <= res { "" } else { " off" }, esc(f)));
    }
    o.push_str("</text>");
    for (i, &(a, b)) in spans.iter().enumerate() {
        let k = i + 1;
        let off = if (k as u64) <= res { "" } else { " off" };
        let y = top + (nf - k) as f64 * row;
        let cx = (a + b) / 2.0;
        o.push_str(&format!(
            "<path class=\"br k{k}{off}\" d=\"M{:.1} 27 v5 H{:.1} v-5\"/><path class=\"ln k{k}{off}\" d=\"M{cx:.1} 32 V{y:.1} H{:.1}\"/><circle class=\"dt k{k}{off}\" cx=\"{:.1}\" cy=\"{y:.1}\" r=\"2.6\"/><text class=\"lb{off}\" x=\"{lx:.1}\" y=\"{:.1}\">{}</text>",
            a + 1.0, b - 1.0, lx - 8.0, lx - 8.0, y + 4.0, esc(&labels[i])
        ));
    }
    o.push_str("</svg>");
    o
}

/// a term with an explanation shown on hover, focus or tap (one floating box, placed by the script)
fn tip(label: &str, text: &str) -> String {
    format!("<span class=\"tip\" tabindex=\"0\" data-tip=\"{}\">{label}</span>", esc(text))
}

/// what a gene is, in one or two sentences
fn gene_info(g: &str, t: &dyn Fn(&'static str, &'static str) -> &'static str) -> &'static str {
    match g {
        "A" | "B" | "C" => t("Klassisches HLA-Gen der Klasse I: zeigt Peptide aus dem Zellinneren den CD8-T-Zellen. Wichtig bei Transplantation, Spenderauswahl und Arzneimittel-Überempfindlichkeit.", "Classical HLA class I gene: shows peptides from inside the cell to CD8 T cells. Matters for transplantation, donor selection and drug hypersensitivity."),
        "DRB1" => t("Klassisches HLA-Gen der Klasse II (beta-Kette von HLA-DR): zeigt Peptide den CD4-T-Zellen. Bei Transplantationen besonders wichtig.", "Classical HLA class II gene (beta chain of HLA-DR): shows peptides to CD4 T cells. Particularly important in transplantation."),
        "DRB3" | "DRB4" | "DRB5" => t("Zweites DR-beta-Gen, nur auf manchen Haplotypen vorhanden: DRB3 gehört zu DR52, DRB4 zu DR53, DRB5 zu DR51. 0, 1 oder 2 Kopien sind normal.", "Second DR beta gene, present only on some haplotypes: DRB3 belongs to DR52, DRB4 to DR53, DRB5 to DR51. 0, 1 or 2 copies are normal."),
        "DQA1" | "DQB1" => t("Klassisches HLA-Gen der Klasse II: alpha- und beta-Kette von HLA-DQ. Wichtig bei Transplantation und Antikörpern gegen Spender-HLA.", "Classical HLA class II gene: alpha and beta chain of HLA-DQ. Matters in transplantation and for antibodies against donor HLA."),
        "DPA1" | "DPB1" => t("Klassisches HLA-Gen der Klasse II: alpha- und beta-Kette von HLA-DP. Wichtig bei Stammzelltransplantation.", "Classical HLA class II gene: alpha and beta chain of HLA-DP. Matters in stem cell transplantation."),
        "DRA" => t("Alpha-Kette von HLA-DR; kaum variabel.", "Alpha chain of HLA-DR; hardly variable."),
        "DMA" | "DMB" => t("HLA-DM: hilft im Zellinneren, Peptide auf HLA der Klasse II zu laden; präsentiert selbst nicht.", "HLA-DM: helps load peptides onto class II HLA inside the cell; presents none itself."),
        "DOA" | "DOB" => t("HLA-DO: reguliert HLA-DM in B-Zellen und im Thymus.", "HLA-DO: regulates HLA-DM in B cells and the thymus."),
        "E" => t("Nicht klassisches Klasse-I-Gen: Ligand des NK-Zell-Rezeptors NKG2A/CD94.", "Non-classical class I gene: ligand of the natural killer cell receptor NKG2A/CD94."),
        "F" => t("Nicht klassisches Klasse-I-Gen mit wenig Variation; Rolle in der Immunregulation.", "Non-classical class I gene with little variation; role in immune regulation."),
        "G" => t("Nicht klassisches Klasse-I-Gen, vor allem in der Plazenta: schützt den Fötus vor der mütterlichen Abwehr.", "Non-classical class I gene, mainly in the placenta: protects the fetus from the maternal immune system."),
        "H" | "J" | "K" | "L" | "V" | "Y" => t("Pseudogen: Rest eines HLA-Gens ohne funktionierendes Protein. Für Forschung und als Marker für Haplotypen.", "Pseudogene: remnant of an HLA gene without a working protein. For research and as a haplotype marker."),
        "MICA" | "MICB" => t("MHC-Klasse-I-ähnliches Gen: Stresssignal auf Zellen, erkannt vom NK-Zell-Rezeptor NKG2D.", "MHC class I related gene: stress signal on cells, recognised by the natural killer cell receptor NKG2D."),
        "TAP1" | "TAP2" => t("Transporter, der Peptide ins endoplasmatische Retikulum bringt, wo sie auf HLA der Klasse I geladen werden.", "Transporter that brings peptides into the endoplasmic reticulum, where they are loaded onto class I HLA."),
        "HFE" => t("HLA-ähnliches Gen des Eisenstoffwechsels; hier nur typisiert, ohne Aussage zur Hämochromatose.", "HLA-like gene of iron metabolism; typed here only, without a statement on haemochromatosis."),
        _ => t("Gen der MHC-Region.", "Gene of the MHC region."),
    }
}

fn res_tip(res: u64, allele: &str, t: &dyn Fn(&'static str, &'static str) -> &'static str) -> &'static str {
    match res {
        0 => t("Die Reads entscheiden nicht einmal die Allelgruppe sicher: ein Allel einer anderen Gruppe erklärt sie fast gleich gut.", "The reads do not even settle the allele group: an allele of another group explains them almost as well."),
        1 => t("Gesichert ist nur die Allelgruppe (erstes Feld), etwa das serologische Antigen.", "Only the allele group (first field) is certain, roughly the serological antigen."),
        2 => t("Gesichert bis zum Protein: die Aminosäuresequenz ist bestimmt. Diese Auflösung verlangen die meisten klinischen Fragen.", "Certain up to the protein: the amino acid sequence is determined. Most clinical questions need this resolution."),
        3 if noncoding3(allele) => t("Gesichert bis zum vollständigen Allel: bei diesem Gen steht das dritte Feld für Änderungen außerhalb der Exons.", "Certain up to the complete allele: in this gene the third field stands for changes outside the exons."),
        3 => t("Gesichert bis zur kodierenden Sequenz: auch stille Basenänderungen in den Exons sind bestimmt; außerhalb der Exons nicht.", "Certain up to the coding sequence: silent base changes in the exons are determined too; outside the exons they are not."),
        _ => t("Gesichert bis zum vollständigen Allel einschließlich der Introns und nicht übersetzten Bereiche.", "Certain up to the complete allele including introns and untranslated regions."),
    }
}

fn ligand_tip(l: &str, allele: &str, t: &dyn Fn(&'static str, &'static str) -> &'static str) -> &'static str {
    // wording follows the pairs of `hla-wgs kir-ligands` (docs/manual/kir-ligands.md): no ranking
    // of isoleucine against threonine 80, Bw4 of HLA-A*25 is not counted for KIR3DL1
    if l.starts_with("Bw4") && allele.starts_with("A*25:") {
        t("Bw4-Motiv (Reste 80, 82 und 83). Bw4 auf HLA-A*25 zählt nicht als Ligand von KIR3DL1.", "Bw4 motif (residues 80, 82 and 83). Bw4 on HLA-A*25 is not counted as a ligand of KIR3DL1.")
    } else if l.starts_with("Bw4-80I") {
        t("Bw4 mit Isoleucin an Position 80: Ligand des hemmenden NK-Zell-Rezeptors KIR3DL1. Wie stark die Bindung ist, hängt vom Subtyp des Rezeptors und des HLA-Allels ab.", "Bw4 with isoleucine at position 80: ligand of the inhibitory natural killer cell receptor KIR3DL1. How strong the binding is depends on the subtype of the receptor and of the HLA allele.")
    } else if l.starts_with("Bw4") {
        t("Bw4 mit Threonin an Position 80: Ligand des hemmenden NK-Zell-Rezeptors KIR3DL1. Wie stark die Bindung ist, hängt vom Subtyp des Rezeptors und des HLA-Allels ab.", "Bw4 with threonine at position 80: ligand of the inhibitory natural killer cell receptor KIR3DL1. How strong the binding is depends on the subtype of the receptor and of the HLA allele.")
    } else if l == "Bw6" {
        t("Bw6 (Glycin an Position 83): kein Ligand für KIR3DL1. Jedes HLA-B-Allel ist entweder Bw4 oder Bw6.", "Bw6 (glycine at position 83): no ligand of KIR3DL1. Every HLA-B allele is either Bw4 or Bw6.")
    } else if l == "C1" {
        t("C1 (Asparagin an Position 80): Ligand der hemmenden NK-Zell-Rezeptoren KIR2DL2 und KIR2DL3.", "C1 (asparagine at position 80): ligand of the inhibitory natural killer cell receptors KIR2DL2 and KIR2DL3.")
    } else {
        t("C2 (Lysin an Position 80): Ligand des hemmenden NK-Zell-Rezeptors KIR2DL1 und des aktivierenden KIR2DS1; KIR2DL2 bindet C2 schwach.", "C2 (lysine at position 80): ligand of the inhibitory natural killer cell receptor KIR2DL1 and of the activating KIR2DS1; KIR2DL2 binds C2 weakly.")
    }
}

/// the measured values behind one allele, for its info box: lead per field against the threshold
/// and the competitor, groups, the reason for the number of fields and the differing sites
fn allele_tech(g: &Value, a: &Value, t: &dyn Fn(&'static str, &'static str) -> &'static str, thr: &dyn Fn(&str) -> f64) -> String {
    let res = a["resolution"].as_u64().unwrap_or(0);
    let mut l = vec![format!("{} {} · {}: {} ({} {})", t("Allel", "Allele"), a["allele"].as_str().unwrap_or(""), t("gesichert", "certain"), a["safe_call"].as_str().unwrap_or(""), res, if res == 1 { t("Feld", "field") } else { t("Felder", "fields") })];
    let nf = a["allele"].as_str().and_then(|x| x.split('*').nth(1)).map(|x| x.split(':').count()).unwrap_or(4);
    let f4_01 = eff_thr(a, "4", thr) != thr("4");
    for (i, k) in ["2", "3", "4"].iter().enumerate() {
        if i + 2 > nf { break; }
        let th = eff_thr(a, k, thr);
        let alt = a["alternative"][*k].as_str().filter(|x| !x.is_empty()).unwrap_or("–");
        let held = (i as u64 + 2) <= res;
        let line = match a["margin"][*k].as_f64() {
            Some(m) => format!("{} {k}: {} {m:.1} {} {} ({} {th:.0}) {}", t("Feld", "Field"), t("Vorsprung", "lead"), t("vor", "over"), alt, t("Schwelle", "threshold"),
                if held { "✓" } else if m >= th { t("· Vorsprung reicht, Feld nicht gesichert (siehe Grund)", "· lead enough, field not certain (see reason)") } else { "✗" }),
            None => format!("{} {k}: {}{}", t("Feld", "Field"), t("kein Konkurrent", "no competitor"), if held { " ✓" } else { t(" · Feld nicht gesichert (siehe Grund)", " · field not certain (see reason)") }),
        };
        l.push(line);
    }
    if f4_01 && nf >= 4 { l.push(t("Viertes Feld 01 (zuerst beschriebenes Allel): Schwelle 1 statt 4", "Fourth field 01 (first-described allele): threshold 1 instead of 4").to_string()); }
    if a["gene_cap"].as_bool().unwrap_or(false) { l.push(t("Feldzahl durch das Gen begrenzt (in der Prüfung nicht verlässlich genug)", "Number of fields capped by the gene (not reliable enough in validation)").to_string()); }
    if let Some(e) = a["measured_error"].as_object() {
        l.push(format!(
            "{} {} {}: {} {} {} {} ({} {} %)",
            t("Gemessener Fehler,", "Measured error,"),
            e["fields"],
            t("Felder", "fields"),
            e["wrong"],
            t("von", "of"),
            e["released"],
            t("so gesicherten Angaben dieses Gens in 169 Genomen mit Assembly-Wahrheit falsch", "calls of this gene certain to that many fields were wrong in 169 genomes with assembly truth"),
            t("95 %: höchstens", "95 %: at most"),
            e["high_pct"].as_f64().map_or("–".to_string(), |x| format!("{x:.1}"))
        ));
    }
    for x in a["expression_markers"].as_array().into_iter().flatten() {
        let rs = x["rs"].as_str().unwrap_or("");
        let line = match (x["state"].as_str(), x["name"].as_str()) {
            (Some(_), Some(n)) => {
                let eff = match (rs, n) {
                    ("rs9277534", "A") => t("niedrige HLA-DP-Expression", "low HLA-DP expression"),
                    ("rs9277534", "G") => t("hohe HLA-DP-Expression", "high HLA-DP expression"),
                    ("rs67384697", "263ins") => t("miR-148a/b-Bindestelle intakt, niedrigere HLA-C-Expression", "miR-148a/b site intact, lower HLA-C expression"),
                    ("rs67384697", "263del") => t("miR-148a/b-Bindestelle zerstört, höhere HLA-C-Expression", "miR-148a/b site disrupted, higher HLA-C expression"),
                    ("rs2395471", "A") => t("stärkere Oct1-Bindung im Promotor, höhere HLA-C-Expression", "stronger Oct1 binding in the promoter, higher HLA-C expression"),
                    ("rs2395471", "G") => t("schwächere Oct1-Bindung im Promotor, niedrigere HLA-C-Expression", "weaker Oct1 binding in the promoter, lower HLA-C expression"),
                    _ => "",
                };
                let from = if x["from"].as_str().unwrap_or("").starts_with("assembled") { t("aus Assemblies gleicher 2-Feld-Allele", "from assemblies of the same two-field allele") } else { t("aus der Allelsequenz", "from the allele sequence") };
                format!("{} {rs}: {n} · {eff} ({from})", t("Expressionsmarker", "Expression marker"))
            }
            _ => format!("{} {rs}: {}", t("Expressionsmarker", "Expression marker"), t("nicht bestimmbar (Allelsequenz reicht nicht bis zur Stelle)", "not determinable (allele sequence does not reach the site)")),
        };
        l.push(line);
    }
    l.push(format!("G: {} · P: {}", a["g_group"].as_str().unwrap_or("–"), a["p_group"].as_str().unwrap_or("–")));
    l.push(format!("{}: {}", t("Grund der Feldzahl", "Why this many fields"), field_reason("", a, t, thr)));
    let sites = a["new_sites"].as_array().cloned().unwrap_or_default();
    for x in sites.iter().take(8) {
        let ch = x["change"].as_str().unwrap_or("");
        if let Some(b) = ch.strip_prefix("blind") {
            l.push(format!("{} {}: {} {}", t("Ungeprüfte Strecke ab Position", "Unchecked stretch from position"), x["pos"], b, t("ohne eindeutig zuordenbare Reads", "without uniquely placed reads")));
        } else {
            let reg = x["region"].as_str().filter(|r| *r != "-").map(|r| r.replace("exon", t("Exon", "exon")).replace("intron", t("Intron", "intron"))).unwrap_or_default();
            let eff = x["effect"].as_str().filter(|e| *e != "-").map(|e| effect_text(e, t)).unwrap_or_default();
            let base = ch.split('(').next().unwrap_or(ch);
            let uns = if ch.contains("unsupported") { t(" · Datenbank-Base von keinem Read gestützt", " · database base backed by no read") } else { "" };
            l.push(format!("{} {}: {base} · {} {}/{} · {reg} {eff}{uns}{}", t("Position", "Position"), x["pos"], t("Reads", "reads"), x["reads"], x["depth"], if x["either_allele"].as_bool().unwrap_or(false) { t(" · keiner Kopie sicher zuzuordnen", " · not assignable to one copy") } else { "" }));
        }
    }
    if sites.len() > 8 { l.push(format!("… {} {}", sites.len() - 8, t("weitere Stellen in den Details", "more sites in the details"))); }
    l.push(format!("{}: {} · {}: {}", t("Reads des Gens", "Reads of the gene"), g["reads"].as_u64().map(|x| x.to_string()).unwrap_or_else(|| "–".into()), t("Vorsprung des besten Allelpaars", "lead of the best allele pair"), g["gap"].as_f64().map(|x| format!("{x:.1}")).unwrap_or_else(|| "–".into())));
    l.join("\n")
}

/// gene, reads, copies and lead of the pair, for the info box of a gene name
fn gene_tech(g: &Value, t: &dyn Fn(&'static str, &'static str) -> &'static str) -> String {
    let name = g["gene"].as_str().unwrap_or("");
    let mut l = vec![gene_info(name, t).to_string()];
    l.push(format!("{}: {} · {}: {} · {}: {}",
        t("Reads", "Reads"), g["reads"].as_u64().map(|x| x.to_string()).unwrap_or_else(|| "–".into()),
        t("Kopien", "Copies"), g["copies"].as_u64().map(|x| x.to_string()).unwrap_or_else(|| "–".into()),
        t("Vorsprung des besten Allelpaars (Log-Likelihood)", "lead of the best allele pair (log-likelihood)"), g["gap"].as_f64().map(|x| format!("{x:.1}")).unwrap_or_else(|| "–".into())));
    if let Some(r) = g["copy_ratio"].as_f64() { l.push(format!("{}: {r:.2}", t("Kopienverhältnis (1 Kopie ≈ 1, 2 Kopien ≈ 2)", "copy ratio (1 copy ≈ 1, 2 copies ≈ 2)"))); }
    l.join("\n")
}

/// the loci of a clinical HLA typing (transplantation, platelet and donor matching), in report order
pub(crate) const CLINICAL: [&str; 11] = ["A", "B", "C", "DRB1", "DRB3", "DRB4", "DRB5", "DQA1", "DQB1", "DPA1", "DPB1"];

/// `res_word` for one allele: three fields of MICA, MICB and HFE are the complete allele
fn res_word_of(res: u64, allele: &str, t: &dyn Fn(&'static str, &'static str) -> &'static str) -> &'static str {
    if res == 3 && noncoding3(allele) { t("Allel (3 Felder)", "allele (3 fields)") } else { res_word(res, t) }
}

/// resolution in the words of an HLA laboratory
fn res_word(res: u64, t: &dyn Fn(&'static str, &'static str) -> &'static str) -> &'static str {
    match res {
        0 => t("nicht bestimmt", "not determined"),
        1 => t("Allelgruppe (1 Feld)", "allele group (1 field)"),
        2 => t("Protein (2 Felder)", "protein (2 fields)"),
        3 => t("kodierende Sequenz (3 Felder)", "coding sequence (3 fields)"),
        _ => t("Allel (4 Felder)", "allele (4 fields)"),
    }
}

/// a supported call cut to at most two fields, the form clinics work with
fn two_field(safe: &str) -> String {
    let (g, rest) = safe.split_once('*').unwrap_or((safe, ""));
    if rest.is_empty() {
        return format!("HLA-{g}");
    }
    let f: Vec<&str> = rest.split(':').take(2).collect();
    format!("HLA-{g}*{}", f.join(":"))
}

/// short report number from the result itself: the same result gives the same number
fn report_id(rep: &Value) -> String {
    let mut h: u64 = 0xcbf29ce484222325;
    for b in rep["genes"].to_string().bytes().chain(rep["input"].to_string().bytes()) {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    format!("HLA-{:08X}", (h >> 32) as u32)
}

/// Genotype List String (GL String, the exchange format of typing results): "+" joins the two copies
/// of a gene, "^" the genes; only supported fields are written
pub(crate) fn gl_string(genes: &[Value]) -> String {
    let mut loci = vec![];
    for name in CLINICAL {
        let Some(g) = genes.iter().find(|g| g["gene"] == name) else { continue };
        if !g["called"].as_bool().unwrap_or(false) || g["copies"].as_u64() == Some(0) {
            continue;
        }
        let copies = g["copies"].as_u64().unwrap_or(2).min(2) as usize;
        let als: Vec<String> = g["alleles"].as_array().map(|v| v.iter().take(copies).filter_map(|a| a["safe_call"].as_str().filter(|s| s.contains('*')).map(|s| format!("HLA-{s}"))).collect()).unwrap_or_default();
        if !als.is_empty() {
            loci.push(als.join("+"));
        }
    }
    loci.join("^")
}

/// A line that says a stretch or a repeat length could not be checked: no difference that was seen.
pub(crate) fn unchecked(x: &Value) -> bool {
    let c = x["change"].as_str().unwrap_or("");
    c.starts_with("blind") || c.starts_with("repunverified")
}

/// Sites that fit both alleles of a gene, each once. Every slot lists such a site at its own position,
/// so the same change on both slots is one difference.
pub(crate) fn either_sites<'a>(als: &[&'a Value]) -> Vec<&'a Value> {
    let mut by: std::collections::BTreeMap<&str, Vec<&Value>> = Default::default();
    for a in als {
        let mut own: std::collections::BTreeMap<&str, Vec<&Value>> = Default::default();
        for x in a["new_sites"].as_array().into_iter().flatten().filter(|x| x["either_allele"] == true && !unchecked(x)) {
            own.entry(x["change"].as_str().unwrap_or("")).or_default().push(x);
        }
        for (c, v) in own {
            let e = by.entry(c).or_default();
            if v.len() > e.len() { *e = v; }
        }
    }
    by.into_values().flatten().collect()
}

/// Only lengths of repeats outside the exons differ: the record may count them otherwise, so this is
/// named as a difference from the entry and not as a new allele.
pub(crate) fn length_only(sites: &[&Value]) -> bool {
    !sites.is_empty() && sites.iter().all(|x| x["exon"] != true && x["effect"] != "splice site"
        && (x["repeat_length"] == true || x["change"].as_str().map_or(false, |c| c.starts_with("rep"))))
}

/// what a new allele differs in, from the annotated sites: count, nearest allele, effect on the protein
fn new_allele_note(a: &Value, i: usize, t: &dyn Fn(&'static str, &'static str) -> &'static str) -> Option<String> {
    let sites: Vec<&Value> = a["new_sites"].as_array().map(|v| v.iter().filter(|x| !unchecked(x) && x["either_allele"] != true).collect()).unwrap_or_default();
    if sites.is_empty() {
        return None;
    }
    let eff: Vec<&str> = sites.iter().map(|x| x["effect"].as_str().unwrap_or("-")).collect();
    let coding = eff.iter().filter(|e| !matches!(**e, "-" | "non-coding" | "synonymous") && !e.starts_with("synonymous")).count();
    let impact = if coding > 0 {
        format!("{coding} {}", t("davon mit Folge für das Protein", "of them changing the protein"))
    } else if eff.iter().all(|e| *e != "-") {
        t("Protein unverändert", "protein unchanged").to_string()
    } else {
        t("Wirkung siehe Details", "effect in the details").to_string()
    };
    Some(format!(
        "<span class=\"warn\">{} {}: {} · {} {} {} · {impact}</span>",
        t("Allel", "Allele"),
        i + 1,
        if length_only(&sites) { t("nur Länge von Wiederholungen", "only lengths of repeats") } else { t("neues Allel", "new allele") },
        sites.len(),
        t(if sites.len() == 1 { "Abweichung zu" } else { "Abweichungen zu" }, if sites.len() == 1 { "difference from" } else { "differences from" }),
        esc(a["allele"].as_str().unwrap_or(""))
    ))
}

/// CPIC recommendation for a carrier, in one sentence, with the guideline
pub(crate) fn pgx_rec(allele: &str, t: &dyn Fn(&'static str, &'static str) -> &'static str) -> (&'static str, &'static str, &'static str) {
    match allele {
        "B*57:01" => (t("Abacavir nicht anwenden (Überempfindlichkeitsreaktion).", "Do not use abacavir (hypersensitivity reaction)."), "CPIC 2014", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3994233"),
        "B*15:02" => (t("Carbamazepin und Oxcarbazepin bei Erstgabe nicht anwenden, Phenytoin und Fosphenytoin nicht neu beginnen (SJS/TEN).", "Do not start carbamazepine or oxcarbazepine, do not start phenytoin or fosphenytoin (SJS/TEN)."), "CPIC 2017, 2020", "https://pmc.ncbi.nlm.nih.gov/articles/PMC5847474"),
        "A*31:01" => (t("Carbamazepin bei Erstgabe möglichst durch eine Alternative ersetzen; ohne Alternative engmaschig überwachen (SJS/TEN, DRESS).", "Prefer an alternative to carbamazepine when starting; without one, monitor closely (SJS/TEN, DRESS)."), "CPIC 2017", "https://pmc.ncbi.nlm.nih.gov/articles/PMC5847474"),
        "B*58:01" => (t("Allopurinol nicht anwenden (SJS/TEN, DRESS).", "Do not use allopurinol (SJS/TEN, DRESS)."), "CPIC 2015", "https://pmc.ncbi.nlm.nih.gov/articles/PMC4675696"),
        _ => ("", "CPIC", "https://cpicpgx.org/guidelines/"),
    }
}

/// drug names in the page language (the JSON carries the English names)
pub(crate) fn drugs_text(d: &str, t: &dyn Fn(&'static str, &'static str) -> &'static str) -> String {
    let mut o = d.to_string();
    for (en, de) in [("carbamazepine", "Carbamazepin"), ("oxcarbazepine", "Oxcarbazepin"), ("fosphenytoin", "Fosphenytoin"), ("phenytoin", "Phenytoin"), ("abacavir", "Abacavir"), ("allopurinol", "Allopurinol")] {
        o = o.split(", ").map(|w| if w == en { t(de, en).to_string() } else { w.to_string() }).collect::<Vec<_>>().join(", ");
    }
    o
}

/// the clinical summary: the eleven loci at two fields with group, antigen and receptor ligand
fn clinical(genes: &[Value], t: &dyn Fn(&'static str, &'static str) -> &'static str, thr: &dyn Fn(&str) -> f64) -> String {
    let empty = vec![];
    let mut rows = String::new();
    let drb345 = genes.iter().any(|g| matches!(g["gene"].as_str(), Some("DRB3" | "DRB4" | "DRB5")) && g["called"].as_bool().unwrap_or(false) && g["copies"].as_u64().unwrap_or(2) > 0);
    for name in CLINICAL {
        if name == "DRB3" && !drb345 {
            rows.push_str(&format!("<tr><td class=\"g\">{}</td><td class=\"note\" colspan=\"2\">{}</td></tr>\n", tip("HLA-DRB3/4/5", gene_info("DRB3", t)), t("keines vorhanden", "none present")));
        }
        let Some(g) = genes.iter().find(|g| g["gene"] == name) else { continue };
        let copies = g["copies"].as_u64().unwrap_or(2);
        let present = g["called"].as_bool().unwrap_or(false) && copies > 0;
        if matches!(name, "DRB3" | "DRB4" | "DRB5") {
            if !present {
                continue;
            }
        }
        let als = g["alleles"].as_array().unwrap_or(&empty);
        let mut cells = vec![];
        for k in 0..2usize {
            if !present || k >= copies as usize {
                cells.push(format!("<td class=\"note\">{}</td>", if !present && k == 0 { t("nicht vorhanden", "absent") } else if copies == 1 && k == 1 { t("– (eine Kopie)", "– (one copy)") } else { "–" }));
                continue;
            }
            let Some(a) = als.get(k) else { cells.push("<td>–</td>".into()); continue };
            let res = a["resolution"].as_u64().unwrap_or(0);
            let safe = a["safe_call"].as_str().unwrap_or("");
            let mut sub: Vec<String> = vec![];
            if res >= 2 {
                if let Some(x) = a["g_group"].as_str() { sub.push(tip(&format!("G {}", esc(x.split('*').nth(1).unwrap_or(x))), t("G-Gruppe: alle Allele mit derselben Basenfolge in den Exons der Antigen-Bindungsstelle (Exon 2 und 3 bei Klasse I, Exon 2 bei Klasse II). Für die Spenderauswahl gelten Allele einer G-Gruppe als gleich.", "G group: all alleles with the same base sequence in the exons of the antigen-binding site (exons 2 and 3 for class I, exon 2 for class II). In donor selection alleles of one G group count as equal."))); }
            }
            if let Some(x) = a["serology"].as_str() {
                let assumed = a["serology_assumed"].as_bool().unwrap_or(false);
                let txt = if assumed { t("Serologisches Antigen nach WHO, wie es Antikörpertests erkennen; in Klammern das übergeordnete (breite) Antigen. *: angenommen oder durch Experten zugeordnet, nicht serologisch getestet.", "Serological antigen after WHO, as antibody tests see it; in brackets the broad parent antigen. *: assumed or assigned by experts, not tested serologically.") } else { t("Serologisches Antigen nach WHO, wie es Antikörpertests erkennen; in Klammern das übergeordnete (breite) Antigen. Wichtig zum Abgleich mit HLA-Antikörpern.", "Serological antigen after WHO, as antibody tests see it; in brackets the broad parent antigen. Matters when comparing with HLA antibodies.") };
                sub.push(tip(&format!("{}{}", esc(x), if assumed { "*" } else { "" }), txt));
            }
            if let Some(x) = a["ligand"].as_str() { sub.push(tip(&esc(x), ligand_tip(x, a["allele"].as_str().unwrap_or(""), t))); }
            let expr = a["expression"].as_str().map(|_| {
                let last = a["allele"].as_str().unwrap_or("").chars().last().unwrap_or(' ');
                format!(" <span class=\"pos tip\" tabindex=\"0\" data-tip=\"{}\">{}</span>", t("Expressionsvariante laut Allelname: N = nicht exprimiert (Null-Allel), L = gering, S = nur sezerniert, Q = fraglich. Ein Null-Allel bildet kein Protein an der Zelloberfläche.", "Expression variant by the allele name: N = not expressed (null allele), L = low, S = secreted only, Q = questionable. A null allele makes no protein on the cell surface."), match last { 'N' => t("Null-Allel", "null allele"), 'L' => t("geringe Expression", "low expression"), 'S' => t("nur sezerniert", "secreted only"), 'Q' => t("Expression fraglich", "questionable expression"), _ => t("abweichende Expression", "aberrant expression") })
            }).unwrap_or_default();
            let call = if res == 0 { format!("<span class=\"note\">{}</span>", t("nicht bestimmt", "not determined")) } else { format!("<span class=\"call tip\" tabindex=\"0\" data-tip=\"{}\">{}</span>", esc(&allele_tech(g, a, t, thr)), esc(&two_field(safe))) };
            cells.push(format!("<td>{call}{expr}<span class=\"full\">{}</span><span class=\"full\">{}</span></td>", sub.join(" · "), tip(res_word_of(res, a["allele"].as_str().unwrap_or(""), t), res_tip(res, a["allele"].as_str().unwrap_or(""), t))));
        }
        rows.push_str(&format!("<tr><td class=\"g\">{}</td>{}</tr>\n", tip(&format!("HLA-{}", esc(name)), &gene_tech(g, t)), cells.join("")));
    }
    format!(
        "<div class=\"panel\"><table class=\"clin\"><thead><tr><th>{}</th><th>{} 1</th><th>{} 2</th></tr></thead><tbody>\n{rows}</tbody></table></div>\n<p class=\"note\">{}</p>\n",
        t("Locus", "Locus"), t("Allel", "Allele"), t("Allel", "Allele"),
        t("Zwei Felder, wie in Klinik und Spenderauswahl üblich; nur von den Reads gestützte Felder. Darunter: G-Gruppe (gleiche Sequenz der Antigen-Bindungsstelle), serologisches Antigen nach WHO (* = angenommen oder durch Experten zugeordnet, nicht serologisch getestet), Ligand der NK-Zell-Rezeptoren und die erreichte Auflösung. Die volle Auflösung steht weiter unten.",
          "Two fields, as used in clinics and donor selection; only fields the reads support. Below: G group (same sequence of the antigen-binding site), serological antigen after WHO (* = assumed or assigned by experts, not tested serologically), ligand of the natural killer cell receptors and the resolution reached. The full resolution follows further down.")
    )
}

/// method and limits in a few lines, with the validation numbers of this version
fn methods(t: &dyn Fn(&'static str, &'static str) -> &'static str) -> String {
    format!(
        "<h2>{}</h2>\n<div class=\"panel prose\"><p>{}</p><p>{}</p><p>{}</p></div>\n",
        t("Methode und Grenzen", "Method and limits"),
        t("Reads aus der Gesamtgenom-Sequenzierung werden gegen alle Allele der IPD-IMGT/HLA-Datenbank verglichen. Für jedes Gen wählt das Programm das Allelpaar, das die Reads am besten erklärt, und gibt je Allel nur die Felder an, bei denen der Vorsprung vor dem nächsten Konkurrenten eine feste, an Assemblies geprüfte Schwelle erreicht. Abweichungen, die die Reads einheitlich zeigen, werden als mögliches neues Allel gemeldet.",
          "Reads from whole-genome sequencing are compared with all alleles of the IPD-IMGT/HLA database. For each gene the program chooses the allele pair that explains the reads best and reports, per allele, only the fields where the lead over the nearest competitor reaches a fixed threshold validated on assemblies. Differences the reads show consistently are reported as a possible new allele."),
        {
            let [d, u] = &crate::report::VALIDATION;
            if t("de", "en") == "de" {
                format!("Prüfung an {} Genomen mit vollständig assemblierten Haplotypen (HPRC, 30x): zwei Felder {} von {} Allelen richtig, gesicherte vier Felder {} von {} exakt. Prüfung an {} weiteren, beim Entwickeln nicht verwendeten Genomen (HGSVC3): zwei Felder {} von {} richtig, gesicherte vier Felder {} von {} exakt.", d.samples, d.two, d.alleles, d.safe4_exact, d.safe4, u.samples, u.two, u.alleles, u.safe4_exact, u.safe4)
            } else {
                format!("Validation on {} genomes with fully assembled haplotypes (HPRC, 30x): two fields right for {} of {} alleles, supported four fields exact for {} of {}. Validation on {} further genomes not used during development (HGSVC3): two fields right for {} of {}, supported four fields exact for {} of {}.", d.samples, d.two, d.alleles, d.safe4_exact, d.safe4, u.samples, u.two, u.alleles, u.safe4_exact, u.safe4)
            }
        },
        t("Grenzen kurzer Reads: Welche Allele verschiedener Gene auf demselben Chromosom liegen (Haplotyp), lässt sich nicht bestimmen. Die Länge langer Einzelbasen-Läufe und Wiederholungen ist nicht messbar; Strecken ohne eindeutig zuordenbare Reads bleiben ungeprüft. Ob ein Allel exprimiert wird, folgt nur aus dem Namen in der Datenbank. Neue Allele sollten mit langen Reads oder Sanger-Sequenzierung bestätigt werden.",
          "Limits of short reads: which alleles of different genes lie on the same chromosome (haplotype) cannot be determined. The length of long single-base runs and repeats cannot be measured; stretches without uniquely placed reads stay unchecked. Whether an allele is expressed follows only from its name in the database. New alleles should be confirmed with long reads or Sanger sequencing.")
    )
}

/// round axis values from 0 up to at least top: steps of 1, 2 or 5 times a power of ten
fn ticks(top: f64) -> Vec<f64> {
    let raw = (top / 4.0).max(1e-9);
    let p = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= raw).unwrap();
    let mut v: Vec<f64> = (0..).map(|i| i as f64 * step).take_while(|v| *v < top + step).collect();
    v.truncate(v.len().max(2));
    v
}

/// one box of a box plot at x (centre) with width w, from the five values of details::tukey:
/// whiskers to the furthest value within 1.5 x the box, box 25 % to 75 %, line at the median
fn boxmark(x: f64, w: f64, q: &Value, y: &dyn Fn(f64) -> f64, cls: &str) -> String {
    let v: Vec<f64> = q.as_array().map(|a| a.iter().map(|x| x.as_f64().unwrap_or(0.0)).collect()).unwrap_or_default();
    if v.len() != 5 {
        return String::new();
    }
    let (x0, hw) = (x - w / 2.0, w / 2.0);
    format!(
        "<g class=\"bx {cls}\"><line class=\"wh\" x1=\"{x:.1}\" y1=\"{:.1}\" x2=\"{x:.1}\" y2=\"{:.1}\"/><line class=\"wh\" x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/><line class=\"wh\" x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/><rect class=\"bb\" x=\"{x0:.1}\" y=\"{:.1}\" width=\"{w:.1}\" height=\"{:.1}\" rx=\"2\"/><line class=\"md\" x1=\"{x0:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/></g>",
        y(v[0]), y(v[4]),
        x - hw / 2.0, y(v[0]), x + hw / 2.0, y(v[0]),
        x - hw / 2.0, y(v[4]), x + hw / 2.0, y(v[4]),
        y(v[3]), (y(v[1]) - y(v[3])).max(1.0),
        y(v[2]), x0 + w, y(v[2])
    )
}

/// box plots of the reads per exon position of each called allele (PREFIX.details.json), one
/// column per gene: allele 1 gold, allele 2 grey, one gold box when both copies carry the same allele
fn depth_plot(det: &Value, genes: &[&str], de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let empty = vec![];
    let rows = det["exon_depth"].as_array().unwrap_or(&empty);
    let cols: Vec<(&str, Vec<&Value>)> = genes.iter().map(|g| (*g, rows.iter().filter(|r| r["gene"] == *g && r["box"].is_array()).collect::<Vec<_>>())).filter(|(_, v)| !v.is_empty()).collect();
    if cols.is_empty() {
        return String::new();
    }
    let top = cols.iter().flat_map(|(_, v)| v.iter().filter_map(|r| r["box"][4].as_f64())).fold(1.0, f64::max);
    let tk = ticks(top);
    let ymax = *tk.last().unwrap();
    let (w, l, r, tp, b) = (940.0, 58.0, 8.0, 12.0, 52.0);
    let h = 258.0;
    let (pw, ph) = (w - l - r, h - tp - b - 8.0);
    let y = |v: f64| tp + ph * (1.0 - v / ymax);
    let step = pw / cols.len() as f64;
    let bw = (step * 0.3).min(22.0);
    let mut s = format!("<svg class=\"dep\" viewBox=\"0 0 {w} {h}\" width=\"{w}\" role=\"img\" aria-label=\"{}\">", t("Reads je Exon-Position je Allel", "Reads per exon position per allele"));
    for v in &tk {
        s.push_str(&format!("<line class=\"grid\" x1=\"{l}\" y1=\"{0:.1}\" x2=\"{1}\" y2=\"{0:.1}\"/><line class=\"axl\" x1=\"{2}\" y1=\"{0:.1}\" x2=\"{l}\" y2=\"{0:.1}\"/><text x=\"{3}\" y=\"{4:.1}\" text-anchor=\"end\">{v}</text>", y(*v), l + pw, l - 4.0, l - 8.0, y(*v) + 4.0));
    }
    s.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{tp}\" x2=\"{l}\" y2=\"{:.1}\"/><line class=\"axl\" x1=\"{l}\" y1=\"{0:.1}\" x2=\"{1}\" y2=\"{0:.1}\"/>", tp + ph, l + pw));
    s.push_str(&format!("<text class=\"axt\" transform=\"translate(12 {:.1}) rotate(-90)\" text-anchor=\"middle\">{}</text>", tp + ph / 2.0, t("READS JE EXON-POSITION", "READS PER EXON POSITION")));
    for (i, (g, v)) in cols.iter().enumerate() {
        let cx = l + (i as f64 + 0.5) * step;
        let both = v.len() == 1 || v.iter().any(|r| r["both_slots"] == true);
        for r in v.iter() {
            let slot = r["slot"].as_u64().unwrap_or(1);
            let x = if both { cx } else if slot == 1 { cx - bw * 0.6 } else { cx + bw * 0.6 };
            let q: Vec<String> = (0..5).map(|k| format!("{}", r["box"][k].as_f64().unwrap_or(0.0))).collect();
            let al = r["allele"].as_str().unwrap_or("");
            let tip = if de {
                format!("{al}{} · {} Exon-Positionen · Median {} Reads · Kasten {}–{} · Antennen {}–{} · {} außerhalb der Antennen", if both { " (beide Kopien)" } else { "" }, r["n"], q[2], q[1], q[3], q[0], q[4], r["outside"]).replace('.', ",").replace("HLA-", "HLA-")
            } else {
                format!("{al}{} · {} exon positions · median {} reads · box {}–{} · whiskers {}–{} · {} outside the whiskers", if both { " (both copies)" } else { "" }, r["n"], q[2], q[1], q[3], q[0], q[4], r["outside"])
            };
            s.push_str(&format!("<g><title>{}</title>{}</g>", esc(&tip), boxmark(x, bw, &r["box"], &y, if slot == 1 || both { "s1" } else { "s2" })));
            if both {
                break;
            }
        }
        let ns: Vec<String> = v.iter().take(if both { 1 } else { 2 }).map(|r| r["n"].to_string()).collect();
        let ns = if ns.len() == 2 && ns[0] == ns[1] { vec![ns[0].clone()] } else { ns };
        s.push_str(&format!("<text class=\"gl\" x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text><text x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">n={}</text>", tp + ph + 17.0, esc(g), tp + ph + 32.0, ns.join("/")));
    }
    s.push_str(&format!("<text class=\"axt\" x=\"{:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text></svg>", l + pw / 2.0, h - 3.0, t("GEN (HLA-…)", "GENE (HLA-…)")));
    s
}

/// the figure with its key and caption, for the genes given
fn depth_section(det: &Value, genes: &[&str], title: &str, de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let fig = depth_plot(det, genes, de);
    if fig.is_empty() {
        return String::new();
    }
    format!(
        "<h2>{}</h2>\n<div class=\"panel\">{fig}<div class=\"dk\"><span><i class=\"s1\"></i>{}</span><span><i class=\"s2\"></i>{}</span><span>{}</span></div><p class=\"note\">{}</p></div>\n",
        esc(title),
        t("Allel 1 (oder beide Kopien gleich)", "allele 1 (or both copies the same)"),
        t("Allel 2", "allele 2"),
        t("Kasten 25–75 %, Strich Median, Antennen bis zum äußersten Wert innerhalb 1,5 × Kastenlänge; n = Exon-Positionen", "box 25–75 %, line median, whiskers to the furthest value within 1.5 × the box length; n = exon positions"),
        t(
            "Wie viele Reads jede Position der Exons des gerufenen Allels abdecken, aus dem Schritt, der neue Stellen sucht. Die Lage der Kästen zeigt, wie dicht die Typisierung belegt ist: Ein neues Allel braucht dort fünf Reads bei üblicher Tiefe, weniger bei dünner Abdeckung. Zwei ungleich hohe Kästen eines Gens heißen, dass ein Allel weniger Reads bekommt, etwa weil es der Datenbank ferner liegt.",
            "How many reads cover each position in the exons of the called allele, from the step that searches new sites. Where the boxes lie shows how densely the typing is supported: a new allele needs five reads there at the usual depth, fewer where coverage is thin. Two boxes of unequal height in one gene mean that one allele receives fewer reads, for example because it lies further from the database."
        )
    )
}

fn class_of(g: &str) -> u8 {
    match g {
        "A" | "B" | "C" => 0,
        "E" | "F" | "G" => 2,
        "H" | "J" | "K" | "L" | "V" | "Y" => 3,
        "MICA" | "MICB" | "TAP1" | "TAP2" | "HFE" => 4,
        _ if g.starts_with('D') => 1,
        _ => 4,
    }
}

/// the page holds the result in German and in English; a switch at the top shows one of them,
/// the default follows HLA_WGS_LANG / LANG
#[cfg(test)]
pub fn render(rep: &Value, sample: &str) -> String {
    render_with(rep, sample, None)
}

/// the result page; `kir`: the receptor-ligand pairs of `hla-wgs kir-ligands` for this result
#[cfg(test)]
pub fn render_with(rep: &Value, sample: &str, kir: Option<&Value>) -> String {
    render_full(rep, sample, kir, None, &RunInput::default())
}

/// what the head of the page says about the input besides the file names: the assembly of a
/// BAM/CRAM and the reference FASTA given for a CRAM. Not in PREFIX.json (schema genome.hla.v1
/// stays as it is): taken from the running program, else from the run log PREFIX.log.jsonl.
#[derive(Default, Debug, PartialEq)]
pub struct RunInput {
    pub assembly: Option<String>,
    pub reference: Option<String>,
}

impl RunInput {
    pub fn load(prefix: &str) -> RunInput {
        let mut r = RunInput::from_log(&std::fs::read_to_string(format!("{prefix}.log.jsonl")).unwrap_or_default());
        if let Some(a) = crate::bamin::ASSEMBLY.get() {
            r.assembly = Some(a.to_string());
        }
        if let Some(f) = crate::output::REFERENCE.get() {
            r.reference = Some(f.clone());
        }
        r
    }

    /// the header (input type, command, inputs) and the decision on the assembly of the run log
    pub fn from_log(log: &str) -> RunInput {
        let mut r = RunInput::default();
        for v in log.lines().filter_map(|l| serde_json::from_str::<Value>(l).ok()) {
            match v["kind"].as_str() {
                Some("header") => {
                    // the run reads the FASTA only for a CRAM; it is the input after the CRAM (command: hla-wgs,
                    // hladb.json.gz, panel.fa, input, ...)
                    let cram = v["parameters"]["input_type"] == "BAM/CRAM" && v["command"][3].as_str().map_or(false, |c| c.to_ascii_lowercase().ends_with(".cram"));
                    r.reference = if cram { v["inputs"][1]["name"].as_str().filter(|n| !n.is_empty()).map(str::to_string) } else { None };
                }
                Some("decision") if v["subject"] == "assembly" => r.assembly = v["decision"].as_str().map(str::to_string),
                _ => {}
            }
        }
        r
    }
}

/// the result page with the box plots of PREFIX.details.json, when there is one
pub fn render_full(rep: &Value, sample: &str, kir: Option<&Value>, det: Option<&Value>, inp: &RunInput) -> String {
    // every printed page names the sample and the report number, so a loose sheet can be assigned
    let foot = format!("{sample} · {} · hla-wgs · RUO", report_id(rep)).replace('\\', "").replace('\'', "\\'");
    let css = CSS.replace("F400", &b64(FONT400)).replace("F500", &b64(FONT500)) + &format!("@page{{@bottom-left{{content:'{foot}'}}}}");
    let de = german();
    let first = if de { "de" } else { "en" };
    format!(
        "<!DOCTYPE html>\n<html lang=\"{first}\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\n<title>hla-wgs · {}</title>\n<style>{css}</style></head><body>\n<input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-de\" aria-label=\"Deutsch\"{}><input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-en\" aria-label=\"English\"{}><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-r\" aria-label=\"Ergebnis / Result\" checked><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-d\" aria-label=\"Details\">\n<header class=\"bar\"><div class=\"bar-in\"><div class=\"brand\">PJ Labs <i>·</i> hla-wgs</div><nav class=\"lang seg\"><label for=\"L-de\">Deutsch</label><label for=\"L-en\">English</label></nav></div></header>\n<main lang=\"de\" class=\"l-de\">\n{}</main>\n<main lang=\"en\" class=\"l-en\">\n{}</main>\n<script>\nconst L=document.getElementById('L-de'),E=document.getElementById('L-en');\ntry{{const s=localStorage.getItem('hla-wgs-lang');if(s==='de')L.checked=true;if(s==='en')E.checked=true}}catch(e){{}}\nfunction lang(){{const l=L.checked?'de':'en';document.documentElement.lang=l;try{{localStorage.setItem('hla-wgs-lang',l)}}catch(e){{}}}}\n[L,E].forEach(x=>x.addEventListener('change',lang));lang();\ndocument.querySelectorAll('#T-r,#T-d').forEach(x=>x.addEventListener('change',()=>scrollTo(0,0)));\nconst tt=document.createElement('div');tt.id='tt';tt.setAttribute('role','tooltip');document.body.appendChild(tt);let cur=null;\nfunction showT(el){{cur=el;tt.textContent=el.dataset.tip;tt.classList.add('on');const r=el.getBoundingClientRect(),w=tt.offsetWidth,h=tt.offsetHeight;let x=Math.min(Math.max(8,r.left),innerWidth-w-8),y=r.bottom+8;if(y+h>innerHeight-8)y=Math.max(8,r.top-h-8);tt.style.left=x+'px';tt.style.top=y+'px'}}\nfunction hideT(){{cur=null;tt.classList.remove('on')}}\ndocument.addEventListener('pointerover',e=>{{if(e.pointerType!=='mouse')return;const el=e.target.closest('[data-tip]');if(el&&el!==cur)showT(el);else if(!el&&cur)hideT()}});\ndocument.addEventListener('focusin',e=>{{const el=e.target.closest('[data-tip]');if(el)showT(el)}});document.addEventListener('focusout',hideT);\ndocument.addEventListener('click',e=>{{const el=e.target.closest('[data-tip]');if(el&&el.tagName!=='A')showT(el);else if(!el)hideT()}});\naddEventListener('scroll',hideT,{{passive:true}});addEventListener('keydown',e=>{{if(e.key==='Escape')hideT()}});\ndocument.querySelectorAll('button.copy').forEach(b=>b.addEventListener('click',()=>{{const c=document.getElementById(b.dataset.copy);if(c&&navigator.clipboard)navigator.clipboard.writeText(c.textContent).then(()=>{{const o=b.textContent;b.textContent='✓';setTimeout(()=>b.textContent=o,1200)}})}}));\naddEventListener('beforeprint',()=>document.querySelectorAll('details').forEach(d=>d.open=true));\n</script></body></html>\n",
        esc(sample),
        if first == "de" { " checked" } else { "" },
        if first == "en" { " checked" } else { "" },
        render_one(rep, sample, true, kir, det, inp),
        render_one(rep, sample, false, kir, det, inp)
    )
}

/// the section with the KIR receptor-ligand pairs (`hla-wgs kir-ligands`, schema
/// hla-wgs.kir-ligands.v1): the same values as PREFIX.kir-ligands.json, nothing derived here
fn kir_section(k: &Value, t: &dyn Fn(&'static str, &'static str) -> &'static str) -> String {
    let s = |v: &Value| esc(v.as_str().unwrap_or(""));
    let kind = |x: &str| match x {
        "inhibitory" => t("hemmend", "inhibitory"),
        "activating" => t("aktivierend", "activating"),
        _ => "",
    };
    let strength = |x: &str| match x {
        "strong" => t("stark", "strong"),
        "weak" => t("schwach", "weak"),
        "subtype-dependent" => t("abhängig vom Subtyp", "subtype-dependent"),
        "peptide-dependent" => t("abhängig vom Peptid", "peptide-dependent"),
        _ => "",
    };
    let state = |x: &str| match x {
        "receptor and ligand" => t("Rezeptor und Ligand", "receptor and ligand"),
        "receptor without ligand" => t("Rezeptor ohne Ligand", "receptor without ligand"),
        "receptor, ligand unknown" => t("Rezeptor, Ligand nicht bestimmbar", "receptor, ligand unknown"),
        "ligand without receptor" => t("Ligand ohne Rezeptor", "ligand without receptor"),
        "neither" => t("keines von beiden", "neither"),
        "no receptor, ligand unknown" => t("kein Rezeptor, Ligand nicht bestimmbar", "no receptor, ligand unknown"),
        _ => "",
    };
    let mut rows = String::new();
    let mut unsure = false;
    for p in k["pairs"].as_array().into_iter().flatten() {
        let la: Vec<String> = p["ligand_alleles"].as_array().into_iter().flatten().filter_map(|x| x.as_str()).map(two_field).map(|x| esc(&x)).collect();
        let mark = if p["receptor_copy_number_certain"] == false {
            unsure = true;
            "<sup>?</sup>"
        } else {
            ""
        };
        rows += &format!(
            "<tr><td><b>{}</b> <span class=\"note\">{}</span></td><td>{} <span class=\"note\">{}</span></td><td>{}{mark}</td><td class=\"hide\">{}</td><td>{}</td></tr>\n",
            s(&p["receptor"]), kind(p["kind"].as_str().unwrap_or("")), s(&p["ligand"]), strength(p["strength"].as_str().unwrap_or("")), p["receptor_copies"].as_u64().unwrap_or(0),
            if la.is_empty() { "-".to_string() } else { la.join(", ") }, state(p["state"].as_str().unwrap_or(""))
        );
    }
    let list = |key: &str| {
        let v: Vec<String> = k[key].as_array().into_iter().flatten().filter_map(|x| x.as_str()).map(esc).collect();
        if v.is_empty() { "-".to_string() } else { v.join(", ") }
    };
    let b21 = match k["hla_b_m21"].as_str().unwrap_or("") {
        "unknown" | "" => t("nicht bestimmbar", "unknown").to_string(),
        x => esc(x),
    };
    let mut h = format!(
        "<h2>{}</h2>\n<div class=\"panel\"><table><thead><tr><th>{}</th><th>{}</th><th>{}</th><th class=\"hide\">{}</th><th>{}</th></tr></thead><tbody>\n{rows}</tbody></table></div>\n",
        t("NK-Zell-Rezeptoren (KIR) und ihre HLA-Liganden", "Natural killer cell receptors (KIR) and their HLA ligands"),
        t("Rezeptor", "Receptor"), t("Ligand, Bindung", "Ligand, binding"), t("Kopien", "Copies"), t("HLA-Allele mit dem Liganden", "HLA alleles with the ligand"), t("Zustand", "State")
    );
    h += &format!(
        "<div class=\"panel prose\"><p>{}: <b>{}</b><br>{}: <b>{}</b><br>{}: <b>{}</b><br>{}: <b>{b21}</b></p></div>\n",
        t("Hemmende KIR mit starkem Liganden", "Inhibitory KIR with a strong ligand"), list("inhibitory_kir_with_strong_ligand"),
        t("Hemmende KIR ohne starken Liganden", "Inhibitory KIR without a strong ligand"), list("inhibitory_kir_without_strong_ligand"),
        t("Hemmende KIR, Ligand nicht bestimmbar", "Inhibitory KIR, ligand unknown"), list("inhibitory_kir_ligand_unknown"),
        t("HLA-B Position -21 (M: Leader-Peptid für HLA-E und NKG2A)", "HLA-B position -21 (M: leader peptide for HLA-E and NKG2A)")
    );
    if k["samples_differ"] == true {
        h += &format!("<p class=\"note\"><b>{}</b> {} / {}</p>\n", t("Achtung: Die beiden Ergebnisse nennen verschiedene Proben:", "Warning: the two results name different samples:"), s(&k["hla_sample"]), s(&k["kir_sample"]));
    }
    if unsure {
        h += &format!("<p class=\"note\"><sup>?</sup> {}</p>\n", t(
            "kir-wgs nennt die Kopienzahl dieses Gens nicht sicher (Angabe aus dem kir-wgs-Ergebnis). Für das Paar zählt nur, ob mindestens eine Kopie gemeldet ist.",
            "kir-wgs does not call the copy number of this gene certain (taken from the kir-wgs result). For the pair only the report of at least one copy counts."
        ));
    }
    h += &format!(
        "<p class=\"note\">{} kir-wgs {}{}. {}</p>\n",
        t("Zusammengeführt mit dem Ergebnis von", "Joined with the result of"), s(&k["kir_version"]),
        k["kir_sample"].as_str().map(|x| format!(" ({})", esc(x))).unwrap_or_default(),
        t(
            "Ein Rezeptor zählt, wenn kir-wgs mindestens eine Kopie des Gens meldet; ein Ligand, wenn das HLA-Allel auf zwei Felder gesichert ist. Wie stark die Bindung ist, hängt zusätzlich von den Subtypen und vom gebundenen Peptid ab. KIR3DS1, KIR2DL4 und KIR2DS4 sind nicht aufgeführt. Paare nach Pende et al. 2019 (Front Immunol 10:1179); Position -21 nach Horowitz et al. 2016 (Sci Immunol 1:eaag1672). In der Prüfung gegen die Assemblies von 165 Genomen stimmten 1462 Paar-Aussagen, 13 blieben offen, 8 waren falsch (jeweils ein von kir-wgs übersehenes KIR-Gen), 2 ließen sich nicht prüfen. Nur für die Forschung.",
            "A receptor counts when kir-wgs reports at least one copy of the gene; a ligand when the HLA allele is certain to two fields. How strong the binding is also depends on the subtypes and on the bound peptide. KIR3DS1, KIR2DL4 and KIR2DS4 are not listed. Pairs after Pende et al. 2019 (Front Immunol 10:1179); position -21 after Horowitz et al. 2016 (Sci Immunol 1:eaag1672). Against the assemblies of 165 genomes 1462 pair statements agreed, 13 stayed open, 8 were wrong (each a KIR gene that kir-wgs missed), 2 could not be checked. Research use only."
        )
    );
    h
}

fn render_one(rep: &Value, sample: &str, de: bool, kir: Option<&Value>, det: Option<&Value>, inp: &RunInput) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let version = rep["version"].as_str().unwrap_or("");
    let now = rep["analysis_time"].as_u64().unwrap_or_else(|| std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0));
    let (y, m, d) = date(now);
    let day = if de { format!("{d:02}.{m:02}.{y}") } else { format!("{y}-{m:02}-{d:02}") };
    let empty = vec![];
    let genes = rep["genes"].as_array().unwrap_or(&empty);

    let (mut n_alleles, mut n4, mut n_new) = (0, 0, 0);
    let mut details = String::new();
    // JSON of 1.1 runs before the key "4_01" existed: the run used the threshold of 1 for a fourth field 01
    // if any allele holds such a field with a lead below the general threshold
    let f401_seen = rep["genes"].as_array().map_or(false, |gs| {
        gs.iter().flat_map(|g| g["alleles"].as_array().cloned().unwrap_or_default()).any(|a| {
            let f4 = a["allele"].as_str().and_then(|x| x.split('*').nth(1)).and_then(|x| x.split(':').nth(3)).map_or(false, |x| x == "01");
            f4 && a["resolution"].as_u64().unwrap_or(0) >= 4 && a["margin"]["4"].as_f64().map_or(false, |m| m < rep["thresholds"]["4"].as_f64().unwrap_or(4.0))
        })
    });
    let thr = |k: &str| match rep["thresholds"][k].as_f64() {
        Some(v) => v,
        None if k == "4_01" && f401_seen && rep["thresholds"].get("4_01").is_none() => 1.0,
        None => 0.0,
    };
    let f1 = |v: &Value| v.as_f64().map(|x| format!("{x:.1}")).unwrap_or_else(|| "–".to_string());
    let mut rows = String::new();
    let mut rrows = String::new();
    let mut last = 9u8;
    let names = [
        t("Klasse I", "Class I"),
        t("Klasse II", "Class II"),
        t("Klasse I, nicht klassisch", "Class I, non-classical"),
        t("Pseudogene", "Pseudogenes"),
        t("Weitere Gene", "Other genes"),
    ];
    let mut order: Vec<&Value> = genes.iter().collect();
    order.sort_by_key(|g| class_of(g["gene"].as_str().unwrap_or("")));
    for g in order {
        let name = g["gene"].as_str().unwrap_or("");
        let c = class_of(name);
        if c != last {
            let tgt = if c >= 2 { &mut rrows } else { &mut rows };
            tgt.push_str(&format!("<tr class=\"cls\"><td colspan=\"5\">{}</td></tr>\n", names[c as usize]));
            last = c;
        }
        let copies = g["copies"].as_u64().unwrap_or(2);
        let als = g["alleles"].as_array().unwrap_or(&empty);
        let called = g["called"].as_bool().unwrap_or(false);
        let mut cells = [String::from("<td class=\"note\">–</td>"), String::from("<td class=\"note\">–</td>")];
        let mut dots = String::new();
        let mut notes: Vec<String> = vec![];
        if copies == 0 && g.get("copies").is_some() {
            notes.push(t("Gen auf keinem Chromosom vorhanden", "gene present on neither chromosome").to_string());
        } else if !called {
            notes.push(t("kein Ergebnis", "no result").to_string());
        } else {
            // sites: a site flagged "either" could belong to either copy; it is one finding for the
            // gene, not one per allele. Blind stretches are reported once, with their length.
            let sites_of = |a: &Value| -> Vec<(i64, String, bool)> {
                a["new_sites"].as_array().map(|v| v.iter().map(|x| (x["pos"].as_i64().unwrap_or(-1), x["change"].as_str().unwrap_or("").to_string(), x["either_allele"].as_bool().unwrap_or(false))).collect()).unwrap_or_default()
            };
            let used: Vec<&Value> = als.iter().take(copies.min(2) as usize).collect();
            let either = either_sites(&used);
            let blind = used.iter().flat_map(|a| sites_of(a)).filter_map(|x| x.1.strip_prefix("blind").and_then(|b| b.trim_end_matches("bp").parse::<u64>().ok())).max();
            let mut gene_new = false;
            for (i, a) in als.iter().take(copies.min(2) as usize).enumerate() {
                let safe = a["safe_call"].as_str().unwrap_or("");
                let full = a["allele"].as_str().unwrap_or("");
                let res = a["resolution"].as_u64().unwrap_or(0);
                n_alleles += 1;
                if res >= 4 {
                    n4 += 1;
                }
                let _ = safe;
                cells[i] = format!("<td><span class=\"tip\" tabindex=\"0\" data-tip=\"{}\">{}</span></td>", esc(&allele_tech(g, a, &t, &thr)), name_html(full, res));
                dots.push_str(&format!("<div class=\"d tip\" tabindex=\"0\" data-tip=\"{}\">", esc(&format!("{}: {}", res_word_of(res, full, &t), res_tip(res, full, &t)))));
                for k in 1..=4 {
                    dots.push_str(if k <= res { "<i class=\"f on\"></i>" } else { "<i class=\"f\"></i>" });
                }
                dots.push_str(&format!(" <span class=\"rw\">{res}/4</span></div>"));
                if let Some(x) = a["expression"].as_str() {
                    notes.push(format!("<span class=\"pos\">{}: {}</span>", esc(full), esc(x)));
                }
                if let Some(n) = new_allele_note(a, i, &t) {
                    gene_new = true;
                    notes.push(n);
                }
                if let Some(x) = a["renamed_from"].as_str() {
                    notes.push(format!("{} {}", t("mit Varianten benannt, Ausgang", "named with its variants, from"), esc(x)));
                }
            }
            if !either.is_empty() {
                gene_new = true;
                notes.push(format!(
                    "<span class=\"warn\">{} {}</span>",
                    either.len(),
                    t("abweichende Stelle(n), keiner der beiden Kopien sicher zuzuordnen", "differing site(s) that cannot be assigned to either copy")
                ));
            }
            if gene_new {
                n_new += 1;
            }
            if let Some(b) = blind {
                notes.push(format!(
                    "{b} {}",
                    t("bp ohne eindeutig zuordenbare Reads (ähnliche Gene, Wiederholungen): dort ist das Allel nicht prüfbar", "bp without uniquely placed reads (similar genes, repeats): the allele cannot be checked there")
                ));
            }
            if copies == 1 {
                notes.push(t("eine Kopie", "one copy").to_string());
            } else if als.len() >= 2 && als[0]["allele"] == als[1]["allele"] {
                notes.push(t("beide Kopien gleich", "both copies alike").to_string());
            } else if als.len() >= 2 && als[0]["safe_call"] == als[1]["safe_call"] {
                notes.push(t("beide Kopien auf den gesicherten Feldern gleich", "both copies alike on the supported fields").to_string());
            }
        }
        details.push_str(&gene_details(g, &t, &thr, &f1));
        (if c >= 2 { &mut rrows } else { &mut rows }).push_str(&format!(
            "<tr><td class=\"g\">{}</td>{}{}<td>{dots}</td><td class=\"note hide\">{}</td></tr>\n",
            tip(&esc(name), &gene_tech(g, &t)),
            cells[0],
            cells[1],
            notes.join("<br>")
        ));
    }

    let mut pgx = String::new();
    let mut carriers = 0;
    for p in rep["pharmacogenetic_alleles"].as_array().unwrap_or(&empty) {
        let n = p["copies"].as_u64().unwrap_or(0);
        let certain = p["certain"].as_bool().unwrap_or(false);
        let state = match (n, certain) {
            (0, true) => t("negativ", "negative").to_string(),
            (0, false) => format!("<span class=\"warn\">{}</span>", t("nicht sicher beurteilbar", "cannot be judged with certainty")),
            (n, c) => {
                carriers += 1;
                format!("<span class=\"pos\">{} ({}){}</span>", t("positiv", "positive"), if n >= 2 { t("homozygot", "homozygous") } else { t("heterozygot", "heterozygous") }, if c { "" } else { t(", unsicher", ", uncertain") })
            }
        };
        let al = p["allele"].as_str().unwrap_or("");
        let (rec, gl, url) = pgx_rec(al, &t);
        let advice = match (n, certain) {
            (0, true) => t("keine Einschränkung aus dieser Leitlinie", "no restriction from this guideline").to_string(),
            (0, false) => t("Bestätigung durch ein HLA-Labor nötig", "confirmation by an HLA laboratory needed").to_string(),
            _ => format!("<span class=\"pos\">{}</span>", esc(rec)),
        };
        let state = tip(&state, &format!("{}: {n} · {}: {} · {}", t("Kopien des Allels", "copies of the allele"), t("auf zwei Feldern gesichert", "certain at two fields"), if certain { t("ja", "yes") } else { t("nein", "no") }, t("Gezählt werden die gesicherten Rufe dieses Gens; ein Allel ist erst ab zwei gesicherten Feldern sicher bestimmt.", "The certain calls of this gene are counted; an allele is determined only from two certain fields.")));
        pgx.push_str(&format!(
            "<tr><td class=\"g\">HLA-{}</td><td>{state}</td><td>{}</td><td>{advice}</td><td class=\"note hide\"><a class=\"tip\" data-tip=\"{}\" href=\"{url}\">{gl}</a></td></tr>\n",
            esc(al),
            esc(&drugs_text(p["drugs"].as_str().unwrap_or(""), &t)),
            esc(&format!("{} {gl} · {url}", t("Leitlinie des Clinical Pharmacogenetics Implementation Consortium,", "Guideline of the Clinical Pharmacogenetics Implementation Consortium,")))
        ));
    }

    // the example for the figure: an allele of this sample with four fields of which not all are supported
    // (shows both kinds), else the first with four fields
    let all: Vec<(String, u64, Value)> = genes.iter().filter(|g| g["copies"].as_u64().unwrap_or(2) > 0).flat_map(|g| g["alleles"].as_array().cloned().unwrap_or_default()).map(|a| (a["allele"].as_str().unwrap_or("").to_string(), a["resolution"].as_u64().unwrap_or(0), a)).filter(|(n, _, _)| n.split(':').count() == 4).collect();
    let example = all.iter().find(|(_, r, _)| *r == 3).or(all.first()).cloned().unwrap_or_else(|| ("A*02:01:01:01".to_string(), 4, Value::Null));
    let mut h = String::with_capacity(32_000);
    h.push_str(&format!(
        "{}",
        ""
    ));
    h.push_str(&format!("<div class=\"ruo\">{}</div>\n", t(
        "Nur für Forschung (RUO). Kein medizinischer Befund und kein Medizinprodukt.",
        "Research use only (RUO). Not a medical report and not a medical device."
    )));
    h.push_str(&format!(
        "<div class=\"eyebrow\">{}</div><h1>{}</h1>\n",
        t("HLA-Typisierung aus dem Genom", "HLA typing from the genome"),
        esc(sample)
    ));
    // report head as in a laboratory: what was analysed, with what, and how well
    let depth = rep["depth_estimate"].as_f64();
    let mask = rep["repeat_mask"].as_bool().unwrap_or(true);
    let clin_ok = CLINICAL.iter().filter(|c| !matches!(**c, "DRB3" | "DRB4" | "DRB5")).all(|c| genes.iter().any(|g| g["gene"] == *c && g["called"].as_bool().unwrap_or(false)));
    let mut limits: Vec<&str> = vec![];
    if depth.map_or(false, |d| d < 18.0) { limits.push(t("geringe Tiefe", "low depth")); }
    if !mask { limits.push(t("ohne Wiederholungsmaske", "without repeat mask")); }
    if !rep["groups_loaded"].as_bool().unwrap_or(true) { limits.push(t("ohne G/P-Gruppen", "without G/P groups")); }
    if !clin_ok { limits.push(t("klinischer Locus ohne Ergebnis", "clinical locus without result")); }
    let qc = if limits.is_empty() { format!("<span class=\"ok\">{}</span>", t("bestanden", "passed")) } else { format!("<span class=\"warn\">{}: {}</span>", t("eingeschränkt", "limited"), limits.join(", ")) };
    // FILE · ASSEMBLY · reference: built in (or the name of the FASTA given for a CRAM), as in all
    // PJ Labs tools; hla-wgs maps the reads to its own panel, so a GRCh37 input is not converted
    let files = rep["input"].as_array().map(|v| v.iter().filter_map(|x| x.as_str()).map(esc).collect::<Vec<_>>().join(", ")).filter(|x| !x.is_empty()).unwrap_or_else(|| "–".into());
    let mut input = vec![files];
    input.extend(inp.assembly.as_deref().map(esc));
    input.push(format!("{}: {}", t("Referenz", "reference"), inp.reference.as_deref().map(esc).unwrap_or_else(|| t("eingebaut", "built&nbsp;in").to_string())));
    let input = nw_join(&input);
    let yesno = |b: bool| if b { t("geladen", "loaded") } else { t("fehlt", "missing") };
    let th = |k: &str| rep["thresholds"][k].as_f64().unwrap_or(0.0);
    let kv: Vec<(&str, String, String)> = vec![
        (t("Probe", "Sample"), esc(sample), t("Name der Probe, aus dem Namen der Ausgabedateien.", "Name of the sample, from the name of the output files.").to_string()),
        (t("Berichtsnummer", "Report number"), report_id(rep), t("Prüfsumme (FNV-1a) über alle Ergebnisse und die Namen der Eingabedateien: gleiches Ergebnis, gleiche Nummer; jede Änderung ergibt eine andere.", "Checksum (FNV-1a) over all results and the names of the input files: same result, same number; any change gives another.").to_string()),
        (t("Eingabe", "Input"), input, t("Eingabedateien ohne Ordner: FASTQ-Paar oder BAM/CRAM. Bei BAM/CRAM die Assembly, erkannt an der Länge von chr6 im Dateikopf; die Reads werden gegen das eigene Panel ausgerichtet, nichts wird umgerechnet. Referenz eingebaut: ein CRAM wird mit dem im Programm eingebauten Stück von GRCh38 bzw. GRCh37 gelesen; sonst steht hier die übergebene FASTA.", "Input files without folders: FASTQ pair or BAM/CRAM. For BAM/CRAM the assembly, recognised by the length of chr6 in the file header; the reads are aligned to the program's own panel, nothing is converted. Reference built in: a CRAM is read with the part of GRCh38 or GRCh37 built into the program; otherwise the FASTA given is named here.").to_string()),
        (t("Analyse", "Analysis"), day.clone(), t("Datum des Laufs (UTC).", "Date of the run (UTC).").to_string()),
        (t("Programm", "Software"), format!("hla-wgs {}", esc(version)), format!("hla-wgs {} · {}: {:.0} / {:.0} / {:.0} ({}) · DOI {DOI}", version, t("Schwellen für Feld 2 / 3 / 4", "thresholds for field 2 / 3 / 4"), th("2"), th("3"), th("4"), t("Log-Likelihood-Vorsprung vor dem nächsten Allel, das sich in diesem Feld unterscheidet", "log-likelihood lead over the nearest allele that differs in this field"))),
        (t("Datenbank", "Database"), rep["database_release"].as_str().map(|r| format!("IPD-IMGT/HLA {}", esc(r))).unwrap_or_else(|| "IPD-IMGT/HLA".into()), format!("IPD-IMGT/HLA {} · {}: {} · {}: {} · {}: {}",
            rep["database_release"].as_str().unwrap_or("?"),
            t("G/P-Gruppen (hla_nom_g/p.txt)", "G/P groups (hla_nom_g/p.txt)"), yesno(rep["groups_loaded"].as_bool().unwrap_or(false)),
            t("Serologie (rel_dna_ser.txt)", "serology (rel_dna_ser.txt)"), yesno(rep["serology_loaded"].as_bool().unwrap_or(false)),
            t("Wiederholungsmaske (panel.fa.mask.bed)", "repeat mask (panel.fa.mask.bed)"), yesno(rep["repeat_mask"].as_bool().unwrap_or(false)))),
        (t("Tiefe über HLA", "Depth over HLA"), depth.map(|d| format!("≈ {d:.0}x")).unwrap_or_else(|| "–".into()), format!("{} {}", depth.map(|d| format!("{d:.1}x.")).unwrap_or_default(), t("Read-Paare der zehn Gene A, B, C, DPA1, DPB1, DQA1, DQB1, E, F, G (immer zwei Kopien), geteilt durch ihren Median bei 30x in der Prüfung (8056), mal 30. Unter 18x sinkt die Zahl gesicherter Felder.", "Read pairs of the ten genes A, B, C, DPA1, DPB1, DQA1, DQB1, E, F, G (always two copies), divided by their median at 30x in the validation (8056), times 30. Below 18x fewer fields are supported."))),
        (t("Qualität", "Quality"), qc, t("Bestanden, wenn: Tiefe mindestens 18x, Wiederholungsmaske geladen, G/P-Gruppen geladen und alle klinischen Loci (A, B, C, DRB1, DQA1, DQB1, DPA1, DPB1) mit Ergebnis. Sonst eingeschränkt, mit Grund.", "Passed when: depth at least 18x, repeat mask loaded, G/P groups loaded and all clinical loci (A, B, C, DRB1, DQA1, DQB1, DPA1, DPB1) with a result. Otherwise limited, with the reason.").to_string()),
    ];
    h.push_str("<div class=\"head\">");
    for (k, v, tp) in kv { h.push_str(&format!("<div><span>{}</span><b>{v}</b></div>", tip(k, &tp))); }
    h.push_str("</div>\n");
    if rep["repeat_mask"].as_bool() == Some(false) {
        h.push_str(&format!("<div class=\"alert\">{}</div>\n", t(
            "Ohne Wiederholungsmaske gerechnet: Reads aus ähnlichen Stellen des Genoms können mitgezählt werden. Das Ergebnis ist weniger zuverlässig als in der Prüfung (zu viele Felder bei MICA/MICB, scheinbare Abweichungen bei DRB1/DRB4). Maske einrichten (hla-wgs build-mask) und neu starten.",
            "Run without the repeat mask: reads from similar places in the genome can be counted. The result is less reliable than in the validation (too many fields for MICA/MICB, apparent differences in DRB1/DRB4). Set up the mask (hla-wgs build-mask) and run again."
        )));
    }
    if let Some(dx) = rep["depth_estimate"].as_f64().filter(|d| *d < 18.0) {
        // validation, 80 HPRC samples thinned (validation/results/depth): certain four-field calls exact
        // 98.8 % at 30x and 20x, 98.6 % at 15x, 97.9 % at 10x, and about 40 % fewer of them at 10x
        let msg = if de {
            format!("Geringe Tiefe: etwa {dx:.0}x über den HLA-Genen. Das Programm sichert dann weniger Felder, und gesicherte vierte Felder sind etwas seltener exakt (Prüfung bei 10x: 97,9 % statt 98,8 % bei 30x). Für ein verlässliches viertes Feld sind 15x oder mehr ratsam.")
        } else {
            format!("Low depth: about {dx:.0}x over the HLA genes. Fewer fields are then supported, and supported fourth fields are somewhat less often exact (validation at 10x: 97.9 % instead of 98.8 % at 30x). For a dependable fourth field, 15x or more is advisable.")
        };
        h.push_str(&format!("<div class=\"alert soft\">{}</div>\n", esc(&msg)));
    }
    if !rep["groups_loaded"].as_bool().unwrap_or(true) {
        h.push_str(&format!("<div class=\"alert soft\">{}</div>\n", t(
            "G- und P-Gruppen fehlen: hla_nom_g.txt und hla_nom_p.txt liegen nicht in der Datenbank.",
            "G and P groups are missing: hla_nom_g.txt and hla_nom_p.txt are not in the database."
        )));
    }
    h.push_str(&format!(
        "<nav class=\"tabs seg\"><label for=\"T-r\">{}</label><label for=\"T-d\">{}</label></nav>\n<section class=\"tab-r\">\n",
        t("Ergebnis", "Result"),
        t("Details je Gen", "Details per gene")
    ));
    h.push_str(&format!(
        "<div class=\"cards\"><div class=\"card\"><b>{}</b><span>{}</span></div><div class=\"card\"><b>{n4} / {n_alleles}</b><span>{}</span></div><div class=\"card\"><b>{n_new}</b><span>{}</span></div><div class=\"card\"><b>{carriers}</b><span>{}</span></div></div>\n",
        genes.len(),
        tip(t("Gene ausgewertet", "genes typed"), t("Alle Gene der Datenbank, die das Programm typisiert: klassische, nicht klassische, Pseudogene und weitere Gene der MHC-Region.", "All genes of the database the program types: classical, non-classical, pseudogenes and further genes of the MHC region.")),
        tip(t("Allele auf vier Felder gesichert", "alleles supported to four fields"), t("Allele, bei denen alle vier Felder gesichert sind, von allen Allelen der vorhandenen Gene. In der Prüfung an 80 Genomen waren 1778 von 1801 solcher Angaben exakt.", "Alleles with all four fields certain, of all alleles of the genes present. In the validation on 80 genomes 1778 of 1801 such calls were exact.")),
        tip(t("Gene mit Abweichungen von der Datenbank", "genes with differences from the database"), t("Gene, bei denen die Reads einheitlich eine Base zeigen, die das nächste Datenbank-Allel nicht hat: mögliches neues Allel. Ungeprüfte Strecken zählen nicht.", "Genes where the reads consistently show a base the nearest database allele lacks: possibly a new allele. Unchecked stretches do not count.")),
        tip(t("pharmakogenetische Treffer", "pharmacogenetic findings"), t("Anzahl der CPIC-Allele (B*57:01, B*15:02, A*31:01, B*58:01), die in dieser Probe vorkommen.", "Number of CPIC alleles (B*57:01, B*15:02, A*31:01, B*58:01) present in this sample."))
    ));
    h.push_str(&format!("<h2>{}</h2>\n{}", t("Klinische Kurzfassung", "Clinical summary"), clinical(genes, &t, &thr)));
    let gl = gl_string(genes);
    if !gl.is_empty() {
        h.push_str(&format!(
            "<h2>{}</h2>\n<div class=\"panel gl\"><code id=\"gl-{}\">{}</code><button type=\"button\" class=\"copy\" data-copy=\"gl-{}\">{}</button></div>\n<p class=\"note\">{}</p>\n",
            t("GL-String", "GL String"), if de { "de" } else { "en" }, esc(&gl), if de { "de" } else { "en" }, t("Kopieren", "Copy"),
            t("Genotype List String, das Austauschformat für HLA-Typisierungen (Loci mit ^, beide Kopien mit + verbunden); nur gestützte Felder.", "Genotype List String, the exchange format for HLA typings (loci joined by ^, both copies by +); supported fields only.")
        ));
    }
    if !pgx.is_empty() {
        h.push_str(&format!(
            "<h2>{}</h2>\n<div class=\"panel\"><table><thead><tr><th>{}</th><th>{}</th><th>{}</th><th>{}</th><th class=\"hide\">{}</th></tr></thead><tbody>\n{pgx}</tbody></table></div>\n<p class=\"note\">{}</p>\n",
            t("Pharmakogenetik", "Pharmacogenetics"),
            t("Allel", "Allele"),
            t("Befund", "Finding"),
            t("Wirkstoffe", "Drugs"),
            t("Empfehlung der Leitlinie", "Guideline recommendation"),
            t("Leitlinie", "Guideline"),
            t("Empfehlungen des Clinical Pharmacogenetics Implementation Consortium (CPIC), gekürzt; sie gelten für den Beginn einer Behandlung. Eine Arzneimittel-Entscheidung braucht ärztliche Beurteilung und einen bestätigten Befund.",
              "Recommendations of the Clinical Pharmacogenetics Implementation Consortium (CPIC), shortened; they apply when starting a treatment. A drug decision needs medical judgement and a confirmed result.")
        ));
    }
    if let Some(k) = kir {
        h.push_str(&kir_section(k, &t));
    }
    h.push_str(&format!(
        "<h2>{}</h2>\n{}<div class=\"panel\"><table class=\"tf\"><thead><tr><th>{}</th><th>{} 1</th><th>{} 2</th><th>{}</th><th class=\"hide\">{}</th></tr></thead><tbody>\n{rows}</tbody></table></div>\n<p class=\"note\">{}</p>\n",
        t("Volle Auflösung", "Full resolution"),
        legend(&t, &example, &thr),
        t("Gen", "Gene"),
        t("Allel", "Allele"),
        t("Allel", "Allele"),
        t("Felder", "Fields"),
        t("Hinweis", "Note"),
        t(
            "Farbig sind die Felder, die die Reads sichern (der sichere Ruf); grau sind Felder des nächstliegenden Datenbank-Allels, die nicht gesichert sind. Die Punkte und die Zahl daneben zählen die gesicherten Felder.",
            "Coloured are the fields the reads support (the safe call); grey are fields of the nearest database allele that are not supported. The dots and the number beside them count the supported fields."
        )
    ));
    if !rrows.is_empty() {
        h.push_str(&format!(
            "<details class=\"more\"><summary><b>{}</b> <span class=\"note\">{}</span></summary><table class=\"tf\"><tbody>\n{rrows}</tbody></table></details>\n",
            t("Weitere Gene", "Further genes"),
            t("nicht klassische HLA-Gene, Pseudogene, MICA/MICB, TAP, HFE: für die Forschung", "non-classical HLA genes, pseudogenes, MICA/MICB, TAP, HFE: for research")
        ));
    }
    // reads per exon position of the called alleles: the classical genes here, the others in the tab Details
    let called: Vec<&str> = genes.iter().filter(|g| g["called"] == true).filter_map(|g| g["gene"].as_str()).collect();
    const CLASSICAL: [&str; 11] = ["A", "B", "C", "DRB1", "DRB3", "DRB4", "DRB5", "DQA1", "DQB1", "DPA1", "DPB1"];
    let (main_g, more_g): (Vec<&str>, Vec<&str>) = called.iter().partition(|g| CLASSICAL.contains(g));
    if let Some(d) = det {
        h.push_str(&depth_section(d, &main_g, t("Abdeckung der Allele", "Coverage of the alleles"), de));
    }
    h.push_str(&methods(&t));
    h.push_str(&format!(
        "</section>\n<section class=\"tab-d\">\n<h2>{}</h2>\n<p class=\"note\">{}</p>\n{}{details}</section>\n",
        t("Details je Gen", "Details per gene"),
        t(
            "Allel 1 und Allel 2 sind die beiden Kopien des Gens, eine von der Mutter und eine vom Vater; die Nummer sagt nicht, von wem welche stammt. Alle Werte aus .tsv und .conf.tsv. Vorsprung: wie viel besser (Log-Likelihood) das gewählte Allel die Reads erklärt als das beste Allel, das sich in diesem Feld unterscheidet; ab der Schwelle gilt das Feld als gesichert. Ein Klick öffnet ein Gen. Gedruckt wird der Reiter, der gerade offen ist; dieser hier mit allen Genen aufgeklappt.",
            "Allele 1 and allele 2 are the two copies of the gene, one from the mother and one from the father; the number does not say which is which. All values of .tsv and .conf.tsv. Lead: how much better (log-likelihood) the chosen allele explains the reads than the best allele that differs in this field; at or above the threshold the field counts as supported. Click a gene to open it. Printing prints the tab that is open; this one with all genes opened."
        ),
        det.map(|d| depth_section(d, &more_g, t("Abdeckung der weiteren Gene", "Coverage of the further genes"), de)).unwrap_or_default()
    ));
    let rel = rep["database_release"].as_str().map(|r| format!(" {} {}.", t("Datenbank: IPD-IMGT/HLA", "Database: IPD-IMGT/HLA"), esc(r))).unwrap_or_default();
    h.push_str(&format!(
        "<footer>\n<p class=\"cite\">{}: Jungwirth P. hla-wgs: HLA typing from whole-genome sequencing with a per-allele statement of what is certain. Zenodo. <a href=\"https://doi.org/{DOI}\">https://doi.org/{DOI}</a> · ORCID <a href=\"https://orcid.org/{ORCID}\">{ORCID}</a></p>\n<p>{}: <a href=\"{ARTICLE}\">{ARTICLE}</a> · {}: <a href=\"{SOURCE}\">{SOURCE}</a></p>\n<p>{}{rel}</p>\n<p>{}</p>\n</footer>\n",
        t("Zitieren", "Cite"),
        t("Forschungsbeitrag mit Methode und Prüfung", "Research article with method and validation"),
        t("Quelltext", "Source code"),
        t(
            "Allelnamen nach IPD-IMGT/HLA. Alle Einzelwerte stehen in den Dateien .conf.tsv und .json neben dieser Seite.",
            "Allele names follow IPD-IMGT/HLA. All values are in the files .conf.tsv and .json next to this page."
        ),
        t(
            "Nur für Forschung (RUO). Kein Medizinprodukt. Vor jeder medizinischen Entscheidung ist eine Bestätigung durch ein akkreditiertes HLA-Labor nötig.",
            "Research use only (RUO). Not a medical device. Any medical decision needs confirmation by an accredited HLA laboratory."
        )
    ));
    h
}

/// one collapsible block with every value the program reports for a gene
fn gene_details(g: &Value, t: &dyn Fn(&'static str, &'static str) -> &'static str, thr: &dyn Fn(&str) -> f64, f1: &dyn Fn(&Value) -> String) -> String {
    let name = g["gene"].as_str().unwrap_or("");
    let empty = vec![];
    let als = g["alleles"].as_array().unwrap_or(&empty);
    let copies = g["copies"].as_u64().unwrap_or(2);
    let calls: Vec<String> = als.iter().take(copies.min(2) as usize).map(|a| name_html(a["allele"].as_str().unwrap_or(""), a["resolution"].as_u64().unwrap_or(0))).collect();
    let summary = if copies == 0 { t("nicht vorhanden", "absent").to_string() } else if !g["called"].as_bool().unwrap_or(false) { t("kein Ergebnis", "no result").to_string() } else { calls.join(" · ") };
    let mut o = format!("<details><summary><b>{}</b> <span class=\"note\">{summary}</span></summary>\n", esc(name));
    o.push_str(&format!(
        "<div class=\"kv\">{}: {} · {}: {} · {}: {}{}</div>\n",
        t("Reads", "Reads"),
        g["reads"].as_u64().map(|x| x.to_string()).unwrap_or_else(|| "–".into()),
        t("Kopien", "Copies"),
        copies,
        t("Vorsprung des besten Allelpaars", "Lead of the best allele pair"),
        f1(&g["gap"]),
        g["copy_ratio"].as_f64().map(|r| format!(" · {}: {r:.2}", t("Kopienverhältnis (1 Kopie ≈ 1, 2 Kopien ≈ 2)", "copy ratio (1 copy ≈ 1, 2 copies ≈ 2)"))).unwrap_or_default()
    ));
    if copies == 0 {
        o.push_str(&format!("<div class=\"kv\">{}</div></details>\n", t("Zu wenige Reads für eine Kopie: das Gen fehlt auf beiden Chromosomen.", "Too few reads for one copy: the gene is absent on both chromosomes.")));
        return o;
    }
    for (i, a) in als.iter().take(copies.min(2) as usize).enumerate() {
        let full = a["allele"].as_str().unwrap_or("");
        let res = a["resolution"].as_u64().unwrap_or(0);
        let nf = full.split('*').nth(1).map(|x| x.split(':').count() as u64).unwrap_or(4);
        let labels: Vec<String> = (1..=4usize).map(|k| {
            let m = if k == 1 { None } else { a["margin"][k.to_string().as_str()].as_f64() };
            let st = if (k as u64) <= res { t("✓ gesichert", "✓ supported") } else { t("? nicht gesichert", "? not supported") };
            if (k as u64) == res + 1 {
                // the first missing field points to the reason, which is not always the lead
                return format!("{} · {st}: {}", field_meaning(t, full, k), short_reason(a, t, thr));
            }
            match m {
                Some(m) if (k as u64) <= res => format!("{} · {st} ({} {m:.1}, {} {:.0})", field_meaning(t, full, k), t("Vorsprung", "lead"), t("Schwelle", "threshold"), eff_thr(a, &k.to_string(), thr)),
                _ => format!("{} · {st}", field_meaning(t, full, k)),
            }
        }).collect();
        o.push_str(&format!("<h4 class=\"ah\">{}</h4>\n", if copies >= 2 { format!("{} {}", t("Allel", "Allele"), i + 1) } else { t("Allel (eine Kopie)", "Allele (one copy)").to_string() }));
        o.push_str(&field_diagram(full, res, &labels));
        o.push_str(&format!(
            "<div class=\"kv\">{}: {} · {}: {} · G: {} · P: {}{}{}</div>\n",
            t("sicherer Ruf", "safe call"),
            esc(a["safe_call"].as_str().unwrap_or("")),
            t("gesicherte Felder", "supported fields"),
            a["resolution"].as_u64().unwrap_or(0),
            esc(a["g_group"].as_str().unwrap_or("–")),
            esc(a["p_group"].as_str().unwrap_or("–")),
            a["expression"].as_str().map(|x| format!(" · {}", esc(x))).unwrap_or_default(),
            a["renamed_from"].as_str().map(|x| format!(" · {} {}", t("benannt aus", "named from"), esc(x))).unwrap_or_default()
        ));
        o.push_str(&format!("<table class=\"dt\"><tr><th>{}</th><th>{}</th><th>{}</th><th>{}</th></tr>",
            tip(t("Feld", "Field"), t("Stelle im Allelnamen: 2 = Protein, 3 = stille Änderung im Exon, 4 = Intron oder Randbereich.", "Position in the allele name: 2 = protein, 3 = silent change in an exon, 4 = intron or flanking region.")),
            tip(t("Vorsprung", "Lead"), t("Log-Likelihood-Abstand zum besten Allel, das sich in diesem Feld unterscheidet. Grün: Feld gesichert. Gelb: Feld nicht gesichert, entweder weil der Vorsprung zu klein ist oder aus dem Grund unter der Tabelle.", "Log-likelihood gap to the best allele that differs in this field. Green: field supported. Yellow: field not supported, either because the lead is too small or for the reason below the table.")),
            tip(t("Schwelle", "Threshold"), t("Mindestvorsprung, ab dem ein Feld als gesichert gilt; auf 80 Proben mit Langread-Wahrheit festgelegt.", "Minimum lead for a field to count as supported; set on 80 samples with long-read truth.")),
            tip(t("nächster Konkurrent", "nearest competitor"), t("Das beste Allel, das sich in diesem Feld vom gewählten unterscheidet.", "The best allele that differs from the chosen one in this field."))));
        for (i, k) in ["2", "3", "4"].into_iter().enumerate() {
            if i as u64 + 2 > nf { break; }
            let m = &a["margin"][k];
            let th = eff_thr(a, k, thr);
            let pass = (i as u64 + 2) <= res && m.as_f64().map(|x| x >= th).unwrap_or(true);
            o.push_str(&format!(
                "<tr><td>{k}</td><td class=\"{}\">{}</td><td>{th:.0}</td><td>{}</td></tr>",
                if pass { "ok" } else { "warn" },
                if m.is_null() { t("kein Konkurrent", "no competitor").to_string() } else { f1(m) },
                esc(a["alternative"][k].as_str().filter(|x| !x.is_empty()).unwrap_or("–"))
            ));
        }
        o.push_str("</table>\n");
        o.push_str(&format!("<div class=\"reason\">{}: {}</div>\n", t("Grund der Feldzahl", "Why this many fields"), field_reason(name, a, t, thr)));
        let sites = a["new_sites"].as_array().cloned().unwrap_or_default();
        if !sites.is_empty() {
            o.push_str(&format!("<table class=\"dt\"><tr><th>{}</th><th>{}</th><th>{}</th><th>{}</th></tr>", t("Position im Gen", "Position in the gene"), t("Abweichung", "Difference"), t("Reads dafür / Tiefe", "Reads for it / depth"), t("Hinweis", "Note")));
            for x in &sites {
                let ch = x["change"].as_str().unwrap_or("");
                let mut nt: Vec<String> = vec![];
                let seen = !ch.starts_with("blind");
                let reg = x["region"].as_str().filter(|r| *r != "-" && seen).map(|r| r.replace("exon", t("Exon", "exon")).replace("intron", t("Intron", "intron")));
                match reg {
                    Some(r) => nt.push(r),
                    None => if x["exon"].as_bool().unwrap_or(false) { nt.push(t("im Exon", "in an exon").to_string()) },
                }
                if let Some(e) = x["effect"].as_str().filter(|e| *e != "-" && seen) { nt.push(effect_text(e, t)); }
                if x["either_allele"].as_bool().unwrap_or(false) { nt.push(t("keiner Kopie sicher zuzuordnen", "cannot be assigned to one copy").to_string()); }
                if ch.starts_with("blind") { nt.push(t("Strecke ohne eindeutig zuordenbare Reads", "stretch without uniquely placed reads").to_string()); }
                if ch.starts_with("repunverified") { nt.push(t("Länge der Wiederholung nicht prüfbar", "length of the repeat cannot be checked").to_string()); }
                if ch.contains("unsupported") { nt.push(t("Datenbank-Base von keinem Read gestützt", "database base backed by no read").to_string()); }
                let rd = if ch.starts_with("blind") { "–".to_string() } else { format!("{} / {}", x["reads"], x["depth"]) };
                o.push_str(&format!("<tr><td>{}</td><td>{}</td><td>{rd}</td><td>{}</td></tr>", x["pos"], esc(ch), nt.join(", ")));
            }
            o.push_str("</table>\n");
        }
    }
    o.push_str("</details>\n");
    o
}

/// why the safe call stops at its number of fields
/// effect of a new site on the protein, in the page language (the JSON carries the English text)
fn effect_text(e: &str, t: &dyn Fn(&'static str, &'static str) -> &'static str) -> String {
    for (en, de) in [
        ("non-coding", "nicht kodierend"), ("splice site", "Spleißstelle"), ("synonymous", "still"), ("missense", "Aminosäure-Austausch"),
        ("stop gained", "Stopp entsteht"), ("stop lost", "Stopp entfällt"), ("start codon lost", "Startcodon entfällt"),
        ("frameshift", "Leseraster verschoben"), ("in-frame length change", "Längenänderung im Leseraster"), ("after an early stop codon", "hinter einem vorzeitigen Stoppcodon"),
    ] {
        if let Some(rest) = e.strip_prefix(en) {
            return format!("{}{}", t(de, en), esc(rest));
        }
    }
    esc(e)
}

fn field_reason(_gene: &str, a: &Value, t: &dyn Fn(&'static str, &'static str) -> &'static str, thr: &dyn Fn(&str) -> f64) -> String {
    let r = a["resolution"].as_u64().unwrap_or(0);
    let nf = a["allele"].as_str().and_then(|x| x.split('*').nth(1)).map(|x| x.split(':').count() as u64).unwrap_or(4);
    if r >= 4 || r >= nf {
        return t("alle Felder des Allelnamens gesichert", "all fields of the allele name are supported").to_string();
    }
    if r == 0 {
        return format!("{} {}", t("auch die Allelgruppe ist nicht gesichert: ein Allel einer anderen Gruppe erklärt die Reads fast gleich gut", "the allele group is not supported either: an allele of another group explains the reads almost as well"), esc(a["alternative"]["2"].as_str().unwrap_or("")));
    }
    if a["gene_cap"].as_bool().unwrap_or(false) {
        return format!("{} {r} {}", t("bei diesem Gen werden höchstens", "for this gene at most"), t("Felder angegeben: das nächste Feld war in der Prüfung nicht verlässlich genug", "fields are given: the next field was not reliable enough in validation"));
    }
    let next = (r + 1).max(2).to_string();
    if let Some(m) = a["margin"][next.as_str()].as_f64() {
        let th = eff_thr(a, &next, thr);
        if m < th {
            return format!("{} {next}: {m:.1} < {th:.0}", t("Vorsprung vor dem nächsten Konkurrenten unter der Schwelle im Feld", "lead over the nearest competitor below the threshold at field"));
        }
    }
    if a["phase_open"] == true {
        return t("ein anderes Allelpaar hat dieselben Exon-Basen, nur anders verteilt, und wegen der vielen abweichenden Stellen entscheiden die Introns nicht, welches vorliegt: nur die gemeinsamen Felder gelten", "another pair of alleles has the same exon bases, only distributed differently, and with this many differing sites the introns do not settle which one is present: only the fields common to both hold").to_string();
    }
    let sites = a["new_sites"].as_array().cloned().unwrap_or_default();
    if sites.iter().any(|x| x["exon"].as_bool().unwrap_or(false)) {
        return t("abweichende Stelle im Exon: das Allel ist neu oder unbekannt, nur die Allelgruppe ist sicher", "differing site in an exon: the allele is new or unknown, only the allele group is certain").to_string();
    }
    if !sites.is_empty() && sites.iter().all(|x| x["change"].as_str().unwrap_or("").starts_with("blind")) {
        return t("Strecke ohne eindeutig zuordenbare Reads (ähnliche Gene, Wiederholungen): dort lässt sich das vierte Feld nicht prüfen", "stretch without uniquely placed reads (similar genes, repeats): the fourth field cannot be checked there").to_string();
    }
    if !sites.is_empty() && r == 2 {
        return t("abweichende Stelle außerhalb der Exons: die ersten zwei Felder gelten, das dritte steht bei diesem Gen selbst für solche Stellen", "differing site outside the exons: the first two fields hold; in this gene the third itself stands for such sites").to_string();
    }
    if !sites.is_empty() {
        return t("abweichende Stelle außerhalb der Exons: die ersten drei Felder gelten, das vierte nicht", "differing site outside the exons: the first three fields hold, the fourth does not").to_string();
    }
    t("Datenlage reicht nicht für mehr Felder", "the data do not support more fields").to_string()
}

#[cfg(test)]
mod tests {
    /// head line "Input": FILE · ASSEMBLY · reference: built in, or the name of the FASTA of a CRAM
    #[test]
    fn input_line() {
        use super::RunInput;
        let log = |cmd: &str, inputs: &str, ty: &str, asm: &str| {
            let mut l = format!("{{\"kind\":\"header\",\"parameters\":{{\"input_type\":\"{ty}\"}},\"command\":[\"hla-wgs\",\"hladb.json.gz\",\"panel.fa\",{cmd}],\"inputs\":[{inputs}]}}\n");
            if !asm.is_empty() {
                l += &format!("{{\"kind\":\"decision\",\"step\":\"read_input\",\"subject\":\"assembly\",\"decision\":\"{asm}\"}}\n");
            }
            RunInput::from_log(&l)
        };
        let cram = log("\"s.cram\",\"out/s\",\"4\"", "{\"name\":\"s.cram\"}", "BAM/CRAM", "GRCh38");
        assert_eq!(cram, RunInput { assembly: Some("GRCh38".into()), reference: None });
        let fa = log("\"s.cram\",\"out/s\",\"4\",\"GRCh37.fa\"", "{\"name\":\"s.cram\"},{\"name\":\"GRCh37.fa\"}", "BAM/CRAM", "GRCh37");
        assert_eq!(fa, RunInput { assembly: Some("GRCh37".into()), reference: Some("GRCh37.fa".into()) });
        // a FASTA after a BAM is not read, and FASTQ has no assembly
        assert_eq!(log("\"s.bam\",\"out/s\",\"4\",\"x.fa\"", "{\"name\":\"s.bam\"},{\"name\":\"x.fa\"}", "BAM/CRAM", "GRCh38").reference, None);
        assert_eq!(log("\"r1.fq.gz\",\"r2.fq.gz\",\"out/s\"", "{\"name\":\"r1.fq.gz\"},{\"name\":\"r2.fq.gz\"}", "paired FASTQ", ""), RunInput::default());
        let page = |rep: &serde_json::Value, i: &RunInput| super::render_full(rep, "s", None, None, i);
        let rep = serde_json::json!({"version": "9", "genes": [], "input": ["s.cram"]});
        let h = page(&rep, &cram);
        assert!(h.contains("s.cram <span class=\"nw\">·&nbsp;GRCh38</span> <span class=\"nw\">·&nbsp;Referenz: eingebaut</span>") && h.contains("s.cram <span class=\"nw\">·&nbsp;GRCh38</span> <span class=\"nw\">·&nbsp;reference: built&nbsp;in</span>"));
        let h = page(&rep, &fa);
        assert!(h.contains("s.cram <span class=\"nw\">·&nbsp;GRCh37</span> <span class=\"nw\">·&nbsp;Referenz: GRCh37.fa</span>") && h.contains("s.cram <span class=\"nw\">·&nbsp;GRCh37</span> <span class=\"nw\">·&nbsp;reference: GRCh37.fa</span>"));
        assert!(!h.contains("GRCh37, auf GRCh38") && !h.contains("GRCh37, lifted"), "hla-wgs does not convert GRCh37");
        let rep = serde_json::json!({"version": "9", "genes": [], "input": ["r1.fq.gz", "r2.fq.gz"]});
        assert!(page(&rep, &RunInput::default()).contains("r1.fq.gz, r2.fq.gz <span class=\"nw\">·&nbsp;Referenz: eingebaut</span>"));
    }

    /// box plots only with PREFIX.details.json: classical genes in the tab Result, the others in Details
    #[test]
    fn depth_boxes_from_details() {
        let rep = serde_json::json!({"version": "9", "genes": [
            {"gene": "A", "called": true, "copies": 2, "alleles": []},
            {"gene": "E", "called": true, "copies": 2, "alleles": []}]});
        let det = serde_json::json!({"schema": crate::details::SCHEMA, "exon_depth": [
            {"gene": "A", "slot": 1, "allele": "A*01:01:01:01", "both_slots": false, "n": 1093, "box": [13.0, 26.0, 33.0, 39.0, 50.0], "outside": 2},
            {"gene": "A", "slot": 2, "allele": "A*02:01:01:01", "both_slots": false, "n": 1093, "box": [12.0, 24.0, 33.0, 39.0, 50.0], "outside": 0},
            {"gene": "E", "slot": 1, "allele": "E*01:01:01:01", "both_slots": true, "n": 1079, "box": [14.0, 26.0, 31.0, 34.0, 41.0], "outside": 6}]});
        assert!(!super::render(&rep, "s").contains("svg class=\"dep\""));
        let h = super::render_full(&rep, "s", None, Some(&det), &super::RunInput::default());
        assert_eq!(h.matches("svg class=\"dep\"").count(), 4, "two figures per language");
        assert_eq!(h.matches("<g class=\"bx s1\">").count(), 4);
        assert_eq!(h.matches("<g class=\"bx s2\">").count(), 2);
        for s in ["n=1093", "n=1079", "2 außerhalb der Antennen", "6 outside the whiskers", "(beide Kopien)", "READS PER EXON POSITION"] {
            assert!(h.contains(s), "{s} missing");
        }
        let r = &h[..h.find("class=\"tab-d\"").unwrap()];
        assert!(r.contains("n=1093") && !r.contains("n=1079"), "E only in the tab Details");
    }

    #[test]
    fn dates() {
        assert_eq!(super::date(0), (1970, 1, 1));
        assert_eq!(super::date(1_795_046_400), (2026, 11, 19));
        assert_eq!(super::date(951_782_400), (2000, 2, 29));
    }
    #[test]
    fn page_escapes_and_links() {
        let rep = serde_json::json!({"version": "x", "genes": [{"gene": "A", "called": true, "copies": 2, "alleles": [
            {"allele": "A*01:01:01:01", "safe_call": "A*01:01:01", "resolution": 3, "new_sites": []},
            {"allele": "A*02:01:01:01", "safe_call": "A*02:01:01:01", "resolution": 4, "new_sites": [{"change": "A>G"}]}]}],
            "pharmacogenetic_alleles": []});
        let h = super::render(&rep, "a<b");
        assert!(h.contains("a&lt;b") && h.contains(super::DOI) && h.contains(super::ARTICLE));
        assert!(h.contains("1 / 2"));
    }
    #[test]
    fn kir_pairs_only_when_given() {
        let rep = serde_json::json!({"version": "x", "genes": [{"gene": "C", "called": true, "copies": 2, "alleles": [
            {"allele": "C*07:01:01:01", "safe_call": "C*07:01:01:01", "resolution": 4, "ligand": "C1", "new_sites": []},
            {"allele": "C*15:02:01:01", "safe_call": "C*15:02:01:01", "resolution": 4, "ligand": "C2", "new_sites": []}]}],
            "pharmacogenetic_alleles": []});
        let kir = serde_json::json!({"schema": "genome.kir.v1", "version": "1.0.0", "sample": "s<1", "copy_number": [{"gene": "KIR2DL1", "copies": 2, "certain": false}],
            "copies": [{"gene": "KIR2DL1", "certain": "KIR2DL1*003"}, {"gene": "KIR2DL1", "certain": "KIR2DL1*003"}]});
        let k = crate::kirlig::combine(&rep, &kir);
        let (without, with) = (super::render(&rep, "s"), super::render_with(&rep, "s", Some(&k)));
        assert!(!without.contains("KIR2DL1</b>") && with.contains("KIR2DL1</b>"));
        // both languages, the copy number mark, the escaped sample of the kir-wgs result
        assert!(with.contains("Rezeptor und Ligand") && with.contains("receptor and ligand") && with.contains("2<sup>?</sup>") && with.contains("(s&lt;1)"));
        assert!(with.contains("HLA-C*15:02") && with.contains("Ligand ohne Rezeptor"));
        // the page without pairs is the page as before, plus nothing
        assert_eq!(without, super::render_with(&rep, "s", None));
    }
    #[test]
    fn clinical_summary_and_gl_string() {
        let g = |n: &str, a: &str, b: &str| serde_json::json!({"gene": n, "called": true, "copies": 2, "alleles": [
            {"allele": a, "safe_call": a, "resolution": 4, "serology": "B60 (B40)", "ligand": "Bw6", "new_sites": []},
            {"allele": b, "safe_call": b.rsplitn(2, ':').nth(1).unwrap(), "resolution": 3, "new_sites": []}]});
        let genes = vec![g("A", "A*02:01:01:01", "A*01:01:01:01"), g("B", "B*40:01:02:01", "B*08:01:01:01"),
            serde_json::json!({"gene": "DRB4", "called": true, "copies": 0, "alleles": []})];
        assert_eq!(super::gl_string(&genes), "HLA-A*02:01:01:01+HLA-A*01:01:01^HLA-B*40:01:02:01+HLA-B*08:01:01");
        assert_eq!(super::two_field("B*40:01:02"), "HLA-B*40:01");
        let t = |d: &'static str, _e: &'static str| d;
        let thr = |_: &str| 6.0;
        let c = super::clinical(&genes, &t, &thr);
        assert!(c.contains("HLA-B*40:01") && c.contains("B60 (B40)") && c.contains("Bw6") && c.contains("keines vorhanden"));
        assert!(!c.contains("HLA-DRB4<"));
        assert_eq!(super::drugs_text("carbamazepine, oxcarbazepine, phenytoin, fosphenytoin", &t), "Carbamazepin, Oxcarbazepin, Phenytoin, Fosphenytoin");
    }
    /// language and tab switch by radio buttons and CSS, without a script
    #[test]
    fn switches_without_script() {
        let rep = serde_json::json!({"version": "x", "genes": [{"gene": "A", "called": true, "copies": 2, "alleles": [
            {"allele": "A*01:01:01:01", "safe_call": "A*01:01:01", "resolution": 3, "new_sites": []},
            {"allele": "A*02:01:01:01", "safe_call": "A*02:01:01:01", "resolution": 4, "new_sites": []}]}]});
        let h = super::render(&rep, "s");
        for id in ["L-de", "L-en", "T-r", "T-d"] {
            assert!(h.contains(&format!(r#"id="{id}""#)), "input {id}");
            assert!(h.contains(&format!(r#"for="{id}""#)), "label {id}");
        }
        assert!(h.contains("body:has(#L-en:checked) main.l-de") && h.contains("body:has(#T-d:checked) section.tab-r"));
        if let Ok(p) = std::env::var("TMP_PAGE") {
            std::fs::write(p, &h).unwrap();
        }
    }
}

/// the parts of the head cell "Input" (file, assembly, reference): each part is an inline block, so
/// a line breaks between parts first and a part breaks in itself only when it is wider than the cell;
/// the separator goes with the following part (the same in all four tools)
fn nw_join(parts: &[String]) -> String {
    parts.iter().enumerate().map(|(i, p)| if i == 0 { p.clone() } else { format!(" <span class=\"nw\">·&nbsp;{p}</span>") }).collect()
}
