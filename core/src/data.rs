//! Data: SuperMix's .ss3 spreadsheets, delimited text (.csv, .txt, .dat) and the .dat files
//! SuperMix's engines read.

/// A data set: named columns of numbers (missing values are NaN). Text cells (rare in SuperMix
/// spreadsheets) are kept in `text` for display and are NaN in the numbers.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Dataset {
    pub names: Vec<String>,
    pub cols: Vec<Vec<f64>>,
    pub text: Vec<Option<Vec<String>>>,
}

impl Dataset {
    pub fn nrow(&self) -> usize {
        self.cols.first().map(|c| c.len()).unwrap_or(0)
    }
    pub fn col(&self, name: &str) -> Option<&[f64]> {
        self.names.iter().position(|n| n == name).map(|i| &self.cols[i][..])
    }
    pub fn from_cols(names: Vec<String>, cols: Vec<Vec<f64>>) -> Dataset {
        let k = names.len();
        Dataset { names, cols, text: vec![None; k] }
    }
}

fn u16le(b: &[u8], i: usize) -> usize {
    b[i] as usize | (b[i + 1] as usize) << 8
}
fn u32le(b: &[u8], i: usize) -> usize {
    u16le(b, i) | u16le(b, i + 2) << 16
}
fn latin1(b: &[u8]) -> String {
    b.iter().map(|&c| c as char).collect()
}

/// Read a SuperMix spreadsheet (.ss3). Layout: a 20-byte header (tag, u16, u16 25, u32 14,
/// u32 columns, u32 rows), then records (u16 type, u16 length incl. the 4-byte header):
/// 0x37 number (u16 0, u32 column from 1, u32 row from 1, f64), 0x38 text (u16 0, u32 column,
/// u32 row, NUL-terminated; row 0 holds "(A)_Name"), 0x5b/0x60 display settings.
pub fn read_ss3(b: &[u8]) -> Result<Dataset, String> {
    if b.len() < 20 {
        return Err("not a SuperMix .ss3 file".into());
    }
    let mut nums: Vec<(usize, usize, f64)> = Vec::new();
    let mut txts: Vec<(usize, usize, String)> = Vec::new();
    let mut i = 20;
    while i + 4 <= b.len() {
        let t = u16le(b, i);
        let l = u16le(b, i + 2);
        if l < 4 || i + l > b.len() {
            return Err(format!("corrupt .ss3 record at byte {i}"));
        }
        if t == 0x37 && l >= 22 {
            let c = u32le(b, i + 6);
            let r = u32le(b, i + 10);
            let v = f64::from_le_bytes(b[i + 14..i + 22].try_into().unwrap());
            nums.push((c, r, v));
        } else if t == 0x38 && l >= 14 {
            let c = u32le(b, i + 6);
            let r = u32le(b, i + 10);
            let s = &b[i + 14..i + l];
            let s = match s.iter().position(|&x| x == 0) {
                Some(z) => &s[..z],
                None => s,
            };
            txts.push((c, r, latin1(s)));
        }
        i += l;
    }
    let mut names: Vec<String> = Vec::new();
    for (c, r, s) in &txts {
        if *r == 0 {
            if names.len() < *c {
                names.resize(*c, String::new());
            }
            let s = match s.find(")_") {
                Some(p) if s.starts_with('(') => s[p + 2..].to_string(),
                _ => s.clone(),
            };
            names[c - 1] = s;
        }
    }
    let nc = nums.iter().map(|x| x.0).chain(txts.iter().map(|x| x.0)).chain(std::iter::once(names.len())).max().unwrap_or(0);
    let nr = nums.iter().map(|x| x.1).chain(txts.iter().map(|x| x.1)).max().unwrap_or(0);
    names.resize(nc, String::new());
    for (k, n) in names.iter_mut().enumerate() {
        if n.is_empty() {
            *n = format!("V{}", k + 1);
        }
    }
    let mut cols = vec![vec![f64::NAN; nr]; nc];
    let mut text: Vec<Option<Vec<String>>> = vec![None; nc];
    for (c, r, v) in nums {
        if c >= 1 && r >= 1 {
            cols[c - 1][r - 1] = v;
        }
    }
    for (c, r, s) in txts {
        if r >= 1 && c >= 1 {
            let t = text[c - 1].get_or_insert_with(|| vec![String::new(); nr]);
            t[r - 1] = s;
        }
    }
    Ok(Dataset { names, cols, text })
}

fn col_letters(mut k: usize) -> String {
    let mut s = String::new();
    while k > 0 {
        let m = (k - 1) % 26;
        s.insert(0, (b'A' + m as u8) as char);
        k = (k - 1) / 26;
    }
    s
}

/// Write a SuperMix spreadsheet (.ss3): the cell records SuperMix reads (numbers, column names).
pub fn write_ss3(d: &Dataset) -> Vec<u8> {
    let nc = d.names.len();
    let nr = d.nrow();
    let mut o: Vec<u8> = vec![0x00, 0x04, 0x00, 0x00];
    o.extend_from_slice(&0u16.to_le_bytes());
    o.extend_from_slice(&25u16.to_le_bytes());
    o.extend_from_slice(&14u32.to_le_bytes());
    o.extend_from_slice(&(nc as u32).to_le_bytes());
    o.extend_from_slice(&(nr as u32).to_le_bytes());
    let rec = |o: &mut Vec<u8>, t: u16, payload: &[u8]| {
        o.extend_from_slice(&t.to_le_bytes());
        o.extend_from_slice(&((payload.len() + 4) as u16).to_le_bytes());
        o.extend_from_slice(payload);
    };
    let enc = |s: &str| -> Vec<u8> { s.chars().map(|c| if (c as u32) < 256 { c as u8 } else { b'?' }).collect() };
    for k in 0..nc {
        let mut p = vec![0u8, 0];
        p.extend_from_slice(&((k + 1) as u32).to_le_bytes());
        p.extend_from_slice(&0u32.to_le_bytes());
        p.extend(enc(&format!("({})_{}", col_letters(k + 1), d.names[k])));
        p.push(0);
        rec(&mut o, 0x38, &p);
    }
    for r in 0..nr {
        for k in 0..nc {
            let txt = d.text.get(k).and_then(|t| t.as_ref()).map(|t| t[r].as_str()).filter(|s| !s.is_empty());
            let mut p = vec![0u8, 0];
            p.extend_from_slice(&((k + 1) as u32).to_le_bytes());
            p.extend_from_slice(&((r + 1) as u32).to_le_bytes());
            if let Some(s) = txt {
                p.extend(enc(s));
                p.push(0);
                rec(&mut o, 0x38, &p);
            } else {
                let v = d.cols[k][r];
                if v.is_nan() {
                    continue;
                }
                p.extend_from_slice(&v.to_le_bytes());
                rec(&mut o, 0x37, &p);
            }
        }
    }
    o
}

fn split_line(l: &str, delim: char) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut q = false;
    for c in l.chars() {
        if c == '"' {
            q = !q;
        } else if !q && ((delim == ' ' && c.is_whitespace()) || c == delim) {
            if delim == ' ' && cur.is_empty() {
                continue;
            }
            out.push(std::mem::take(&mut cur));
        } else {
            cur.push(c);
        }
    }
    if !(delim == ' ' && cur.is_empty()) {
        out.push(cur);
    }
    out.into_iter().map(|s| s.trim().to_string()).collect()
}

fn parse_num(s: &str) -> f64 {
    let t = s.trim();
    if t.is_empty() || t == "." || t.eq_ignore_ascii_case("NA") {
        f64::NAN
    } else {
        t.parse().unwrap_or(f64::NAN)
    }
}

/// Delimited text with the names in the first row (comma, tab, semicolon or blanks).
pub fn read_delimited(text: &str) -> Result<Dataset, String> {
    let lines: Vec<&str> = text.lines().map(|l| l.trim_end_matches('\r')).filter(|l| !l.trim().is_empty()).collect();
    if lines.is_empty() {
        return Err("the file is empty".into());
    }
    let h = lines[0];
    let delim = if h.contains('\t') { '\t' } else if h.contains(',') { ',' } else if h.contains(';') { ';' } else { ' ' };
    let names = split_line(h, delim);
    let k = names.len();
    let mut cols = vec![Vec::with_capacity(lines.len()); k];
    for l in &lines[1..] {
        let f = split_line(l, delim);
        for j in 0..k {
            cols[j].push(f.get(j).map(|s| parse_num(s)).unwrap_or(f64::NAN));
        }
    }
    Ok(Dataset::from_cols(names, cols))
}

/// A .dat file as SuperMix's engines read it: whitespace-separated numbers, no header; the
/// columns are named by `varnames`.
pub fn read_dat(text: &str, varnames: &[String]) -> Result<Dataset, String> {
    let k = varnames.len();
    let mut cols = vec![Vec::new(); k];
    for (ln, l) in text.lines().enumerate() {
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.is_empty() {
            continue;
        }
        if f.len() < k {
            return Err(format!("line {} of the data file has {} values; the syntax names {}", ln + 1, f.len(), k));
        }
        for j in 0..k {
            cols[j].push(parse_num(f[j]));
        }
    }
    Ok(Dataset::from_cols(varnames.to_vec(), cols))
}

/// Shortest decimal form of a number (R's format(..., digits = 15) without trailing zeros), as
/// SuperMix's GUI writes .dat files.
pub fn fmtnum(v: f64) -> String {
    if v.is_nan() {
        return "NA".into();
    }
    if v == v.trunc() && v.abs() < 1e15 {
        return format!("{}", v as i64);
    }
    // 15 significant digits, then strip zeros
    let mag = v.abs().log10().floor() as i32;
    let dec = (14 - mag).clamp(0, 20) as usize;
    let mut s = format!("{:.*}", dec, v);
    if s.contains('.') {
        while s.ends_with('0') {
            s.pop();
        }
        if s.ends_with('.') {
            s.pop();
        }
    }
    s
}

/// The .dat file SuperMix's engines read: tab-separated values of `varnames` (with the
/// intercept column of ones), CR-LF line ends; empty cells as `miss`.
pub fn write_dat(d: &Dataset, varnames: &[String], miss: f64) -> String {
    let n = d.nrow();
    let cols: Vec<Option<&[f64]>> = varnames.iter().map(|v| d.col(v)).collect();
    let mut o = String::new();
    for i in 0..n {
        let row: Vec<String> = varnames
            .iter()
            .zip(&cols)
            .map(|(v, c)| match c {
                Some(c) => fmtnum(if c[i].is_nan() { miss } else { c[i] }),
                None if v == "intercept" || v == "intcept" => "1".into(),
                None => fmtnum(miss),
            })
            .collect();
        o += &row.join("\t");
        o += "\r\n";
    }
    o
}

/// Read any supported data file by its extension (.ss3, .csv/.txt/.dat with a header row).
pub fn read_any(name: &str, b: &[u8]) -> Result<Dataset, String> {
    let lower = name.to_lowercase();
    if lower.ends_with(".ss3") {
        return read_ss3(b);
    }
    if [".xlsx", ".xlsm", ".xlsb", ".xls", ".ods"].iter().any(|e| lower.ends_with(e)) {
        return crate::formats::read_excel(name, b);
    }
    if lower.ends_with(".sav") || lower.ends_with(".zsav") {
        return crate::formats::read_sav(b);
    }
    if lower.ends_with(".dta") {
        return crate::formats::read_dta(b);
    }
    let text: String = match std::str::from_utf8(b) {
        Ok(s) => s.to_string(),
        Err(_) => latin1(b),
    };
    read_delimited(&text)
}
