//! Data files from other programs: Excel workbooks (.xlsx, .xlsm, .xls) and OpenDocument sheets
//! (.ods) through calamine, SPSS system files (.sav and compressed .zsav) and Stata files (.dta,
//! formats 113-115 and 117-119). Each gives a Dataset with one column per variable; text columns
//! keep their text, and missing values (SPSS's system-missing and user-missing values, Stata's
//! missing values, empty cells) become NaN, which SuperMix's missing-value code replaces when the
//! .dat file is written.

use crate::data::Dataset;

fn finish(names: Vec<String>, cols: Vec<Vec<f64>>, text: Vec<Option<Vec<String>>>) -> Result<Dataset, String> {
    if names.is_empty() {
        return Err("the file has no variables".into());
    }
    // unique, non-empty names (SuperMix refers to variables by name)
    let mut seen: Vec<String> = Vec::new();
    let names: Vec<String> = names
        .into_iter()
        .enumerate()
        .map(|(i, n)| {
            let base = if n.trim().is_empty() { format!("V{}", i + 1) } else { n.trim().to_string() };
            let mut m = base.clone();
            let mut k = 2;
            while seen.contains(&m) {
                m = format!("{base}_{k}");
                k += 1;
            }
            seen.push(m.clone());
            m
        })
        .collect();
    Ok(Dataset { names, cols, text })
}

// ------------------------------------------------------------------------------------------
// Excel and OpenDocument

/// The first worksheet; the first row holds the variable names.
pub fn read_excel(name: &str, b: &[u8]) -> Result<Dataset, String> {
    use calamine::{open_workbook_auto_from_rs, Data, Reader};
    let _ = name;
    let mut wb = open_workbook_auto_from_rs(std::io::Cursor::new(b.to_vec())).map_err(|e| format!("can't read the workbook: {e}"))?;
    let sheet = wb.sheet_names().first().cloned().ok_or("the workbook has no sheets")?;
    let range = wb.worksheet_range(&sheet).map_err(|e| format!("can't read sheet {sheet}: {e}"))?;
    let rows: Vec<&[Data]> = range.rows().collect();
    let Some(head) = rows.first() else { return Err(format!("sheet {sheet} is empty")) };
    let k = head.len();
    let cell_text = |c: &Data| -> String {
        match c {
            Data::Empty => String::new(),
            Data::String(s) => s.clone(),
            Data::Float(f) => crate::data::fmtnum(*f),
            Data::Int(i) => i.to_string(),
            Data::Bool(b) => (if *b { "1" } else { "0" }).into(),
            Data::DateTime(d) => crate::data::fmtnum(d.as_f64()),
            Data::DateTimeIso(s) | Data::DurationIso(s) => s.clone(),
            Data::Error(_) => String::new(),
        }
    };
    let names: Vec<String> = head.iter().map(cell_text).collect();
    let body = &rows[1..];
    // drop trailing all-empty rows
    let nr = body.iter().rposition(|r| r.iter().any(|c| !matches!(c, Data::Empty))).map(|i| i + 1).unwrap_or(0);
    let mut cols = vec![vec![f64::NAN; nr]; k];
    let mut text: Vec<Option<Vec<String>>> = vec![None; k];
    for (i, r) in body[..nr].iter().enumerate() {
        for j in 0..k {
            let c = r.get(j).unwrap_or(&Data::Empty);
            match c {
                Data::Float(f) => cols[j][i] = *f,
                Data::Int(v) => cols[j][i] = *v as f64,
                Data::Bool(v) => cols[j][i] = if *v { 1.0 } else { 0.0 },
                Data::DateTime(d) => cols[j][i] = d.as_f64(),
                Data::String(s) => {
                    let t = s.trim();
                    if let Ok(v) = t.parse::<f64>() {
                        cols[j][i] = v;
                    } else if !t.is_empty() {
                        text[j].get_or_insert_with(|| vec![String::new(); nr])[i] = t.to_string();
                    }
                }
                _ => {}
            }
        }
    }
    // a column is text only when it has no numbers at all
    for j in 0..k {
        if text[j].is_some() && cols[j].iter().any(|v| v.is_finite()) {
            text[j] = None;
        }
    }
    finish(names, cols, text)
}

// ------------------------------------------------------------------------------------------
// SPSS system files (PSPP's "System File Format" documentation)

struct Rd<'a> {
    b: &'a [u8],
    p: usize,
    be: bool,
}

impl<'a> Rd<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8], String> {
        if self.p + n > self.b.len() {
            return Err("the file ends early".into());
        }
        let s = &self.b[self.p..self.p + n];
        self.p += n;
        Ok(s)
    }
    fn i32(&mut self) -> Result<i32, String> {
        let s: [u8; 4] = self.take(4)?.try_into().unwrap();
        Ok(if self.be { i32::from_be_bytes(s) } else { i32::from_le_bytes(s) })
    }
    fn i64(&mut self) -> Result<i64, String> {
        let s: [u8; 8] = self.take(8)?.try_into().unwrap();
        Ok(if self.be { i64::from_be_bytes(s) } else { i64::from_le_bytes(s) })
    }
    fn f64(&mut self) -> Result<f64, String> {
        let s: [u8; 8] = self.take(8)?.try_into().unwrap();
        Ok(f64_of(s, self.be))
    }
}

fn f64_of(s: [u8; 8], be: bool) -> f64 {
    if be {
        f64::from_be_bytes(s)
    } else {
        f64::from_le_bytes(s)
    }
}

fn text_of(b: &[u8]) -> String {
    let s = match std::str::from_utf8(b) {
        Ok(s) => s.to_string(),
        Err(_) => b.iter().map(|c| *c as char).collect(),
    };
    s.trim_end_matches(['\0', ' ']).to_string()
}

pub fn read_sav(b: &[u8]) -> Result<Dataset, String> {
    if b.len() < 176 || !(&b[..4] == b"$FL2" || &b[..4] == b"$FL3") {
        return Err("not an SPSS system file".into());
    }
    let zsav = &b[..4] == b"$FL3";
    let lay_le = i32::from_le_bytes(b[64..68].try_into().unwrap());
    let be = !(lay_le == 2 || lay_le == 3);
    let mut r = Rd { b, p: 64, be };
    let _layout = r.i32()?;
    let _case_size = r.i32()?;
    let compression = r.i32()?;
    let _weight = r.i32()?;
    let _ncases = r.i32()?;
    let bias = r.f64()?;
    r.p = 176;
    // variables: (short name, width (0 numeric), first 8-byte slot, user-missing spec)
    struct Var {
        name: String,
        width: usize,
        slot: usize,
        miss: Vec<f64>,
        nmiss: i32,
    }
    let mut vars: Vec<Var> = Vec::new();
    let mut slots = 0usize;
    let mut long_names: Vec<(String, String)> = Vec::new();
    let mut very_long: Vec<(String, usize)> = Vec::new();
    loop {
        let rt = r.i32()?;
        match rt {
            2 => {
                let ty = r.i32()?;
                let has_label = r.i32()?;
                let nmiss = r.i32()?;
                let _print = r.i32()?;
                let _write = r.i32()?;
                let name = text_of(r.take(8)?);
                if has_label == 1 {
                    let len = r.i32()? as usize;
                    r.take(len.div_ceil(4) * 4)?;
                }
                let mut miss = Vec::new();
                for _ in 0..nmiss.unsigned_abs() {
                    miss.push(r.f64()?);
                }
                if ty >= 0 {
                    vars.push(Var { name, width: ty as usize, slot: slots, miss, nmiss });
                }
                slots += 1;
            }
            3 => {
                let n = r.i32()?;
                for _ in 0..n {
                    r.take(8)?;
                    let len = r.take(1)?[0] as usize;
                    r.take((len + 1).div_ceil(8) * 8 - 1)?;
                }
                if r.i32()? == 4 {
                    let n = r.i32()?;
                    r.take(4 * n.max(0) as usize)?;
                }
            }
            6 => {
                let n = r.i32()?;
                r.take(80 * n.max(0) as usize)?;
            }
            7 => {
                let sub = r.i32()?;
                let size = r.i32()? as usize;
                let count = r.i32()? as usize;
                let data = r.take(size * count)?;
                if sub == 13 {
                    for pair in text_of(data).split('\t') {
                        if let Some((s, l)) = pair.split_once('=') {
                            long_names.push((s.to_string(), l.to_string()));
                        }
                    }
                } else if sub == 14 {
                    for pair in text_of(data).split(['\0', '\t']) {
                        if let Some((s, w)) = pair.split_once('=') {
                            if let Ok(w) = w.trim().parse::<usize>() {
                                very_long.push((s.to_string(), w));
                            }
                        }
                    }
                }
            }
            999 => {
                r.i32()?;
                break;
            }
            _ => return Err(format!("unknown record type {rt} in the SPSS file")),
        }
    }
    // the case data as 8-byte slots
    let raw: Vec<u8> = if zsav {
        let zheader = r.p;
        let mut h = Rd { b, p: zheader, be };
        let _zh = h.i64()?;
        let ztrailer = h.i64()? as usize;
        let _len = h.i64()?;
        let mut t = Rd { b, p: ztrailer, be };
        let _bias = t.i64()?;
        let _zero = t.i64()?;
        let _block = t.i32()?;
        let nb = t.i32()?.max(0) as usize;
        let mut out = Vec::new();
        for _ in 0..nb {
            let _uofs = t.i64()?;
            let cofs = t.i64()? as usize;
            let _usize = t.i32()?;
            let csize = t.i32()? as usize;
            if cofs + csize > b.len() {
                return Err("a compressed block runs past the end of the file".into());
            }
            use std::io::Read;
            let mut d = flate2::read::ZlibDecoder::new(&b[cofs..cofs + csize]);
            d.read_to_end(&mut out).map_err(|e| format!("can't decompress the data: {e}"))?;
        }
        out
    } else {
        b[r.p..].to_vec()
    };
    let cells: Vec<[u8; 8]> = if compression == 0 {
        raw.chunks_exact(8).map(|c| c.try_into().unwrap()).collect()
    } else {
        // bytecode: a block of 8 codes, then the 8-byte values of the codes that need them
        let mut out = Vec::new();
        let mut p = 0;
        'outer: while p + 8 <= raw.len() {
            let codes: [u8; 8] = raw[p..p + 8].try_into().unwrap();
            p += 8;
            for c in codes {
                match c {
                    0 => {}
                    252 => break 'outer,
                    253 => {
                        if p + 8 > raw.len() {
                            break 'outer;
                        }
                        out.push(raw[p..p + 8].try_into().unwrap());
                        p += 8;
                    }
                    254 => out.push(*b"        "),
                    255 => out.push(f64::MIN.to_le_bytes()),
                    n => {
                        let v = n as f64 - bias;
                        out.push(if be { v.to_be_bytes() } else { v.to_le_bytes() });
                    }
                }
            }
        }
        out
    };
    let sysmis = f64::MIN;
    let ncase = if slots == 0 { 0 } else { cells.len() / slots };
    // very long strings: a variable of width > 255 spans several 255-wide segments; keep the
    // first segment's name and join the text
    let vl: std::collections::HashMap<String, usize> = very_long.into_iter().collect();
    let mut names = Vec::new();
    let mut cols = Vec::new();
    let mut text = Vec::new();
    let mut skip = 0usize;
    for (vi, v) in vars.iter().enumerate() {
        if skip > 0 {
            skip -= 1;
            continue;
        }
        let lname = long_names.iter().find(|(s, _)| s.eq_ignore_ascii_case(&v.name)).map(|x| x.1.clone()).unwrap_or(v.name.clone());
        names.push(lname);
        if v.width == 0 {
            let mut c = Vec::with_capacity(ncase);
            for i in 0..ncase {
                let raw8 = cells[i * slots + v.slot];
                let x = if compression != 0 && raw8 == f64::MIN.to_le_bytes() { f64::MIN } else { f64_of(raw8, be) };
                let missing = x == sysmis
                    || x == -f64::MAX
                    || (v.nmiss > 0 && v.miss.contains(&x))
                    || (v.nmiss == -2 && v.miss.len() >= 2 && x >= v.miss[0] && x <= v.miss[1])
                    || (v.nmiss == -3 && v.miss.len() >= 3 && ((x >= v.miss[0] && x <= v.miss[1]) || x == v.miss[2]));
                c.push(if missing { f64::NAN } else { x });
            }
            cols.push(c);
            text.push(None);
        } else {
            let width = vl.get(&v.name).copied().unwrap_or(v.width);
            // the segments of a very long string follow as further variables
            let mut segs = vec![vi];
            if width > 255 {
                let n = width.div_ceil(252);
                for s in 1..n {
                    if vi + s < vars.len() {
                        segs.push(vi + s);
                    }
                }
                skip = segs.len() - 1;
            }
            let mut tv = Vec::with_capacity(ncase);
            for i in 0..ncase {
                let mut s = Vec::new();
                for &sv in &segs {
                    let w = vars[sv].width.min(255);
                    let nslot = w.div_ceil(8);
                    for k in 0..nslot {
                        s.extend_from_slice(&cells[i * slots + vars[sv].slot + k]);
                    }
                    s.truncate(s.len() - (nslot * 8 - w));
                }
                tv.push(text_of(&s));
            }
            let nums: Vec<f64> = tv.iter().map(|t| t.trim().parse::<f64>().unwrap_or(f64::NAN)).collect();
            let numeric = tv.iter().all(|t| t.trim().is_empty() || t.trim().parse::<f64>().is_ok());
            cols.push(nums);
            text.push(if numeric { None } else { Some(tv) });
        }
    }
    finish(names, cols, text)
}

// ------------------------------------------------------------------------------------------
// Stata (the dta format documentation, help dta)

fn stata_missing(v: f64, ty: u16) -> bool {
    match ty {
        65530 => v > 100.0,
        65529 => v > 32740.0,
        65528 => v > 2147483620.0,
        65527 => v > 1.701e38,
        _ => v > 8.988e307,
    }
}

pub fn read_dta(b: &[u8]) -> Result<Dataset, String> {
    if b.starts_with(b"<stata_dta>") {
        return read_dta_new(b);
    }
    if b.len() < 109 || !(113..=115).contains(&b[0]) {
        return Err("not a Stata file this program reads (formats 113-115 and 117-119)".into());
    }
    let ver = b[0];
    let be = b[1] == 1;
    let mut r = Rd { b, p: 4, be };
    let u16v = |r: &mut Rd| -> Result<usize, String> {
        let s: [u8; 2] = r.take(2)?.try_into().unwrap();
        Ok(if r.be { u16::from_be_bytes(s) } else { u16::from_le_bytes(s) } as usize)
    };
    let nvar = u16v(&mut r)?;
    let nobs = r.i32()? as usize;
    r.take(81 + 18)?;
    let types: Vec<u16> = r.take(nvar)?.iter().map(|t| match t {
        251 => 65530,
        252 => 65529,
        253 => 65528,
        254 => 65527,
        255 => 65526,
        n => *n as u16,
    }).collect();
    let names: Vec<String> = (0..nvar).map(|_| r.take(33).map(text_of)).collect::<Result<_, _>>()?;
    r.take(2 * (nvar + 1))?;
    r.take(nvar * if ver == 113 { 12 } else { 49 })?;
    r.take(nvar * 33)?;
    r.take(nvar * 81)?;
    loop {
        let t = r.take(1)?[0];
        let len = r.i32()? as usize;
        if t == 0 && len == 0 {
            break;
        }
        r.take(len)?;
    }
    stata_rows(&mut r, &names, &types, nobs)
}

fn read_dta_new(b: &[u8]) -> Result<Dataset, String> {
    let find = |tag: &str, from: usize| -> Option<usize> { b[from..].windows(tag.len()).position(|w| w == tag.as_bytes()).map(|i| i + from + tag.len()) };
    let rel = find("<release>", 0).ok_or("no release tag")?;
    let ver: u32 = text_of(&b[rel..rel + 3]).parse().map_err(|_| "bad release")?;
    let bo = find("<byteorder>", 0).ok_or("no byteorder tag")?;
    let be = &b[bo..bo + 3] == b"MSF";
    let mut r = Rd { b, p: find("<K>", 0).ok_or("no K tag")?, be };
    let nvar = if ver >= 119 {
        r.i32()? as usize
    } else {
        let s: [u8; 2] = r.take(2)?.try_into().unwrap();
        (if be { u16::from_be_bytes(s) } else { u16::from_le_bytes(s) }) as usize
    };
    r.p = find("<N>", r.p).ok_or("no N tag")?;
    let nobs = if ver >= 118 { r.i64()? as usize } else { r.i32()? as usize };
    r.p = find("<variable_types>", r.p).ok_or("no variable_types tag")?;
    let mut types = Vec::with_capacity(nvar);
    for _ in 0..nvar {
        let s: [u8; 2] = r.take(2)?.try_into().unwrap();
        types.push(if be { u16::from_be_bytes(s) } else { u16::from_le_bytes(s) });
    }
    r.p = find("<varnames>", r.p).ok_or("no varnames tag")?;
    let w = if ver >= 118 { 129 } else { 33 };
    let names: Vec<String> = (0..nvar).map(|_| r.take(w).map(text_of)).collect::<Result<_, _>>()?;
    r.p = find("<data>", r.p).ok_or("no data tag")?;
    stata_rows(&mut r, &names, &types, nobs)
}

fn stata_rows(r: &mut Rd, names: &[String], types: &[u16], nobs: usize) -> Result<Dataset, String> {
    let nvar = names.len();
    let mut cols = vec![Vec::with_capacity(nobs); nvar];
    let mut text: Vec<Option<Vec<String>>> = types.iter().map(|t| if *t <= 2045 { Some(Vec::with_capacity(nobs)) } else { None }).collect();
    for _ in 0..nobs {
        for j in 0..nvar {
            let t = types[j];
            let v = match t {
                65530 => r.take(1)?[0] as i8 as f64,
                65529 => {
                    let s: [u8; 2] = r.take(2)?.try_into().unwrap();
                    (if r.be { i16::from_be_bytes(s) } else { i16::from_le_bytes(s) }) as f64
                }
                65528 => r.i32()? as f64,
                65527 => {
                    let s: [u8; 4] = r.take(4)?.try_into().unwrap();
                    (if r.be { f32::from_be_bytes(s) } else { f32::from_le_bytes(s) }) as f64
                }
                65526 => r.f64()?,
                32768 => {
                    r.take(8)?;
                    f64::NAN
                }
                n => {
                    let s = text_of(r.take(n as usize)?);
                    let v = s.trim().parse::<f64>().unwrap_or(f64::NAN);
                    text[j].as_mut().unwrap().push(s);
                    cols[j].push(v);
                    continue;
                }
            };
            cols[j].push(if t >= 65526 && stata_missing(v, t) { f64::NAN } else { v });
        }
    }
    for j in 0..nvar {
        if let Some(tv) = &text[j] {
            if tv.iter().all(|s| s.trim().is_empty() || s.trim().parse::<f64>().is_ok()) {
                text[j] = None;
            }
        }
    }
    finish(names.to_vec(), cols, text)
}
