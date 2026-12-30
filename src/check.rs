//! Concordance vs a reference 23andMe file, and the independent trio Mendelian check.
use crate::util::{commas, is_autosome, norm_chrom};
use anyhow::{Context, Result};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::{BufRead, BufReader};

type Key = (String, u64);

/// An insertion/deletion genotype (`DD`, `DI`, `I` ...).
fn is_indel(g: &str) -> bool {
    !g.is_empty() && g.bytes().all(|b| b == b'D' || b == b'I')
}

/// (chrom, pos) -> raw upper-case base genotype, and the number of indel rows left out: a file
/// can hold a base row and several indel rows at one position, and an `I`/`D` can neither be
/// compared with letters nor with another row's alleles.
pub fn load(path: &str, chroms: Option<&[String]>) -> Result<(HashMap<Key, String>, u64)> {
    let f = std::fs::File::open(path).with_context(|| format!("not found: {path}"))?;
    let mut d: HashMap<Key, String> = HashMap::new();
    let mut indels = 0u64;
    let mut buf = Vec::new();
    let mut rd = BufReader::with_capacity(1 << 20, f);
    while {
        buf.clear();
        rd.read_until(b'\n', &mut buf)? > 0
    } {
        if buf.first() == Some(&b'#') {
            continue;
        }
        let l = String::from_utf8_lossy(&buf);
        let f: Vec<&str> = l.trim_end_matches(['\r', '\n']).split('\t').collect();
        if f.len() < 4 {
            continue;
        }
        let chrom = norm_chrom(f[1]);
        if chroms.is_some_and(|c| !c.contains(&chrom)) {
            continue;
        }
        if let Ok(p) = f[2].trim().parse() {
            let g = f[3].trim().to_uppercase();
            if is_indel(&g) {
                indels += 1;
            } else if g.contains('-') {
                // a no-call (perhaps of an indel row) never hides the base row's genotype
                d.entry((chrom, p)).or_insert(g);
            } else {
                d.insert((chrom, p), g);
            }
        }
    }
    Ok((d, indels))
}

/// Sorted unique alleles: AG == GA, hemizygous 'C' == 'CC'; no-call -> "--".
pub fn norm(g: &str) -> String {
    let mut v: Vec<char> = g.chars().filter(|c| "ACGTDI".contains(*c)).collect();
    v.sort_unstable();
    v.dedup();
    if v.is_empty() {
        "--".into()
    } else {
        v.into_iter().collect()
    }
}

pub fn validate(
    a_path: &str,
    b_path: &str,
    chroms: Option<&[String]>,
    show: usize,
) -> Result<(String, serde_json::Value)> {
    let ((a, a_indels), (b, b_indels)) = (load(a_path, chroms)?, load(b_path, chroms)?);
    let (mut both, mut m, mut mm, mut an_bc, mut bn_ac, mut bn, mut a_called, mut shared) =
        (0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    let mut cat: BTreeMap<String, u64> = BTreeMap::new();
    let mut ex = Vec::new();
    let zyg = |g: &str| {
        if g == "--" {
            "nocall"
        } else if g.len() == 1 {
            "hom"
        } else {
            "het"
        }
    };
    let mut keys: Vec<&Key> = a.keys().filter(|k| b.contains_key(*k)).collect();
    keys.sort();
    for k in keys {
        shared += 1;
        let (ga, gb) = (norm(&a[k]), norm(&b[k]));
        let (x, y) = (ga == "--", gb == "--");
        a_called += u64::from(!x);
        match (x, y) {
            (true, true) => bn += 1,
            (true, false) => an_bc += 1,
            (false, true) => bn_ac += 1,
            _ => {
                both += 1;
                if ga == gb {
                    m += 1;
                } else {
                    mm += 1;
                    *cat.entry(format!("{} vs {}", zyg(&ga), zyg(&gb)))
                        .or_default() += 1;
                    if ex.len() < show {
                        ex.push(format!("    {}:{:<12} {ga} / {gb}", k.0, k.1));
                    }
                }
            }
        }
    }
    let conc = if both > 0 {
        format!("{:.3}%", 100.0 * m as f64 / both as f64)
    } else {
        "n/a (no site is called in both files)".into()
    };
    let cr = if shared > 0 {
        100.0 * a_called as f64 / shared as f64
    } else {
        0.0
    };
    let mut o = String::new();
    let (eq, da) = ("=".repeat(64), "-".repeat(64));
    let _ = writeln!(
        o,
        "{eq}\n  OpaqsBamExtractor CONCORDANCE vs reference\n{eq}"
    );
    let _ = writeln!(
        o,
        "  OpaqsBamExtractor file   : {a_path}\n  Reference file : {b_path}"
    );
    if let Some(c) = chroms {
        let _ = writeln!(o, "  Restricted to  : {}", c.join(", "));
    }
    let _ = writeln!(
        o,
        "  Shared sites             : {}\n  Both called (comparable) : {}\n  Concordant genotypes     : {}\n  Discordant genotypes     : {}",
        commas(shared),
        commas(both),
        commas(m),
        commas(mm)
    );
    let _ = writeln!(
        o,
        "  >>> CONCORDANCE          : {conc}  at {cr:.2}% call rate (the two must be read together: a stricter depth floor raises the first by lowering the second)"
    );
    if a_indels + b_indels > 0 {
        let _ = writeln!(
            o,
            "  Insertion/deletion rows  : {} / {} (I/D genotypes, not compared)",
            commas(a_indels),
            commas(b_indels)
        );
    }
    let _ = writeln!(
        o,
        "{da}\n  Both no-call             : {}\n  OpaqsBamExtractor no-call, ref call: {}\n  ref no-call, OpaqsBamExtractor call: {}",
        commas(bn),
        commas(an_bc),
        commas(bn_ac)
    );
    if !cat.is_empty() {
        let _ = writeln!(o, "{da}\n  Discordance types:");
        let mut v: Vec<_> = cat.iter().collect();
        v.sort_by(|x, y| y.1.cmp(x.1));
        for (k, n) in v {
            let _ = writeln!(o, "    {k:<24} {}", commas(*n));
        }
    }
    if !ex.is_empty() {
        let _ = writeln!(
            o,
            "{da}\n  Example discordant sites (chrom,pos  OpaqsBamExtractor / ref):\n{}",
            ex.join("\n")
        );
    }
    let _ = writeln!(o, "{eq}");
    let j = serde_json::json!({"ours": a_path, "reference": b_path, "chroms": chroms, "shared": shared, "both_called": both,
        "concordant": m, "discordant": mm, "concordance": (both > 0).then(|| m as f64 / both as f64),
        "ours_call_rate_at_shared": (shared > 0).then(|| a_called as f64 / shared as f64),
        "indel_rows_not_compared": [a_indels, b_indels],
        "both_nocall": bn, "ours_nocall_ref_called": an_bc, "ref_nocall_ours_called": bn_ac, "discordance_types": cat});
    Ok((o, j))
}

fn alleles(g: &str) -> Option<[char; 2]> {
    let v: Vec<char> = g.chars().filter(|c| "ACGT".contains(*c)).collect();
    match v.len() {
        1 => Some([v[0], v[0]]),
        2 => Some([v[0], v[1]]),
        _ => None,
    }
}

pub fn trio(
    child: &str,
    father: &str,
    mother: &str,
    chroms: Option<&[String]>,
) -> Result<(String, serde_json::Value)> {
    let (c, d, m) = (
        load(child, chroms)?.0,
        load(father, chroms)?.0,
        load(mother, chroms)?.0,
    );
    let (mut n, mut err, mut nx, mut ex_) = (0u64, 0u64, 0u64, 0u64);
    let mut by: BTreeMap<&str, (u64, u64)> = BTreeMap::new();
    let mut ex = Vec::new();
    let mut keys: Vec<&Key> = c
        .keys()
        .filter(|k| d.contains_key(*k) && m.contains_key(*k))
        .collect();
    keys.sort();
    for k in keys {
        let (cg, dg, mg) = (&c[k], &d[k], &m[k]);
        let (Some(cn), Some(dn), Some(mn)) = (alleles(cg), alleles(dg), alleles(mg)) else {
            continue;
        };
        if is_autosome(&k.0) {
            n += 1;
            let z = if cn[0] == cn[1] { "hom" } else { "het" };
            let ok = (dn.contains(&cn[0]) && mn.contains(&cn[1]))
                || (mn.contains(&cn[0]) && dn.contains(&cn[1]));
            let e = by.entry(z).or_default();
            e.0 += 1;
            if !ok {
                err += 1;
                e.1 += 1;
                if ex.len() < 10 {
                    ex.push(format!("    {}:{:<12} {cg} / {dg} / {mg}", k.0, k.1));
                }
            }
        } else if k.0 == "X" && cg.chars().filter(|x| "ACGT".contains(*x)).count() == 1 {
            nx += 1;
            ex_ += u64::from(!mn.contains(&cn[0]));
        }
    }
    let eq = "=".repeat(64);
    let mut o = String::new();
    let _ = writeln!(
        o,
        "{eq}\n  OpaqsBamExtractor TRIO MENDELIAN CHECK (independent: parental arrays)\n{eq}"
    );
    let _ = writeln!(
        o,
        "  child  : {child}\n  father : {father}\n  mother : {mother}"
    );
    let _ = writeln!(
        o,
        "  autosomal sites called in all three : {}\n  Mendelian errors                     : {}",
        commas(n),
        commas(err)
    );
    if n > 0 {
        let _ = writeln!(
            o,
            "  >>> MENDELIAN ERROR RATE             : {:.3}%  (array error alone is typically 0.1-0.3%)",
            100.0 * err as f64 / n as f64
        );
    }
    for z in ["hom", "het"] {
        if let Some(&(t, e)) = by.get(z).filter(|v| v.0 > 0) {
            let _ = writeln!(
                o,
                "      child {z:<3}: {} / {} ({:.3}%)",
                commas(e),
                commas(t),
                100.0 * e as f64 / t as f64
            );
        }
    }
    if nx > 0 {
        let _ = writeln!(
            o,
            "  male-X hemizygous sites vs mother    : {} / {} inconsistent ({:.3}%)",
            commas(ex_),
            commas(nx),
            100.0 * ex_ as f64 / nx as f64
        );
    }
    if !ex.is_empty() {
        let _ = writeln!(
            o,
            "  example errors (chrom:pos  child / father / mother):\n{}",
            ex.join("\n")
        );
    }
    let _ = writeln!(o, "{eq}");
    let j = serde_json::json!({"engine_version": crate::util::VERSION, "child": child, "father": father, "mother": mother,
        "chroms": chroms, "autosomal_sites": n, "mendelian_errors": err, "error_rate": (n > 0).then(|| err as f64 / n as f64),
        "by_child_zygosity": by.iter().map(|(z, (t, e))| (z.to_string(), serde_json::json!({"n": t, "errors": e}))).collect::<serde_json::Map<_, _>>(),
        "male_x_sites": nx, "male_x_inconsistent": ex_});
    Ok((o, j))
}

/// Chromosome name -> small id, so (chrom, pos) keys stay one `u64`.
#[derive(Debug, Default)]
/// Chromosome-name interner. Names are normalised first (`chr1` = `1`, `M`/`chrM` = `MT`), so
/// a caller's VCF, a 23andMe-format file and our output that spell chromosomes differently still meet.
struct Interner(HashMap<String, u64>);
impl Interner {
    fn canon(chrom: &str) -> std::borrow::Cow<'_, str> {
        if chrom.starts_with("chr") || chrom == "M" {
            std::borrow::Cow::Owned(norm_chrom(chrom))
        } else {
            std::borrow::Cow::Borrowed(chrom)
        }
    }
    fn key(&mut self, chrom: &str, pos: u64) -> u64 {
        let c = Self::canon(chrom);
        let id = if let Some(&id) = self.0.get(c.as_ref()) {
            id
        } else {
            let n = self.0.len() as u64;
            self.0.insert(c.into_owned(), n);
            n
        };
        id << 40 | pos
    }
    fn get(&self, chrom: &str, pos: u64) -> Option<u64> {
        self.0
            .get(Self::canon(chrom).as_ref())
            .map(|id| id << 40 | pos)
    }
}

/// Every line of a (b)gzipped or plain text file, `#` lines skipped.
fn for_each_line(path: &str, f: &mut dyn FnMut(&str)) -> Result<()> {
    let file = std::fs::File::open(path).with_context(|| format!("not found: {path}"))?;
    let rd: Box<dyn BufRead> = if path.ends_with(".gz") {
        Box::new(BufReader::with_capacity(
            1 << 20,
            flate2::read::MultiGzDecoder::new(file),
        ))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, file))
    };
    let mut rd = rd;
    let mut buf = Vec::new();
    while {
        buf.clear();
        rd.read_until(b'\n', &mut buf)? > 0
    } {
        if buf.first() == Some(&b'#') {
            continue;
        }
        let l = String::from_utf8_lossy(&buf);
        f(l.trim_end_matches(['\r', '\n']));
    }
    Ok(())
}

/// The genotype letters of a VCF record whose alleles are all single bases; `None` for any other
/// record or an incomplete genotype. Records with several ALTs count: leaving them out hid that
/// every site with two different ALTs was called wrongly before 2.2.0.
fn snv_genotype(refa: &str, alts: &str, format: &str, sample: &str) -> Option<String> {
    let alleles: Vec<&str> = std::iter::once(refa).chain(alts.split(',')).collect();
    if alleles
        .iter()
        .any(|a| a.len() != 1 || !"ACGT".contains(&a.to_ascii_uppercase()))
    {
        return None;
    }
    let gi = format.split(':').position(|k| k == "GT")?;
    sample
        .split(':')
        .nth(gi)?
        .split(['/', '|'])
        .map(|a| alleles.get(a.parse::<usize>().ok()?).copied())
        .collect::<Option<String>>()
        .map(|g| g.to_ascii_uppercase())
}

/// DRAGEN SNV truth: PASS SNVs with a full genotype -> normalised genotype, plus every
/// position the VCF has a record for (any FILTER). Same fields `bcftools query
/// -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%GT]'` gives for the first sample.
fn load_dragen(path: &str, ids: &mut Interner) -> Result<(HashMap<u64, String>, HashSet<u64>)> {
    let (mut d, mut seen) = (HashMap::new(), HashSet::new());
    for_each_line(path, &mut |l| {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 10 {
            return;
        }
        let Ok(pos) = f[1].parse::<u64>() else {
            return;
        };
        let key = ids.key(f[0], pos);
        seen.insert(key);
        if (f[6] == "PASS" || f[6] == ".")
            && let Some(g) = snv_genotype(f[3], f[4], f[8], f[9])
        {
            d.insert(key, norm(&g));
        }
    })?;
    Ok((d, seen))
}

fn genotype_token_ok(g: &str) -> bool {
    let b = g.as_bytes();
    matches!(g, "--" | "-" | "DD" | "II" | "DI")
        || (b.len() == 1 && b"ACGTID".contains(&b[0]))
        || (b.len() == 2 && b"ACGT".contains(&b[0]) && b"ACGT".contains(&b[1]))
}

/// Structural integrity + concordance vs a 23andMe-format file (same BAM) and vs DRAGEN (independent
/// caller, same BAM; reported in three directions because its VCF is variants-only).
#[allow(clippy::too_many_lines)]
pub fn doublecheck(
    ours: &str,
    compare: &str,
    dragen: &str,
    log: &mut dyn FnMut(&str),
) -> Result<(String, serde_json::Value)> {
    for (p, what) in [
        (ours, "OpaqsBamExtractor output"),
        (compare, "23andMe-format file"),
        (dragen, "DRAGEN VCF"),
    ] {
        if !std::path::Path::new(p).exists() {
            anyhow::bail!("{what} not found: {p} (pass --compare/--dragen explicitly)");
        }
    }
    let mut ids = Interner::default();
    log("Loading the 23andMe-format file ...");
    let mut ck: HashMap<u64, String> = HashMap::new();
    for_each_line(compare, &mut |l| {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() >= 4
            && let Ok(pos) = f[2].parse::<u64>()
        {
            let g = f[3].trim().to_uppercase();
            if !is_indel(&g) {
                ck.insert(ids.key(f[1], pos), norm(&g));
            }
        }
    })?;
    log(&format!("  its sites: {}", commas(ck.len() as u64)));
    log("Loading DRAGEN SNV calls ...");
    let (dr, dr_seen) = load_dragen(dragen, &mut ids)?;
    log(&format!(
        "  DRAGEN PASS SNVs: {} (records of any FILTER: {})",
        commas(dr.len() as u64),
        commas(dr_seen.len() as u64)
    ));

    let (mut total, mut bad_fields, mut bad_geno, mut order_err, mut nocall) =
        (0u64, 0u64, 0u64, 0u64, 0u64);
    let mut per_chrom: BTreeMap<String, u64> = BTreeMap::new();
    let mut last_pos: HashMap<String, u64> = HashMap::new();
    let (mut ck_comp, mut ck_match) = (0u64, 0u64);
    let (mut dr_comp, mut dr_match, mut dr_nocall, mut dr_absent_het) = (0u64, 0u64, 0u64, 0u64);
    let mut examples: Vec<String> = Vec::new();
    let mut indel_rows = 0u64;
    // The rows of one position, which can be a base row and several indel rows: the position
    // counts as "we did not call it" only when no row there has a base genotype.
    let (mut here, mut here_called, mut here_nocall) = (None::<u64>, false, false);
    for_each_line(ours, &mut |l| {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != 4 {
            bad_fields += 1;
            return;
        }
        let (chrom, pos_s, geno) = (f[1], f[2], f[3]);
        total += 1;
        *per_chrom.entry(chrom.to_string()).or_default() += 1;
        if !genotype_token_ok(geno) {
            bad_geno += 1;
        }
        let Ok(pos) = pos_s.parse::<u64>() else {
            bad_fields += 1;
            return;
        };
        if last_pos.get(chrom).is_some_and(|&p| pos < p) {
            order_err += 1;
        }
        last_pos.insert(chrom.to_string(), pos);
        if geno == "--" || geno == "-" {
            nocall += 1;
        }
        if is_indel(geno) {
            indel_rows += 1;
            return;
        }
        let gn = norm(geno);
        let key = ids.get(chrom, pos);
        if key != here {
            dr_nocall +=
                u64::from(here_nocall && !here_called && here.is_some_and(|k| dr.contains_key(&k)));
            (here, here_called, here_nocall) = (key, false, false);
        }
        here_called |= gn != "--";
        here_nocall |= gn == "--";
        if let Some(c) = key.and_then(|k| ck.get(&k))
            && c != "--"
            && gn != "--"
        {
            ck_comp += 1;
            ck_match += u64::from(*c == gn);
        }
        if let Some(d) = key.and_then(|k| dr.get(&k)) {
            if gn != "--" {
                dr_comp += 1;
                if *d == gn {
                    dr_match += 1;
                } else if examples.len() < 8 {
                    // `d` is a set of letters: one letter is a homozygote
                    let d = if d.len() == 1 { d.repeat(2) } else { d.clone() };
                    examples.push(format!("      {chrom}:{pos_s}  {geno} / {d}"));
                }
            }
        } else {
            let b = gn.as_bytes();
            if b.len() == 2
                && b[0] != b[1]
                && b"ACGT".contains(&b[0])
                && b"ACGT".contains(&b[1])
                && !key.is_some_and(|k| dr_seen.contains(&k))
            {
                dr_absent_het += 1;
            }
        }
    })?;
    dr_nocall +=
        u64::from(here_nocall && !here_called && here.is_some_and(|k| dr.contains_key(&k)));

    let (eq, da) = ("=".repeat(66), "-".repeat(66));
    let mut o = String::new();
    let _ = writeln!(o, "{eq}\n  OpaqsBamExtractor DOUBLE-CHECK\n{eq}");
    let _ = writeln!(o, "  File: {ours}");
    if total == 0 {
        let _ = writeln!(o, "  No genotype lines found (empty or malformed file).");
        return Ok((
            o,
            serde_json::json!({"engine_version": crate::util::VERSION, "total": 0}),
        ));
    }
    let pct = |a: u64, b: u64| 100.0 * a as f64 / b.max(1) as f64;
    let _ = writeln!(o, "  Total genotype lines : {}", commas(total));
    let _ = writeln!(
        o,
        "  No-calls             : {} ({:.2}%)",
        commas(nocall),
        pct(nocall, total)
    );
    let _ = writeln!(
        o,
        "  Call rate            : {:.3}%",
        pct(total - nocall, total)
    );
    if indel_rows > 0 {
        let _ = writeln!(
            o,
            "  I/D genotypes        : {} (the comparisons below are for bases only)",
            commas(indel_rows)
        );
    }
    let _ = writeln!(o, "{da}\n  STRUCTURAL INTEGRITY");
    let _ = writeln!(o, "    malformed lines (!=4 cols / bad pos): {bad_fields}");
    let _ = writeln!(o, "    invalid genotype tokens            : {bad_geno}");
    let _ = writeln!(o, "    out-of-order positions             : {order_err}");
    let present: Vec<&str> = crate::util::CHROMS
        .iter()
        .map(|c| c.0)
        .filter(|c| per_chrom.contains_key(*c))
        .collect();
    let odd: Vec<&String> = per_chrom
        .keys()
        .filter(|c| crate::util::chrom_index(c).is_none())
        .collect();
    let _ = writeln!(
        o,
        "    chromosomes present                : {} ({})",
        per_chrom.len(),
        present.join(", ")
    );
    let _ = writeln!(
        o,
        "    non-canonical contigs              : {}",
        if odd.is_empty() {
            "none".to_string()
        } else {
            format!("{odd:?}")
        }
    );
    let _ = writeln!(
        o,
        "{da}\n  CONCORDANCE vs the 23andMe-format file (if it was made from the SAME BAM: consistency, not independence)"
    );
    let _ = writeln!(o, "    comparable sites : {}", commas(ck_comp));
    let _ = writeln!(o, "    concordant       : {}", commas(ck_match));
    let _ = writeln!(
        o,
        "{}",
        if ck_comp > 0 {
            format!("    >>> {:.3}%", pct(ck_match, ck_comp))
        } else {
            "    n/a".into()
        }
    );
    let _ = writeln!(
        o,
        "{da}\n  CONCORDANCE vs DRAGEN SNV caller (same BAM, independent caller)"
    );
    let _ = writeln!(o, "    both-called sites: {}", commas(dr_comp));
    let _ = writeln!(o, "    concordant       : {}", commas(dr_match));
    let _ = writeln!(
        o,
        "{}",
        if dr_comp > 0 {
            format!(
                "    >>> {:.3}%  (genotype agreement where both call)",
                pct(dr_match, dr_comp)
            )
        } else {
            "    n/a".into()
        }
    );
    let _ = writeln!(
        o,
        "    OpaqsBamExtractor no-call where DRAGEN called: {} (conservative, not miscalls)",
        commas(dr_nocall)
    );
    let _ = writeln!(
        o,
        "    OpaqsBamExtractor SNV-het where DRAGEN has NO record (any FILTER): {} (candidate false hets / paralogs, {:.3}% of sites)",
        commas(dr_absent_het),
        pct(dr_absent_het, total)
    );
    if !examples.is_empty() {
        let _ = writeln!(
            o,
            "    example DRAGEN mismatches (chrom:pos OpaqsBamExtractor / DRAGEN):\n{}",
            examples.join("\n")
        );
    }
    let _ = writeln!(o, "{eq}");
    let size = |p: &str| std::fs::metadata(p).map(|m| m.len()).ok();
    let j = serde_json::json!({
        "engine_version": crate::util::VERSION,
        "date": chrono::Local::now().format("%Y-%m-%d %H:%M:%S %z").to_string(),
        "inputs": {
            "ours": {"path": ours, "size": size(ours)},
            "compare": {"path": compare, "size": size(compare)},
            "dragen": {"path": dragen, "size": size(dragen)},
        },
        "dragen_reader": "built-in VCF reader (bcftools query fields)",
        "total": total, "nocall": nocall, "indel_genotypes_not_compared": indel_rows, "call_rate": (total - nocall) as f64 / total as f64,
        "structural": {"malformed": bad_fields, "bad_genotype": bad_geno,
                       "out_of_order": order_err, "chromosomes": per_chrom},
        "compare": {"comparable": ck_comp, "concordant": ck_match,
                        "concordance": (ck_comp > 0).then(|| ck_match as f64 / ck_comp as f64),
                        "note": "same-BAM second caller, not an independent assay"},
        "dragen": {"both_called": dr_comp, "concordant": dr_match,
                   "concordance": (dr_comp > 0).then(|| dr_match as f64 / dr_comp as f64),
                   "ours_nocall_dragen_called": dr_nocall,
                   "ours_het_dragen_absent": dr_absent_het},
    });
    Ok((o, j))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chromosome_spellings_meet() {
        let mut ids = Interner::default();
        let k = ids.key("chr1", 5);
        assert_eq!(ids.key("1", 5), k);
        assert_eq!(ids.get("chr1", 5), Some(k));
        let m = ids.key("MT", 3);
        assert_eq!((ids.key("chrM", 3), ids.key("M", 3)), (m, m));
        assert_ne!(ids.key("2", 5), k);
    }
    #[test]
    fn norm_collapses() {
        assert_eq!(norm("GA"), "AG");
        assert_eq!(norm("C"), norm("CC"));
        assert_eq!(norm("--"), "--");
        assert_eq!(norm("DI"), "DI");
    }
    fn write(dir: &std::path::Path, name: &str, text: &str) -> String {
        let p = dir.join(name);
        std::fs::write(&p, text).expect("write");
        p.to_string_lossy().into_owned()
    }

    /// One position with a base row and indel rows: the last row used to replace the base.
    #[test]
    fn indel_rows_are_not_compared_with_bases() {
        let dir = tempfile::tempdir().expect("dir");
        let ours = write(
            dir.path(),
            "ours.txt",
            "# x\nrs1\t1\t100\tAG\nrs2\t1\t100\tDD\nrs3\t1\t100\t--\n\
             rs4\t1\t200\t--\nrs5\t1\t300\tCC\nrs6\t1\t400\tAC\n",
        );
        // the reference spells chromosomes the other way
        let kit = write(
            dir.path(),
            "kit.txt",
            "rs1\tchr1\t100\tGA\nrs4\tchr1\t200\tTT\nrs5\tchr1\t300\tII\nrs6\tchr1\t400\tAA\n",
        );
        let (text, j) = validate(&ours, &kit, None, 5).expect("validate");
        assert_eq!(
            (&j["both_called"], &j["concordant"], &j["discordant"]),
            (&2.into(), &1.into(), &1.into()),
            "{text}"
        );
        assert_eq!(j["ours_nocall_ref_called"], 1);
        assert_eq!(j["indel_rows_not_compared"], serde_json::json!([1, 1]));
        let (text, _) = validate(&ours, &kit, Some(&["2".into()]), 5).expect("validate");
        assert!(text.contains("n/a"), "nothing compared is not 0 %: {text}");

        let vcf = write(
            dir.path(),
            "dragen.vcf",
            "##x\n1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30\n\
             1\t200\t.\tT\tC\t50\tPASS\t.\tGT\t1/1\n\
             1\t400\t.\tG\tA,C\t50\tPASS\t.\tGT\t1/2\n",
        );
        let (text, j) = doublecheck(&ours, &kit, &vcf, &mut |_| {}).expect("doublecheck");
        assert_eq!(
            (&j["dragen"]["both_called"], &j["dragen"]["concordant"]),
            (&2.into(), &2.into()),
            "{text}"
        );
        // 1:100 has a base genotype next to its no-call row; only 1:200 was not called
        assert_eq!(j["dragen"]["ours_nocall_dragen_called"], 1);
        assert_eq!(j["indel_genotypes_not_compared"], 1);
    }

    #[test]
    fn dragen_records_with_several_alts_are_read() {
        let g = |r, a, gt| snv_genotype(r, a, "GT:DP", gt);
        assert_eq!(g("G", "A,T", "1/2:30").as_deref(), Some("AT"));
        assert_eq!(g("G", "A", "0|1:30").as_deref(), Some("GA"));
        assert_eq!(g("G", "A", "1:30").as_deref(), Some("A"));
        for (r, a, gt) in [
            ("G", "A", "./."),
            ("G", "A", "0/."),
            ("G", "A", "0/2"),
            ("G", "GT", "0/1"),
            ("G", "A,GT", "0/1"),
            ("GT", "G", "0/1"),
            ("G", "*", "0/1"),
        ] {
            assert_eq!(g(r, a, gt), None, "{r} {a} {gt}");
        }
    }

    #[test]
    fn alleles_hemizygous() {
        assert_eq!(alleles("C"), Some(['C', 'C']));
        assert_eq!(alleles("--"), None);
    }
}
