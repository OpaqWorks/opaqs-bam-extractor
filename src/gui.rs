//! egui front end: every job is this exe re-launched in CLI mode, streamed into the log.
use eframe::egui::{self, Color32, RichText};
use opaqs_bam_extractor::util;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::process::{Child, Stdio};
use std::sync::{Arc, Mutex};

const TITLE: &str = "OpaqsBamExtractor: BAM Toolkit (23andMe extractor + BAM analyzer)";

#[derive(PartialEq, Eq, Clone, Copy)]
enum Tpl {
    Dbsnp,
    /// A list the user names: any 23andMe-format file or VCF.
    Own,
}

#[derive(Debug)]
struct Job {
    child: Child,
    name: String,
    /// It writes a genotype file (the other jobs only read one).
    extracts: bool,
    /// The threads that copy the child's output into the log.
    readers: Vec<std::thread::JoinHandle<()>>,
}

struct App {
    bam: String,
    reference: String,
    tpl: Tpl,
    /// The file behind each choice of the SNP list; empty until one is set.
    own_list: String,
    dbsnp: String,
    out: String,
    sex: usize,
    chroms: String,
    indels: bool,
    baq: bool,
    resume: bool,
    hemi_double: bool,
    father: String,
    mother: String,
    /// The two files the checks compare the result with: another 23andMe-format file of the
    /// same person, and a variant caller's VCF of the same sample.
    compare: String,
    dragen: String,
    log: Arc<Mutex<Vec<String>>>,
    job: Option<Job>,
    progress: (usize, usize),
    status: String,
    /// First log line of the current job: the progress bar reads nothing older.
    job_log: usize,
    /// Output of an extraction that was started and has not finished well: whatever file has
    /// that name is the result of an earlier run.
    unfinished: Option<String>,
    autorun_done: bool,
}

impl App {
    fn new() -> Self {
        let bam = util::bam_default();
        let own_list = util::ck_default();
        Self {
            bam: if Path::new(&bam).exists() {
                bam
            } else {
                String::new()
            },
            reference: util::ref_default(),
            // the list this PC is set up with, when there is one
            tpl: if own_list.is_empty() {
                Tpl::Dbsnp
            } else {
                Tpl::Own
            },
            own_list,
            out: String::new(),
            sex: 0,
            chroms: String::new(),
            indels: false,
            baq: false,
            resume: false,
            hemi_double: false,
            father: util::father_default(),
            mother: util::mother_default(),
            dbsnp: util::dbsnp_default(),
            compare: util::ck_default(),
            dragen: util::dragen_default(),
            log: Arc::new(Mutex::new(Vec::new())),
            job: None,
            progress: (0, 0),
            status: "Ready.".into(),
            job_log: 0,
            unfinished: None,
            autorun_done: false,
        }
    }

    fn template(&self) -> String {
        match self.tpl {
            Tpl::Dbsnp => self.dbsnp.clone(),
            Tpl::Own => self.own_list.clone(),
        }
    }

    /// The child CLI treats a blank argument as "use the default from the environment or the
    /// defaults file", which could be another person's file. A blank field the user left empty
    /// therefore stops the action here instead.
    fn blank(fields: &[(&str, &str)]) -> Option<String> {
        fields
            .iter()
            .find(|(_, v)| v.trim().is_empty())
            .map(|(what, _)| format!("ERROR: no {what} is set"))
    }

    fn out_path(&self) -> String {
        if !self.out.trim().is_empty() {
            return self.out.trim().into();
        }
        let stem = |p: &str, or: &str| {
            Path::new(p)
                .file_stem()
                .map_or(or.to_string(), |s| s.to_string_lossy().into_owned())
        };
        // The name says what is in the file, so a test on one chromosome does not replace the
        // whole genome extracted before it.
        let mut what = match self.tpl {
            Tpl::Dbsnp => "_dbSNP",
            Tpl::Own => "",
        }
        .to_string();
        if self.indels {
            what.push_str("_indels");
        }
        if !self.chroms.trim().is_empty() {
            let list = util::chrom_list(&self.chroms).map_or("some".into(), |c| c.join("-"));
            what.push_str("_chr");
            what.push_str(&list);
        }
        Path::new(&self.bam)
            .with_file_name(format!(
                "{}_OpaqsBamExtractor_23andMe{what}.txt",
                stem(&self.bam, "sample")
            ))
            .to_string_lossy()
            .into_owned()
    }

    /// Say so when the checks are about to read a file the last extraction did not write.
    fn warn_if_old(&self, out: &str) {
        if self.unfinished.as_deref() == Some(out) && Path::new(out).exists() {
            self.push(
                "WARNING: the last extraction into this file did not finish. What follows is \
                 about the result of an EARLIER run.",
            );
        }
    }

    fn push(&self, s: impl Into<String>) {
        self.log.lock().expect("log").push(s.into());
    }

    fn start(&mut self, ctx: &egui::Context, name: &str, args: &[String]) {
        if self.job.is_some() {
            return;
        }
        let exe = std::env::current_exe().unwrap_or_else(|_| "OpaqsBamExtractor.exe".into());
        self.job_log = self.log.lock().expect("log").len();
        self.push(format!("\n$ OpaqsBamExtractor {}", args.join(" ")));
        let extracts = args.first().is_some_and(|a| a == "extract");
        if extracts {
            self.unfinished = args
                .iter()
                .position(|a| a == "--out")
                .and_then(|i| args.get(i + 1).cloned());
        }
        let mut readers = Vec::new();
        let mut c = util::cmd(&exe.to_string_lossy());
        c.args(args)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());
        match c.spawn() {
            Ok(mut child) => {
                for r in [
                    child
                        .stdout
                        .take()
                        .map(|s| Box::new(s) as Box<dyn std::io::Read + Send>),
                    child
                        .stderr
                        .take()
                        .map(|s| Box::new(s) as Box<dyn std::io::Read + Send>),
                ]
                .into_iter()
                .flatten()
                {
                    let log = Arc::clone(&self.log);
                    let ctx = ctx.clone();
                    readers.push(std::thread::spawn(move || {
                        // bytes, not `lines()`: a line that is not UTF-8 must not end the
                        // reading, which would break the child's pipe
                        let mut r = BufReader::new(r);
                        let mut line = Vec::new();
                        while matches!(r.read_until(b'\n', &mut line), Ok(1..)) {
                            let text = String::from_utf8_lossy(&line);
                            log.lock()
                                .expect("log")
                                .push(text.trim_end_matches(['\r', '\n']).to_string());
                            line.clear();
                            ctx.request_repaint();
                        }
                    }));
                }
                self.progress = (0, 0);
                self.status = format!("{name} running…");
                self.job = Some(Job {
                    child,
                    name: name.into(),
                    extracts,
                    readers,
                });
            }
            Err(e) => self.push(format!("ERROR: cannot start: {e}")),
        }
    }

    fn stop(&mut self) {
        if let Some(j) = &mut self.job {
            let _ = util::cmd("taskkill")
                .args(["/F", "/T", "/PID", &j.child.id().to_string()])
                .output();
            self.push("[stopped by user]");
        }
    }

    fn poll(&mut self) {
        {
            let log = self.log.lock().expect("log");
            let from = self.job_log.min(log.len());
            for l in log[from..].iter().rev().take(40) {
                if let Some(r) = l
                    .split_once(") chr")
                    .and_then(|(a, _)| a.rsplit_once('('))
                    .map(|x| x.1)
                    && let Some((n, m)) = r.split_once('/')
                    && let (Ok(n), Ok(m)) = (n.parse(), m.parse())
                {
                    self.progress = (n, m);
                    break;
                }
            }
        }
        // finished = the program has ended and its last lines are in the log
        if let Some(j) = &mut self.job
            && let Ok(Some(st)) = j.child.try_wait()
            && j.readers.iter().all(std::thread::JoinHandle::is_finished)
        {
            if st.success() && j.extracts {
                self.unfinished = None;
            }
            self.status = format!(
                "{} finished: {}",
                j.name,
                if st.success() {
                    "OK".to_string()
                } else {
                    format!("FAILED ({st})")
                }
            );
            self.push(format!("[{}]", self.status));
            self.job = None;
        }
    }

    fn extract_args(&self) -> Vec<String> {
        let mut a = vec![
            "extract".into(),
            "--bam".into(),
            self.bam.clone(),
            "--ref".into(),
            self.reference.clone(),
            "--template".into(),
            self.template(),
            "--out".into(),
            self.out_path(),
        ];
        if self.sex > 0 {
            a.extend(["--sex".into(), ["", "male", "female"][self.sex].into()]);
        }
        if !self.chroms.trim().is_empty() {
            // the extractor reads the list as typed (and refuses what is not a chromosome)
            a.extend(["--chroms".into(), self.chroms.trim().into()]);
        }
        for (on, f) in [
            (self.indels, "--include-indels"),
            (self.baq, "--baq"),
            (self.resume, "--resume"),
        ] {
            if on {
                a.push(f.into());
            }
        }
        if self.hemi_double {
            a.extend(["--hemizygous-style".into(), "double".into()]);
        }
        a
    }
}

/// A path field. Without a filter it names a file to write: its dialog is a save dialog, which
/// takes a new name and asks before it returns an existing one.
fn file_row(ui: &mut egui::Ui, label: &str, v: &mut String, filter: Option<(&str, &[&str])>) {
    ui.horizontal(|ui| {
        let l = ui.add_sized([110.0, 20.0], egui::Label::new(label));
        // the field carries its label's name, so screen readers announce it
        ui.add(egui::TextEdit::singleline(v).desired_width(ui.available_width() - 80.0))
            .labelled_by(l.id);
        if ui.button("Browse…").clicked() {
            let d = rfd::FileDialog::new();
            let picked = match filter {
                Some((n, e)) => d.add_filter(n, e).pick_file(),
                None => d.add_filter("23andMe text", &["txt"]).save_file(),
            };
            if let Some(p) = picked {
                *v = p.to_string_lossy().into_owned();
            }
        }
    });
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        self.poll();
        // OPAQS_AUTORUN="<cli args>": drive one job through the real GUI path (test hook)
        if !self.autorun_done
            && let Ok(a) = std::env::var("OPAQS_AUTORUN")
        {
            self.autorun_done = true;
            let a: Vec<String> = a.split_whitespace().map(String::from).collect();
            self.start(&ctx, "Autorun", &a);
        }
        if self.job.is_none() {
            opaqs_bam_extractor::shot::self_shot(&ctx);
        }
        if self.job.is_some() {
            ctx.request_repaint_after(std::time::Duration::from_millis(250));
        }
        egui::Panel::top("top").show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.heading(RichText::new("OpaqsBamExtractor").strong());
                ui.label(
                    RichText::new(format!(
                        "v{} · built-in Rust BAM engine (no samtools needed)",
                        util::VERSION
                    ))
                    .weak(),
                );
            });
        });
        egui::Panel::bottom("status").show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.label(&self.status);
                let (n, m) = self.progress;
                if m > 0 {
                    ui.add(
                        egui::ProgressBar::new(n as f32 / m as f32)
                            .text(format!("{n}/{m} chromosomes"))
                            .desired_width(300.0),
                    );
                }
            });
        });
        egui::Panel::left("settings")
            .resizable(true)
            .default_size(520.0)
            .min_size(440.0)
            .show(ui, |ui| {
                egui::ScrollArea::vertical().show(ui, |ui| {
                    ui.label(RichText::new("1. Inputs").strong());
                    file_row(ui, "BAM", &mut self.bam, Some(("BAM", &["bam"])));
                    file_row(
                        ui,
                        "Reference",
                        &mut self.reference,
                        Some(("FASTA", &["gz", "fa", "fasta"])),
                    );
                    ui.horizontal(|ui| {
                        ui.add_sized([110.0, 20.0], egui::Label::new("SNP list"));
                        ui.radio_value(&mut self.tpl, Tpl::Dbsnp, "dbSNP common (~38M)");
                        ui.radio_value(&mut self.tpl, Tpl::Own, "My own list");
                    });
                    match self.tpl {
                        Tpl::Dbsnp => file_row(
                            ui,
                            "dbSNP file",
                            &mut self.dbsnp,
                            Some(("VCF", &["gz", "vcf"])),
                        ),
                        Tpl::Own => file_row(
                            ui,
                            "My list",
                            &mut self.own_list,
                            Some(("23andMe text / VCF", &["txt", "vcf", "gz"])),
                        ),
                    }
                    ui.label(
                        RichText::new(
                            "The positions the program reads from the BAM. dbSNP comes with \
                             OpaqsBamExtractor_Setup; your own list is any 23andMe-format file \
                             or VCF.",
                        )
                        .weak()
                        .small(),
                    );
                    file_row(ui, "Output (opt.)", &mut self.out, None);
                    ui.label(
                        RichText::new(format!("-> {}", self.out_path()))
                            .weak()
                            .small(),
                    );
                    ui.separator();
                    ui.label(RichText::new("2. Options").strong());
                    ui.horizontal(|ui| {
                        ui.label("Sex");
                        for (i, s) in ["auto", "male", "female"].iter().enumerate() {
                            ui.radio_value(&mut self.sex, i, *s);
                        }
                    });
                    ui.horizontal(|ui| {
                        ui.label("Chromosomes");
                        ui.add(
                            egui::TextEdit::singleline(&mut self.chroms)
                                .hint_text("all  (or e.g. 21,22,X)")
                                .desired_width(180.0),
                        );
                    });
                    ui.horizontal(|ui| {
                        ui.checkbox(&mut self.indels, "Include indels (I/D)");
                        ui.checkbox(&mut self.hemi_double, "Double hemizygous (AA, not A)");
                    });
                    ui.horizontal(|ui| {
                        ui.checkbox(&mut self.resume, "Resume");
                        ui.checkbox(&mut self.baq, "BAQ (slower)");
                    });
                    ui.separator();
                    ui.label(RichText::new("3. Run").strong());
                    let idle = self.job.is_none();
                    ui.horizontal(|ui| {
                        if ui
                            .add_enabled(idle, egui::Button::new("Analyze BAM (QC)"))
                            .clicked()
                        {
                            if let Some(e) = Self::blank(&[("BAM file", &self.bam)]) {
                                self.push(e);
                            } else {
                                let a = vec!["bamqc".into(), "--bam".into(), self.bam.clone()];
                                self.start(&ctx, "BAM QC", &a);
                            }
                        }
                        if ui
                            .add_enabled(
                                idle,
                                egui::Button::new(RichText::new("Extract 23andMe").strong()),
                            )
                            .clicked()
                        {
                            // An empty --template would fall back to the default template
                            // in the child: never run on a list the user did not choose.
                            let tpl = self.template();
                            if let Some(e) = Self::blank(&[
                                ("BAM file", &self.bam),
                                ("reference FASTA", &self.reference),
                                ("SNP list file", &tpl),
                            ]) {
                                self.push(e);
                            } else if !self.chroms.trim().is_empty()
                                && let Err(e) = util::chrom_list(&self.chroms)
                            {
                                self.push(format!("ERROR: {e}"));
                            } else {
                                let a = self.extract_args();
                                self.start(&ctx, "Extract", &a);
                            }
                        }
                        if ui
                            .add_enabled(
                                !idle,
                                egui::Button::new(RichText::new("Stop").color(Color32::LIGHT_RED)),
                            )
                            .clicked()
                        {
                            self.stop();
                        }
                    });
                    ui.separator();
                    ui.label(RichText::new("4. Check the result (optional)").strong());
                    file_row(
                        ui,
                        "23andMe file",
                        &mut self.compare,
                        Some(("23andMe text", &["txt"])),
                    );
                    file_row(
                        ui,
                        "Caller VCF",
                        &mut self.dragen,
                        Some(("VCF", &["gz", "vcf"])),
                    );
                    ui.horizontal(|ui| {
                        // the file the checks read: the output of the extraction above
                        let out = if self.bam.trim().is_empty() {
                            self.out.clone()
                        } else {
                            self.out_path()
                        };
                        if ui
                            .add_enabled(idle, egui::Button::new("Compare with 23andMe file"))
                            .on_hover_text(
                                "How many genotypes agree with another 23andMe-format file of the \
                                 same person: an array, or an earlier extract",
                            )
                            .clicked()
                        {
                            if let Some(e) = Self::blank(&[
                                ("output file", &out),
                                ("23andMe file to compare with", &self.compare),
                            ]) {
                                self.push(e);
                            } else {
                                self.warn_if_old(&out);
                                let a = vec!["validate".into(), out.clone(), self.compare.clone()];
                                self.start(&ctx, "Compare", &a);
                            }
                        }
                        if ui
                            .add_enabled(idle, egui::Button::new("Double-check"))
                            .on_hover_text(
                                "Integrity of the result, and agreement with the 23andMe file and \
                                 with a variant caller's VCF of the same sample",
                            )
                            .clicked()
                        {
                            if let Some(e) = Self::blank(&[
                                ("output file", &out),
                                ("23andMe file to compare with", &self.compare),
                                ("caller VCF", &self.dragen),
                            ]) {
                                self.push(e);
                            } else {
                                self.warn_if_old(&out);
                                let a = vec![
                                    "doublecheck".into(),
                                    out.clone(),
                                    "--compare".into(),
                                    self.compare.clone(),
                                    "--dragen".into(),
                                    self.dragen.clone(),
                                ];
                                self.start(&ctx, "Double-check", &a);
                            }
                        }
                    });
                    ui.separator();
                    ui.label(
                        RichText::new("5. Trio (independent check vs parents' arrays)").strong(),
                    );
                    file_row(ui, "Father", &mut self.father, Some(("23andMe", &["txt"])));
                    file_row(ui, "Mother", &mut self.mother, Some(("23andMe", &["txt"])));
                    ui.horizontal(|ui| {
                        if ui
                            .add_enabled(idle, egui::Button::new("Run trio check"))
                            .clicked()
                        {
                            let out = if self.bam.trim().is_empty() {
                                self.out.clone()
                            } else {
                                self.out_path()
                            };
                            if let Some(e) = Self::blank(&[
                                ("output file", &out),
                                ("father's file", &self.father),
                                ("mother's file", &self.mother),
                            ]) {
                                self.push(e);
                            } else {
                                self.warn_if_old(&self.out_path());
                                let a = vec![
                                    "trio".into(),
                                    self.out_path(),
                                    self.father.clone(),
                                    self.mother.clone(),
                                ];
                                self.start(&ctx, "Trio", &a);
                            }
                        }
                        if ui.button("Open output folder").clicked()
                            && let Some(d) = Path::new(&self.out_path()).parent()
                        {
                            let _ = std::process::Command::new("explorer.exe").arg(d).spawn();
                        }
                        if ui.button("Clear log").clicked() {
                            self.log.lock().expect("log").clear();
                        }
                    });
                });
            });
        egui::CentralPanel::default().show(ui, |ui| {
            let log = self.log.lock().expect("log");
            egui::ScrollArea::both()
                .stick_to_bottom(true)
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    for l in log.iter() {
                        let col = if l.starts_with("ERROR") || l.contains("FAILED") {
                            Color32::LIGHT_RED
                        } else if l.contains("WARNING") {
                            Color32::from_rgb(240, 190, 90)
                        } else if l.contains(">>>") {
                            Color32::from_rgb(110, 200, 120)
                        } else {
                            ui.visuals().text_color()
                        };
                        ui.label(RichText::new(l).monospace().color(col));
                    }
                });
        });
    }
}

impl Drop for App {
    fn drop(&mut self) {
        self.stop();
    }
}

pub fn run() -> eframe::Result {
    let go = |renderer: eframe::Renderer| {
        let options = eframe::NativeOptions {
            viewport: egui::ViewportBuilder::default()
                .with_title(TITLE)
                .with_icon(egui::IconData {
                    rgba: opaqs_bam_extractor::icon::draw(64).into_iter().flatten().collect(),
                    width: 64,
                    height: 64,
                })
                // fits a 1208x783 remote-desktop session
                .with_inner_size([1180.0, 730.0])
                .with_min_inner_size([900.0, 560.0]),
            renderer,
            ..Default::default()
        };
        eframe::run_native(
            TITLE,
            options,
            Box::new(|cc| {
                cc.egui_ctx.set_theme(egui::Theme::Dark);
                Ok(Box::new(App::new()))
            }),
        )
    };
    go(eframe::Renderer::Wgpu).or_else(|_| go(eframe::Renderer::Glow))
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui_kittest::Harness;
    use egui_kittest::kittest::Queryable;

    fn harness() -> Harness<'static, App> {
        let mut h = Harness::builder()
            .with_size(egui::vec2(1180.0, 730.0))
            .build_eframe(|_cc| App::new());
        h.run_steps(2);
        h
    }

    fn log_has(h: &Harness<'_, App>, text: &str) -> bool {
        h.state().log.lock().expect("log").iter().any(|l| l == text)
    }

    #[test]
    fn the_output_name_says_what_is_in_the_file() {
        let mut a = App::new();
        a.bam = "x/NA1.bam".into();
        a.out.clear();
        let name = |a: &App| {
            Path::new(&a.out_path())
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
        };
        a.tpl = Tpl::Own;
        let full = name(&a);
        assert_eq!(full.as_deref(), Some("NA1_OpaqsBamExtractor_23andMe.txt"));
        a.chroms = "21 x".into();
        assert_eq!(
            name(&a).as_deref(),
            Some("NA1_OpaqsBamExtractor_23andMe_chr21-X.txt")
        );
        a.chroms.clear();
        a.tpl = Tpl::Dbsnp;
        a.indels = true;
        assert_eq!(
            name(&a).as_deref(),
            Some("NA1_OpaqsBamExtractor_23andMe_dbSNP_indels.txt")
        );
        a.out = " my.txt ".into();
        assert_eq!(a.out_path(), "my.txt", "a typed name is used as typed");
    }

    /// The list reaches the extractor as typed: joined up, "1 2" was chromosome 12.
    #[test]
    fn chromosomes_are_passed_as_typed() {
        let mut a = App::new();
        a.chroms = " 1 2 ".into();
        let args = a.extract_args();
        let i = args.iter().position(|x| x == "--chroms").expect("--chroms");
        assert_eq!(args[i + 1], "1 2");
    }

    /// A finished job's "(25/25) chr..." line must not fill the next job's progress bar.
    #[test]
    fn progress_starts_over_with_each_job() {
        let mut a = App::new();
        a.push("[OpaqsBamExtractor] (25/25) chrMT done: 1 called");
        a.poll();
        assert_eq!(a.progress, (25, 25));
        a.progress = (0, 0);
        a.job_log = a.log.lock().expect("log").len();
        a.poll();
        assert_eq!(a.progress, (0, 0));
        a.push("[OpaqsBamExtractor] (1/3) chr1 done: 1 called");
        a.poll();
        assert_eq!(a.progress, (1, 3));
        // "Clear log" while a job runs
        a.log.lock().expect("log").clear();
        a.poll();
    }

    #[test]
    fn checks_say_when_the_file_is_from_an_earlier_run() {
        let dir = tempfile::tempdir().expect("dir");
        let out = dir.path().join("o.txt").to_string_lossy().into_owned();
        let mut a = App::new();
        let warned = |a: &App| {
            a.log
                .lock()
                .expect("log")
                .iter()
                .any(|l| l.starts_with("WARNING"))
        };
        a.unfinished = Some(out.clone());
        a.warn_if_old(&out);
        assert!(!warned(&a), "there is no file to be misled by");
        std::fs::write(&out, "old").expect("write");
        a.warn_if_old("another.txt");
        assert!(!warned(&a));
        a.warn_if_old(&out);
        assert!(warned(&a));
    }

    /// A blank field must stop the action in the GUI: the child CLI would read a blank argument
    /// as "use the default", which can be another person's BAM.
    #[test]
    fn blank_fields_stop_the_action_instead_of_falling_back_to_defaults() {
        let mut h = harness();
        h.state_mut().bam.clear();
        h.get_by_label("Analyze BAM (QC)").click();
        h.run_steps(2);
        assert!(h.state().job.is_none(), "QC started with no BAM");
        assert!(log_has(&h, "ERROR: no BAM file is set"));

        h.state_mut().bam = "x.bam".into();
        h.state_mut().reference.clear();
        h.get_by_label("Extract 23andMe").click();
        h.run_steps(2);
        assert!(h.state().job.is_none(), "Extract started with no reference");
        assert!(log_has(&h, "ERROR: no reference FASTA is set"));

        // a list that is not a list of chromosomes: "1 23" must not start anything
        h.state_mut().reference = "ref.fa".into();
        h.state_mut().tpl = Tpl::Own;
        h.state_mut().own_list = "sites.txt".into();
        h.state_mut().chroms = "1 23".into();
        h.get_by_label("Extract 23andMe").click();
        h.run_steps(2);
        assert!(h.state().job.is_none(), "Extract started for chromosome 23");

        // the checks name their files in the window: nothing comes from a settings file unseen
        h.state_mut().compare.clear();
        h.get_by_label("Compare with 23andMe file").click();
        h.run_steps(2);
        assert!(h.state().job.is_none(), "compared with no file to compare");
        assert!(log_has(&h, "ERROR: no 23andMe file to compare with is set"));
        h.state_mut().compare = "array.txt".into();
        h.state_mut().dragen.clear();
        h.get_by_label("Double-check").click();
        h.run_steps(2);
        assert!(h.state().job.is_none(), "double-check with no VCF");
        assert!(log_has(&h, "ERROR: no caller VCF is set"));

        h.state_mut().father.clear();
        h.get_by_label("Run trio check").click();
        h.run_steps(2);
        assert!(
            h.state().job.is_none(),
            "trio started with no father's file"
        );
        assert!(log_has(&h, "ERROR: no father's file is set"));
    }
}
