//! The icon and the version resource of both EXEs. A build without the Windows SDK only warns.
fn main() {
    const ICON: &str = "assets/opaqs-bam-extractor.ico";
    println!("cargo:rerun-if-changed={ICON}");
    println!("cargo:rerun-if-changed=build.rs");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows")
        && std::path::Path::new(ICON).exists()
    {
        let mut res = winresource::WindowsResource::new();
        res.set_icon(ICON);
        res.set("ProductName", "OpaqsBamExtractor");
        res.set(
            "FileDescription",
            "OpaqsBamExtractor: BAM to 23andMe-format genotypes",
        );
        res.set("LegalCopyright", "Copyright (C) 2026 Opaq");
        if let Err(e) = res.compile() {
            println!("cargo:warning=no icon resource: {e}");
        }
    }
}
