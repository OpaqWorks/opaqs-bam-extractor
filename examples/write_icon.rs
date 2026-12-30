//! Writes `assets/opaqs-bam-extractor.ico` from the picture in `src/icon.rs`, and with a path as
//! argument a PNG of 256 pixels there (to look at it).
fn main() -> std::io::Result<()> {
    let ico = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/assets/opaqs-bam-extractor.ico"
    );
    std::fs::write(ico, opaqs_bam_extractor::icon::ico())?;
    println!("wrote {ico}");
    if let Some(png) = std::env::args().nth(1) {
        std::fs::write(&png, opaqs_bam_extractor::icon::png(256))?;
        println!("wrote {png}");
    }
    Ok(())
}
