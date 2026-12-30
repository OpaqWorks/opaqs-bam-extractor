//! GUI test hook shared by both programs.
use eframe::egui;

/// `OPAQS_SHOT=<file.bmp>`: save the rendered window after a few frames, then exit. GPU
/// surfaces are invisible to PrintWindow and to screen grabs on a locked/RDP desktop.
static SHOT: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

pub fn self_shot(ctx: &egui::Context) {
    let Some(path) = std::env::var_os("OPAQS_SHOT") else {
        return;
    };
    ctx.request_repaint();
    if ctx.cumulative_frame_nr() < 20 || SHOT.swap(true, std::sync::atomic::Ordering::SeqCst) {
        return;
    }
    let c2 = ctx.clone();
    ctx.request_screenshot(move |img| {
        let (w, h) = (img.size[0], img.size[1]);
        let mut b = Vec::with_capacity(54 + w * h * 4);
        let le = |b: &mut Vec<u8>, v: u32| b.extend_from_slice(&v.to_le_bytes());
        b.extend_from_slice(b"BM");
        le(&mut b, (54 + w * h * 4) as u32);
        le(&mut b, 0);
        le(&mut b, 54);
        le(&mut b, 40);
        le(&mut b, w as u32);
        le(&mut b, (h as u32).wrapping_neg()); // negative height = top-down rows
        b.extend_from_slice(&1u16.to_le_bytes());
        b.extend_from_slice(&32u16.to_le_bytes());
        for _ in 0..6 {
            le(&mut b, 0);
        }
        for p in &img.pixels {
            b.extend_from_slice(&[p.b(), p.g(), p.r(), 255]);
        }
        let _ = std::fs::write(&path, b);
        c2.send_viewport_cmd(egui::ViewportCommand::Close);
    });
}
