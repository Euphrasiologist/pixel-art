//! Mathematical objects: fractals, the classic hidden-line "sombrero",
//! spirographs, strange attractors, L-systems and graphs.
//!
//! cargo run --release --example maths
use pixel_art::maths::{self, FractalView, Surface, Viewport};
use pixel_art::prelude::*;
use pixel_art::turtle::LSystem;

fn main() -> pixel_art::Result<()> {
    std::fs::create_dir_all("gallery")?;

    // --- Mandelbrot set, MODE 2: crisp contour bands, the 1980s way --------
    let mut s = Screen::new(2);
    s.set_dither(Dither::None);
    let view = FractalView::mandelbrot().at(-0.6, 0.0, 3.1).iterations(60).cycles(2.5);
    s.fractal(&view, &[BLUE, CYAN, GREEN, YELLOW, RED, MAGENTA, BLUE]);
    s.save_png("gallery/mandelbrot.png")?;

    // ... and a Julia set, dithered smoothly, in MODE 1.
    let mut s = Screen::new(1);
    s.palette(1, BLUE).palette(2, CYAN).palette(3, WHITE);
    let view = FractalView::julia(-0.8, 0.156).iterations(120).cycles(1.5);
    s.fractal(&view, &[0, 1, 2, 3]);
    s.save_png("gallery/julia.png")?;

    // --- The sombrero: a hidden-line surface plot, MODE 1 -------------------
    let mut s = Screen::new(1);
    s.palette(1, RED).palette(2, YELLOW).palette(3, WHITE);
    let surf = Surface {
        x_range: (-9.0, 9.0),
        z_range: (-9.0, 9.0),
        rows: 64,
        samples: 240,
        centre: (640.0, 330.0),
        size: 560.0,
        height: 360.0,
        tilt: 32.0,
        turn: 35.0,
        row_colours: vec![3, 3, 2, 1],
        ..Surface::default()
    };
    s.surface(&surf, |x, z| {
        let r = (x * x + z * z).sqrt();
        if r < 1e-9 { 1.0 } else { r.sin() / r }
    });
    s.gcol(0, 3).text(24, 1000, "SIN(R)/R");
    s.save_png("gallery/surface.png")?;

    // --- Spirograph, MODE 1, drawn with OR so overlapping colours mix:
    //     magenta (1) OR cyan (2) = white (3) where the curves cross.
    let mut s = Screen::new(1);
    s.palette(1, MAGENTA).palette(2, CYAN).palette(3, WHITE);
    let vp = Viewport::new((-1.0, 1.0), (-1.0, 1.0)).on(140, 0, 1140, 1024).equal_aspect();
    s.gcol(1, 1).polyline(&vp.map_all(&scale(&maths::hypotrochoid(10.0, 7.0, 6.5, 4000), 1.0 / 9.6)));
    s.gcol(1, 2).polyline(&vp.map_all(&scale(&maths::epitrochoid(5.0, 3.0, 4.0, 3000), 1.0 / 12.2)));
    s.gcol(1, 1).polyline(&vp.map_all(&scale(&maths::hypotrochoid(5.0, 3.0, 1.2, 2000), 0.16)));
    s.save_png("gallery/spirograph.png")?;

    // --- A Clifford strange attractor as a density plot, MODE 2 ------------
    let mut s = Screen::new(2);
    s.palette_rgb(8, Rgb::hex(0x1A1050));
    s.palette_rgb(9, Rgb::hex(0x5A1A8A));
    s.palette_rgb(10, Rgb::hex(0xC02A7A));
    s.palette_rgb(11, Rgb::hex(0xFF7A3A));
    s.palette_rgb(12, Rgb::hex(0xFFE08A));
    let vp = Viewport::new((-2.1, 2.1), (-1.8, 1.8)).equal_aspect();
    let pts = maths::clifford(-1.4, 1.6, 1.0, 0.7, 1_500_000);
    s.density(vp.map_all(&pts), &[8, 9, 10, 11, 12, WHITE]);
    s.save_png("gallery/attractor.png")?;

    // --- Curves in four graphics windows, MODE 1 --------------------------
    let mut s = Screen::new(1);
    s.palette(1, RED).palette(2, CYAN).palette(3, YELLOW);
    let panels = [(0.0, 512.0), (640.0, 512.0), (0.0, 0.0), (640.0, 0.0)];
    let curves = [
        ("LISSAJOUS 5:4", maths::lissajous(5.0, 4.0, 0.6, 2000)),
        ("ROSE 5/7", maths::rose(5.0, 7.0, 3000)),
        ("SUPERFORMULA", maths::superformula(6.0, 1.0, 7.0, 8.0, 1500)),
        ("HARMONOGRAPH", maths::harmonograph([2.0, 2.0, 3.01, 3.01], [0.0, 0.0, 1.57, 1.57], 0.012, 120.0, 6000)),
    ];
    for ((px, py), (name, pts)) in panels.iter().zip(curves.iter()) {
        let (x0, y0) = (*px, *py);
        s.graphics_window(x0, y0, x0 + 636.0, y0 + 508.0);
        s.gcol(0, 1).rect(x0 + 8.0, y0 + 8.0, 620, 492);
        let b = pixel_art::geom::bounds(pts).unwrap();
        let vp = Viewport::new((b.0, b.2), (b.1, b.3)).on(x0 + 40.0, y0 + 30.0, x0 + 600.0, y0 + 440.0).equal_aspect();
        s.gcol(0, 2).polyline(&vp.map_all(pts));
        s.gcol(0, 3).text(x0 + 24.0, y0 + 490.0, name);
    }
    s.reset_windows();
    s.save_png("gallery/curves.png")?;

    // --- L-systems, MODE 1 ---------------------------------------------------
    let mut s = Screen::new(1);
    s.palette(1, GREEN).palette(2, CYAN).palette(3, YELLOW);
    s.gcol(0, 2).lsystem(&LSystem::dragon().expand(10), 90.0, (40.0, 520.0, 600.0, 480.0));
    s.gcol(0, 3).lsystem(&LSystem::koch().expand(4), 60.0, (680.0, 540.0, 560.0, 440.0));
    let plant = LSystem::plant();
    s.gcol(0, 1).lsystem(&plant.expand(6), plant.angle, (20.0, 20.0, 600.0, 480.0));
    s.gcol(0, 2).lsystem(&LSystem::hilbert().expand(5), 90.0, (720.0, 40.0, 440.0, 440.0));
    s.save_png("gallery/lsystems.png")?;

    // --- Graph paper, MODE 0 --------------------------------------------------
    let mut s = Screen::new(0);
    s.palette(0, BLUE).palette(1, WHITE);
    let vp = Viewport::fit(&s, (-7.0, 7.0), (-1.6, 1.6), 64.0);
    s.set_dot_pattern(0b1000_1000).grid(&vp, 1.0, 0.5);
    s.axes(&vp, 1.0, 0.5);
    s.graph(&vp, |x| x.sin());
    s.graph(&vp, |x| (x * 0.5).cos() * 0.6);
    s.graph(&vp, |x| if x.abs() < 1e-9 { 1.4 } else { (2.0 * x).sin() / (2.0 * x) * 1.4 });
    s.text(80, 1000, "y = sin x,  y = 0.6 cos x/2,  y = 0.7 sin 2x / x");
    s.save_png("gallery/graphs.png")?;
    Ok(())
}

fn scale(pts: &[(f64, f64)], k: f64) -> Vec<(f64, f64)> {
    pts.iter().map(|&(x, y)| (x * k, y * k)).collect()
}
