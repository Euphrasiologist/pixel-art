//! 3D: flat-shaded Platonic solids with dithered lighting, a hidden-line
//! torus, and a rotating icosahedron saved as an animated GIF.
//!
//! cargo run --release --example solids
use pixel_art::prelude::*;
use pixel_art::three::{Camera, Mesh, Vec3};

fn main() -> pixel_art::Result<()> {
    std::fs::create_dir_all("gallery")?;
    let light = Vec3::new(-0.6, 0.8, 0.9);

    let mut s = Screen::new(2);
    s.palette_rgb(8, Rgb::hex(0x101030));
    s.gradient(0, 0, 1280, 1024, &[8, BLACK], 90);
    let solids = [
        (Mesh::tetrahedron(), (240.0, 740.0), [RED, YELLOW, WHITE]),
        (Mesh::cube(), (640.0, 740.0), [BLUE, CYAN, WHITE]),
        (Mesh::octahedron(), (1040.0, 740.0), [GREEN, YELLOW, WHITE]),
        (Mesh::dodecahedron(), (420.0, 290.0), [RED, MAGENTA, WHITE]),
        (Mesh::icosahedron(), (860.0, 290.0), [BLUE, MAGENTA, CYAN]),
    ];
    for (i, (mesh, centre, ramp)) in solids.iter().enumerate() {
        let cam = Camera { centre: *centre, scale: 150.0, ..Camera::default() };
        let m = mesh.rotated(20.0 + i as f64 * 9.0, 30.0 + i as f64 * 17.0, 0.0);
        s.solid(&m, &cam, &[ramp[0], ramp[1], ramp[2]], light);
    }
    s.save_png("gallery/solids.png")?;

    // Hidden-line torus in MODE 0 (painter's algorithm: faces filled in
    // the background colour, edges in the foreground).
    let mut s = Screen::new(0);
    s.palette(1, CYAN);
    let torus = Mesh::torus(1.0, 0.42, 40, 20).rotated(58.0, 0.0, 18.0);
    s.hidden_line(&torus, &Camera { scale: 360.0, ..Camera::default() });
    s.save_png("gallery/torus.png")?;

    // A spinning icosahedron, MODE 1, as a GIF.
    let mut s = Screen::new(1);
    s.palette(1, BLUE).palette(2, MAGENTA).palette(3, WHITE);
    let mut anim = Animation::new(Export::scale(1));
    let cam = Camera { scale: 260.0, ..Camera::default() };
    for f in 0..36 {
        s.clg();
        let m = Mesh::icosahedron().rotated(f as f64 * 5.0, f as f64 * 10.0, 15.0);
        s.solid_outlined(&m, &cam, &[0, 1, 2, 3], light, Some(3));
        anim.push(&s, 6);
    }
    anim.save_gif("gallery/spin.gif")?;
    Ok(())
}
