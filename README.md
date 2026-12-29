# pixel-art

Retro pixel art in the style of the BBC Micro, rendered to PNG and GIF.

`pixel-art` copies the BBC Micro's graphics system closely: screen modes,
logical and physical palettes, `GCOL` plotting actions, every `PLOT` code
(including the Graphics Extension ROM's circles, ellipses, arcs and flood
fills), the `VDU` byte stream, 8×8 text, and MODE 7 teletext. On top of
that it adds what you need for generative art: dithered shading, patterns,
sprites, curves, fractals, strange attractors, 3D solids, L-systems and
ready-made pieces for space scenes, landscapes and cities.

It is written with [BBC Micro Bot](https://www.bbcmicrobot.com/) in mind:
the API keeps the names and coordinates of BBC BASIC, so programs from
there port line for line, and you also get a modern Rust API.

| | | |
|:-:|:-:|:-:|
| ![space](gallery/space.png) | ![city](gallery/city.png) | ![sunset](gallery/sunset.png) |
| `examples/space.rs` | `examples/city.rs` | `examples/sunset.rs` |
| ![mandelbrot](gallery/mandelbrot.png) | ![solids](gallery/solids.png) | ![teletext](gallery/teletext.png) |
| `examples/maths.rs` | `examples/solids.rs` | `examples/teletext.rs` |

## Quick start

```toml
[dependencies]
pixel-art = { path = "../pixel-art" }   # or a git URL
```

```rust,no_run
use pixel_art::prelude::*;

fn main() -> pixel_art::Result<()> {
    let mut s = Screen::new(2);                                    // MODE 2: 160×256, 16 colours
    s.gradient(0, 0, 1280, 1024, &[BLUE, MAGENTA, RED, YELLOW], 90); // dithered sky
    s.gcol(0, YELLOW).circle_fill(640, 600, 180);                  // a sun
    s.gcol(0, BLACK).polygon_fill(&[(0, 0), (300, 420), (560, 160), (900, 500), (1280, 0)]);
    s.gcol(0, WHITE).text(16, 1008, "HELLO WORLD");
    s.save_png("hello.png")                                        // 1280×1024 PNG
}
```

Run the examples to fill `gallery/` with every image in this README:

```sh
for e in space city sunset landscape maths solids teletext bbc_basic animation; do
  cargo run --release --example $e
done
```

## The model in five minutes

**Modes.** `Screen::new(n)` opens a BBC screen mode:

| Mode | Pixels | Colours | Pixel shape |
|---|---|---|---|
| 0 | 640×256 | 2 | tall (1:2) |
| 1 | 320×256 | 4 | square |
| 2 | 160×256 | 16 (8 steady + 8 flashing) | wide (2:1) |
| 4 | 320×256 | 2 | square |
| 5 | 160×256 | 4 | wide (2:1) |
| 7 | 40×25 teletext, see [Teletext](#teletext-mode-7) | 8 | |

`ModeSpec::new(w, h, colours)` makes a custom screen (any size, up to 256
colours), and `.with_palette(...)` gives it any palette (`palettes::C64`,
`palettes::ZX_SPECTRUM`, `palettes::CGA`, `palettes::grayscale(16)`, ...).

**Coordinates.** Every BBC mode uses the same 1280×1024 *logical* space with
(0, 0) at the **bottom-left**, so a picture draws the same in any mode. PNGs
come out at 1280×1024 by default, with the mode's pixel shape kept.

**Colours.** You draw with *logical* colours (0 to colours−1). The palette
maps each one to a *physical* colour, which is either one of the BBC's 16
(black, red, green, yellow, blue, magenta, cyan, white, then 8 flashing
pairs) or any RGB value:

```rust,no_run
# use pixel_art::prelude::*;
# let mut s = Screen::new(1);
s.palette(1, RED);                    // VDU 19,1,1,0,0,0
s.palette_rgb(2, Rgb::hex(0xFF8800)); // any RGB (as on the Archimedes)
s.gcol(0, 1);                         // draw in logical colour 1
s.gcol(3, 2);                         // ...or EOR colour 2 onto the screen
```

`gcol(action, colour)` takes the BBC actions: 0 set, 1 OR, 2 AND, 3 EOR,
4 invert, 5 no-op, 6 AND NOT, 7 OR NOT. Add 128 to the colour to set the
background colour. An action of 16 or more paints with an ECF pattern.

## API tour

### Primitives (`Screen`, `draw`)

```rust,no_run
# use pixel_art::prelude::*;
# let mut s = Screen::new(2);
s.move_to(100, 100).draw(600, 400);              // MOVE / DRAW
s.line(0, 0, 1279, 1023).dotted_line(0, 1023, 1279, 0);
s.thick_line(100, 900, 500, 700, 12);
s.rect(40, 40, 300, 200).rect_fill(400, 40, 300, 200);
s.triangle_fill(0, 0, 200, 400, 400, 0);
s.circle(640, 512, 200).ellipse_fill(640, 512, 300, 120);
s.ellipse_rotated(640, 512, 300, 120, 30, true);  // tilted 30°
s.arc(640, 512, 250, 0, 120).sector(640, 512, 250, 200, 260); // degrees
s.polygon_fill(&[(0, 0), (300, 600), (600, 0)]);
s.regular_polygon(900, 300, 150, 6, 0, true).star(300, 700, 120, 50, 5, 0, true);
s.bezier((0, 0), (300, 900), (900, -300), (1279, 600));
s.spline(&[(0, 500), (300, 700), (600, 300), (1279, 500)]);
s.catenary((100, 800), (1100, 800), 1.3);        // a hanging cable
s.fill(640, 512);                                 // flood fill
```

Points are `(x, y)` tuples or `[x, y]` arrays of any number type. Anything
that fills can paint a pattern instead of a flat colour:
`s.fg(Pattern::checker(RED, YELLOW))`.

### BBC BASIC compatibility (`plot`, `vdu`)

```rust,no_run
# use pixel_art::prelude::*;
# let mut s = Screen::new(1);
s.plot(4, 640, 512);                 // PLOT 4: move
s.plot(85, 900, 300);                // PLOT 85: filled triangle
s.plot(157, 700, 512);               // GXR PLOT 157: filled circle
vdu!(s => 19, 1, 4, 0, 0, 0);        // VDU 19: palette; `;` sends 16-bit words
vdu!(s => 25, 4, 100; 200;);         // VDU 25 = PLOT 4,100,200
s.vdu5().move_to(400, 900).print("TEXT AT THE GRAPHICS CURSOR");
s.vdu4().tab(2, 30).colour(2).print("TEXT IN THE TEXT WINDOW");
```

All of `VDU 0–31` and `127` work, including text and graphics windows,
`VDU 23` character definitions and ECF patterns, origin and cursor
control. See `examples/bbc_basic.rs` for whole programs translated.

### Shading and texture (`shade`, `pattern`)

```rust,no_run
# use pixel_art::prelude::*;
# let mut s = Screen::new(2);
s.set_dither(Dither::Bayer8);                     // or Bayer4, Noise, Checker, None
s.gradient(0, 0, 1280, 1024, &[BLUE, CYAN, WHITE], 90);   // angle in degrees
s.radial_gradient(640, 512, 400, &[YELLOW, RED, BLACK]);
s.sphere(640, 512, 300, &[BLACK, BLUE, CYAN, WHITE], (-1.0, 1.0, 1.0));
s.stipple_circle(640, 512, 300, WHITE, |_, _| 0.25); // 25% dithered "transparency"
s.glow(640, 512, 200, YELLOW, 0.8);
s.shade(&[BLACK, RED, YELLOW], |x, y| (x / 1280.0) * (y / 1024.0)); // any function
let photo = Image::load_png("photo.png").unwrap();
s.set_dither(Dither::FloydSteinberg);
s.draw_image(&photo, 0, 0, 1280, 1024);          // reduce a photo to the palette
let ship = Sprite::from_art("
    ..W..
    .WCW.
    WWWWW
    R.R.R", &[('W', WHITE), ('C', CYAN), ('R', RED)]); // '.' is transparent
s.sprite(&ship, 600, 500);
```

### Maths (`maths`, `geom`, `turtle`)

```rust,no_run
# use pixel_art::prelude::*;
use pixel_art::maths::{self, FractalView, Surface, Viewport};
use pixel_art::turtle::LSystem;
# let mut s = Screen::new(1);
let vp = Viewport::fit(&s, (-6.3, 6.3), (-1.5, 1.5), 0.08);
s.axes(&vp, 1.0, 0.5).graph(&vp, |x| x.sin());
s.graph_polar(&vp, 0.0, std::f64::consts::TAU, 2000, |t| (4.0 * t).cos());
s.polyline(&vp.map_all(&maths::lissajous(5.0, 4.0, 0.6, 2000)));
s.fractal(&FractalView::mandelbrot().iterations(60), &[BLUE, CYAN, YELLOW, RED]);
s.surface(&Surface::default(), |x, z| (x * x + z * z).sqrt().sin());
s.density(vp.map_all(&maths::clifford(-1.4, 1.6, 1.0, 0.7, 1_000_000)), &[1, 2, 3]);
s.lsystem(&LSystem::plant().expand(5), 25.0, (100.0, 0.0, 500.0, 1000.0));
```

Curves: `lissajous`, `rose`, `hypotrochoid`, `epitrochoid`, `harmonograph`,
`superformula`, `spiral`, `phyllotaxis`, `hilbert`. Attractors and IFS:
`clifford`, `de_jong`, `lorenz`, `barnsley_fern`, `chaos_game`. Fractals:
Mandelbrot, Julia, Burning Ship, Tricorn. L-systems: Koch, dragon,
Sierpiński, Hilbert, Gosper, plant, bush, or your own rules.

### 3D (`three`)

```rust,no_run
# use pixel_art::prelude::*;
use pixel_art::three::{Camera, Mesh, Vec3};
# let mut s = Screen::new(2);
let cam = Camera::default();
let cube = Mesh::cube().rotated(30.0, 40.0, 0.0);
s.gcol(0, WHITE).wireframe(&cube, &cam);
s.solid(&Mesh::icosahedron(), &cam, &[BLUE, CYAN, WHITE], Vec3::new(-1.0, 1.0, 2.0));
s.hidden_line(&Mesh::torus(1.0, 0.4, 36, 18).rotated(60.0, 0.0, 0.0), &cam);
```

Meshes: the five Platonic solids, sphere, torus, any `z = f(x, y)` surface,
or your own vertices and faces. Solids are lit and dithered, and drawn
back to front with back faces removed.

### Scenes (`scene`)

Ready-made parts for generative art, all seeded so the same seed gives the
same picture: `starfield`, `sparkle`, `nebula`, `galaxy`, `Planet` (bands,
craters, rings, atmosphere), `sky`, `sun`, `mountains`, `snowcaps`, `sea`,
`reflection`, `clouds`, `pine`, `forest`, `perspective_grid` and `skyline`.

```rust,no_run
# use pixel_art::prelude::*;
use pixel_art::scene::{self, Planet, Ring};
# let mut s = Screen::new(2);
let mut rng = Rng::new(1981);
scene::starfield(&mut s, &mut rng, 250, &[WHITE, CYAN, YELLOW]);
Planet::new(640, 512, 250, &[BLACK, RED, YELLOW, WHITE])
    .bands(7.0)
    .ring(Ring::new(&[RED, YELLOW, WHITE]))
    .draw(&mut s);
```

### Teletext (MODE 7)

```rust,no_run
use pixel_art::teletext::{codes::*, Teletext};
let mut t = Teletext::new();
for row in 0..2 {                                   // double height spans two rows
    t.put(0, row, &[ALPHA_BLUE, NEW_BACKGROUND, ALPHA_YELLOW, DOUBLE_HEIGHT]);
    t.print_at(6, row, "CEEFAX PAGE 100");
}
t.fill_column(0, 3..20, GRAPHICS_GREEN);            // mosaic graphics from row 3
t.sixels_where(1..40, |x, y| (x - 40) * (x - 40) + (y - 35) * (y - 35) < 200);
t.save_png("teletext.png").unwrap();
```

### Output (`export`)

```rust,no_run
# use pixel_art::prelude::*;
# let s = Screen::new(2);
s.save_png("out.png").unwrap();                                    // 1280×1024
s.save_png_with("small.png", &Export::scale(1)).unwrap();          // 640×512
s.save_png_with("tiny.png", &Export::native()).unwrap();           // one pixel per pixel
s.save_png_with("crt.png", &Export::crt()).unwrap();               // scanlines + border
s.save_flashing_gif("flash.gif", &Export::scale(1)).unwrap();      // flashing colours

let mut anim = Animation::new(Export::scale(1));                   // any animation
anim.push(&s, 10);                                                 // delay in 1/100 s
anim.save_gif("anim.gif").unwrap();
```

## Gallery

| | | |
|:-:|:-:|:-:|
| ![galaxy](gallery/galaxy.png) | ![landscape](gallery/landscape.png) | ![julia](gallery/julia.png) |
| ![surface](gallery/surface.png) | ![attractor](gallery/attractor.png) | ![spirograph](gallery/spirograph.png) |
| ![curves](gallery/curves.png) | ![lsystems](gallery/lsystems.png) | ![graphs](gallery/graphs.png) |
| ![torus](gallery/torus.png) | ![moire](gallery/moire.png) | ![gxr](gallery/gxr.png) |
| ![spiral](gallery/spiral.png) | ![tunnel](gallery/tunnel.gif) | ![spin](gallery/spin.gif) |

## Licence

MIT
